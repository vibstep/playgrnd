//! (KFSHARP) Keyframes at sharp frames. In low light the image smear (the image motion over the exposure caused by
//! the head's rotation) changes from frame to frame; a keyframe hosts and anchors points, so it should be a sharp one.
//!
//!   KFSHARP=<gap s> (0: off)   the frame judged by the keyframe decision (`Brk::slide`) is ALSO made a keyframe when at
//!                              least `gap` seconds have passed since the last keyframe and its predicted smear is at
//!                              most KFSHARPPX pixels (1.5): the first sharp frame after the gap. The ordinary rule
//!                              (KFTHR, KFGAP) keeps acting next to it.
//!   KFSHARPONLY=1 (0)          in addition, the ordinary rule may not make a keyframe at a frame whose predicted smear
//!                              is above KFSHARPPX, unless KFSHARPMAX seconds (3) have passed since the last keyframe:
//!                              keyframes are moved to sharp frames instead of added. Never suppressed: the first
//!                              keyframe of the run, a query frame of the matcher rigs (MR), a frame whose smear is
//!                              unknown (no exposure).
//!   KFSHARPEXP=<ms> (0)        the two rules act only on frames whose exposure is at least this (0: always)
//!   KFSHARPLOG=<n> (0)         every n-th frame (by frame number) a line "KFSHARPF frame t exposure_ms smear_px kf rule"
//!
//! The predicted smear of a frame: the length (pixels) of the image motion over the exposure caused by the body's
//! rotation, at the principal point of each SLAM camera, the larger of the two (pls.rs `smear_seg`), from the frame's
//! gyroscope line at its stamp minus its gyroscope bias estimate (`Win::xb_frsh`: the row-time model's data when it
//! is on, else the exposures and gyroscope rates loaded for PHXBLUR / KFSHARP alone, pls.rs `xb_setup`).
use crate::brk::Brk;
use crate::cam::Kb;
use crate::config::env;
use crate::fmt::g6;
use crate::mat::*;
use crate::Real;

/// (KFSHARP) switches, state and statistics
#[derive(Default)]
pub struct KfSharp {
    pub on: bool,
    /// KFSHARP (s), KFSHARPPX (px), KFSHARPONLY, KFSHARPMAX (s), KFSHARPEXP (s), KFSHARPLOG
    pub gap: f64,
    pub px: Real,
    pub only: bool,
    pub max: f64,
    pub exp: f64,
    pub log_n: i32,
    /// the camera models of the two SLAM cameras (PHCAL)
    pub kb: [Kb; 2],
    /// time of the last keyframe (any rule)
    pub last_t: f64,
    /// times of all keyframes
    pub kf_t: Vec<f64>,
    /// frames judged; keyframes by the ordinary rule (the first frame included), added by KFSHARP, suppressed by
    /// KFSHARPONLY, made by a matcher query alone; frames at or below KFSHARPPX, frames of unknown smear
    pub n: [i64; 7],
}

/// the switch is set (pls.rs: the smear's inputs are loaded for it)
pub fn wanted() -> bool {
    env("KFSHARP", 0.0) > 0.0
}

/// (tolerance of the time comparisons, s: the stamps are rounded to nanoseconds, a gap of 0.6 s is six frames apart)
const TEPS: f64 = 1e-4;

impl Brk {
    /// (main, after pls.rs `setup`) the switches; Err: exit code. `real`: a run on a recording; `nfr`: its frames.
    pub fn kfs_setup(&mut self, real: bool, nfr: usize) -> Result<(), i32> {
        let gap = f64::from(env("KFSHARP", 0.0));
        let only = env("KFSHARPONLY", 0.0) > 0.0;
        if !(gap > 0.0) {
            if only {
                eprintln!("KFSHARPONLY: needs KFSHARP=<gap s>");
                return Err(1);
            }
            return Ok(());
        }
        if !real {
            eprintln!("KFSHARP: only in runs on a recording (the exposures)");
            return Err(1);
        }
        if !self.ph.kb_ok {
            eprintln!("KFSHARP: PHCAL (the camera models the smear is computed with) not readable");
            return Err(1);
        }
        // the smear's inputs: from the row-time model (PLS) or loaded for PHXBLUR / KFSHARP alone (pls.rs)
        let known = (0..nfr as i32)
            .filter(|&id| match self.w.xb_frsh(&crate::points::Fr { id, ..Default::default() }) {
                Some(xs) => (0..2).any(|c| xs.te[c].is_finite() && xs.te[c] > 0.0),
                None => false,
            })
            .count();
        if known == 0 {
            eprintln!("KFSHARP: no exposure of camera 0 or 1 ($PHDIR/cam<k>/expo.csv or CAM<k>_EXPO): the predicted smear needs them");
            return Err(1);
        }
        let k = &mut self.kfs;
        k.on = true;
        k.gap = gap;
        k.px = env("KFSHARPPX", 1.5);
        k.only = only;
        k.max = f64::from(env("KFSHARPMAX", 3.0));
        k.exp = 1e-3 * f64::from(env("KFSHARPEXP", 0.0));
        k.log_n = env("KFSHARPLOG", 0.0) as i32;
        k.kb = self.ph.kb;
        k.last_t = f64::NEG_INFINITY;
        eprintln!(
            "KFSHARP: a keyframe also at the first frame with predicted smear <= {} px at least {} s after the last keyframe{}{}; frames with exposure {} of {} (smear data from {})",
            g6(k.px),
            g6(gap as Real),
            if only { format!("; the ordinary rule suppressed at frames above {} px unless {} s have passed (KFSHARPONLY)", g6(k.px), g6(k.max as Real)) } else { String::new() },
            if k.exp > 0.0 { format!("; only at exposures >= {} ms", g6((1e3 * k.exp) as Real)) } else { String::new() },
            known,
            nfr,
            if self.w.pls.on { "the row-time model" } else { "the exposures and gyroscope rates loaded alone" }
        );
        Ok(())
    }

    /// (KFSHARP) the predicted smear of frame `fi` of the window (px; the larger of the two SLAM cameras, at their
    /// principal points) and its exposure (s; the larger of the two); None where unknown
    pub fn kfs_smear(&self, fi: usize) -> (Option<Real>, Option<f64>) {
        let f = &self.w.fr[fi];
        let xs = match self.w.xb_frsh(f) {
            Some(x) => x,
            None => return (None, None),
        };
        let (mut sm, mut te): (Option<Real>, Option<f64>) = (None, None);
        for c in 0..2 {
            let t = xs.te[c];
            // (KFSHARP, open) the exposure of a frame is the larger of the two cameras' (they are set together on
            // Aria); a camera whose exposure is unknown does not count
            if t.is_finite() && t > 0.0 {
                te = Some(te.map_or(t, |a| a.max(t)));
            }
            let kb = &self.kfs.kb[c];
            // (the image centre: the principal point of the camera model)
            if let Some(g) = crate::pls::smear_seg(kb, &self.w.rc[c], &xs.om, t, c, &V2::new(kb.cx, kb.cy)) {
                let l = g.norm();
                sm = Some(sm.map_or(l, |a| a.max(l)));
            }
        }
        (sm, te)
    }

    /// (KFSHARP, from `slide`) the keyframe decision for frame `fi` of the window: `kf_ord` what the ordinary rule
    /// decided, `first` the first keyframe of the run, `query` a query frame of the matcher rigs (a keyframe whatever
    /// this returns). Returns the decision of the ordinary rule and of KFSHARP together.
    pub fn kfs_judge(&mut self, fi: usize, kf_ord: bool, first: bool, query: bool) -> bool {
        let (t, fid) = (self.w.fr[fi].t, self.w.fr[fi].id);
        let (sm, te) = self.kfs_smear(fi);
        let k = &mut self.kfs;
        k.n[0] += 1;
        let sharp = matches!(sm, Some(s) if s <= k.px);
        let smeared = matches!(sm, Some(s) if s > k.px);
        k.n[5] += sharp as i64;
        k.n[6] += sm.is_none() as i64;
        // (KFSHARPEXP) the rules act only at this exposure or longer; never at the first keyframe of the run
        let acts = !first && (k.exp <= 0.0 || matches!(te, Some(e) if e >= k.exp));
        let since = t - k.last_t;
        let mut kf = kf_ord;
        let mut rule = if first { "first" } else if kf_ord { "ordinary" } else { "-" };
        if acts {
            if kf_ord && k.only && smeared && since < k.max - TEPS {
                kf = false;
                k.n[3] += 1;
                rule = "suppressed";
            } else if !kf_ord && sharp && since >= k.gap - TEPS {
                kf = true;
                k.n[2] += 1;
                rule = "sharp";
            }
        }
        if kf && kf_ord {
            k.n[1] += 1;
        }
        if query && !kf {
            k.n[4] += 1;
            rule = if rule == "suppressed" { "suppressed, matcher query" } else { "matcher query" };
        }
        if kf || query {
            k.last_t = t;
            k.kf_t.push(t);
        }
        if k.log_n > 0 && fid % k.log_n == 0 {
            eprintln!(
                "KFSHARPF {} {:.6} {} {} {} {}",
                fid,
                t,
                te.map_or("nan".to_string(), |e| g6((1e3 * e) as Real)),
                sm.map_or("nan".to_string(), |s| g6(s)),
                if kf || query { "kf" } else { "no" },
                rule
            );
        }
        kf
    }

    /// (KFSHARP) the line at the end of the run
    pub fn kfs_report(&self) {
        let k = &self.kfs;
        if !k.on {
            return;
        }
        let mut d: Vec<f64> = k.kf_t.windows(2).map(|w| w[1] - w[0]).collect();
        let mean = if d.is_empty() { 0.0 } else { d.iter().sum::<f64>() / d.len() as f64 };
        d.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        let med = if d.is_empty() { 0.0 } else if d.len() % 2 == 1 { d[d.len() / 2] } else { 0.5 * (d[d.len() / 2 - 1] + d[d.len() / 2]) };
        let nj = k.n[0].max(1) as f64;
        eprintln!(
            "  KFSHARP: frames judged {}, keyframes {}: by the ordinary rule {} (the first included), added by KFSHARP {}, by a matcher query alone {}; suppressed by KFSHARPONLY {}; time between keyframes mean {} s median {} s; frames at or below {} px {} % (smear unknown {} %)",
            k.n[0],
            k.kf_t.len(),
            k.n[1],
            k.n[2],
            k.n[4],
            k.n[3],
            g6(mean as Real),
            g6(med as Real),
            g6(k.px),
            g6((100.0 * k.n[5] as f64 / nj) as Real),
            g6((100.0 * k.n[6] as f64 / nj) as Real)
        );
    }
}
