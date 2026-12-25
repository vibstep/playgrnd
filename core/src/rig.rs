//! The rig: N cameras (N <= `MAXCAM`), each with its calibration, image stream, shutter, time model, states and
//! front-end role, from configuration (report/general_rig.md of the estimator directory; rigs/*.rig).
//!
//! Configuration = environment. A rig file (RIG=<name>: rigs/<name>.rig, built into the binary, or
//! <RIGDIR>/<name>.rig when RIGDIR is set; or RIG=<path>) holds
//! `KEY=value` lines (`#` comments, `$VAR` / `${VAR}` expanded from the environment, `${VAR:-default}` with a default); `apply_file` puts every key that
//! the environment does not already hold into the environment before anything reads it, so a key of the rig and an
//! environment switch are the same thing and any key can be overridden per run (CAM2_OFFSET=-2.4 ...). A rig file may
//! also hold the estimator's other switches (PHCAMS, PLS, ...).
//!
//! Per camera k (all optional; without them the camera is what today's switches make it: `legacy`):
//!   CAM<k>_NAME      a label for the log lines
//!   CAM<k>_CAL       calibration: `phcal:<line>` (line of PHCAL, the format of the front end's calibration file) or a
//!                    file in the format of RGBCAL (lines K: Fisheye624 at full size, E: camera to body, S: width height
//!                    radius, T: factory time offset and readout, s), or `vrs:rgb`: that text made from the factory
//!                    calibration of the recording PHVRS (feature vrs; also for CAM<k>_RECORDS: the RGB stream's records)
//!   CAM<k>_STREAM    images: `slam` (cam<k> of PHDIR or the SLAM stream k of PHVRS), `vrs:rgb` (the RGB stream of
//!                    PHVRS: JPEG), `png:<dir>` (PNG files <t_ns>.png of the RECORDS times), `none`
//!   CAM<k>_RECORDS   a camera that is not triggered with the filter's frames: its records, lines `t_ns,exposure_s,
//!                    gain`; an image goes with the first frame whose stamp is not earlier than its stamp - LEAD (ms, 5)
//!   CAM<k>_STEP      (1) only the records whose index is a multiple of STEP are used
//!   CAM<k>_TEMAX     (0) records whose exposure (ms) is longer are not used (every one too long: no observation)
//!   CAM<k>_BLURF     (0) records whose predicted rotational smear (px of the image as used) is longer are not used
//!   CAM<k>_BLURP     (0) an auxiliary camera: points whose predicted blur (px) is longer are not aligned in its image
//!   CAM<k>_BLURLOG   a file: per frame with a record, its smear and the point gate's numbers (timing.rs, photo)
//!   CAM<k>_DIAG      (0) the log line of the camera's residuals by motion blur
//!   CAM<k>_SHUTTER   global | rolling;  CAM<k>_READOUT (ms; first row to last; negative: the last row first)
//!   CAM<k>_OFFSET    time offset (ms): the true time of the image is stamp - offset
//!   CAM<k>_TIME      stamp | shift | pose | full: how an observation's time enters (timing.rs)
//!   CAM<k>_TMODEL    2 (the row term), 1 (one time per image), 0 (the image taken at the frame's stamp)
//!   CAM<k>_PLS       (shift cameras) the parasitic-light term of pls.rs; CAM<k>_EXPO: its exposures (csv)
//!   CAM<k>_WIN       min,max (ms) of an observation's time against its frame, or `auto`
//!   CAM<k>_STATES    letters of the states: r t (extrinsics) i (intrinsics) o (time offset) u (readout); else the
//!                    values are constants (factory / configured). Priors and walks: CAM<k>_ROTSIG (mrad), _TRSIG (mm),
//!                    _OFFSIG, _ROSIG (ms), _OFFRW, _RORW (ms / sqrt(s))
//!   CAM<k>_CHART     (1) a point first seen by this camera gets the camera's attitude at the row time as its chart
//!   CAM<k>_FE        slam (cameras 0, 1: the primary pair) | aux (an auxiliary camera: FOLLOW, MAKE, ANCHOR, PARTNER,
//!                    N, LEV, W, TRY, HOST, DEC, MAXR, THMAX: the options RGBUSE .. of the RGB camera) | none
//! Global: RIG_NCAM (number of cameras), RIG_NAME.
use crate::Real;
use crate::config::{env, env_str};

/// the largest number of cameras (the size of the per-camera arrays)
pub const MAXCAM: usize = 8;

/// `CAM<k>_<key>` from the environment
pub fn cam_str(k: usize, key: &str) -> Option<String> {
    env_str(&format!("CAM{}_{}", k, key)).filter(|s| !s.is_empty())
}
pub fn cam_num(k: usize, key: &str, dflt: Real) -> Real {
    match cam_str(k, key) {
        Some(v) => crate::fmt::atof(&v) as Real,
        None => dflt,
    }
}
pub fn cam_set(k: usize, key: &str) -> bool {
    cam_str(k, key).is_some()
}

fn expand(v: &str) -> String {
    let mut out = String::new();
    let b: Vec<char> = v.chars().collect();
    let mut i = 0;
    while i < b.len() {
        if b[i] == '$' && i + 1 < b.len() {
            let (name, next) = if b[i + 1] == '{' {
                let e = b[i + 2..].iter().position(|c| *c == '}').map(|p| i + 2 + p).unwrap_or(b.len());
                (b[i + 2..e].iter().collect::<String>(), e + 1)
            } else {
                let e = b[i + 1..].iter().position(|c| !(c.is_ascii_alphanumeric() || *c == '_')).map(|p| i + 1 + p).unwrap_or(b.len());
                (b[i + 1..e].iter().collect::<String>(), e)
            };
            // (${VAR:-default}: the default when VAR is unset or empty)
            let (name, dflt) = match name.split_once(":-") {
                Some((a, b)) => (a.to_string(), Some(b.to_string())),
                None => (name, None),
            };
            let val = std::env::var(&name).unwrap_or_default();
            out += &if val.is_empty() { dflt.unwrap_or_default() } else { val };
            i = next;
        } else {
            out.push(b[i]);
            i += 1;
        }
    }
    out
}

/// The rig files of `rigs/`, built into the binary: `RIG=<name>` needs no source tree, so a binary that is moved or
/// copied elsewhere still finds them. `RIGDIR=<dir>` reads `<dir>/<name>.rig` from disk instead.
pub const BUILTIN: &[(&str, &str)] = &[
    ("aria", include_str!("../rigs/aria.rig")),
    ("aria_rgb", include_str!("../rigs/aria_rgb.rig")),
    ("sim_c4", include_str!("../rigs/sim_c4.rig")),
    ("tumvi", include_str!("../rigs/tumvi.rig")),
];

/// the text of the built-in rig file `name`
pub fn builtin(name: &str) -> Option<&'static str> {
    BUILTIN.iter().find(|(n, _)| *n == name).map(|(_, t)| *t)
}

/// RIG=<name | path>: the keys of the rig file into the environment (those it does not hold already). Call first in
/// `main`, before anything reads the environment and before threads exist. Err: exit code.
/// A name (no '/', not ending in `.rig`) is a built-in rig file (`BUILTIN`), or `<RIGDIR>/<name>.rig` when RIGDIR is
/// set; anything else is a path.
pub fn apply_file() -> Result<Option<String>, i32> {
    let r = match env_str("RIG").filter(|s| !s.is_empty() && s != "none") {
        Some(r) => r,
        None => return Ok(None),
    };
    let rigdir = env_str("RIGDIR").filter(|s| !s.is_empty());
    let (path, txt) = if r.contains('/') || r.ends_with(".rig") || rigdir.is_some() {
        let path = if r.contains('/') || r.ends_with(".rig") { r.clone() } else { format!("{}/{}.rig", rigdir.unwrap_or_default(), r) };
        match std::fs::read_to_string(&path) {
            Ok(t) => (path, t),
            Err(_) => {
                eprintln!("RIG: cannot read {}", path);
                return Err(1);
            }
        }
    } else {
        match builtin(&r) {
            Some(t) => (format!("built-in {}", r), t.to_string()),
            None => {
                let names: Vec<&str> = BUILTIN.iter().map(|(n, _)| *n).collect();
                eprintln!("RIG: no built-in rig {} (built in: {}; RIG=<path> or RIGDIR=<dir> for a file)", r, names.join(", "));
                return Err(1);
            }
        }
    };
    let mut n = 0;
    for ln in txt.lines() {
        let ln = ln.split('#').next().unwrap_or("").trim();
        if ln.is_empty() {
            continue;
        }
        let (k, v) = match ln.split_once('=') {
            Some((k, v)) => (k.trim(), v.trim()),
            None => {
                eprintln!("RIG {}: not a KEY=value line: {}", path, ln);
                return Err(1);
            }
        };
        if std::env::var_os(k).is_none() {
            std::env::set_var(k, expand(v));
            n += 1;
        }
    }
    Ok(Some(format!("{} ({} keys set from it)", path, n)))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TimeMode {
    /// taken at the frame's stamp
    Stamp,
    /// the measurement shifted by the displacement over its time (pls.rs; no velocity / time columns)
    Shift,
    /// the residual at the moved pose (timing.rs), Jacobians on pose, extrinsics and time states
    Pose,
    /// as Pose, and on the frame's velocity
    Full,
}
impl TimeMode {
    pub fn parse(s: &str) -> Option<TimeMode> {
        match s {
            "stamp" => Some(TimeMode::Stamp),
            "shift" | "rigid" => Some(TimeMode::Shift),
            "pose" => Some(TimeMode::Pose),
            "full" => Some(TimeMode::Full),
            _ => None,
        }
    }
    pub fn name(&self) -> &'static str {
        match self {
            TimeMode::Stamp => "stamp",
            TimeMode::Shift => "shift",
            TimeMode::Pose => "pose",
            TimeMode::Full => "full",
        }
    }
    /// the observation is evaluated at the moved pose
    pub fn moved(&self) -> bool {
        matches!(self, TimeMode::Pose | TimeMode::Full)
    }
}

/// The front-end role of a camera
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FeRole {
    None,
    Slam,
    Aux,
}

/// one camera of the rig, as configured (values in SI units: s, rad, m)
#[derive(Clone, Debug)]
pub struct CamCfg {
    pub name: String,
    pub cal: String,
    pub stream: String,
    pub records: Option<String>,
    pub lead: f64,
    pub step: i64,
    /// (CAM<k>_TEMAX ms; the RGB camera: RGBTEMAX) a record whose exposure is longer is given to no frame (0: no bound)
    pub temax: f64,
    /// (CAM<k>_BLURF px; RGBBLURF) a record whose predicted rotational smear over its exposure (largest of the top,
    /// centre and bottom rows, px of the image as used) is longer is given to no frame (0: off); (CAM<k>_BLURP px;
    /// RGBBLURP) the front end does not align a point in its image whose predicted blur is longer (0: off);
    /// (CAM<k>_BLURLOG; RGBBLURLOG) a file: one line per frame with a record that passed TEMAX (timing.rs, photo)
    pub blurf: f64,
    pub blurp: f64,
    /// (CAM<k>_BLURTE ms; RGBBLURTE; 0: none) the point gate BLURP lets every point pass in an image whose exposure is
    /// at or under that (s here)
    pub blurte: f64,
    pub blurlog: Option<String>,
    /// (CAM<k>_DIAG; the RGB camera: RGBDIAG) the log line of its residuals by motion blur (timing.rs rs_done)
    pub diag: bool,
    pub rolling: bool,
    /// readout (s), time offset (s): None = from the calibration file's T line (or the legacy default)
    pub readout: Option<Real>,
    pub offset: Option<Real>,
    pub time: TimeMode,
    pub tmodel: i32,
    pub pls: bool,
    /// window of an observation's time (s), None: auto
    pub win: Option<[f64; 2]>,
    /// states: extrinsics rotation / position, intrinsics, time offset, readout
    pub st: [bool; 5],
    pub chart: bool,
    pub fe: FeRole,
    /// the camera was configured by the legacy switches of the RGB camera (RGB=1 / SIMRGB=1: its log lines keep
    /// their text)
    pub legacy_rgb: bool,
}

/// the rig as configured
#[derive(Clone, Debug)]
pub struct Rig {
    pub n: usize,
    pub name: String,
    pub cams: Vec<CamCfg>,
    /// RIG was given (the rig file's line is printed)
    pub from_file: Option<String>,
}

/// (the RGB camera, RGB=1) RGBCAL / RGBCSV not given: the recording PHVRS holds both (timing.rs `side_text`)
fn vrs_side() -> Option<String> {
    env_str("PHVRS").map(|_| VRS_RGB.to_string())
}
/// the value of CAM<k>_CAL / CAM<k>_RECORDS that takes the text from the RGB stream of the recording PHVRS (feature vrs)
pub const VRS_RGB: &str = "vrs:rgb";

/// the switches of pls.rs that turn it on (its `setup`)
pub fn pls_wanted() -> bool {
    env("PLS", 0.0) != 0.0 || env("PLSTD", 0.0) != 0.0 || env("PLSW", 0.0) != 0.0 || env_str("PLSLOG").is_some_and(|p| !p.is_empty()) || env("PLSRS", 0.0) > 0.0 || env("PLSCMP", 0.0) > 0.0
}

impl Rig {
    /// The rig from the environment (after `apply_file`): the CAM<k>_* keys, defaults from today's switches. `sim`: the
    /// simulation (three cameras unless SIMNCAM, camera 2 rolling with SIMRGB=1).
    pub fn load(sim: bool, file: Option<String>) -> Result<Rig, i32> {
        let rgb = if sim { env("SIMRGB", 0.0) > 0.0 } else { env("RGB", 0.0) > 0.0 };
        let n_dflt = if sim {
            env("SIMNCAM", 3.0) as usize
        } else if rgb {
            3
        } else {
            2
        };
        let n = env("RIG_NCAM", n_dflt as Real) as usize;
        if n == 0 || n > MAXCAM {
            eprintln!("RIG: {} cameras (1 .. {})", n, MAXCAM);
            return Err(1);
        }
        let cal_s = env_str("CAL").unwrap_or_default();
        let pls = !sim && pls_wanted();
        let mut cams = Vec::with_capacity(n);
        for k in 0..n {
            let leg_rgb = rgb && k == 2 && !cam_set(k, "TIME") && !cam_set(k, "SHUTTER");
            let time_d = if leg_rgb {
                if env("RGBJV", 1.0) > 0.0 {
                    "full"
                } else {
                    "pose"
                }
            } else if k < 2 && pls {
                "shift"
            } else {
                "stamp"
            };
            let ts = cam_str(k, "TIME").unwrap_or_else(|| time_d.to_string());
            let time = match TimeMode::parse(&ts) {
                Some(t) => t,
                None => {
                    eprintln!("RIG: CAM{}_TIME={} (stamp, shift, pose, full)", k, ts);
                    return Err(1);
                }
            };
            let sh = cam_str(k, "SHUTTER").unwrap_or_else(|| if leg_rgb { "rolling".into() } else { "global".into() });
            let rolling = match sh.as_str() {
                "rolling" => true,
                "global" => false,
                _ => {
                    eprintln!("RIG: CAM{}_SHUTTER={} (global, rolling)", k, sh);
                    return Err(1);
                }
            };
            let ms = |key: &str, legacy: Option<&str>| -> Option<Real> {
                if let Some(v) = cam_str(k, key) {
                    return Some(1e-3 * crate::fmt::atof(&v) as Real);
                }
                match legacy {
                    Some(l) if leg_rgb && env_str(l).is_some() => Some(1e-3 * env(l, 0.0)),
                    _ => None,
                }
            };
            let win = match cam_str(k, "WIN") {
                Some(w) if w != "auto" => {
                    let v: Vec<f64> = w.split(',').filter_map(|x| x.trim().parse::<f64>().ok()).collect();
                    if v.len() != 2 || !(v[0] <= v[1]) {
                        eprintln!("RIG: CAM{}_WIN={} (min,max in ms)", k, w);
                        return Err(1);
                    }
                    Some([1e-3 * v[0], 1e-3 * v[1]])
                }
                _ => None,
            };
            // states: the rig's letters, or the CAL tokens (r<k> t<k> i<k> oc<k> ro<k>; tc, ro: camera 2)
            let st = match cam_str(k, "STATES") {
                Some(s) => [s.contains('r'), s.contains('t'), s.contains('i'), s.contains('o'), s.contains('u')],
                None => [cal_s.contains(&format!("r{}", k)), cal_s.contains(&format!("t{}", k)), cal_s.contains(&format!("i{}", k)), cal_tok_offset(&cal_s, k), cal_tok_readout(&cal_s, k)],
            };
            let fe_s = cam_str(k, "FE").unwrap_or_else(|| if k < 2 { "slam".into() } else if leg_rgb && !sim { "aux".into() } else { "none".into() });
            let fe = match fe_s.as_str() {
                "slam" if k < 2 => FeRole::Slam,
                "aux" if k >= 2 => FeRole::Aux,
                "none" => FeRole::None,
                _ => {
                    eprintln!("RIG: CAM{}_FE={} (slam: cameras 0 and 1; aux: cameras 2 ..; none)", k, fe_s);
                    return Err(1);
                }
            };
            let c = CamCfg {
                name: cam_str(k, "NAME").unwrap_or_else(|| if leg_rgb { "RGB".into() } else { format!("CAM{}", k) }),
                cal: cam_str(k, "CAL").unwrap_or_else(|| if k < 2 { format!("phcal:{}", k) } else if leg_rgb && !sim { env_str("RGBCAL").or_else(vrs_side).unwrap_or_default() } else { String::new() }),
                stream: cam_str(k, "STREAM").unwrap_or_else(|| if k < 2 { "slam".into() } else if leg_rgb && !sim { "vrs:rgb".into() } else { "none".into() }),
                records: cam_str(k, "RECORDS").or_else(|| if leg_rgb && !sim { env_str("RGBCSV").or_else(vrs_side) } else { None }),
                lead: 1e-3 * f64::from(cam_num(k, "LEAD", if leg_rgb { env("RGBLEAD", 5.0) } else { 5.0 })),
                step: (cam_num(k, "STEP", if leg_rgb { env("RGBSTEP", 1.0) } else { 1.0 }) as i64).max(1),
                temax: 1e-3 * f64::from(cam_num(k, "TEMAX", if leg_rgb { env("RGBTEMAX", 0.0) } else { 0.0 })),
                blurf: f64::from(cam_num(k, "BLURF", if leg_rgb { env("RGBBLURF", 0.0) } else { 0.0 })),
                blurp: f64::from(cam_num(k, "BLURP", if leg_rgb { env("RGBBLURP", 0.0) } else { 0.0 })),
                blurte: 1e-3 * f64::from(cam_num(k, "BLURTE", if leg_rgb { env("RGBBLURTE", 0.0) } else { 0.0 })),
                blurlog: cam_str(k, "BLURLOG").or_else(|| if leg_rgb { env_str("RGBBLURLOG").filter(|s| !s.is_empty()) } else { None }),
                diag: cam_num(k, "DIAG", if leg_rgb { env("RGBDIAG", 0.0) } else { 0.0 }) > 0.0,
                rolling,
                readout: ms("READOUT", Some("RGBRO")),
                offset: ms("OFFSET", Some("RGBTD")),
                time,
                tmodel: cam_num(k, "TMODEL", if leg_rgb { env("RGBMODEL", 2.0) } else { 2.0 }) as i32,
                pls: k < 2 && pls && time == TimeMode::Shift && cam_num(k, "PLS", 1.0) > 0.0 || k >= 2 && cam_num(k, "PLS", 0.0) > 0.0,
                win,
                st,
                chart: cam_num(k, "CHART", if leg_rgb { env("RGBCHART", 1.0) } else { 1.0 }) > 0.0,
                fe,
                legacy_rgb: leg_rgb,
            };
            if (c.st[3] || c.st[4]) && !c.time.moved() {
                eprintln!("RIG: camera {}: its time offset / readout as states need CAM{}_TIME=pose or full (it is {})", k, k, c.time.name());
                return Err(1);
            }
            if c.st[4] && !c.rolling {
                eprintln!("RIG: camera {}: a readout state for a global-shutter camera", k);
                return Err(1);
            }
            if c.pls && c.time != TimeMode::Shift {
                eprintln!("RIG: camera {}: the parasitic-light term (CAM{}_PLS) is a shift (CAM{}_TIME=shift)", k, k, k);
                return Err(1);
            }
            cams.push(c);
        }
        Ok(Rig { n, name: env_str("RIG_NAME").unwrap_or_else(|| if file.is_some() { env_str("RIG").unwrap_or_default() } else { "legacy".into() }), cams, from_file: file })
    }
    /// some camera is evaluated at the moved pose
    pub fn any_moved(&self) -> bool {
        self.cams.iter().any(|c| c.time.moved())
    }
    /// the line of the log (printed only when the rig came from a file or a CAM<k>_ key: the default runs keep their
    /// log lines)
    pub fn describe(&self) -> String {
        let mut s = format!("RIG {}: {} cameras", self.name, self.n);
        for (k, c) in self.cams.iter().enumerate() {
            s += &format!(
                "; {} {} ({}): {} {}{}, time {}{}, states {}{}{}{}{}, fe {:?}",
                k,
                c.name,
                c.stream,
                if c.rolling { "rolling" } else { "global" },
                c.readout.map(|r| format!("readout {} ms ", crate::fmt::g6(1e3 * r))).unwrap_or_default(),
                c.offset.map(|o| format!("offset {} ms", crate::fmt::g6(1e3 * o))).unwrap_or_default(),
                c.time.name(),
                if c.pls { " + PLS" } else { "" },
                if c.st[0] { "r" } else { "" },
                if c.st[1] { "t" } else { "" },
                if c.st[2] { "i" } else { "" },
                if c.st[3] { "o" } else { "" },
                if c.st[4] { "u" } else { "" },
                c.fe
            );
        }
        s
    }
}

/// is a key CAM<k>_* set for any camera (then the rig's line is printed)
pub fn any_cam_key() -> bool {
    std::env::vars().any(|(k, _)| k.starts_with("CAM") && k.as_bytes().get(3).is_some_and(|c| c.is_ascii_digit()) && k.contains('_'))
}

/// (once per process, before the calibration is set up) with a rig file or a CAM<k>_* key: the rig's line is printed and
/// the states the rig asks for (CAM<k>_STATES) go into CAL as tokens
pub fn cal_tokens(rig: &Rig) {
    if !(rig.from_file.is_some() || any_cam_key()) {
        return;
    }
    eprintln!("{}", rig.describe());
    let mut cal = env_str("CAL").unwrap_or_default();
    let n0 = cal.len();
    for (k, c) in rig.cams.iter().enumerate() {
        if cam_str(k, "STATES").is_none() {
            continue;
        }
        for (on, tok) in c.st.iter().zip(["r", "t", "i", "oc", "ro"]) {
            let t = format!("{}{}", tok, k);
            if *on && !cal.contains(&t) {
                cal += &format!(",{}", t);
            }
        }
    }
    if cal.len() != n0 {
        std::env::set_var("CAL", &cal);
        eprintln!("RIG: CAL={}", cal);
    }
}

/// CAL tokens of the time offset of camera k: `oc<k>`, and `tc` (RGB=1: camera 2)
pub fn cal_tok_offset(s: &str, k: usize) -> bool {
    s.contains(&format!("oc{}", k)) || (k == 2 && s.contains("tc"))
}
/// CAL tokens of the readout of camera k: `ro<k>`, and `ro` not followed by a digit (RGB=1: camera 2)
pub fn cal_tok_readout(s: &str, k: usize) -> bool {
    if s.contains(&format!("ro{}", k)) {
        return true;
    }
    if k != 2 {
        return false;
    }
    let b = s.as_bytes();
    let mut i = 0;
    while let Some(p) = s[i..].find("ro") {
        let j = i + p + 2;
        if j >= b.len() || !b[j].is_ascii_digit() {
            return true;
        }
        i = j;
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn tokens() {
        assert!(cal_tok_offset("r0t0i2tc", 2) && !cal_tok_offset("r0t0i2tc", 3));
        assert!(cal_tok_offset("oc3", 3) && !cal_tok_offset("oc3", 2));
        assert!(cal_tok_readout("r2t2tcro", 2) && cal_tok_readout("ro2", 2) && !cal_tok_readout("ro3", 2) && cal_tok_readout("ro3", 3));
        assert!(cal_tok_readout("gmrotd", 2) && !cal_tok_readout("gmro4td", 2));
        assert_eq!(expand("a${HOME}b"), format!("a{}b", std::env::var("HOME").unwrap_or_default()));
        assert_eq!(expand("x$NOT_SET_HERE_Y/z"), "x/z");
        assert_eq!(expand("${NOT_SET_HERE_Y:-vrs:rgb}"), "vrs:rgb");
        assert_eq!(expand("a${HOME:-x}b"), format!("a{}b", std::env::var("HOME").unwrap_or_default()));
    }
    #[test]
    fn builtin_rigs() {
        // every built-in rig is the file of rigs/ and holds only KEY=value lines
        for (n, t) in BUILTIN {
            let disk = std::fs::read_to_string(format!("{}/rigs/{}.rig", env!("CARGO_MANIFEST_DIR"), n)).unwrap();
            assert_eq!(*t, disk, "rig {}", n);
            for ln in t.lines() {
                let ln = ln.split('#').next().unwrap_or("").trim();
                assert!(ln.is_empty() || ln.contains('='), "rig {}: {}", n, ln);
            }
        }
        assert!(builtin("aria").is_some() && builtin("nonesuch").is_none());
    }
}
