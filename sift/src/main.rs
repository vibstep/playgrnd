//! srif-sift track <recording.vrs> <times.txt> <calibration.txt> <calibration.json> <trajectory> <out prefix>
//!
//! The tracker alone on a recording, with a stored trajectory in the place of the filter's estimate (what an
//! earlier prototype did): for comparisons of its stages on one trajectory, and for a tracks file without the filter.
//!   times.txt         the capture time (ns) of every rig, one per line (rig k is frame k * STEP of the filter's run)
//!   calibration.txt   the two grey cameras, as the estimator's PHCAL with PHARIA=1 (aria.rs)
//!   calibration.json  the cameras' rotations in the body: "cam0" / "cam1" with "T_b_s": {"qvec": [x, y, z, w]}
//!   trajectory        lines "t x y z qw qx qy qz ..." (the estimate made at each frame); <trajectory>.seg or .srcseg:
//!                     the starts of its segments (third column, s), where the standing place rigs are given up
//! Written: <out>.log (the counters, also printed), <out>.places.txt, <out>.revisits.txt, <out>.feat.txt (features
//! per image), and with ROWS=1 <out>.rows.txt ("F frame t", then the frame's "O", "K", "D" lines as a tracks file
//! has them, identifiers from 30000000).
//! Environment: STEP (2), KMAX (rigs), THREADS, LAGS, REV (1), PD, PA, PN, PS0, MINAGE, RAD, NCAND, PSTART, VMAX (2;
//! 0: no vehicle rule), VHOLD (60), OTIE (1: ties only among the "O" rows), NFEAT (900), SIG (0.225,0.036), SOLVER (5), ITERS;
//! THIN (0; 1: the lattice rule of tracker.rs) with LT0 (2), LA0 (45), LG (1.5), LNEAR (0), LBOOST (0), LADMIT (1), LSYNC (-1);
//! CANDANG (0; 1: the NCAND candidates counted after the view-angle test), NCANDOLD (0), OLDAGE (120).
use rayon::prelude::*;
use srif_sift::aria::{parse_cal, AriaCam};
use srif_sift::tracker::{image_part, Pose, TrackOpts, Tracker, M3};
use srif_sift::{extract, row_sigma, ImgFeat, SiftOpts};
use srif_vrs::Recording;
use std::io::Write;
use std::sync::Arc;
use std::time::Instant;

fn ev(k: &str, d: f64) -> f64 {
    std::env::var(k).ok().and_then(|v| v.trim().parse::<f64>().ok()).unwrap_or(d)
}

fn quat_r(x: f64, y: f64, z: f64, w: f64) -> M3 {
    let n = (x * x + y * y + z * z + w * w).sqrt();
    let (x, y, z, w) = (x / n, y / n, z / n, w / n);
    [
        [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - z * w), 2.0 * (x * z + y * w)],
        [2.0 * (x * y + z * w), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - x * w)],
        [2.0 * (x * z - y * w), 2.0 * (y * z + x * w), 1.0 - 2.0 * (x * x + y * y)],
    ]
}

/// the rotation of "cam<c>" in the body from the calibration file: the first "qvec": [x, y, z, w] after its name
fn cam_rot(txt: &str, c: usize) -> Option<M3> {
    let a = txt.find(&format!("\"cam{}\"", c))?;
    let b = a + txt[a..].find("\"qvec\"")?;
    let l = b + txt[b..].find('[')? + 1;
    let r = l + txt[l..].find(']')?;
    let v: Vec<f64> = txt[l..r].split(',').filter_map(|x| x.trim().parse::<f64>().ok()).collect();
    if v.len() != 4 {
        return None;
    }
    Some(quat_r(v[0], v[1], v[2], v[3]))
}

fn fail(m: String) -> ! {
    eprintln!("srif-sift: {}", m);
    std::process::exit(1)
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    if a.len() < 8 || a[1] != "track" {
        eprintln!("usage: srif-sift track <recording.vrs> <times.txt> <calibration.txt> <calibration.json> <trajectory> <out prefix>");
        std::process::exit(1);
    }
    let nth = ev("THREADS", 0.0) as usize;
    if nth > 0 {
        rayon::ThreadPoolBuilder::new().num_threads(nth).build_global().ok();
    }
    let rec = Recording::open(&a[2]).unwrap_or_else(|e| fail(e));
    rec.set_max_readers(2);
    let times: Vec<i64> = std::fs::read_to_string(&a[3]).unwrap_or_else(|e| fail(format!("{}: {}", a[3], e))).split_ascii_whitespace().filter_map(|x| x.parse().ok()).collect();
    let cams: [AriaCam; 2] = std::fs::read_to_string(&a[4]).ok().and_then(|t| parse_cal(&t)).unwrap_or_else(|| fail(format!("{}: not a calibration of two cameras", a[4])));
    let cj = std::fs::read_to_string(&a[5]).unwrap_or_else(|e| fail(format!("{}: {}", a[5], e)));
    let cam_r: [M3; 2] = match (cam_rot(&cj, 0), cam_rot(&cj, 1)) {
        (Some(x), Some(y)) => [x, y],
        _ => fail(format!("{}: no rotations of cam0 and cam1", a[5])),
    };
    // the trajectory: (time ns, pose)
    let mut traj: Vec<(i64, Pose)> = Vec::new();
    for l in std::fs::read_to_string(&a[6]).unwrap_or_else(|e| fail(format!("{}: {}", a[6], e))).lines() {
        let v: Vec<f64> = l.split_ascii_whitespace().take(8).filter_map(|x| x.parse().ok()).collect();
        if v.len() == 8 {
            traj.push(((v[0] * 1e9).round() as i64, Pose { p: [v[1], v[2], v[3]], r: quat_r(v[5], v[6], v[7], v[4]) }));
        }
    }
    let mut seg: Vec<i64> = Vec::new();
    for ext in [".seg", ".srcseg"] {
        if let Ok(t) = std::fs::read_to_string(format!("{}{}", a[6], ext)) {
            seg = t.lines().filter(|l| !l.trim().is_empty() && !l.starts_with('#')).filter_map(|l| l.split_ascii_whitespace().nth(2).and_then(|x| x.parse::<f64>().ok())).map(|s| (s * 1e9).round() as i64).skip(1).collect();
            break;
        }
    }
    let step = ev("STEP", 2.0).max(1.0) as usize;
    let mut o = TrackOpts::default();
    if let Ok(v) = std::env::var("LAGS") {
        o.lags = v.split(',').filter_map(|x| x.trim().parse().ok()).collect();
    }
    o.rev = ev("REV", 1.0) as usize;
    o.pd = ev("PD", o.pd);
    o.pa = ev("PA", o.pa);
    o.pn = ev("PN", o.pn as f64) as usize;
    o.ps0 = ev("PS0", o.ps0);
    o.minage = ev("MINAGE", o.minage);
    o.rad = ev("RAD", o.rad);
    o.ncand = ev("NCAND", o.ncand as f64) as usize;
    o.cand_ang = ev("CANDANG", 0.0) > 0.0;
    o.ncand_old = ev("NCANDOLD", 0.0) as usize;
    o.oldage = ev("OLDAGE", o.oldage);
    o.pstart = ev("PSTART", o.pstart);
    o.vmax = ev("VMAX", o.vmax);
    o.vhold = ev("VHOLD", o.vhold);
    o.ties_only = ev("OTIE", 1.0) > 0.0;
    o.thin = ev("THIN", 0.0) as u8;
    o.lt0 = ev("LT0", o.lt0);
    o.la0 = ev("LA0", o.la0);
    o.lg = ev("LG", o.lg);
    o.lnear = ev("LNEAR", o.lnear);
    o.lboost = ev("LBOOST", o.lboost);
    o.ladmit = ev("LADMIT", 1.0) > 0.0;
    o.lsync = ev("LSYNC", -1.0) as i32;
    o.m.iters = ev("ITERS", o.m.iters as f64) as usize;
    o.m.solver = ev("SOLVER", o.m.solver as f64) as usize;
    let so = SiftOpts { nfeatures: ev("NFEAT", 900.0) as usize, ..Default::default() };
    let sig: (f64, f64) = std::env::var("SIG").ok().and_then(|v| v.split_once(',').and_then(|(x, y)| Some((x.trim().parse().ok()?, y.trim().parse().ok()?)))).unwrap_or((0.225, 0.036));
    let n = times.len().min(ev("KMAX", 1e9) as usize);
    let out = &a[7];
    let mk = |ext: &str| std::io::BufWriter::new(std::fs::File::create(format!("{}{}", out, ext)).unwrap_or_else(|e| fail(format!("{}{}: {}", out, ext, e))));
    let mut f_feat = mk(".feat.txt");
    let mut f_rows = if ev("ROWS", 0.0) > 0.0 { Some(mk(".rows.txt")) } else { None };
    let mut trk = Tracker::new(o.clone());
    let (mut t_read, mut t_sift, mut t_match, mut t_step) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    let (mut ti, mut si) = (0usize, 0usize);
    let (mut n_dark, mut n_noimg) = (0u64, 0u64);
    let t_all = Instant::now();
    for k in 0..n {
        let ts = times[k];
        let t = ts as f64 * 1e-9;
        // the poses up to this rig (every frame of the trajectory, for the speed); the rig's own if within 2 ms
        let mut pose = None;
        while ti < traj.len() && traj[ti].0 <= ts + 2_000_000 {
            trk.note_pose(traj[ti].0 as f64 * 1e-9, Some(traj[ti].1.p));
            if (traj[ti].0 - ts).abs() < 2_000_000 {
                pose = Some(traj[ti].1);
            }
            ti += 1;
        }
        let mut d_seg: Vec<i32> = Vec::new();
        while si < seg.len() && ts >= seg[si] {
            d_seg.extend(trk.restart(false));
            si += 1;
        }
        let t0 = Instant::now();
        let im: Vec<Option<srif_vrs::Image>> = (0..2).map(|c| rec.image_at(Recording::slam(c), ts).ok().filter(|i| i.channels == 1)).collect();
        let (Some(i0), Some(i1)) = (&im[0], &im[1]) else {
            n_noimg += 1;
            continue;
        };
        t_read += t0.elapsed().as_secs_f64();
        let t0 = Instant::now();
        let fe: Vec<(Arc<ImgFeat>, bool)> = [i0, i1]
            .par_iter()
            .enumerate()
            .map(|(c, i)| {
                let f = extract(&i.d, i.w, i.h, &so);
                let dark = f.dark;
                let cam = cams[c];
                (
                    Arc::new(ImgFeat::from_feats(f, |x, y| {
                        let r = cam.unproject(f64::from(x), f64::from(y));
                        [r[0] as f32, r[1] as f32, r[2] as f32]
                    })),
                    dark,
                )
            })
            .collect();
        t_sift += t0.elapsed().as_secs_f64();
        n_dark += fe[0].1 as u64 + fe[1].1 as u64;
        let _ = writeln!(f_feat, "{} {} {}", k, fe[0].0.n(), fe[1].0.n());
        let feat = [fe[0].0.clone(), fe[1].0.clone()];
        let t0 = Instant::now();
        let ip = image_part(k, feat.clone(), &trk.older_for(k), &o);
        t_match += t0.elapsed().as_secs_f64();
        let t0 = Instant::now();
        let frame = (k * step) as i32;
        let mut r = trk.step(ip, frame, t, pose, &cam_r);
        t_step += t0.elapsed().as_secs_f64();
        d_seg.append(&mut r.d);
        if let Some(w) = f_rows.as_mut() {
            if !(r.o.is_empty() && r.k.is_empty() && d_seg.is_empty()) {
                let _ = writeln!(w, "F {} {:.9}", frame, t);
                for (tag, rows) in [("O", &r.o), ("K", &r.k)] {
                    for x in rows.iter() {
                        let ray = feat[x.cam as usize].ray[x.feat as usize];
                        let _ = writeln!(w, "{} {} {} {:.7} {:.7} {:.4}", tag, 30_000_000 + x.id, x.cam, ray[0] / ray[2], ray[1] / ray[2], row_sigma(sig, x.size));
                    }
                }
                for d in &d_seg {
                    let _ = writeln!(w, "D {}", d);
                }
            }
        }
        if (k + 1) % 500 == 0 {
            eprintln!("rig {} of {}: {:.0} s", k + 1, n, t_all.elapsed().as_secs_f64());
        }
    }
    let wall = t_all.elapsed().as_secs_f64();
    let nr = trk.st.rigs.max(1) as f64;
    let mut s = format!("srif-sift track: {} rigs of {} ({} without images), step {}, {} threads\n", trk.st.rigs, a[2], n_noimg, step, rayon::current_num_threads());
    s += &trk.summary();
    s += &format!("  images under the dark threshold {}\n", n_dark);
    s += &format!(
        "  time (wall, s): {:.1} in all; per rig (ms): images {:.1}, features {:.1}, backward matches {:.1}, revisits and rows {:.1}; per frame of the run {:.1} ms\n",
        wall,
        1e3 * t_read / nr,
        1e3 * t_sift / nr,
        1e3 * t_match / nr,
        1e3 * t_step / nr,
        1e3 * (t_read + t_sift + t_match + t_step) / (nr * step as f64)
    );
    print!("{}", s);
    let _ = mk(".log").write_all(s.as_bytes());
    let mut w = mk(".places.txt");
    let lat = o.thin == 1;
    let _ = writeln!(w, "# rig frame t path_m retired_at_rig(-1: standing){}", if lat { " level" } else { "" });
    for p in &trk.place_log {
        if lat {
            let _ = writeln!(w, "{} {} {:.6} {:.3} {} {}", p.k, p.frame, p.t, p.s, p.retired_at, p.lev);
        } else {
            let _ = writeln!(w, "{} {} {:.6} {:.3} {}", p.k, p.frame, p.t, p.s, p.retired_at);
        }
    }
    let mut w = mk(".revisits.txt");
    let _ = writeln!(w, "# rig place_rig cam cam_of_place inliers(0: refused) dist_m angle_rad age_s");
    for r in &trk.rev_log {
        let _ = writeln!(w, "{} {} {} {} {} {:.3} {:.3} {:.1}", r.k, r.place, r.cam, r.cam_place, r.inl, r.dist, r.ang, r.age);
    }
}
