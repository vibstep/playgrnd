//! `srif evalmodel <tracks.txt> <trajectory> <calibration table> <out dir> [<observations>]`: the filter's cost terms
//! evaluated OFFLINE on a stored (smoothed) trajectory and calibration path, with the filter's own code, so that a
//! transcription of the model elsewhere (a batch) can be checked term by term. Nothing is estimated; no run is made.
//!
//! **Setup.** As `srif bridge`: the run's settings come from the environment exactly as for `srif real` (give it the
//! run's environment: run.sh with a stand-in binary, as bridge.sh does), and `bridge::setup` builds what `srif real`
//! builds before its first frame: `io::load_rig` (frame times, the inertial samples of every frame interval, noise
//! densities, bias walks, gravity, the Earth's rate), `timing::pre_setup`, `calx::load_raw`, `timing::setup`,
//! `cal::setup` (calibration columns, priors `rx`, walk `cal_w`, the safe start: hold, `w_infl`, `w_open`, focal
//! coupling). Images and label maps are not read.
//!
//! **Inputs.** `<trajectory>`: lines of `io::traj_line` (one per frame, matched to the recording's frames by time);
//! `<calibration table>`: the 4th output of `srif smooth` (`# prev t sub <name>:c <name>:s ...`, one row per
//! calibration step: the walk of every added frame (sub 0) and the release of the safe start (sub 1); the values are
//! those of the OLD copy of the step, i.e. the calibration of frame `prev`'s solve). EVCOL=s (default) uses the
//! smoothed columns, EVCOL=c the causal ones.
//!
//! **Stage A** (always): files in `<out dir>`:
//!   imu.txt       per pair of consecutive lines k -> k+1 the inertial factor of the frame of line k+1 (optimize.rs
//!                 `add_frame`: `predict` from state k with `Win::imu_c` of that frame's samples, covariance from zero,
//!                 whitening `whiten(cov)`), the error e = boxminus(x_{k+1}, predict(x_k)) and r = L^-1 e
//!   imu_cov.txt   per pair the full 15 x 15 covariance (upper triangle by rows)
//!   walk.txt      per calibration step the whitened walk / release rows on the stored path, per column group
//!   walk_rows.txt the same rows, every column
//!   prior.txt     the prior rows rx (c0 - factory) at the first step
//!   totals.txt    totals per group
//! **Stage B** (EVSTAGE=ab, with `<observations>`): see `obs_stage`. EVFITCAM=<c> fits every point on the rows of
//! camera c alone (anchor: its first row there; a point with fewer than two rows of that camera is left out) and
//! evaluates the rows of the other cameras at that point: the offset of a point's rows between cameras. EVXC=1
//! appends to every row of obs.txt `| ex ey fit` (pixels per 1/m: how the predicted pixel moves with the point's
//! inverse distance, i.e. the epipolar direction of the row; 1 when the row is in the fit) and to every point of
//! points.txt the sd of its inverse distance from the fit's whitened rows.
use crate::Real;
use crate::calx::CalVals;
use crate::fmt::g;
use crate::mat::*;
use crate::nav::*;
use crate::qr::whiten;
use std::io::Write;

/// a trajectory line
#[derive(Clone, Debug)]
pub struct TLine {
    pub t: f64,
    pub x: Nav,
}
pub fn parse_traj(text: &str) -> Result<Vec<TLine>, String> {
    let mut out = Vec::new();
    for (k, s) in text.lines().enumerate() {
        if s.trim().is_empty() || s.starts_with('#') {
            continue;
        }
        let tok: Vec<&str> = s.split_whitespace().collect();
        if tok.len() != 21 {
            return Err(format!("line {}: {} fields, not a trajectory line of 21", k + 1, tok.len()));
        }
        let f: Vec<f64> = tok[..17].iter().map(|t| t.parse::<f64>().map_err(|_| format!("line {}: {}", k + 1, t))).collect::<Result<Vec<f64>, String>>()?;
        let r = |i: usize| f[i] as Real;
        let x = Nav {
            p: V3::new(r(1), r(2), r(3)),
            r: quat_normalized_matrix(&[r(4), r(5), r(6), r(7)]),
            v: V3::new(r(8), r(9), r(10)),
            ba: V3::new(r(11), r(12), r(13)),
            bg: V3::new(r(14), r(15), r(16)),
        };
        out.push(TLine { t: f[0], x });
    }
    Ok(out)
}

/// one row of the calibration table
#[derive(Clone, Debug)]
pub struct CRow {
    pub prev: i64,
    pub t: f64,
    pub sub: u32,
    /// per dense calibration column: (causal, smoothed)
    pub c: Vec<f64>,
    pub s: Vec<f64>,
}
/// the table of one segment (the first part only; several segments are refused): rows with the values ordered by the
/// dense calibration columns of `names`
pub fn parse_cal(text: &str, names: &[String]) -> Result<Vec<CRow>, String> {
    let mut map: Option<Vec<usize>> = None;
    let mut rows = Vec::new();
    for (ln, line) in text.lines().enumerate() {
        let tok: Vec<&str> = line.split_whitespace().collect();
        if tok.is_empty() {
            continue;
        }
        if tok[0] == "#" && tok.get(1) == Some(&"segment") {
            if map.is_some() {
                return Err(format!("line {}: a second segment (not supported)", ln + 1));
            }
            continue;
        }
        if tok[0] == "#" && tok.get(1) == Some(&"prev") {
            let hn: Vec<String> = tok.iter().skip(4).take_while(|t| !t.starts_with('(')).filter_map(|t| t.strip_suffix(":c")).map(|s| s.to_string()).collect();
            let mut m = Vec::new();
            for n in names {
                match hn.iter().position(|h| h == n) {
                    Some(q) => m.push(q),
                    None => return Err(format!("the table has no column {}", n)),
                }
            }
            if hn.len() != names.len() {
                return Err(format!("the table has {} columns, the run's setup {}", hn.len(), names.len()));
            }
            map = Some(m);
            continue;
        }
        if tok[0].starts_with('#') {
            continue;
        }
        let m = map.as_ref().ok_or_else(|| format!("line {}: a row before the header", ln + 1))?;
        let v: Vec<f64> = tok.iter().map(|t| t.parse::<f64>().unwrap_or(f64::NAN)).collect();
        if v.len() != 3 + 2 * m.len() {
            return Err(format!("line {}: {} fields", ln + 1, v.len()));
        }
        rows.push(CRow { prev: v[0] as i64, t: v[1], sub: v[2] as u32, c: m.iter().map(|&q| v[3 + 2 * q]).collect(), s: m.iter().map(|&q| v[4 + 2 * q]).collect() });
    }
    Ok(rows)
}

/// the index of the value of `ta` (increasing) nearest to t
fn nearest(ta: &[f64], t: f64) -> usize {
    let k = ta.partition_point(|&x| x < t);
    if k == 0 {
        0
    } else if k >= ta.len() {
        ta.len() - 1
    } else if ta[k] - t < t - ta[k - 1] {
        k
    } else {
        k - 1
    }
}

/// the column groups: name prefix (r<k>/t<k> -> ext<k>, i<k> -> i<k>, g.. -> gm, others by their prefix), groups
/// that one of the matrices couples merged (the focal lengths of CALFCPL: i0+i1)
fn groups(names: &[String], mats: &[&M]) -> (Vec<String>, Vec<usize>) {
    let key = |n: &str| -> String {
        let b = n.as_bytes();
        if (b[0] == b'r' || b[0] == b't') && b.len() > 1 && b[1].is_ascii_digit() {
            format!("ext{}", b[1] as char)
        } else if b[0] == b'i' && b.len() > 1 && b[1].is_ascii_digit() {
            format!("i{}", b[1] as char)
        } else if b[0] == b'g' && b.len() == 3 && b[1].is_ascii_digit() {
            "gm".to_string()
        } else {
            n.split('.').next().unwrap_or(n).to_string()
        }
    };
    let nc = names.len();
    let mut gid: Vec<usize> = Vec::new();
    let mut gname: Vec<String> = Vec::new();
    for n in names {
        let k = key(n);
        match gname.iter().position(|x| *x == k) {
            Some(q) => gid.push(q),
            None => {
                gname.push(k);
                gid.push(gname.len() - 1);
            }
        }
    }
    // merge coupled groups
    loop {
        let mut merged = false;
        'o: for m in mats {
            if m.nrows() != nc || m.ncols() != nc {
                continue;
            }
            for a in 0..nc {
                for b in 0..nc {
                    if a != b && m[(a, b)] != 0.0 && gid[a] != gid[b] {
                        let (ga, gb) = (gid[a].min(gid[b]), gid[a].max(gid[b]));
                        let nm = format!("{}+{}", gname[ga], gname[gb]);
                        gname[ga] = nm;
                        for x in gid.iter_mut() {
                            if *x == gb {
                                *x = ga;
                            }
                        }
                        merged = true;
                        break 'o;
                    }
                }
            }
        }
        if !merged {
            break;
        }
    }
    // renumber
    let used: Vec<usize> = {
        let mut u: Vec<usize> = gid.clone();
        u.sort();
        u.dedup();
        u
    };
    let names2: Vec<String> = used.iter().map(|&q| gname[q].clone()).collect();
    let gid2: Vec<usize> = gid.iter().map(|q| used.iter().position(|u| u == q).unwrap()).collect();
    (names2, gid2)
}

fn wr(path: &str) -> Result<std::io::BufWriter<std::fs::File>, i32> {
    std::fs::File::create(path).map(std::io::BufWriter::new).map_err(|e| {
        eprintln!("evalmodel: cannot write {}: {}", path, e);
        1
    })
}

pub fn main(args: &[String]) -> i32 {
    if args.len() < 6 {
        eprintln!("usage: srif evalmodel <tracks.txt> <trajectory> <calibration table> <out dir> [<observations>] (EVCOL=s|c, EVSTAGE=a|ab, EVOBSFRAC, EVOBSSEED, EVFITCAM, EVXC; core/src/evalmodel.rs)");
        return 2;
    }
    // the run's own output files (logs, records) are never opened here (as `srif bridge`)
    let outs: Vec<String> = std::env::vars().map(|(k, _)| k).filter(|k| k.ends_with("LOG") || ["RTS", "FRAMETIMES", "SEMSAVE", "OBSUSE"].contains(&k.as_str())).collect();
    for k in outs {
        std::env::remove_var(k);
    }
    match run(args) {
        Ok(()) => 0,
        Err(c) => c,
    }
}

fn run(args: &[String]) -> Result<(), i32> {
    let (tracks, traj, calf, outd) = (&args[2], &args[3], &args[4], &args[5]);
    let fail = |m: String| -> i32 {
        eprintln!("evalmodel: {}", m);
        1
    };
    std::fs::create_dir_all(outd).map_err(|e| fail(format!("{}: {}", outd, e)))?;
    let smoothed = crate::config::env_str("EVCOL").map_or(true, |v| v != "c");
    let mut su = setup(tracks)?;
    // (the values of the calibration that are not columns, e.g. the RGB camera's time offset and readout: as set up)
    let v_base = su.e.w.x.v;
    eprintln!("evalmodel: the filter's inertial model: {}", crate::bridge::settings_line(&su.e.w));
    let lines = parse_traj(&std::fs::read_to_string(traj).map_err(|e| fail(format!("{}: {}", traj, e)))?).map_err(|e| fail(format!("{}: {}", traj, e)))?;
    let nc = su.e.w.n_cal;
    let names: Vec<String> = su.e.w.x.names.clone();
    let rows = parse_cal(&std::fs::read_to_string(calf).map_err(|e| fail(format!("{}: {}", calf, e)))?, &names).map_err(|e| fail(format!("{}: {}", calf, e)))?;
    eprintln!("evalmodel: {}: {} lines; {}: {} rows, {} columns ({}), column {}", traj, lines.len(), calf, rows.len(), nc, names.join(" "), if smoothed { "smoothed (:s)" } else { "causal (:c)" });
    let stamp = su.stamp.clone();
    // frame of every line
    let mut fr: Vec<usize> = Vec::with_capacity(lines.len());
    for (k, l) in lines.iter().enumerate() {
        let f = nearest(&stamp, l.t);
        if (stamp[f] - l.t).abs() > 1e-4 {
            return Err(fail(format!("line {} (t {}): no frame (nearest {})", k, g(l.t, 15), g(stamp[f], 15))));
        }
        fr.push(f);
    }
    // the calibration of frame f's solve: the old copy of the first step whose `prev` is f (its walk, sub 0); the last
    // frame has none (its value is the new copy of the last step, not in the table): the last row instead
    let val = |r: &CRow| -> Vec<f64> { if smoothed { r.s.clone() } else { r.c.clone() } };
    let cal_of_frame = |f: usize| -> (Vec<f64>, bool) {
        match rows.iter().find(|r| r.prev == f as i64) {
            Some(r) => (val(r), true),
            None => (val(rows.last().unwrap()), false),
        }
    };
    let calvals = |w: &crate::points::Win, c: &[f64]| -> CalVals {
        let mut v = v_base;
        for &(col, j) in &w.x.icols {
            v.imu_add(j, c[col] as Real - v_base.imu(j));
        }
        for cam in 0..crate::MAXCAM {
            if w.x.cal_k[cam] >= 0 {
                for q in 0..w.x.nk {
                    v.kd[cam][w.x.kidx[q]] = c[w.x.cal_k[cam] as usize + q] as Real;
                }
            }
        }
        v
    };

    // ---------------- (2) inertial factors
    let mut fo = wr(&format!("{}/imu.txt", outd))?;
    let mut fc = wr(&format!("{}/imu_cov.txt", outd))?;
    let nm15 = ["p.x", "p.y", "p.z", "th.x", "th.y", "th.z", "v.x", "v.y", "v.z", "ba.x", "ba.y", "ba.z", "bg.x", "bg.y", "bg.z"];
    let _ = writeln!(
        fo,
        "# k frame_k t_k dt nsamp cal_ok | e[15] = boxminus(x_k+1, predict(x_k)) ({}) | r[15] = L^-1 e | cost15 = |r|^2  cost_nav9 = |r[0..9]|^2 (= e_nav' Q_nav^-1 e_nav, marginal)  cost_bias6 = |r[9..15]|^2 (biases given the nav part) | walk_ba = |dba|^2 / (BAW^2 dt)  walk_bg = |dbg|^2 / (BGW^2 dt) (the bias walks alone, diagonal; already inside Q) | Qdiag[15]",
        nm15.join(" ")
    );
    let _ = writeln!(fc, "# k frame_k t_k Q[i][j] for i <= j by rows (15 x 15 covariance of predict, order {})", nm15.join(" "));
    let (mut s15, mut s9, mut s6, mut sba, mut sbg) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
    let mut n_imu = 0usize;
    let mut n_skip = 0usize;
    let mut n_nocal = 0usize;
    let mut worst: Vec<(f64, usize)> = Vec::new();
    for k in 0..lines.len().saturating_sub(1) {
        let (fa, fb) = (fr[k], fr[k + 1]);
        if fb != fa + 1 {
            n_skip += 1;
            eprintln!("evalmodel: lines {} -> {}: frames {} -> {} (not consecutive): skipped", k, k + 1, fa, fb);
            continue;
        }
        let imu = &su.imu[fb];
        let dtf: f64 = imu.iter().map(|m| m.dt).sum();
        let (c, ok) = cal_of_frame(fb);
        if !ok {
            n_nocal += 1;
        }
        let v = calvals(&su.e.w, &c);
        su.e.w.x.v = v;
        let xa = lines[k].x;
        let xb = lines[k + 1].x;
        let mut cov = M15::zeros();
        // (optimize.rs add_frame: with raw samples or compensation the samples of `imu_c`, else the samples as they are)
        let xp = if su.e.w.x.raw_on || su.e.w.x.comp_on() {
            if su.e.w.x.raw_on {
                return Err(fail("IMURAW runs (raw samples cut at the time offsets) are not supported here".into()));
            }
            predict(&su.e.w.g, &xa, &su.e.w.imu_c(imu), su.e.w.sa, su.e.w.sg, Some(&mut cov))
        } else {
            predict(&su.e.w.g, &xa, imu, su.e.w.sa, su.e.w.sg, Some(&mut cov))
        };
        let linv = M15::from_column_slice(whiten(&dynm(&cov)).as_slice());
        let e = boxminus(&xb, &xp);
        let r = linv * e;
        let c15: f64 = r.iter().map(|x| f64::from(*x) * f64::from(*x)).sum();
        let c9: f64 = r.iter().take(9).map(|x| f64::from(*x) * f64::from(*x)).sum();
        let c6 = c15 - c9;
        let dba = xb.ba - xa.ba;
        let dbg = xb.bg - xa.bg;
        let wba = f64::from(dba.norm_squared()) / (f64::from(su.e.w.g.ba_walk * su.e.w.g.ba_walk) * dtf);
        let wbg = f64::from(dbg.norm_squared()) / (f64::from(su.e.w.g.bg_walk * su.e.w.g.bg_walk) * dtf);
        s15 += c15;
        s9 += c9;
        s6 += c6;
        sba += wba;
        sbg += wbg;
        n_imu += 1;
        worst.push((c15, k));
        let row15 = |v: &V15| -> String { v.iter().map(|x| g(*x, 10)).collect::<Vec<_>>().join(" ") };
        let qd: Vec<String> = (0..15).map(|i| g(cov[(i, i)], 10)).collect();
        let _ = writeln!(fo, "{} {} {} {} {} {} | {} | {} | {} {} {} | {} {} | {}", k, fa, g(lines[k].t, 15), g(dtf, 10), imu.len(), ok as i32, row15(&e), row15(&r), g(c15, 10), g(c9, 10), g(c6, 10), g(wba, 10), g(wbg, 10), qd.join(" "));
        let mut up = Vec::with_capacity(120);
        for i in 0..15 {
            for j in i..15 {
                up.push(g(cov[(i, j)], 10));
            }
        }
        let _ = writeln!(fc, "{} {} {} {}", k, fa, g(lines[k].t, 15), up.join(" "));
    }
    let _ = fo.flush();
    let _ = fc.flush();
    worst.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap_or(std::cmp::Ordering::Equal));

    // ---------------- (3) calibration walks and priors
    let cal_w = su.e.w.cal_w.clone();
    let w_open = su.e.w.x.w_open.clone();
    let w_infl = su.e.w.x.w_infl.clone();
    let rx0: M = su.e.rx.view((0, 0), (nc, nc)).into_owned();
    let (gnames, gid) = groups(&names, &[&cal_w, &w_open, &w_infl, &rx0]);
    let ng = gnames.len();
    // the clock of the calibration start: t_cal = the first solved frame (with VIA the frame of the alignment = the
    // first trajectory line), the release (CALHOLDBG) at the step with sub 1, the opening from then on for CALOPEN s
    // (`add_frame`: open_now is decided at the start of a frame, before that frame's release sets open_from)
    let t_cal = match crate::config::env_str("EVTCAL") {
        Some(v) => v.parse::<f64>().map_err(|_| fail(format!("EVTCAL {}", v)))?,
        None => lines[0].t,
    };
    let rel = rows.iter().position(|r| r.sub == 1);
    let open_s = su.e.w.x.open_s;
    let open_from: Option<Real> = rel.map(|i| (stamp[(rows[i].prev + 1) as usize] - t_cal) as Real);
    if let Some(i) = rel {
        eprintln!("evalmodel: t_cal {} (first trajectory line, EVTCAL overrides); release (CALRESET) at the step of row {} (frame {} added, t {} s after t_cal); opening {} s", g(t_cal, 15), i, rows[i].prev + 1, g(stamp[(rows[i].prev + 1) as usize] - t_cal, 6), g(open_s, 6));
    }
    let infl: M = if w_infl.nrows() == nc {
        w_infl.clone()
    } else {
        let mut m = M::zeros(nc, nc);
        for j in 0..nc {
            m[(j, j)] = if su.e.w.x.value(j).is_some() { 1.0 / su.e.w.x.sg0[j].max(crate::prec!(1e-300, 1e-30)) } else { 1e12 };
        }
        m
    };
    let mut fw = wr(&format!("{}/walk.txt", outd))?;
    let mut fwr = wr(&format!("{}/walk_rows.txt", outd))?;
    let _ = writeln!(
        fw,
        "# i prev frame_added t_prev sub phase matrix dt | cost per group: {} | total   (rows W (c_{{i+1}} - c_i) / sqrt(dt) of the walk, W = cal_w or w_open; release: w_infl (c_{{i+1}} - c_i); c = the table's {} values)",
        gnames.join(" "),
        if smoothed { "smoothed" } else { "causal" }
    );
    let _ = writeln!(fwr, "# i prev sub matrix | whitened rows (one per calibration column): {}", names.join(" "));
    let mut gsum = vec![[0.0f64; 4]; ng]; // per group: hold walk, release, open walk, normal walk
    let mut nph = [0usize; 4];
    for i in 0..rows.len().saturating_sub(1) {
        let (a, b) = (&rows[i], &rows[i + 1]);
        let (ca, cb) = (val(a), val(b));
        let d = V::from_iterator(nc, (0..nc).map(|j| (cb[j] - ca[j]) as Real));
        let f_add = (a.prev + 1) as usize;
        let (phase, mname, rws): (usize, &str, V) = if a.sub == 1 {
            (1, "w_infl", &infl * &d)
        } else {
            let dtf: f64 = su.imu[f_add].iter().map(|m| m.dt).sum();
            let dt = dtf as Real;
            let t = stamp[f_add];
            let open_now = open_s > 0.0 && open_from.map_or(false, |of| (a.prev + 1) as usize > (rows[rel.unwrap()].prev + 1) as usize && {
                let el = t - t_cal;
                el >= f64::from(of) && el < f64::from(of + open_s)
            });
            let w = if open_now && w_open.nrows() == nc { &w_open } else { &cal_w };
            let ph = if rel.map_or(false, |r| i < r) { 0 } else if open_now { 2 } else { 3 };
            (ph, if open_now && w_open.nrows() == nc { "w_open" } else { "cal_w" }, (w * &d) / dt.sqrt())
        };
        let mut gc = vec![0.0f64; ng];
        for j in 0..nc {
            gc[gid[j]] += f64::from(rws[j]) * f64::from(rws[j]);
        }
        let tot: f64 = gc.iter().sum();
        for q in 0..ng {
            gsum[q][phase] += gc[q];
        }
        nph[phase] += 1;
        let dt = if a.sub == 1 { 0.0 } else { su.imu[f_add].iter().map(|m| m.dt).sum::<f64>() };
        let pn = ["hold", "release", "open", "normal"][phase];
        let _ = writeln!(fw, "{} {} {} {} {} {} {} {} | {} | {}", i, a.prev, f_add, g(a.t, 15), a.sub, pn, mname, g(dt, 10), gc.iter().map(|x| g(*x, 8)).collect::<Vec<_>>().join(" "), g(tot, 10));
        let _ = writeln!(fwr, "{} {} {} {} | {}", i, a.prev, a.sub, mname, rws.iter().map(|x| g(*x, 8)).collect::<Vec<_>>().join(" "));
    }
    let _ = fw.flush();
    let _ = fwr.flush();
    // the prior at the first step: rows rx (c0 - factory), c0 = the first row's values (the calibration of frame 0)
    let c0 = val(&rows[0]);
    let d0 = V::from_iterator(nc, c0.iter().map(|x| *x as Real));
    let pr = &rx0 * &d0;
    // the plain prior (what the safe start adds up to: hold + release + opening = the prior sigma, the same focal
    // coupling): the start rows of the states of calx.rs are whiten_pairs(s0 x sigma, coupling) (calx.rs setup_start,
    // s0 = 1e-3 with CALHOLD or CALPIN, else CALOPEN0 with CALOPEN, else 1), so the plain rows are s0 x those rows
    let s0: Real = if crate::config::env("CALHOLD", 0.0) > 0.0 || crate::config::env("CALPIN", 0.0) > 0.0 {
        1e-3
    } else if crate::config::env("CALOPEN", 0.0) > 0.0 {
        crate::config::env("CALOPEN0", 0.1)
    } else {
        1.0
    };
    let own: Vec<bool> = (0..nc).map(|a| su.e.w.x.value(a).is_some()).collect();
    let mut rxp = rx0.clone();
    for a in 0..nc {
        for b in 0..nc {
            if own[a] && own[b] {
                rxp[(a, b)] *= s0;
            }
        }
    }
    let pp = &rxp * &d0;
    let mut fp = wr(&format!("{}/prior.txt", outd))?;
    let _ = writeln!(fp, "# column name group c0 (deviation from factory, first row of the table) prior_sd (sg0) row (rx (c0 - 0))[a] row^2 | plain_row plain_row^2   (rx: the filter's prior rows at the start, with the hold: sigma x {} for the states of calx.rs, coupled focal lengths; plain: the same rows with sigma x 1 (rx x {} on the states of calx.rs), what the hold, the release and the opening add up to; matrices below)", g(s0, 6), g(s0, 6));
    let mut gp = vec![0.0f64; ng];
    let mut gpp = vec![0.0f64; ng];
    for a in 0..nc {
        gp[gid[a]] += f64::from(pr[a]) * f64::from(pr[a]);
        gpp[gid[a]] += f64::from(pp[a]) * f64::from(pp[a]);
        let _ = writeln!(fp, "{} {} {} {} {} {} {} | {} {}", a, names[a], gnames[gid[a]], g(c0[a], 10), g(su.e.w.x.sg0[a], 6), g(pr[a], 10), g(pr[a] * pr[a], 10), g(pp[a], 10), g(pp[a] * pp[a], 10));
    }
    let _ = writeln!(fp, "# rx (upper triangular, {} x {}), by rows:", nc, nc);
    for a in 0..nc {
        let _ = writeln!(fp, "# rx {} {}", names[a], (0..nc).map(|b| g(rx0[(a, b)], 8)).collect::<Vec<_>>().join(" "));
    }
    let mats = [("cal_w", &cal_w), ("w_open", &w_open), ("w_infl", &w_infl)];
    for (nm, m) in mats {
        if m.nrows() == nc {
            let _ = writeln!(fp, "# {} (upper triangular, {} x {}), by rows:", nm, nc, nc);
            for a in 0..nc {
                let _ = writeln!(fp, "# {} {} {}", nm, names[a], (0..nc).map(|b| g(m[(a, b)], 8)).collect::<Vec<_>>().join(" "));
            }
        }
    }
    let _ = fp.flush();

    // ---------------- (4) totals
    let mut ft = wr(&format!("{}/totals.txt", outd))?;
    let _ = writeln!(ft, "# evalmodel stage A: trajectory {} ({} lines), calibration table {} ({} rows), values {}", traj, lines.len(), calf, rows.len(), if smoothed { "smoothed (:s)" } else { "causal (:c)" });
    let _ = writeln!(ft, "# inertial model: {}", crate::bridge::settings_line(&su.e.w));
    let _ = writeln!(ft, "imu intervals {} (skipped, frames not consecutive: {}; calibration of the last frame from the last row: {})", n_imu, n_skip, n_nocal);
    let _ = writeln!(ft, "imu cost15 {}  (mean {} per interval, expected 15)", g(s15, 10), g(s15 / n_imu.max(1) as f64, 6));
    let _ = writeln!(ft, "imu cost_nav9 {}  (mean {})", g(s9, 10), g(s9 / n_imu.max(1) as f64, 6));
    let _ = writeln!(ft, "imu cost_bias6 {}  (mean {})", g(s6, 10), g(s6 / n_imu.max(1) as f64, 6));
    let _ = writeln!(ft, "bias walks alone (diagonal; inside cost15 already): ba {} bg {}  (means {} {}, expected 3)", g(sba, 10), g(sbg, 10), g(sba / n_imu.max(1) as f64, 6), g(sbg / n_imu.max(1) as f64, 6));
    let _ = writeln!(ft, "largest imu cost15: {}", worst.iter().take(10).map(|(c, k)| format!("line {} {}", k, g(*c, 6))).collect::<Vec<_>>().join(", "));
    let _ = writeln!(ft, "calibration steps: hold {} release {} open {} normal {} (the last row's step has no next value: not evaluated)", nph[0], nph[1], nph[2], nph[3]);
    let _ = writeln!(ft, "# group  walk_hold  release  walk_open  walk_normal  walk_all  prior(filter, hold)  prior(plain)  rows");
    let mut tw = [0.0f64; 4];
    let (mut tp, mut tpp) = (0.0, 0.0);
    for q in 0..ng {
        let nr = gid.iter().filter(|&&x| x == q).count();
        let all: f64 = gsum[q].iter().sum();
        for p in 0..4 {
            tw[p] += gsum[q][p];
        }
        tp += gp[q];
        tpp += gpp[q];
        let _ = writeln!(ft, "{} {} {} {} {} {} {} {} {}", gnames[q], g(gsum[q][0], 10), g(gsum[q][1], 10), g(gsum[q][2], 10), g(gsum[q][3], 10), g(all, 10), g(gp[q], 10), g(gpp[q], 10), nr);
    }
    let _ = writeln!(ft, "all {} {} {} {} {} {} {} {}", g(tw[0], 10), g(tw[1], 10), g(tw[2], 10), g(tw[3], 10), g(tw.iter().sum::<f64>(), 10), g(tp, 10), g(tpp, 10), nc);
    let _ = ft.flush();
    eprintln!("evalmodel: stage A written to {} (imu cost15 {} over {} intervals; walks {}; prior {})", outd, g(s15, 8), n_imu, g(tw.iter().sum::<f64>(), 8), g(tp, 8));

    if crate::config::env_str("EVSTAGE").map_or(false, |s| s.contains('b')) {
        let obs = args.get(6).ok_or_else(|| fail("EVSTAGE=ab needs <observations>".into()))?;
        // per trajectory line: the frame's state and its calibration (CalVals, camera rotations and positions)
        let mut fc: Vec<FrameCal> = Vec::with_capacity(lines.len());
        for (k, l) in lines.iter().enumerate() {
            let (c, _) = cal_of_frame(fr[k]);
            let v = calvals(&su.e.w, &c);
            let w = &su.e.w;
            let mut rc = w.rc0;
            let mut tc = w.tc0;
            for cam in 0..crate::MAXCAM {
                if w.cal_col[cam] >= 0 {
                    let a = w.cal_col[cam] as usize;
                    rc[cam] = w.rc0[cam] * exp_r(&V3::new(c[a] as Real, c[a + 1] as Real, c[a + 2] as Real));
                }
                if w.cal_t[cam] >= 0 {
                    let a = w.cal_t[cam] as usize;
                    tc[cam] = w.tc0[cam] + V3::new(c[a] as Real, c[a + 1] as Real, c[a + 2] as Real);
                }
            }
            fc.push(FrameCal { fid: fr[k] as i32, x: l.x, v, rc, tc });
        }
        obs_stage(&mut su, &fc, obs, outd).map_err(fail)?;
    }
    Ok(())
}

/// what `srif real` builds before its first frame (main.rs), without the images and the label maps: the calls of
/// `bridge::setup` (`io::load_rig`, `timing::pre_setup`, `calx::load_raw`, `timing::setup`, `cal::setup`), and for the
/// observations the front end's pixel models of cameras 0 and 1 (PHCAL as `photo_setup` reads it: `io::read_kb` is
/// the same parser), the photometric id offset (`photo_setup`: the number of corner-track points) and the parasitic-
/// light row-time model (`pls::setup`)
pub struct Setup {
    pub e: crate::brk::Brk,
    pub imu: Vec<Vec<Imu>>,
    pub stamp: Vec<f64>,
    pub all_obs: Vec<Vec<crate::points::Ob>>,
    pub rig: crate::rig::Rig,
    pub cam: crate::cam::Camera,
}
pub fn setup(tracks: &str) -> Result<Setup, i32> {
    use crate::config::{env_str, Config};
    let rig = crate::rig::Rig::load(false, std::env::var("RIG").ok().filter(|s| !s.is_empty() && s != "none"))?;
    crate::rig::cal_tokens(&rig);
    let mut g_in = Inertial::new(crate::config::env("GRAVITY", 9.81));
    let r = crate::io::load_rig(&mut g_in, tracks, "-", Some(&rig))?;
    let crate::io::RealRun { d, stamp, all_obs, last_fr, stamp_s, stamp_f, .. } = r;
    let mut d = d;
    crate::timing::pre_setup(&mut d, &rig)?;
    let mut e = crate::brk::Brk::new(&d, Config::from_env(), g_in);
    e.last_fr = last_fr;
    let cal_set = crate::cal::CalSet::from_env()?;
    crate::calx::load_raw(&mut e.w.x, &env_str("CAL").unwrap_or_default(), &stamp_s, &stamp_f)?;
    crate::timing::setup(&mut e, &d, &stamp, &rig, crate::io::read_kb(env_str("PHCAL")))?;
    crate::cal::setup(&mut e, &d, &cal_set, false)?;
    if e.w.x.mean_on {
        eprintln!("evalmodel: CALMEAN: the calibration table holds deviations from the thermal mean; not supported");
        return Err(1);
    }
    // (photo_setup) the pixel models of cameras 0 and 1, the first identifier of the front end's points
    e.ph.id0 = e.last_fr.len() as i32;
    if let Some(kb) = crate::io::read_kb(env_str("PHCAL")) {
        e.ph.kb = kb;
        e.ph.kb_ok = true;
    }
    crate::pls::setup(&mut e, &d, &stamp)?;
    let cam = d.cam;
    Ok(Setup { e, imu: d.imu, stamp, all_obs, rig, cam })
}

/// the state and the calibration of the frame of a trajectory line
pub struct FrameCal {
    pub fid: i32,
    pub x: Nav,
    pub v: CalVals,
    pub rc: [M3; crate::MAXCAM],
    pub tc: [V3; crate::MAXCAM],
}

/// one row of the observation log with use codes
#[derive(Clone, Copy)]
struct ORow {
    line: u32,
    id: i32,
    cam: u8,
    kind: u8,
    usec: u8,
    px: V2,
}

/// the evaluation of one observation at a point
struct OEval {
    r: V2,
    jf: M23,
    /// the observation as the residual takes it (z0 + Gz dK - c), the shift c of the row-time model, the weight, the
    /// time against the frame's stamp (row time / rolling shutter)
    z: V2,
    c: V2,
    w: Real,
    tau: Real,
}

/// Stage B. The observations of the log with use 1 (linearized by the filter) or 4 (raw at the end), at the given
/// states and calibration. Per point (identifier of the log): Gauss-Newton on the point alone with the filter's own
/// residual (`Win::obs_res_at`, and through it `obs_res_rs` for the RGB camera's rolling shutter), the observation made
/// as the filter makes it (pixel -> whitened ideal coordinates as io.rs replays a log; intrinsics: z0 + Gz dK with Gz
/// at the predicted observation, `CalX::gz`; parasitic-light row time: minus the shift of `Win::pls_eval` with the
/// frame's motion table `Win::frame_tab`), Huber on the norm as `ingest_ob` applies it (IRLS). Every observation is
/// evaluated with the calibration of its own frame (the stored path: rotations, positions, intrinsics, gyroscope
/// matrix); the point's anchor is the camera of its first observation.
fn obs_stage(su: &mut Setup, fc: &[FrameCal], obs: &str, outd: &str) -> Result<(), String> {
    use crate::points::{Ob, ObsJac, Pt, Win, JF};
    let t_start = std::time::Instant::now();
    // ---- read the log (zstd through the zstd command)
    let text: Vec<u8> = if obs.ends_with(".zst") {
        let o = std::process::Command::new("zstd").args(["-dcq", obs]).output().map_err(|e| format!("zstd -dc {}: {}", obs, e))?;
        if !o.status.success() {
            return Err(format!("zstd -dc {}: exit {:?}", obs, o.status.code()));
        }
        o.stdout
    } else {
        std::fs::read(obs).map_err(|e| format!("{}: {}", obs, e))?
    };
    let frac = crate::config::env("EVOBSFRAC", 1.0) as f64;
    let seed = crate::config::env("EVOBSSEED", 1.0) as u64;
    let keep_id = |id: i32| -> bool {
        if frac >= 1.0 {
            return true;
        }
        // (a fixed hash of the identifier: the same subset every time)
        let mut h = (id as u32 as u64) ^ seed.wrapping_mul(0x9E3779B97F4A7C15);
        h = (h ^ (h >> 33)).wrapping_mul(0xff51afd7ed558ccd);
        h = (h ^ (h >> 33)).wrapping_mul(0xc4ceb9fe1a85ec53);
        h ^= h >> 33;
        (h as f64 / u64::MAX as f64) < frac
    };
    let mut rows: Vec<ORow> = Vec::new();
    let (mut n_all, mut n_used) = (0usize, 0usize);
    for ln in text.split(|&b| b == b'\n') {
        if ln.is_empty() || ln[0] == b'#' {
            continue;
        }
        let s = std::str::from_utf8(ln).map_err(|e| e.to_string())?;
        let t: Vec<&str> = s.split_ascii_whitespace().collect();
        if t.len() < 6 {
            continue;
        }
        n_all += 1;
        // (7 or 10 columns: the 7th is the use code; 6 or 9 (the last three: the square root of the alignment's
        // Hessian, not used here): rows without a code, all used)
        let usec: u8 = if t.len() == 7 || t.len() >= 10 { t[6].parse().unwrap_or(0) } else { 1 };
        if usec != 1 && usec != 4 {
            continue;
        }
        n_used += 1;
        let id: i32 = t[1].parse().map_err(|_| format!("bad row: {}", s))?;
        if !keep_id(id) {
            continue;
        }
        rows.push(ORow {
            line: t[0].parse().map_err(|_| format!("bad row: {}", s))?,
            id,
            cam: t[2].parse().map_err(|_| format!("bad row: {}", s))?,
            px: V2::new(t[3].parse::<f64>().map_err(|_| format!("bad row: {}", s))? as Real, t[4].parse::<f64>().map_err(|_| format!("bad row: {}", s))? as Real),
            kind: t[5].parse().map_err(|_| format!("bad row: {}", s))?,
            usec,
        });
    }
    drop(text);
    eprintln!("evalmodel: stage B: {}: {} rows, {} with use 1 or 4, {} taken (EVOBSFRAC {}), {} s", obs, n_all, n_used, rows.len(), frac, g(t_start.elapsed().as_secs_f64(), 4));
    rows.sort_by(|a, b| (a.id, a.line, a.cam).cmp(&(b.id, b.line, b.cam)));
    let w: &mut Win = &mut su.e.w;
    let cam = su.cam;
    // ---- the frames' motion tables (timing.rs `frame_tab`, at each frame's state and gyroscope matrix): the RGB
    // camera's rolling shutter reads them from `Timing::tab`, the row-time model is given them
    for f in fc {
        w.x.v = f.v;
        let tab = w.frame_tab(f.fid, &f.x);
        w.tm.tab.insert(f.fid, tab);
    }
    // ---- the observations as the filter makes them
    let kb01 = su.e.ph.kb;
    let w = &mut su.e.w;
    let nk = w.x.nk;
    let replay: Vec<Option<(crate::cam::Kb, Real)>> = (0..w.tm.n.max(2)).map(|k| if k < 2 { None } else { crate::timing::replay_model(&su.rig, k, kb01[0].fx) }).collect();
    let kbm = |c: usize| -> Option<crate::cam::Kb> {
        if c < 2 {
            Some(kb01[c])
        } else {
            replay.get(c).and_then(|x| x.map(|y| y.0))
        }
    };
    let wk = [crate::config::env("WCORN", 1.0), crate::config::env("PHW", 1.0), crate::config::env("REW", 1.0)];
    let w_aux = |c: usize| -> Real { replay.get(c).and_then(|x| x.map(|y| y.1)).unwrap_or(1.0) };
    // the corner tracks of the tracks file, as the filter got them: (frame, id, camera) -> (z, w)
    let mut corner: std::collections::HashMap<(i32, i32, usize), (V2, Real)> = std::collections::HashMap::new();
    for (fi, v) in su.all_obs.iter().enumerate() {
        for o in v {
            corner.insert((fi as i32, o.id, o.cam), (o.z, o.w));
        }
    }
    let id0 = su.e.ph.id0;
    eprintln!(
        "evalmodel: stage B: ideal camera sigma {} (KB {}), photometric ids from {}, weights corner {} photometric {} found again {}, camera 2 x {}, Huber {}, gate {}, PLS on {} cams {:?} int {}, RGB time model on {} (offset {} s, readout {} s)",
        g(cam.sigma, 8),
        cam.kb as i32,
        id0,
        g(wk[0], 6),
        g(wk[1], 6),
        g(wk[2], 6),
        g(w_aux(2), 8),
        g(w.cfg.huber, 6),
        g(w.cfg.gate, 6),
        w.pls.on as i32,
        &w.pls.cams[..w.tm.n],
        w.pls.int,
        (w.tm.n > 2 && w.tm.c[2].on) as i32,
        if w.tm.n > 2 { g(w.x.v.rs[2][0], 6) } else { "-".into() },
        if w.tm.n > 2 { g(w.x.v.rs[2][1], 6) } else { "-".into() }
    );
    // line of every frame id
    let mut line_of: std::collections::HashMap<i32, usize> = std::collections::HashMap::new();
    for (k, f) in fc.iter().enumerate() {
        line_of.insert(f.fid, k);
    }
    // the measured z0 and the weight of every row (None: not usable)
    struct OBase {
        z0: V2,
        w0: Real,
        from_corner: bool,
    }
    let mut base: Vec<Option<OBase>> = Vec::with_capacity(rows.len());
    let (mut n_corner_match, mut n_corner_px) = (0usize, 0usize);
    for r in &rows {
        let c = r.cam as usize;
        if (r.line as usize) >= fc.len() {
            base.push(None);
            continue;
        }
        let fid = fc[r.line as usize].fid;
        if r.kind == 0 {
            if let Some((z, wt)) = corner.get(&(fid, r.id, c)) {
                n_corner_match += 1;
                base.push(Some(OBase { z0: *z, w0: *wt, from_corner: true }));
                continue;
            }
            n_corner_px += 1;
        }
        let kb = match kbm(c) {
            Some(k) => k,
            None => {
                base.push(None);
                continue;
            }
        };
        let ray = kb.unproj(&r.px);
        if !(ray.z > 0.05 * ray.norm()) {
            base.push(None);
            continue;
        }
        let z0 = cam.project(&V3::new(ray.x / ray.z, ray.y / ray.z, 1.0), None);
        let w0 = wk[(r.kind as usize).min(2)] * if c >= 2 { w_aux(c) } else { 1.0 };
        base.push(Some(OBase { z0, w0, from_corner: false }));
    }
    eprintln!("evalmodel: stage B: corner rows matched to the tracks file {} (z and weight from it), not matched {} (from the pixel)", n_corner_match, n_corner_px);
    let px_z = w.pls.px_z;
    let huber = w.cfg.huber;
    let gate = w.cfg.gate;
    let rho_l = |n: Real| -> f64 {
        let n = f64::from(n);
        let h = f64::from(huber);
        if huber > 0.0 && n > h {
            2.0 * h * n - h * h
        } else {
            n * n
        }
    };
    let sw_of = |n: Real| -> Real { if huber > 0.0 && n > huber { (huber / n).sqrt() } else { 1.0 } };
    // the evaluation of row i at the point (pt with its parameters f); `gzat`: where Gz is taken
    let eval = |w: &mut Win, i: usize, r: &ORow, b: &OBase, pt: &Pt, f: &V3, gzat: &V2, want: u8| -> Option<OEval> {
        let k = r.line as usize;
        let fcx = &fc[k];
        let c = r.cam as usize;
        w.rc = fcx.rc;
        w.tc = fcx.tc;
        w.x.v = fcx.v;
        // intrinsics: z0 + Gz dK (calx.rs intr_new / shifted)
        let mut z = b.z0;
        if nk > 0 && w.x.cal_k[c] >= 0 {
            let mut e = vec![0.0 as Real; 2 + 2 * nk];
            e[0] = b.z0[0];
            e[1] = b.z0[1];
            if !w.x.gz(&cam, c, gzat, &mut e[2..]) {
                w.x.gz(&cam, c, &b.z0, &mut e[2..]);
            }
            z = w.x.shifted(&e, c);
        }
        let mut o = Ob { id: r.id, cam: c, z, w: b.w0, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf: crate::timing::NORS, fid: fcx.fid, wm: None };
        let mut cshift = V2::zeros();
        let mut tau: Real = 0.0;
        if w.pls.on && w.pls.cams[c] {
            // (pls.rs pls_new / pls_refresh) the shift at the current estimates of frame and point
            let e = w.pls_entry(c, &b.z0, b.w0);
            let fr = crate::points::Fr { id: fcx.fid, t: 0.0, x: fcx.x, ..Default::default() };
            let empty = crate::rs::RsTab::default();
            let tab = w.tm.tab.get(&fcx.fid).unwrap_or(&empty);
            // (the caller keeps pt.f = f: the inverse depth of the shift's translation part is the point's)
            debug_assert!(pt.f == *f);
            let (cc, d, _dm, wf, _) = w.pls_eval(&fr, &fcx.x, tab, &o, &e, Some(pt));
            o.z -= cc;
            o.w = b.w0 * wf;
            cshift = cc;
            tau = d;
        }
        if w.tm.on && w.tm.c[c].on {
            // (timing.rs tm_join / the front end) the row fraction of the measured pixel
            o.rf = w.tm.row_frac(c, r.px.y);
            tau = w.tm.tau(c, &w.x.v.rs[c], fcx.fid, o.rf);
        }
        let _ = i;
        let mut jac = ObsJac::zeros();
        let tc = fcx.tc;
        let res = w.obs_res_at(&fcx.x, &o, pt, f, None, &tc, want, if want != 0 { Some(&mut jac) } else { None })?;
        Some(OEval { r: res, jf: jac.jf, z: o.z, c: cshift, w: o.w, tau })
    };
    // ---- per point
    // (cross-camera study) EVFITCAM=<c>: the point is fitted on the rows of camera c alone (anchor: its first row
    // there; a point without two rows of that camera is left out), the rows of the other cameras are evaluated at
    // that point; EVXC=1: three more columns per row and one more per point
    let fit_cam = crate::config::env("EVFITCAM", -1.0) as i32;
    let xc = crate::config::env("EVXC", 0.0) > 0.0;
    eprintln!("evalmodel: stage B: fit on {} (EVFITCAM), extra columns {} (EVXC)", if fit_cam < 0 { "all the rows".to_string() } else { format!("the rows of camera {}", fit_cam) }, xc as i32);
    let mut out = std::process::Command::new("zstd")
        .args(["-q", "-T2", "-f", "-o", &format!("{}/obs.txt.zst", outd)])
        .stdin(std::process::Stdio::piped())
        .spawn()
        .map_err(|e| format!("zstd: {}", e))?;
    let mut fo = std::io::BufWriter::with_capacity(1 << 20, out.stdin.take().unwrap());
    let mut fp = wr(&format!("{}/points.txt", outd)).map_err(|_| "points.txt".to_string())?;
    let _ = writeln!(
        fo,
        "# line id cam kind use | X Y Z (world, m) | host_line host_cam rho (1/m: inverse distance from the host camera, the first observation) | px py (measured, full-size pixel at the factory intrinsics) | pxp pyp (predicted pixel at the factory intrinsics, with the row-time shift (cameras 0, 1) or at the rolling-shutter pose (camera 2)) | shx shy (row-time shift c of pls.rs, units of z x px_z = px) | tau_ms (time of the observation against the frame's stamp) | w | r0 r1 (whitened residual w (project(q) - z)) | n = |r| | sw (Huber weight sqrt(h / n), 1 below h) | row2 = sw^2 n^2 (the filter's rows) | huber = n^2 or 2 h n - h^2 | flag (0 ok, 1 gate exceeded n > GATE){}",
        if xc { " | ex ey (EVXC: pixels per 1/m, the motion of the predicted pixel with the point's inverse distance) fit (1: the row is in the point's fit, EVFITCAM)" } else { "" }
    );
    let _ = writeln!(fp, "# id n_rows n_used_in_fit host_line host_cam X Y Z rho iterations cost_huber status (0 ok, 1 single frame and camera: not triangulated, 2 failed){}", if xc { " rho_sd (EVXC: sd of rho from the fit's whitened rows)" } else { "" });
    let mut tot = ObsTot::default();
    let mut i0 = 0usize;
    let n_rows = rows.len();
    let mut n_pts = 0usize;
    let mut last_report = std::time::Instant::now();
    while i0 < n_rows {
        let mut i1 = i0 + 1;
        while i1 < n_rows && rows[i1].id == rows[i0].id {
            i1 += 1;
        }
        n_pts += 1;
        let idx: Vec<usize> = (i0..i1).filter(|&i| base[i].is_some()).collect();
        tot.rows_unusable += (i1 - i0) - idx.len();
        i0 = i1;
        if idx.is_empty() {
            continue;
        }
        let id = rows[idx[0]].id;
        // (EVFITCAM) the rows of the fit
        let infit: Vec<bool> = idx.iter().map(|&i| fit_cam < 0 || rows[i].cam as i32 == fit_cam).collect();
        let jh = match infit.iter().position(|&b| b) {
            Some(j) => j,
            None => continue,
        };
        if fit_cam >= 0 && infit.iter().filter(|&&b| b).count() < 2 {
            continue;
        }
        // the anchor: the camera of the first observation (its frame's state and calibration)
        let h = idx[jh];
        let hk = rows[h].line as usize;
        let hc = rows[h].cam as usize;
        let ca = fc[hk].x.p + fc[hk].x.r * fc[hk].tc[hc];
        // world rays of the observations (measured, intrinsics-shifted z0; no row-time shift) for the start
        let mut ray_o: Vec<V3> = Vec::with_capacity(idx.len());
        let mut ray_d: Vec<V3> = Vec::with_capacity(idx.len());
        for &i in &idx {
            let k = rows[i].line as usize;
            let c = rows[i].cam as usize;
            let x = &fc[k].x;
            let q = cam.unproject(&base[i].as_ref().unwrap().z0);
            ray_o.push(x.p + x.r * fc[k].tc[c]);
            ray_d.push((x.r * (fc[k].rc[c] * q)).normalize());
        }
        let distinct = idx.iter().zip(&infit).any(|(&i, &b)| b && (rows[i].line != rows[h].line || rows[i].cam != rows[h].cam));
        if !distinct {
            tot.pts_single += 1;
            tot.rows_single += idx.len();
            let _ = writeln!(fp, "{} {} 0 {} {} nan nan nan nan 0 nan 1", id, idx.len(), hk, hc);
            continue;
        }
        // linear start: the point nearest to all the rays
        let mut a = M3::zeros();
        let mut bv = V3::zeros();
        for ((o, d), _) in ray_o.iter().zip(&ray_d).zip(&infit).filter(|x| *x.1) {
            let p = M3::identity() - d * d.transpose();
            a += p;
            bv += p * o;
        }
        let d0 = ray_d[jh];
        let mut xw = a.try_inverse().map(|ai| ai * bv).filter(|x| x.iter().all(|v| v.is_finite())).unwrap_or(ca + 100.0 * d0);
        if (xw - ca).dot(&d0) <= 0.0 {
            xw = ca + 100.0 * d0;
        }
        let dir = (xw - ca).normalize();
        let ra = Win::chart_for(&dir);
        let mut pt = Pt::default();
        pt.ra = ra;
        pt.ca = ca;
        pt.hcam = hc;
        pt.hi = -1;
        pt.hh = -1;
        pt.host = fc[hk].fid;
        pt.moved = false;
        pt.bc = false;
        // (the point's distance is known: `Win::mature` for the translation part of the row-time shift)
        pt.sr = 1e-12;
        pt.tri = true;
        let mut f = Win::to_chart(&ra, &dir, (1.0 / (xw - ca).norm()).min(10.0));
        pt.f = f;
        pt.lin = f;
        // Gz at the predicted observation (CALINTAT=1): first at the measured one, then at the prediction
        let mut gzat: Vec<V2> = idx.iter().map(|&i| base[i].as_ref().unwrap().z0).collect();
        let cost_of = |w: &mut Win, f: &V3, pt: &Pt, gzat: &[V2]| -> (f64, usize) {
            let mut c = 0.0;
            let mut n = 0;
            for (j, &i) in idx.iter().enumerate() {
                if !infit[j] {
                    continue;
                }
                if let Some(e) = eval(w, i, &rows[i], base[i].as_ref().unwrap(), pt, f, &gzat[j], 0) {
                    c += rho_l(e.r.norm());
                    n += 1;
                }
            }
            (c, n)
        };
        let mut iters = 0;
        let mut status = 0;
        for pass in 0..2 {
            let mut lam: Real = 1e-6;
            let (mut cost, _) = cost_of(w, &f, &pt, &gzat);
            for _ in 0..30 {
                iters += 1;
                let mut hm = M3::zeros();
                let mut gv = V3::zeros();
                for (j, &i) in idx.iter().enumerate() {
                    if !infit[j] {
                        continue;
                    }
                    pt.f = f;
                    if let Some(e) = eval(w, i, &rows[i], base[i].as_ref().unwrap(), &pt, &f, &gzat[j], JF) {
                        let s = sw_of(e.r.norm());
                        let jw = e.jf * s;
                        hm += jw.transpose() * jw;
                        gv += jw.transpose() * (e.r * s);
                    }
                }
                let mut done = false;
                let mut accepted = false;
                for _ in 0..8 {
                    let mut hd = hm;
                    for q in 0..3 {
                        hd[(q, q)] += lam * hm[(q, q)].max(1e-12);
                    }
                    let step = match hd.try_inverse() {
                        Some(hi) => -(hi * gv),
                        None => break,
                    };
                    let fn_ = f + step;
                    pt.f = fn_;
                    let (cn, nn) = cost_of(w, &fn_, &pt, &gzat);
                    if nn > 0 && cn <= cost {
                        let small = step.norm() < 1e-9 * (1.0 + f.norm()) || cost - cn < 1e-10 * (1.0 + cost);
                        f = fn_;
                        cost = cn;
                        lam = (lam * 0.3).max(1e-9);
                        accepted = true;
                        done = small;
                        break;
                    }
                    lam *= 10.0;
                }
                pt.f = f;
                if !accepted || done {
                    break;
                }
            }
            if pass == 0 {
                // Gz again at the predicted observations
                for (j, &i) in idx.iter().enumerate() {
                    pt.f = f;
                    if let Some(e) = eval(w, i, &rows[i], base[i].as_ref().unwrap(), &pt, &f, &gzat[j], 0) {
                        gzat[j] = e.r / e.w + e.z;
                    }
                }
            }
        }
        pt.f = f;
        // the point in the world
        let m = V3::new(f[0], f[1], 1.0);
        let xw = if f[2].abs() > 1e-12 { ca + pt.ra * m / f[2] } else { V3::new(Real::NAN, Real::NAN, Real::NAN) };
        // (EVXC) the sd of rho from the whitened rows of the fit at the fitted point
        let mut rho_sd = Real::NAN;
        if xc {
            let mut hm = M3::zeros();
            for (j, &i) in idx.iter().enumerate() {
                if !infit[j] {
                    continue;
                }
                if let Some(e) = eval(w, i, &rows[i], base[i].as_ref().unwrap(), &pt, &f, &gzat[j], JF) {
                    let jw = e.jf * sw_of(e.r.norm());
                    hm += jw.transpose() * jw;
                }
            }
            if let Some(hi) = hm.try_inverse() {
                if hi[(2, 2)] > 0.0 {
                    rho_sd = hi[(2, 2)].sqrt();
                }
            }
        }
        let drho: Real = 1e-3 * f[2].abs().max(1e-2);
        let mut cpt = 0.0;
        let mut nfit = 0;
        for (j, &i) in idx.iter().enumerate() {
            let r = &rows[i];
            let b = base[i].as_ref().unwrap();
            let c = r.cam as usize;
            match eval(w, i, r, b, &pt, &f, &gzat[j], 0) {
                Some(e) => {
                    let n = e.r.norm();
                    let sw = sw_of(n);
                    let row2 = f64::from(sw * sw * n * n);
                    let hl = rho_l(n);
                    let gated = gate > 0.0 && n > gate;
                    cpt += hl;
                    nfit += 1;
                    // the predicted measurement at the factory intrinsics: z_model + c - Gz dK = z0 + (z_model - z)
                    let zm = e.r / e.w + e.z;
                    let z0p = b.z0 + (zm - e.z);
                    let pxp = kbm(c).map(|kb| kb.proj(&cam.unproject(&z0p)).0).unwrap_or(V2::new(Real::NAN, Real::NAN));
                    // (EVXC) the predicted pixel's motion with the inverse distance
                    let mut xcs = String::new();
                    if xc {
                        let mut ep = V2::new(Real::NAN, Real::NAN);
                        let f2 = V3::new(f[0], f[1], f[2] + drho);
                        pt.f = f2;
                        if let Some(e2) = eval(w, i, r, b, &pt, &f2, &gzat[j], 0) {
                            let zm2 = e2.r / e2.w + e2.z;
                            let z0p2 = b.z0 + (zm2 - e2.z);
                            if let Some(kb) = kbm(c) {
                                ep = (kb.proj(&cam.unproject(&z0p2)).0 - pxp) / drho;
                            }
                        }
                        pt.f = f;
                        xcs = format!(" | {} {} {}", g(ep.x, 7), g(ep.y, 7), infit[j] as i32);
                    }
                    if fit_cam < 0 || infit[j] {
                        tot.add(c, r.kind as usize, row2, hl, gated, b.from_corner);
                    }
                    let _ = writeln!(
                        fo,
                        "{} {} {} {} {} | {} {} {} | {} {} {} | {} {} | {} {} | {} {} | {} | {} | {} {} | {} | {} | {} | {} | {}{}",
                        r.line,
                        r.id,
                        c,
                        r.kind,
                        r.usec,
                        g(xw.x, 10),
                        g(xw.y, 10),
                        g(xw.z, 10),
                        hk,
                        hc,
                        g(f[2], 8),
                        g(r.px.x, 9),
                        g(r.px.y, 9),
                        g(pxp.x, 9),
                        g(pxp.y, 9),
                        g(e.c.x * px_z, 6),
                        g(e.c.y * px_z, 6),
                        g(1e3 * e.tau, 6),
                        g(e.w, 6),
                        g(e.r.x, 8),
                        g(e.r.y, 8),
                        g(n, 8),
                        g(sw, 6),
                        g(row2, 8),
                        g(hl, 8),
                        gated as i32,
                        xcs
                    );
                }
                None => {
                    tot.behind += 1;
                    let _ = writeln!(fo, "{} {} {} {} {} | nan nan nan | {} {} nan | {} {} | nan nan | nan nan | nan | nan | nan nan | nan | nan | nan | nan | 2", r.line, r.id, c, r.kind, r.usec, hk, hc, g(r.px.x, 9), g(r.px.y, 9));
                }
            }
        }
        if nfit == 0 || !f.iter().all(|v| v.is_finite()) {
            status = 2;
            tot.pts_failed += 1;
        } else {
            tot.pts_ok += 1;
        }
        let _ = writeln!(fp, "{} {} {} {} {} {} {} {} {} {} {} {}{}", id, idx.len(), nfit, hk, hc, g(xw.x, 10), g(xw.y, 10), g(xw.z, 10), g(f[2], 8), iters, g(cpt, 8), status, if xc { format!(" {}", g(rho_sd, 6)) } else { String::new() });
        if last_report.elapsed().as_secs() >= 60 {
            last_report = std::time::Instant::now();
            eprintln!("evalmodel: stage B: {} points, {} of {} rows, {} s", n_pts, i1, n_rows, g(t_start.elapsed().as_secs_f64(), 5));
        }
    }
    let _ = fo.flush();
    drop(fo);
    let _ = out.wait();
    let _ = fp.flush();
    let mut ft = wr(&format!("{}/obs_totals.txt", outd)).map_err(|_| "obs_totals.txt".to_string())?;
    let _ = writeln!(ft, "# evalmodel stage B: {} ({} rows, {} with use 1 or 4, {} taken with EVOBSFRAC {}); {} s", obs, n_all, n_used, n_rows, frac, g(t_start.elapsed().as_secs_f64(), 5));
    let _ = writeln!(ft, "points {} triangulated {} single-view (not triangulated) {} ({} rows) failed {}; rows not usable (pixel) {}; rows behind the camera / out of the time window at the fitted point {}", n_pts, tot.pts_ok, tot.pts_single, tot.rows_single, tot.pts_failed, tot.rows_unusable, tot.behind);
    let _ = writeln!(ft, "rows from the tracks file's corner observations {}", tot.from_corner);
    let _ = writeln!(ft, "# group  rows  sum_row2 (= sum sw^2 n^2, the filter's rows)  sum_huber (n^2 / 2hn - h^2)  mean_row2  gated(n > GATE)");
    for c in 0..3 {
        for k in 0..3 {
            let (n, r2, hl, gt) = tot.g[c][k];
            if n > 0 {
                let _ = writeln!(ft, "cam{}_kind{} {} {} {} {} {}", c, k, n, g(r2, 10), g(hl, 10), g(r2 / n as f64, 6), gt);
            }
        }
    }
    let (mut n, mut r2, mut hl, mut gt) = (0usize, 0.0, 0.0, 0usize);
    for c in 0..3 {
        for k in 0..3 {
            n += tot.g[c][k].0;
            r2 += tot.g[c][k].1;
            hl += tot.g[c][k].2;
            gt += tot.g[c][k].3;
        }
    }
    let _ = writeln!(ft, "all {} {} {} {} {}", n, g(r2, 10), g(hl, 10), g(r2 / n.max(1) as f64, 6), gt);
    let _ = ft.flush();
    eprintln!("evalmodel: stage B written to {} ({} rows: sum of the rows' squares {}, Huber {}; {} s)", outd, n, g(r2, 8), g(hl, 8), g(t_start.elapsed().as_secs_f64(), 5));
    Ok(())
}

#[derive(Default)]
struct ObsTot {
    /// per camera (0, 1, 2) and kind: rows, sum row2, sum huber, gated
    g: [[(usize, f64, f64, usize); 3]; 3],
    behind: usize,
    pts_ok: usize,
    pts_single: usize,
    rows_single: usize,
    pts_failed: usize,
    rows_unusable: usize,
    from_corner: usize,
}
impl ObsTot {
    fn add(&mut self, c: usize, k: usize, row2: f64, hl: f64, gated: bool, corner: bool) {
        let e = &mut self.g[c.min(2)][k.min(2)];
        e.0 += 1;
        e.1 += row2;
        e.2 += hl;
        e.3 += gated as usize;
        self.from_corner += corner as usize;
    }
}
