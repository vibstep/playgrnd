//! `srif-viz import`: a record made from the stored logs of a past run (no point cloud: no stored log holds the
//! points). Read:
//!   the raw observation log joined with the use log   frame id camera px py kind code [...]   (kind 0 corner,
//!       1 photometric, 2 found again; code 1 linearized, 2 gated, 3 behind the camera, 4 still raw at the end,
//!       0 never offered); the plain observation log (OBSLOG, six columns) is read as "used"
//!   the frame table            frame t_ns line_causal line_smoothed
//!   the causal trajectory      t p(3) q(w x y z) v(3) ba(3) bg(3) ...   and its segment file (<trajectory>.seg)
//!   reference trajectories     the same format (the smoothed trajectory, ...), shown as lines of their own
//!   the tie log                frame id file_id rig_frame cam cam2   (the points made in place rigs)
//!   the tie tracks             track frame cam px py sigma role ...   (role 1: the feature's pixel in its place rig)
//! A file ending in `.zst` is read through the program `zstd`.
use srif_viz::format::*;
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, BufReader, BufWriter, Read};

pub struct Args {
    pub obs: String,
    pub frames: String,
    pub traj: Option<String>,
    pub refs: Vec<(String, String)>,
    pub tie: Option<String>,
    pub tietracks: Option<String>,
    pub out: String,
    pub name: String,
}

/// a reader of a text file, through `zstd -dc` when its name ends in .zst
fn open(path: &str) -> Result<Box<dyn BufRead>, String> {
    if path.ends_with(".zst") {
        let mut ch = std::process::Command::new("zstd")
            .args(["-dc", path])
            .stdout(std::process::Stdio::piped())
            .stderr(std::process::Stdio::null())
            .spawn()
            .map_err(|e| format!("{}: cannot run zstd: {}", path, e))?;
        let out: Box<dyn Read> = Box::new(ch.stdout.take().ok_or("zstd: no output")?);
        // (the child is reaped when its pipe closes and the process ends; a short-lived tool)
        std::mem::forget(ch);
        Ok(Box::new(BufReader::with_capacity(1 << 20, out)))
    } else {
        let f = std::fs::File::open(path).map_err(|e| format!("{}: {}", path, e))?;
        Ok(Box::new(BufReader::with_capacity(1 << 20, f)))
    }
}

struct Pose {
    t: f64,
    p: [f64; 3],
    q: [f32; 4],
    v: [f32; 3],
    ba: [f32; 3],
    bg: [f32; 3],
}

/// the lines of a trajectory file (comment and empty lines left out)
fn read_traj(path: &str) -> Result<Vec<Pose>, String> {
    let mut v = Vec::new();
    for (n, l) in open(path)?.lines().enumerate() {
        let l = l.map_err(|e| format!("{}: {}", path, e))?;
        if l.starts_with('#') || l.trim().is_empty() {
            continue;
        }
        let x: Vec<f64> = l.split_ascii_whitespace().take(17).map(|s| s.parse().unwrap_or(f64::NAN)).collect();
        if x.len() < 8 {
            return Err(format!("{}: line {}: {} fields", path, n + 1, x.len()));
        }
        let g = |i: usize| x.get(i).copied().unwrap_or(0.0) as f32;
        v.push(Pose { t: x[0], p: [x[1], x[2], x[3]], q: [g(4), g(5), g(6), g(7)], v: [g(8), g(9), g(10)], ba: [g(11), g(12), g(13)], bg: [g(14), g(15), g(16)] });
    }
    Ok(v)
}

/// the segments of a segment file: (first frame, last frame, end)
fn read_segs(path: &str) -> Vec<Seg> {
    let mut v = Vec::new();
    let Ok(r) = open(path) else { return v };
    for l in r.lines().map_while(Result::ok) {
        if l.starts_with('#') || l.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = l.split_ascii_whitespace().collect();
        if f.len() < 14 {
            continue;
        }
        let end = match f[13] {
            "div" | "diverged" => seg_end::DIVERGED,
            "lost" => seg_end::LOST,
            "end" | "data" => seg_end::DATA,
            "stop" => seg_end::STOP,
            _ => seg_end::RUNNING,
        };
        v.push(Seg {
            seg: f[0].parse().unwrap_or(v.len() as u32),
            first: f[1].parse().unwrap_or(-1),
            last: f[3].parse().unwrap_or(-1),
            end,
            kept: f[10].parse().unwrap_or(0),
            removed: f[11].parse().unwrap_or(0),
            // (the trajectory file is already in the frame of the trajectory: the splice is not applied again)
            psi: 0.0,
            tau: [0.0; 3],
        });
    }
    v
}

pub fn run(a: &Args) -> Result<(), String> {
    // frame table
    let mut ft: Vec<(i64, i64)> = Vec::new(); // t_ns, line of the causal trajectory
    for l in open(&a.frames)?.lines().map_while(Result::ok) {
        if l.starts_with('#') || l.trim().is_empty() {
            continue;
        }
        let f: Vec<i64> = l.split_ascii_whitespace().map(|s| s.parse().unwrap_or(-1)).collect();
        if f.len() < 3 || f[0] != ft.len() as i64 {
            return Err(format!("{}: frame {} out of order", a.frames, ft.len()));
        }
        ft.push((f[1], f[2]));
    }
    let traj = match &a.traj {
        Some(p) => read_traj(p)?,
        None => Vec::new(),
    };
    let segs = a.traj.as_ref().map(|p| read_segs(&format!("{}.seg", p))).unwrap_or_default();
    let seg_of = |frame: i32| -> u32 { segs.iter().rev().find(|s| s.first >= 0 && frame >= s.first).map_or(0, |s| s.seg) };
    // ties: the points made in place rigs, and the feature's pixel in the rig
    let mut tie_ids: HashSet<i32> = HashSet::new();
    let mut ties: HashMap<i32, Vec<Tie>> = HashMap::new();
    let mut rig_px: HashMap<(i32, i32, u8), [f32; 2]> = HashMap::new(); // (file id, rig frame, camera)
    if let Some(p) = &a.tietracks {
        for l in open(p)?.lines().map_while(Result::ok) {
            if l.starts_with('#') {
                continue;
            }
            let f: Vec<&str> = l.split_ascii_whitespace().collect();
            if f.len() >= 7 && f[6] == "1" {
                if let (Ok(tr), Ok(fr), Ok(c), Ok(x), Ok(y)) = (f[0].parse(), f[1].parse(), f[2].parse(), f[3].parse(), f[4].parse()) {
                    rig_px.insert((tr, fr, c), [x, y]);
                }
            }
        }
    }
    if let Some(p) = &a.tie {
        for l in open(p)?.lines().map_while(Result::ok) {
            let f: Vec<i32> = l.split_ascii_whitespace().filter_map(|s| s.parse().ok()).collect();
            // (6 fields; the lines "S <n>" mark the run's attempts)
            if f.len() != 6 || l.starts_with('S') {
                continue;
            }
            let (frame, id, file_id, rig, cam, cam2) = (f[0], f[1], f[2], f[3], f[4], f[5]);
            tie_ids.insert(id);
            let nan = [f32::NAN; 2];
            ties.entry(frame).or_default().push(Tie {
                id,
                rig_frame: rig,
                cam: cam.clamp(0, 254) as u8,
                cam2: if cam2 < 0 { 255 } else { cam2.clamp(0, 254) as u8 },
                px: rig_px.get(&(file_id, rig, cam as u8)).copied().unwrap_or(nan),
                px2: if cam2 < 0 { nan } else { rig_px.get(&(file_id, rig, cam2 as u8)).copied().unwrap_or(nan) },
                file_id,
            });
        }
    }
    let header = format!(
        "name={}\nsource=import\ncams=3\ncam0.name=grey left\ncam1.name=grey right\ncam2.name=colour\ncam0.rot=90\ncam1.rot=90\ncam2.rot=90\ncam0.size=640x480\ncam1.size=640x480\ncam2.size=1408x1408\nframes={}\n",
        a.name,
        ft.len()
    );
    let out = std::fs::File::create(&a.out).map_err(|e| format!("{}: {}", a.out, e))?;
    let mut w = Writer::new(BufWriter::with_capacity(1 << 20, out), &header).map_err(|e| e.to_string())?;
    let io = |e: std::io::Error| format!("{}: {}", a.out, e);
    let mut b = Buf::new();
    // reference trajectories and the segment table come first
    for (name, path) in &a.refs {
        let t = read_traj(path)?;
        b.clear();
        b.text(name);
        let at = b.begin(sec::REF, size::REF);
        for p in &t {
            b.f64(p.t);
            b.f64s(&p.p);
        }
        b.end(at);
        w.message(msg::REFTRAJ, 0, 0, &b.0).map_err(io)?;
    }
    if !segs.is_empty() {
        b.clear();
        let at = b.begin(sec::SEG, size::SEG);
        for s in &segs {
            s.put(&mut b);
        }
        b.end(at);
        w.message(msg::SEGS, 0, 0, &b.0).map_err(io)?;
    }
    let mut seen: HashSet<i32> = HashSet::new();
    let (mut n_obs, mut n_frames) = (0u64, 0u64);
    let mut rows: Vec<Obs> = Vec::new();
    let mut cur: i32 = -1;
    let mut next_out: i32 = 0;
    // one frame message (also for a frame without observations, so that every frame of the table can be shown)
    let mut emit = |frame: i32, rows: &mut Vec<Obs>, w: &mut Writer<BufWriter<std::fs::File>>| -> Result<(), String> {
        let Some(&(t_ns, lc)) = ft.get(frame as usize) else { return Err(format!("{}: frame {} is not in the frame table", a.obs, frame)) };
        let pose = if lc >= 0 { traj.get(lc as usize) } else { None };
        b.clear();
        let nobs = rows.iter().filter(|o| o.state == state::USED).count() as u32;
        let ngate = rows.iter().filter(|o| o.state == state::GATED).count() as u32;
        Head {
            t: t_ns as f64 * 1e-9,
            origin: pose.map_or([0.0; 3], |p| p.p),
            seg: seg_of(frame),
            nobs,
            npts: 0,
            ngate,
            flags: head::IMPORTED | if pose.is_some() { head::SOLVED } else { 0 },
        }
        .put(&mut b);
        let at = b.begin(sec::IMG, size::IMG);
        for c in 0..3u32 {
            b.u32(c);
            b.u32(0);
            b.i64(t_ns);
        }
        b.end(at);
        if let Some(p) = pose {
            let at = b.begin(sec::FRAME, size::FRAME);
            Frame { id: frame, flags: frame::NEWEST, t: p.t, p: p.p, q: p.q, v: p.v, ba: p.ba, bg: p.bg }.put(&mut b);
            b.end(at);
        }
        let at = b.begin(sec::OBS, size::OBS);
        for o in rows.iter() {
            o.put(&mut b);
        }
        b.end(at);
        w.message(msg::FRAME, 0, frame as u32, &b.0).map_err(io)?;
        if let Some(t) = ties.get(&frame) {
            b.clear();
            let at = b.begin(sec::TIE, size::TIE);
            for x in t {
                x.put(&mut b);
            }
            b.end(at);
            w.message(msg::TIE, 0, frame as u32, &b.0).map_err(io)?;
        }
        rows.clear();
        Ok(())
    };
    for (n, l) in open(&a.obs)?.lines().enumerate() {
        let l = l.map_err(|e| format!("{}: {}", a.obs, e))?;
        let mut it = l.split_ascii_whitespace();
        let (Some(f), Some(id), Some(c), Some(x), Some(y), Some(k)) = (it.next(), it.next(), it.next(), it.next(), it.next(), it.next()) else { continue };
        let (Ok(f), Ok(id), Ok(c), Ok(x), Ok(y), Ok(k)) = (f.parse::<i32>(), id.parse::<i32>(), c.parse::<u8>(), x.parse::<f32>(), y.parse::<f32>(), k.parse::<u8>()) else {
            return Err(format!("{}: line {}: not an observation row", a.obs, n + 1));
        };
        let code: u8 = it.next().and_then(|s| s.parse().ok()).unwrap_or(1);
        if f != cur {
            if f < cur {
                return Err(format!("{}: line {}: frame {} after frame {}", a.obs, n + 1, f, cur));
            }
            if cur >= 0 {
                emit(cur, &mut rows, &mut w)?;
                next_out = cur + 1;
                n_frames += 1;
            }
            // frames without observations between the two
            while next_out < f {
                emit(next_out, &mut rows, &mut w)?;
                next_out += 1;
                n_frames += 1;
            }
            cur = f;
        }
        let kind = if tie_ids.contains(&id) {
            kind::TIE
        } else if k == 0 {
            kind::CORNER
        } else {
            kind::PHOTO
        };
        let st = match code {
            1 => state::USED,
            2 => state::GATED,
            3 => state::BEHIND,
            _ => state::UNUSED,
        };
        let mut fl = 0;
        if seen.insert(id) {
            fl |= obs::NEW;
        }
        if k == 2 {
            fl |= obs::AGAIN;
        }
        rows.push(Obs { id, cam: c, kind, state: st, flags: fl, px: [x, y], r: [f32::NAN; 2] });
        n_obs += 1;
    }
    if cur >= 0 {
        emit(cur, &mut rows, &mut w)?;
        next_out = cur + 1;
        n_frames += 1;
    }
    while (next_out as usize) < ft.len() {
        emit(next_out, &mut rows, &mut w)?;
        next_out += 1;
        n_frames += 1;
    }
    w.message(msg::END, 0, next_out.max(1) as u32 - 1, &[]).map_err(io)?;
    w.flush().map_err(io)?;
    let size = std::fs::metadata(&a.out).map(|m| m.len()).unwrap_or(0);
    eprintln!(
        "import: {} frames, {} observations, {} poses, {} segments, {} points with a tie ({} tie records), {} reference trajectories; {} ({:.1} MB)",
        n_frames,
        n_obs,
        traj.len(),
        segs.len(),
        tie_ids.len(),
        ties.values().flatten().filter(|t| t.px[0].is_finite()).count(),
        a.refs.len(),
        a.out,
        size as f64 / 1e6
    );
    Ok(())
}
