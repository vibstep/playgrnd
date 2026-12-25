//! srif-viz: the viewer program of the visualizer (README.md).
//!   srif-viz serve <record> [--vrs <recording.vrs> | --png <dir>] [--port 8808] [--bind 127.0.0.1] [--web <dir>]
//!                  [--map-rel 0.3] [--map-cell 0.02] [--gt <file or folder>]
//!       --gt        a ground truth drawn beside the estimate (gt.rs): a CSV in EuRoC layout or a folder with
//!                   state_groundtruth_estimate0/data.csv or mocap0/data.csv, or a text file 't x y z ...'
//!       --map-rel   a point that leaves the estimator goes into the map only when the standard deviation of its
//!                   inverse distance is at most this share of the inverse distance (0: every point)
//!       --map-cell  and only the first point in a cell of this size in metres (0: every point)
//!   srif-viz import --obs <f> --frames <f> [--traj <f>] [--ref <name>=<f>]... [--tie <f>] [--tietracks <f>]
//!                   [--name <text>] -o <record>
//!   srif-viz import --run <dir> <seq> [--tag G5] -o <record>     the stored products of a run: <dir>/<seq>_...
//!   srif-viz info <record>
mod gt;
mod http;
mod images;
mod import;
mod serve;
mod state;

use srif_viz::format::*;
use std::sync::Arc;

fn usage() -> i32 {
    eprintln!(
        "srif-viz serve <record> [--vrs <recording.vrs> | --png <dir>] [--port 8808] [--bind 127.0.0.1] [--web <dir>] [--map-rel 0.3] [--map-cell 0.02] [--gt <file or folder>]\n\
         srif-viz import --obs <f> --frames <f> [--traj <f>] [--ref <name>=<f>]... [--tie <f>] [--tietracks <f>] [--name <text>] -o <record>\n\
         srif-viz import --run <dir> <seq> [--tag G5] -o <record>\n\
         srif-viz info <record>"
    );
    2
}

/// the value after a flag; the arguments without their flags
struct Cli {
    flags: Vec<(String, String)>,
    rest: Vec<String>,
}
impl Cli {
    fn parse(args: &[String], with_value: &[&str]) -> Result<Cli, String> {
        let (mut flags, mut rest) = (Vec::new(), Vec::new());
        let mut i = 0;
        while i < args.len() {
            let a = &args[i];
            if with_value.contains(&a.as_str()) {
                let v = args.get(i + 1).ok_or_else(|| format!("{}: a value is missing", a))?;
                flags.push((a.clone(), v.clone()));
                i += 2;
            } else if a.starts_with('-') && a.len() > 1 {
                return Err(format!("{}: not an option", a));
            } else {
                rest.push(a.clone());
                i += 1;
            }
        }
        Ok(Cli { flags, rest })
    }
    fn get(&self, f: &str) -> Option<&str> {
        self.flags.iter().rev().find(|(k, _)| k == f).map(|(_, v)| v.as_str())
    }
    fn all(&self, f: &str) -> Vec<&str> {
        self.flags.iter().filter(|(k, _)| k == f).map(|(_, v)| v.as_str()).collect()
    }
}

fn info(path: &str) -> Result<(), String> {
    let e = |e: std::io::Error| format!("{}: {}", path, e);
    let mut f = std::fs::File::open(path).map_err(e)?;
    let (header, off) = read_header(&mut f).map_err(e)?;
    let len = f.metadata().map_err(e)?.len();
    let mut heads = Vec::new();
    let end = scan(&mut f, off, len, &mut heads).map_err(e)?;
    print!("{}", header);
    let mut n = [0usize; 16];
    let mut bytes = [0u64; 16];
    for m in &heads {
        n[(m.ty as usize).min(15)] += 1;
        bytes[(m.ty as usize).min(15)] += m.len as u64;
    }
    let names = ["?", "frame", "timing", "restart", "segments", "rig", "tie", "marginal", "end", "reference"];
    for (k, name) in names.iter().enumerate() {
        if n[k] > 0 {
            println!("messages {:10} {:8}  {:10.1} MB", name, n[k], bytes[k] as f64 / 1e6);
        }
    }
    let gaps = heads.iter().filter(|m| m.flags & GAP != 0).count();
    println!("frames {} .. {}; gaps {}; {} of {} bytes are whole messages", heads.iter().filter(|m| m.ty == msg::FRAME).map(|m| m.frame).min().unwrap_or(0), heads.iter().filter(|m| m.ty == msg::FRAME).map(|m| m.frame).max().unwrap_or(0), gaps, end, len);
    // the sections of the first and the last frame message
    for m in heads.iter().filter(|m| m.ty == msg::FRAME).take(1).chain(heads.iter().rev().filter(|m| m.ty == msg::FRAME).take(1)) {
        let p = payload(&mut f, m).map_err(e)?;
        let s: Vec<String> = Sections(&p).map(|s| format!("{}:{}x{}", s.tag, s.count, s.entry)).collect();
        println!("frame {}: {} bytes stored, {} unpacked; sections (tag:count x size) {}", m.frame, m.len, p.len(), s.join(" "));
    }
    Ok(())
}

fn serve_main(args: &[String]) -> Result<(), String> {
    let c = Cli::parse(args, &["--vrs", "--png", "--port", "--bind", "--web", "--map-rel", "--map-cell", "--gt"])?;
    let path = c.rest.first().ok_or("serve: the record is missing")?.clone();
    let images = match (c.get("--vrs"), c.get("--png")) {
        (Some(v), _) => images::Images::vrs(v)?,
        (None, Some(d)) => images::Images::Png(images::PngDir::open(d)),
        _ => images::Images::None,
    };
    // the record may not exist yet (a run that is about to start): wait for its header
    let mut f = loop {
        if let Ok(mut f) = std::fs::File::open(&path) {
            if let Ok((h, off)) = read_header(&mut f) {
                break (f, h, off);
            }
        }
        std::thread::sleep(std::time::Duration::from_millis(200));
    };
    let mut st = state::State::new(f.1.clone(), f.2);
    st.map_rel = c.get("--map-rel").map_or(Ok(0.3), |v| v.parse().map_err(|_| format!("--map-rel {}: not a number", v)))?;
    st.map_cell = c.get("--map-cell").map_or(Ok(0.02), |v| v.parse().map_err(|_| format!("--map-cell {}: not a number", v)))?;
    if let Some(g) = c.get("--gt") {
        let g = gt::load(g)?;
        eprintln!("srif-viz: ground truth: {} positions over {:.0} s", g.t.len(), g.t[g.t.len() - 1] - g.t[0]);
        st.gt = Some(g);
    }
    let app = Arc::new(serve::App::new(path.clone(), st, images, c.get("--web").map(String::from)));
    let bind = c.get("--bind").unwrap_or("127.0.0.1");
    let port: u16 = c.get("--port").map_or(Ok(8808), |p| p.parse().map_err(|_| format!("--port {}: not a port", p)))?;
    let listener = std::net::TcpListener::bind((bind, port)).map_err(|e| format!("{}:{}: {}", bind, port, e))?;
    eprintln!("srif-viz: {} at http://{}:{}/ (images: {})", path, bind, port, app.images.what());
    // the reader of the record: all of it, then on while it grows
    let a2 = app.clone();
    std::thread::Builder::new()
        .name("record".into())
        .spawn(move || {
            let t = std::time::Instant::now();
            let mut first = true;
            let mut fitted = (std::time::Instant::now(), usize::MAX);
            loop {
                let n = a2.poll(&mut f.0);
                // the ground truth is fitted again when the record has grown, at most every 2 s, and at its end
                {
                    let s = a2.state.read().unwrap();
                    let due = s.gt.is_some() && s.n_frames != fitted.1 && (n == 0 || fitted.1 == usize::MAX) && (fitted.0.elapsed().as_secs_f64() > 2.0 || fitted.1 == usize::MAX || s.ended);
                    if due {
                        let fit = s.gt.as_ref().and_then(|g| g.fit(&s));
                        let nf = s.n_frames;
                        drop(s);
                        let mut s = a2.state.write().unwrap();
                        if let Some(ft) = &fit {
                            if s.ended {
                                eprintln!("srif-viz: ground truth fitted to {} frames ({}), rms distance there {:.3} m", ft.n, if ft.start_only { "its first stretch" } else { "all that have one" }, ft.rms);
                            }
                        }
                        s.gt_fit = fit;
                        s.gt_ver += 1;
                        fitted = (std::time::Instant::now(), nf);
                    }
                }
                if n == 0 {
                    if first {
                        first = false;
                        let mut s = a2.state.write().unwrap();
                        s.loading = false;
                        eprintln!("srif-viz: {} frames read in {:.1} s ({} map points; not taken: {} with an uncertain depth, {} in a cell already taken); {}", s.n_frames, t.elapsed().as_secs_f64(), s.map.len(), s.map_skipped[0], s.map_skipped[1], if s.ended { "the record is complete" } else { "following the record" });
                    }
                    if a2.state.read().unwrap().ended {
                        return;
                    }
                    std::thread::sleep(std::time::Duration::from_millis(30));
                }
            }
        })
        .map_err(|e| e.to_string())?;
    let h: Arc<dyn Fn(&http::Request) -> http::Response + Send + Sync> = Arc::new(move |r| app.handle(r));
    http::serve(listener, h);
    Ok(())
}

fn import_main(args: &[String]) -> Result<(), String> {
    let c = Cli::parse(args, &["--obs", "--frames", "--traj", "--ref", "--tie", "--tietracks", "--name", "--run", "--tag", "-o"])?;
    let out = c.get("-o").ok_or("import: -o <record> is missing")?.to_string();
    let a = if let Some(dir) = c.get("--run") {
        let seq = c.rest.first().ok_or("import --run <dir> <seq>: the recording's name is missing")?;
        let tag = c.get("--tag").unwrap_or("G5");
        let p = |s: &str| format!("{}/{}_{}", dir, seq, s);
        let have = |s: &String| std::path::Path::new(s).exists();
        // (each file plain or compressed)
        let pick = |s: &str| -> Option<String> { [p(s), format!("{}.zst", p(s))].into_iter().find(have) };
        let traj = pick(&format!("{}c.txt", tag));
        let mut refs = Vec::new();
        if let Some(z) = pick(&format!("{}z.txt", tag)) {
            refs.push(("smoothed".to_string(), z));
        }
        import::Args {
            obs: pick("raw.obsu").ok_or_else(|| format!("{}: no observation file", p("raw.obsu")))?,
            frames: pick("frames.txt").ok_or_else(|| format!("{}: no frame table", p("frames.txt")))?,
            traj,
            refs,
            tie: pick("tie"),
            tietracks: pick("tietracks"),
            out,
            name: c.get("--name").map_or_else(|| seq.clone(), String::from),
        }
    } else {
        let mut refs = Vec::new();
        for r in c.all("--ref") {
            let (n, f) = r.split_once('=').ok_or_else(|| format!("--ref {}: <name>=<file> expected", r))?;
            refs.push((n.to_string(), f.to_string()));
        }
        import::Args {
            obs: c.get("--obs").ok_or("import: --obs is missing")?.to_string(),
            frames: c.get("--frames").ok_or("import: --frames is missing")?.to_string(),
            traj: c.get("--traj").map(String::from),
            refs,
            tie: c.get("--tie").map(String::from),
            tietracks: c.get("--tietracks").map(String::from),
            out,
            name: c.get("--name").unwrap_or("run").to_string(),
        }
    };
    import::run(&a)
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let r = match args.first().map(String::as_str) {
        Some("serve") => serve_main(&args[1..]),
        Some("import") => import_main(&args[1..]),
        Some("info") if args.len() == 2 => info(&args[1]),
        _ => std::process::exit(usage()),
    };
    if let Err(e) = r {
        eprintln!("srif-viz: {}", e);
        std::process::exit(1);
    }
}
