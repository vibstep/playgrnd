use srif_track::klt::{self, Opts, Tracker};
use srif_track::tools;
use std::collections::HashMap;
use std::path::{Path, PathBuf};

const USAGE: &str = "srif-track: corner tracks for the estimator (klt_frontend.py, lamaria_merge.py, init_att.py without OpenCV)
  srif-track klt <mav0 dir> <out.txt> --aria|--tumvi|--euroc [--stereo] [--cam cam0] [--cam2 <dir>] --t0 <s> [--dur <s>]
        [--zero-bg] [--maxr <px>] [--mindist 30] [--nfeat 100] [--step 2] [--angular <px>] [--anchor <px>] [--fb 1]
        [--xepi 1.5] (--tumvi --stereo: largest distance, px, of a cross-camera match from its epipolar line)
        [--xcal <n>] (--tumvi --stereo: before the tracking, the second camera's rotation against the first refined
                      from the cross-camera matches of n images spread over the recording)
        [--xcal-live] (--tumvi --stereo: the same fit from the cross-camera matches seen so far, nothing later, for
                      the gate only: the tracks file keeps the extrinsics as calibrated)
        [--mask <png>[,<png>]] (--tumvi: masks of the tracked and the second camera, 0 = the vehicle: no corners there;
                      a .txt file: the list of `mask --live`, each mask from its time on)
        one camera, the options of klt_frontend.py (t0 < 0: the quietest second among the first -t0 seconds)
  srif-track mask <mav0> <out.png> [--cam cam0] [--n 300] [--grow 10]
        the parts of the vehicle that the camera sees (static edges of n images spread over the recording, grown
        by --grow px, and what they cut off from the middle of the image): an 8-bit mask, 255 usable, 0 vehicle
  srif-track mask <mav0> <out.txt> --live [--cam cam0] [--every 5] [--grow 10] [--dur <s>]
        the masks as they are known while the recording runs (every 5th image in time order; a mask after 30, 45,
        68, ... images with motion): <out>_<nnn>.png and the list <out.txt> of lines <time> <file>, a mask from its time on
  srif-track lamaria <raw dir> <out prefix> <t0> [tracker options] [--no-initatt]
        tools/lamaria_track.sh: both cameras in one pass (--aria --stereo --zero-bg --maxr 300 --mindist 22
        --angular 2.5 --anchor 3), merged, initial attitude recomputed: <prefix>c0.txt, c1.txt, 2.txt, 2ns.txt, *.klt.log
  srif-track merge <a.txt> <b.txt> <out.txt> [--noshared]
  srif-track init-att <raw dir> <tracks in> <tracks out> [--before 1] [--after 1]
  common: --threads <n> (default 4), --overwrite (an existing output file is an error otherwise)
  klt, lamaria: --gpu (build with --features cuda) equalization, pyramids, corner response, searches and remap on
        the GPU (the same tracks); --timing <file> per-frame times of the stages (ms; does not change the tracks)
  klt, lamaria: --vrs <file.vrs> (build with --features vrs) the images from the Aria recording instead of the PNG
        files of <dir>/cam0/data, cam1/data (the other files of the folder are still read: data.csv, sensor.yaml, imu0)
  diagnostic: --seed <n> (klt, lamaria) starts the RANSAC of the epipolar test elsewhere than OpenCV does: another,
        equally valid set of tracks (to see how much the estimator's result moves with such a change)";

struct Args {
    pos: Vec<String>,
    opt: HashMap<String, String>,
}

const FLAGS: [&str; 12] = ["--stereo", "--tumvi", "--aria", "--euroc", "--zero-bg", "--noshared", "--no-initatt", "--overwrite", "--help", "--gpu", "--xcal-live", "--live"];
const VALUED: [&str; 24] = [
    "--every", "--mask", "--n", "--grow", "--xcal", "--xepi", "--seed", "--step", "--nfeat", "--mindist", "--t0", "--dur", "--maxr", "--angular", "--fb", "--anchor", "--cam", "--cam2", "--threads", "--before", "--after", "--log",
    "--timing", "--vrs",
];

fn parse_args(a: &[String]) -> Result<Args, String> {
    let mut r = Args { pos: Vec::new(), opt: HashMap::new() };
    let mut i = 0;
    while i < a.len() {
        let s = &a[i];
        // a negative number is a value, not an option
        if s.starts_with("--") {
            if FLAGS.contains(&s.as_str()) {
                r.opt.insert(s.clone(), "1".into());
            } else if VALUED.contains(&s.as_str()) {
                i += 1;
                let v = a.get(i).ok_or(format!("{} needs a value", s))?;
                r.opt.insert(s.clone(), v.clone());
            } else {
                return Err(format!("unknown option {} (see the README for the options of klt_frontend.py that are not ported)", s));
            }
        } else {
            r.pos.push(s.clone());
        }
        i += 1;
    }
    Ok(r)
}

impl Args {
    fn f(&self, k: &str) -> Result<Option<f64>, String> {
        match self.opt.get(k) {
            Some(v) => v.parse().map(Some).map_err(|_| format!("{}: '{}' is not a number", k, v)),
            None => Ok(None),
        }
    }
    fn u(&self, k: &str) -> Result<Option<usize>, String> {
        match self.opt.get(k) {
            Some(v) => v.parse().map(Some).map_err(|_| format!("{}: '{}' is not a count", k, v)),
            None => Ok(None),
        }
    }
    fn has(&self, k: &str) -> bool {
        self.opt.contains_key(k)
    }
    fn tracker_opts(&self, o: &mut Opts) -> Result<(), String> {
        if let Some(v) = self.u("--step")? {
            o.step = v.max(1);
        }
        if let Some(v) = self.u("--nfeat")? {
            o.nfeat = v;
        }
        if let Some(v) = self.u("--mindist")? {
            o.mindist = v as i32;
        }
        if let Some(v) = self.f("--t0")? {
            o.t0 = v;
        }
        if let Some(v) = self.f("--dur")? {
            o.dur = v;
        }
        if let Some(v) = self.f("--maxr")? {
            o.maxr = v;
        }
        if let Some(v) = self.f("--angular")? {
            o.angular = v;
        }
        if let Some(v) = self.f("--fb")? {
            o.fb = v;
        }
        if let Some(v) = self.f("--anchor")? {
            o.anchor = v;
        }
        if let Some(v) = self.opt.get("--mask") {
            let mut it = v.split(',');
            o.mask = [it.next().filter(|p| !p.is_empty()).map(PathBuf::from), it.next().filter(|p| !p.is_empty()).map(PathBuf::from)];
        }
        if let Some(v) = self.u("--xcal")? {
            o.xcal = v as usize;
        }
        if let Some(v) = self.f("--xepi")? {
            o.xepi = v;
        }
        if let Some(v) = self.u("--seed")? {
            o.seed = v as u64;
        }
        if let Some(v) = self.opt.get("--cam") {
            o.cam = v.clone();
        }
        if let Some(v) = self.opt.get("--cam2") {
            o.cam2 = Some(v.clone());
        }
        o.stereo |= self.has("--stereo");
        o.tumvi |= self.has("--tumvi");
        o.aria |= self.has("--aria");
        o.euroc |= self.has("--euroc");
        o.zero_bg |= self.has("--zero-bg");
        o.gpu |= self.has("--gpu");
        o.xlive |= self.has("--xcal-live");
        Ok(())
    }
}

fn guard(p: &Path, overwrite: bool) -> Result<(), String> {
    if p.exists() && !overwrite {
        return Err(format!("{} exists (give --overwrite to replace it)", p.display()));
    }
    Ok(())
}

fn with_suffix(prefix: &str, s: &str) -> PathBuf {
    PathBuf::from(format!("{}{}", prefix, s))
}

/// where the time went, in ms per tracked image (the phases of the cameras run side by side)
fn phases(tr: &[Tracker], tload: f64, n: usize) -> String {
    let k = 1e3 / n.max(1) as f64;
    let s = |i: usize| tr.iter().map(|t| t.tm[i]).sum::<f64>() * k;
    format!("per image: decoding and pyramid {:.2} ms, search {:.2}, detection {:.2}, cross-camera {:.2}, undistortion and writing {:.2}", tload * k, s(0), s(1), s(2), s(3))
}

fn main_r() -> Result<(), String> {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    if argv.is_empty() {
        return Err(USAGE.into());
    }
    let a = parse_args(&argv[1..])?;
    if a.has("--help") {
        println!("{}", USAGE);
        return Ok(());
    }
    if a.has("--gpu") && !cfg!(feature = "cuda") {
        return Err("--gpu: this srif-track was built without the cuda feature (build with --features cuda)".into());
    }
    let threads = a.u("--threads")?.unwrap_or(4).max(1);
    rayon::ThreadPoolBuilder::new().num_threads(threads).build_global().map_err(|e| e.to_string())?;
    let ow = a.has("--overwrite");
    match argv[0].as_str() {
        "klt" => {
            if a.pos.len() != 2 {
                return Err(USAGE.into());
            }
            let mut o = Opts { mav0: PathBuf::from(&a.pos[0]), out: PathBuf::from(&a.pos[1]), ..Opts::default() };
            a.tracker_opts(&mut o)?;
            if let Some(v) = a.opt.get("--vrs") {
                srif_track::img::set_vrs(&o.mav0, Path::new(v))?;
            }
            guard(&o.out, ow)?;
            let mut tr = vec![Tracker::new(&o, &mut HashMap::new())?];
            let (sec, n, tl, gs) = klt::run_timed(&mut tr, a.opt.get("--timing").map(Path::new))?;
            print!("{}", tr[0].log);
            if let Some(l) = a.opt.get("--log") {
                std::fs::write(l, &tr[0].log).map_err(|e| format!("{}: {}", l, e))?;
            }
            eprint!("{}", gs);
            eprintln!("{} images in {:.1} s: {:.2} ms per image ({} threads); {}", n, sec, 1e3 * sec / n.max(1) as f64, threads, phases(&tr, tl, n));
        }
        "mask" => {
            if a.pos.len() != 2 {
                return Err(USAGE.into());
            }
            let cam = a.opt.get("--cam").cloned().unwrap_or_else(|| "cam0".to_string());
            let out = PathBuf::from(&a.pos[1]);
            guard(&out, ow)?;
            if a.has("--live") {
                let dur = a.f("--dur")?.unwrap_or(1e9);
                println!("{}", srif_track::mask::make_live(Path::new(&a.pos[0]), &cam, a.u("--every")?.unwrap_or(5), a.u("--grow")?.unwrap_or(10), dur, &out)?);
            } else {
                let (m, line) = srif_track::mask::make(Path::new(&a.pos[0]), &cam, a.u("--n")?.unwrap_or(300), a.u("--grow")?.unwrap_or(10))?;
                srif_track::mask::save(&m, &out)?;
                println!("{}", line);
            }
        }
        "lamaria" => {
            if a.pos.len() != 3 {
                return Err(USAGE.into());
            }
            let (raw, pre) = (PathBuf::from(&a.pos[0]), a.pos[1].clone());
            let t0: f64 = a.pos[2].parse().map_err(|_| "t0 is not a number")?;
            let outs: Vec<PathBuf> = ["c0.txt", "c1.txt", "2.txt", "2ns.txt"].iter().map(|s| with_suffix(&pre, s)).collect();
            for p in &outs {
                guard(p, ow)?;
            }
            if let Some(v) = a.opt.get("--vrs") {
                srif_track::img::set_vrs(&raw, Path::new(v))?;
            }
            let mut cache = HashMap::new();
            let mut tr = Vec::new();
            for c in 0..2 {
                let mut o = Opts {
                    mav0: raw.clone(),
                    out: outs[c].clone(),
                    aria: true,
                    stereo: true,
                    zero_bg: true,
                    maxr: 300.0,
                    mindist: 22,
                    angular: 2.5,
                    anchor: 3.0,
                    t0,
                    ..Opts::default()
                };
                a.tracker_opts(&mut o)?;
                o.cam = format!("cam{}", c);
                o.cam2 = None;
                o.t0 = t0;
                tr.push(Tracker::new(&o, &mut cache)?);
            }
            let (sec, n, tl, gs) = klt::run_timed(&mut tr, a.opt.get("--timing").map(Path::new))?;
            for c in 0..2 {
                let l = with_suffix(&pre, &format!("c{}.klt.log", c));
                std::fs::write(&l, &tr[c].log).map_err(|e| format!("{}: {}", l.display(), e))?;
            }
            eprint!("{}", gs);
            eprintln!("{} images in {:.1} s: {:.2} ms per image per camera ({} threads); {}", n, sec, 1e3 * sec / n.max(1) as f64, threads, phases(&tr, tl, n));
            drop(tr);
            println!("{}", tools::merge(&outs[0], &outs[1], &outs[2], false)?);
            tools::merge(&outs[0], &outs[1], &outs[3], true)?;
            if !a.has("--no-initatt") {
                for p in &outs[2..] {
                    let tmp = with_suffix(&p.to_string_lossy(), ".tmp");
                    println!("{}", tools::init_att(&raw, p, &tmp, 1.0, 1.0)?);
                    std::fs::rename(&tmp, p).map_err(|e| e.to_string())?;
                }
            }
        }
        "bench" => {
            // srif-track bench <a.png> <b.png> : time of the primitives on one image pair, single thread
            use srif_track::{corners, img, lk};
            let rep = 50;
            let bytes = std::fs::read(&a.pos[0]).map_err(|e| e.to_string())?;
            let tm = |name: &str, f: &mut dyn FnMut()| {
                // the fastest of the repetitions: other jobs on the machine only ever add time
                let mut best = f64::INFINITY;
                for _ in 0..rep {
                    let c = std::time::Instant::now();
                    f();
                    best = best.min(c.elapsed().as_secs_f64());
                }
                println!("{:28} {:8.3} ms", name, 1e3 * best);
            };
            let raw = img::decode_png(&bytes)?;
            let raw1 = img::load_png(Path::new(&a.pos[1]))?;
            let (eq, eq1) = (img::equalize_hist(&raw), img::equalize_hist(&raw1));
            tm("PNG decoding", &mut || {
                std::hint::black_box(img::decode_png(&bytes).unwrap());
            });
            tm("histogram equalization", &mut || {
                std::hint::black_box(img::equalize_hist(&raw));
            });
            tm("pyramid with derivatives", &mut || {
                std::hint::black_box(img::Pyr::build(&eq, 21, 3, true));
            });
            let mask = corners::detect_mask(eq.w, eq.h, 10, eq.w as f64 / 2.0, eq.h as f64 / 2.0, 230.0, &[], 22);
            tm("detection mask", &mut || {
                std::hint::black_box(corners::detect_mask(eq.w, eq.h, 10, eq.w as f64 / 2.0, eq.h as f64 / 2.0, 230.0, &[[100.0, 100.0]; 80], 22));
            });
            tm("corner response", &mut || {
                std::hint::black_box(corners::min_eigen_val(&eq, 5));
            });
            let eig = corners::min_eigen_val(&eq, 5);
            tm("corner selection", &mut || {
                std::hint::black_box(corners::good_features_eig(&eig, eq.w, eq.h, 100, 0.01, 22.0, &mask));
            });
            let mut c = corners::good_features_eig(&eig, eq.w, eq.h, 100, 0.01, 22.0, &mask);
            tm("cornerSubPix, 100 corners", &mut || {
                let mut d = c.clone();
                corners::corner_subpix(&eq, &mut d, 3, 20, 0.01);
            });
            corners::corner_subpix(&eq, &mut c, 3, 20, 0.01);
            let (p0, p1) = (img::Pyr::build(&eq, 21, 3, true), img::Pyr::build(&eq1, 21, 3, true));
            let prm = lk::LkParams::default21();
            tm("LK, 100 corners, one way", &mut || {
                for p in &c {
                    std::hint::black_box(lk::lk_point(&p0, &p1, *p, None, &prm));
                }
            });
            let mx: Vec<f32> = (0..eq.w * eq.h).map(|i| (i % eq.w) as f32 + 3.3).collect();
            let my: Vec<f32> = (0..eq.w * eq.h).map(|i| (i / eq.w) as f32 - 2.7).collect();
            tm("remap", &mut || {
                std::hint::black_box(img::remap_linear(&eq1, &mx, &my, eq.w, eq.h));
            });
        }
        "merge" => {
            if a.pos.len() != 3 {
                return Err(USAGE.into());
            }
            guard(Path::new(&a.pos[2]), ow)?;
            println!("{}", tools::merge(Path::new(&a.pos[0]), Path::new(&a.pos[1]), Path::new(&a.pos[2]), a.has("--noshared"))?);
        }
        "init-att" => {
            if a.pos.len() != 3 {
                return Err(USAGE.into());
            }
            guard(Path::new(&a.pos[2]), ow)?;
            let (b, f) = (a.f("--before")?.unwrap_or(1.0), a.f("--after")?.unwrap_or(1.0));
            println!("{}", tools::init_att(Path::new(&a.pos[0]), Path::new(&a.pos[1]), Path::new(&a.pos[2]), b, f)?);
        }
        _ => return Err(USAGE.into()),
    }
    Ok(())
}

fn main() {
    if let Err(e) = main_r() {
        eprintln!("{}", e);
        std::process::exit(1);
    }
}
