//! srif-vrs: inspection of Aria .vrs recordings and the identity test against our PNG folders (README.md).
//!   srif-vrs info <file.vrs> [--layout]
//!   srif-vrs dump-image <file.vrs> <stream label | id> <index | @t_ns> <out.png>
//!   srif-vrs dump-imu <file.vrs> <stream label | id> [out.csv]
//!   srif-vrs dump-baro <file.vrs> [out.txt]
//!   srif-vrs check-png <file.vrs> <raw dir> [--all | --n N] [--seed S] [--threads T] [--cams 0,1]
//!   srif-vrs bench <file.vrs> <raw dir> [--n N] [--threads T]
//!   srif-vrs rgb-side <file.vrs> <out prefix> [<seq name>] | rgb-side --json <file.vrs>
//!   srif-vrs prep <file.vrs> <sequence dir> [--imu1]
use rayon::prelude::*;
use srif_vrs::{Recording, StreamId};
use std::io::Write;
use std::path::Path;
use std::time::Instant;

fn usage() -> ! {
    eprintln!(
        "srif-vrs info <file.vrs> [--layout]\n\
         srif-vrs dump-image <file.vrs> <stream label|id> <index|@t_ns> <out.png>\n\
         srif-vrs dump-imu <file.vrs> <stream label|id> [out.csv]\n\
         srif-vrs dump-baro <file.vrs> [out.txt]\n\
         srif-vrs check-png <file.vrs> <raw dir> [--all | --n N] [--seed S] [--threads T] [--cams 0,1]\n\
         srif-vrs bench <file.vrs> <raw dir> [--n N] [--threads T]\n\
         srif-vrs rgb-side <file.vrs> <out prefix> [<seq name>] | rgb-side --json <file.vrs>\n\
         srif-vrs prep <file.vrs> <sequence dir> [--imu1]"
    );
    std::process::exit(2)
}

fn stream_arg(s: &str) -> Result<StreamId, String> {
    StreamId::parse(s).or_else(|| StreamId::from_label(s)).ok_or_else(|| format!("unknown stream {}", s))
}

fn opt<T: std::str::FromStr>(a: &[String], name: &str, d: T) -> T {
    a.iter().position(|x| x == name).and_then(|i| a.get(i + 1)).and_then(|v| v.parse().ok()).unwrap_or(d)
}

/// lines "t_ns,name" of raw/cam{c}/data.csv
fn names(raw: &Path, c: usize) -> Result<Vec<(i64, String)>, String> {
    let p = raw.join(format!("cam{}/data.csv", c));
    let s = std::fs::read_to_string(&p).map_err(|e| format!("{}: {}", p.display(), e))?;
    Ok(s.lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .filter_map(|l| {
            let (t, n) = l.split_once(',')?;
            Some((t.trim().parse().ok()?, n.trim().to_string()))
        })
        .collect())
}

/// 8-bit grey PNG (as the tracker's img::load_png reads it)
fn read_png(p: &Path) -> Result<(usize, usize, Vec<u8>), String> {
    let b = std::fs::read(p).map_err(|e| format!("{}: {}", p.display(), e))?;
    let mut dec = png::Decoder::new(&b[..]);
    dec.set_transformations(png::Transformations::IDENTITY);
    let mut rd = dec.read_info().map_err(|e| e.to_string())?;
    let mut buf = vec![0u8; rd.output_buffer_size()];
    let info = rd.next_frame(&mut buf).map_err(|e| e.to_string())?;
    if info.color_type != png::ColorType::Grayscale || info.bit_depth != png::BitDepth::Eight {
        return Err(format!("{}: not an 8-bit grey PNG", p.display()));
    }
    let (w, h) = (info.width as usize, info.height as usize);
    let mut d = vec![0u8; w * h];
    for y in 0..h {
        d[y * w..(y + 1) * w].copy_from_slice(&buf[y * info.line_size..y * info.line_size + w]);
    }
    Ok((w, h, d))
}

fn write_png(p: &str, w: usize, h: usize, ch: usize, d: &[u8]) -> Result<(), String> {
    let f = std::fs::File::create(p).map_err(|e| format!("{}: {}", p, e))?;
    let mut e = png::Encoder::new(std::io::BufWriter::new(f), w as u32, h as u32);
    e.set_color(if ch == 1 { png::ColorType::Grayscale } else { png::ColorType::Rgb });
    e.set_depth(png::BitDepth::Eight);
    let mut wr = e.write_header().map_err(|e| e.to_string())?;
    wr.write_image_data(d).map_err(|e| e.to_string())
}

/// a deterministic sample of k of n indices (sorted)
fn sample(n: usize, k: usize, seed: u64) -> Vec<usize> {
    let mut s = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    let mut v: Vec<usize> = (0..n).collect();
    let k = k.min(n);
    for i in 0..k {
        s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        let j = i + ((s >> 33) as usize) % (n - i);
        v.swap(i, j);
    }
    v.truncate(k);
    v.sort();
    v
}

fn info(a: &[String]) -> Result<(), String> {
    let r = Recording::open(&a[0])?;
    println!("{}", a[0]);
    for s in r.streams() {
        let t = r.times_ns(s.id);
        let span = if t.len() > 1 { (t[t.len() - 1] - t[0]) as f64 * 1e-9 } else { 0.0 };
        let rate = if t.len() > 1 { (t.len() - 1) as f64 / span } else { 0.0 };
        let mut extra = String::new();
        if let (Some(w), Some(h)) = (r.config_value(s.id, "image_width"), r.config_value(s.id, "image_height")) {
            extra = format!(" image {}x{}", w, h);
        }
        if let Some(nr) = r.config_value(s.id, "nominal_rate") {
            extra += &format!(" nominal {} Hz", nr);
        }
        println!(
            "  {:8} {:18} {:28} {:7} data {:3} config  t {:.3} .. {:.3} s, {:.2} Hz{}",
            s.id.to_string(),
            s.id.label().unwrap_or("-"),
            s.name,
            s.n_data,
            s.n_config,
            t.first().map_or(0.0, |&x| x as f64 * 1e-9),
            t.last().map_or(0.0, |&x| x as f64 * 1e-9),
            rate,
            extra
        );
    }
    for tag in ["device_serial", "device_type", "hardware_version", "firmware_version", "capture_time_epoch"] {
        if let Some(v) = r.file_tag(tag) {
            println!("  tag {} = {}", tag, v);
        }
    }
    println!("  calib_json: {} bytes", r.calib_json().map_or(0, |s| s.len()));
    for id in [StreamId::SLAM_LEFT, StreamId::SLAM_RIGHT, StreamId::RGB] {
        if r.stream(id).map_or(0, |s| s.n_data) > 0 {
            let im = r.image(id, 0, true)?;
            let m = &im.meta;
            println!(
                "  {} first image: {}x{} x{} (image format {}, {} bytes encoded), capture {} ns, exposure {} s, gain {}, temperature {} degC, frame {}",
                id, im.w, im.h, im.channels, m.image_format, m.encoded_bytes, m.capture_timestamp_ns, m.exposure, m.gain, m.temperature, m.frame_number
            );
        }
    }
    if a.iter().any(|x| x == "--layout") {
        for id in [StreamId::SLAM_LEFT, StreamId::RGB, StreamId::IMU_RIGHT, StreamId::IMU_LEFT, StreamId::BARO] {
            println!("--- {} configuration record 0:\n{}", id, r.layout_text(id, 0, true).unwrap_or_default());
            println!("--- {} data record 0:\n{}", id, r.layout_text(id, 0, false).unwrap_or_default());
        }
    }
    Ok(())
}

fn dump_image(a: &[String]) -> Result<(), String> {
    if a.len() < 4 {
        usage();
    }
    let r = Recording::open(&a[0])?;
    let id = stream_arg(&a[1])?;
    let im = if let Some(t) = a[2].strip_prefix('@') {
        r.image_at(id, t.parse().map_err(|_| "bad time stamp")?)?
    } else {
        r.image(id, a[2].parse().map_err(|_| "bad index")?, true)?
    };
    write_png(&a[3], im.w, im.h, im.channels, &im.d)?;
    let m = &im.meta;
    println!(
        "{} {}x{} x{} -> {}; capture {} ns, exposure {} s, gain {}, temperature {} degC, frame {}, {} bytes encoded (image format {})",
        id, im.w, im.h, im.channels, a[3], m.capture_timestamp_ns, m.exposure, m.gain, m.temperature, m.frame_number, m.encoded_bytes, m.image_format
    );
    Ok(())
}

fn dump_imu(a: &[String]) -> Result<(), String> {
    if a.len() < 2 {
        usage();
    }
    let r = Recording::open(&a[0])?;
    let id = stream_arg(&a[1])?;
    let mut out: Box<dyn Write> = match a.get(2) {
        Some(p) => Box::new(std::io::BufWriter::new(std::fs::File::create(p).map_err(|e| format!("{}: {}", p, e))?)),
        None => Box::new(std::io::BufWriter::new(std::io::stdout())),
    };
    writeln!(out, "#capture_ns,record_time_s,gx,gy,gz,ax,ay,az,temperature_degC,gyro_valid,accel_valid").unwrap();
    let n = r.imu_each(id, |v| {
        for s in v {
            writeln!(
                out,
                "{},{:?},{:?},{:?},{:?},{:?},{:?},{:?},{},{},{}",
                // (the float32 samples printed as doubles: a reader parsing doubles gets the exact recorded values)
                s.capture_timestamp_ns,
                s.record_time,
                s.gyro[0] as f64,
                s.gyro[1] as f64,
                s.gyro[2] as f64,
                s.accel[0] as f64,
                s.accel[1] as f64,
                s.accel[2] as f64,
                s.temperature,
                s.gyro_valid as i32,
                s.accel_valid as i32
            )
            .unwrap();
        }
    })?;
    eprintln!("{}: {} samples", id, n);
    Ok(())
}

/// seconds with 9 decimals from integer nanoseconds (exact)
fn ns_s(t: i64) -> String {
    let (s, f) = (t.div_euclid(1_000_000_000), t.rem_euclid(1_000_000_000));
    format!("{}.{:09}", s, f)
}

/// dump-baro <file.vrs> [out.txt]: the barometer stream baro0, one line per sample `t_s pressure_Pa temperature_degC`
/// (t: capture time on the device clock, the clock of the images and the IMUs); only the stream's records are read
fn dump_baro(a: &[String]) -> Result<(), String> {
    if a.is_empty() {
        usage();
    }
    let r = Recording::open(&a[0])?;
    let id = StreamId::BARO;
    if r.stream(id).map_or(0, |s| s.n_data) == 0 {
        return Err(format!("{}: no barometer stream ({})", a[0], id));
    }
    let mut out: Box<dyn Write> = match a.get(1) {
        Some(p) => Box::new(std::io::BufWriter::new(std::fs::File::create(p).map_err(|e| format!("{}: {}", p, e))?)),
        None => Box::new(std::io::BufWriter::new(std::io::stdout())),
    };
    let mut bad = 0usize;
    let n = r.baro_each(id, |v| {
        for s in v {
            if s.capture_timestamp_ns < 0 || !s.pressure.is_finite() {
                bad += 1;
                continue;
            }
            writeln!(out, "{} {:.3} {:.3}", ns_s(s.capture_timestamp_ns), s.pressure, s.temperature).unwrap();
        }
    })?;
    out.flush().map_err(|e| e.to_string())?;
    eprintln!("{}: {} samples{}", id, n - bad, if bad > 0 { format!(", {} records without a capture time or a pressure left out", bad) } else { String::new() });
    Ok(())
}

fn check_png(a: &[String]) -> Result<(), String> {
    if a.len() < 2 {
        usage();
    }
    let r = Recording::open(&a[0])?;
    let raw = Path::new(&a[1]);
    let all = a.iter().any(|x| x == "--all");
    let n = opt(a, "--n", 200usize);
    let seed = opt(a, "--seed", 1u64);
    let threads = opt(a, "--threads", 4usize);
    let cams: Vec<usize> = opt(a, "--cams", "0,1".to_string()).split(',').filter_map(|x| x.parse().ok()).collect();
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().map_err(|e| e.to_string())?;
    let tn = Instant::now();
    let vnames = r.slam_names()?;
    println!("names of both cameras from the records' metadata: {:.2} s", tn.elapsed().as_secs_f64());
    let mut bad_total = 0usize;
    for &c in &cams {
        let id = Recording::slam(c);
        let ls = names(raw, c)?;
        // the stamps of the folder against the recording: every data.csv stamp must name a record (by the
        // converter's rule), and the converter's names of the records that the folder holds must be the stamps
        let vset: std::collections::HashMap<i64, usize> = vnames[c].iter().enumerate().map(|(i, &t)| (t, i)).collect();
        let unnamed = ls.iter().filter(|l| !vset.contains_key(&l.0)).count();
        // index time (double s) against the capture time of every record of the stream
        let caps = r.capture_times(id)?;
        let dmax = caps.iter().zip(r.times_ns(id)).map(|(a, b)| (a - b).abs()).max().unwrap_or(0);
        let ndiff = caps.iter().zip(r.times_ns(id)).filter(|(a, b)| a != b).count();
        let name_ok = ls.iter().all(|l| l.1 == format!("{}.png", l.0));
        // folder subsampling: data.csv rows per record
        let every = if ls.len() > 1 {
            let i0 = vset.get(&ls[0].0).copied().unwrap_or(0);
            let i1 = vset.get(&ls[1].0).copied().unwrap_or(1);
            i1 as i64 - i0 as i64
        } else {
            1
        };
        let sel: Vec<usize> = if all { (0..ls.len()).collect() } else { sample(ls.len(), n, seed + c as u64) };
        let t0 = Instant::now();
        let res: Vec<Result<(bool, usize, u8, bool, bool, f64, f64), String>> = pool.install(|| {
            sel.par_iter()
                .map(|&i| {
                    let (t, ref name) = ls[i];
                    let c1 = Instant::now();
                    let p = read_png(&raw.join(format!("cam{}/data/{}", c, name)));
                    let tp = c1.elapsed().as_secs_f64();
                    let c2 = Instant::now();
                    let im = r.image_at(id, t)?;
                    let tv = c2.elapsed().as_secs_f64();
                    let (w, h, d) = p?;
                    let same = w == im.w && h == im.h && im.channels == 1 && d == im.d;
                    let (mut nd, mut md) = (0usize, 0u8);
                    if !same && d.len() == im.d.len() {
                        for (x, y) in d.iter().zip(&im.d) {
                            if x != y {
                                nd += 1;
                                md = md.max(x.abs_diff(*y));
                            }
                        }
                    }
                    // the record's capture time against the file name (cam0: equal; cam1: within 1 ms) and the index
                    let cap = im.meta.capture_timestamp_ns;
                    let tok = if c == 0 { cap == t } else { (cap - t).abs() < 1_000_000 };
                    // the lookup found the record whose index time is nearest: its capture time is the name's
                    let iok = (cap - t).abs() < 1_000_000 && r.index_at(id, cap, srif_vrs::NAME_TOL_NS) == r.index_at(id, t, srif_vrs::NAME_TOL_NS);
                    Ok((same, nd, md, tok, iok, tp, tv))
                })
                .collect()
        });
        let wall = t0.elapsed().as_secs_f64();
        let mut cnt = [0usize; 6];
        let mut maxd = 0u8;
        let mut maxn = 0usize;
        let (mut tp, mut tv) = (0.0, 0.0);
        let mut errs = Vec::new();
        for x in &res {
            match x {
                Ok((same, nd, md, tok, iok, a, b)) => {
                    cnt[0] += 1;
                    cnt[1] += *same as usize;
                    cnt[2] += (!*same) as usize;
                    cnt[3] += *tok as usize;
                    cnt[4] += *iok as usize;
                    maxd = maxd.max(*md);
                    maxn = maxn.max(*nd);
                    tp += a;
                    tv += b;
                }
                Err(e) => {
                    cnt[5] += 1;
                    if errs.len() < 3 {
                        errs.push(e.clone());
                    }
                }
            }
        }
        bad_total += cnt[2] + cnt[5] + unnamed + (cnt[0] - cnt[3]) + (cnt[0] - cnt[4]);
        println!(
            "cam{} ({}): folder {} images (every {} record(s) of {}), stamps not naming a record {}, names t.png {}; compared {}: identical {}, different {} (max |diff| {}, max pixels {}), capture time = name {}, lookup = record of that capture time {}, errors {}; per image PNG {:.2} ms, VRS {:.2} ms ({} threads, wall {:.1} s); index time != capture time in {} of {} records (max {} ns)",
            c,
            id.label().unwrap_or(""),
            ls.len(),
            every,
            vnames[c].len(),
            unnamed,
            if name_ok { "yes" } else { "NO" },
            cnt[0],
            cnt[1],
            cnt[2],
            maxd,
            maxn,
            cnt[3],
            cnt[4],
            cnt[5],
            1e3 * tp / cnt[0].max(1) as f64,
            1e3 * tv / cnt[0].max(1) as f64,
            threads,
            wall,
            ndiff,
            caps.len(),
            dmax
        );
        for e in errs {
            println!("  error: {}", e);
        }
    }
    println!("readers opened: {}", r.readers_opened());
    println!("{}", if bad_total == 0 { "CHECK OK" } else { "CHECK FAILED" });
    if bad_total != 0 {
        std::process::exit(1);
    }
    Ok(())
}

/// time per image: PNG read + decode against VRS read + decode, on N consecutive images of cam0 from the middle of
/// the recording; one thread, T threads with one reader per thread (the pool), T threads on one reader (a mutex)
fn bench(a: &[String]) -> Result<(), String> {
    let r = Recording::open(&a[0])?;
    let raw = Path::new(&a[1]);
    let n = opt(a, "--n", 400usize);
    let threads = opt(a, "--threads", 4usize);
    let ls = names(raw, 0)?;
    let s0 = ls.len().saturating_sub(n) / 2;
    let sel: Vec<(i64, String)> = ls[s0..(s0 + n).min(ls.len())].to_vec();
    let m = sel.len() as f64;
    let png = |l: &(i64, String)| read_png(&raw.join("cam0/data").join(&l.1)).map(|x| x.2.len());
    let vrs = |l: &(i64, String)| r.image_at(StreamId::SLAM_LEFT, l.0).map(|x| x.d.len());
    // warm both (page cache), then time
    for l in &sel {
        png(l)?;
        vrs(l)?;
    }
    let t = Instant::now();
    for l in &sel {
        png(l)?;
    }
    let p1 = t.elapsed().as_secs_f64();
    let t = Instant::now();
    for l in &sel {
        vrs(l)?;
    }
    let v1 = t.elapsed().as_secs_f64();
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().map_err(|e| e.to_string())?;
    let t = Instant::now();
    pool.install(|| sel.par_iter().map(png).collect::<Result<Vec<_>, _>>())?;
    let pt = t.elapsed().as_secs_f64();
    let t = Instant::now();
    pool.install(|| sel.par_iter().map(vrs).collect::<Result<Vec<_>, _>>())?;
    let vt = t.elapsed().as_secs_f64();
    let opened = r.readers_opened();
    // up to `threads` readers (opened in a first pass, then timed)
    let r4 = Recording::open(&a[0])?;
    r4.set_max_readers(threads);
    let f4 = |l: &(i64, String)| r4.image_at(StreamId::SLAM_LEFT, l.0).map(|x| x.d.len());
    pool.install(|| sel.par_iter().map(f4).collect::<Result<Vec<_>, _>>())?;
    let t = Instant::now();
    pool.install(|| sel.par_iter().map(f4).collect::<Result<Vec<_>, _>>())?;
    let v4 = t.elapsed().as_secs_f64();
    // everything (reading and decoding) under one mutex
    let lock = std::sync::Mutex::new(());
    let t = Instant::now();
    pool.install(|| {
        sel.par_iter()
            .map(|l| {
                let _g = lock.lock().unwrap();
                vrs(l)
            })
            .collect::<Result<Vec<_>, _>>()
    })?;
    let vm = t.elapsed().as_secs_f64();
    let t = Instant::now();
    let r2 = Recording::open(&a[0])?;
    let topen = t.elapsed().as_secs_f64();
    drop(r2);
    println!(
        "{} images of cam0, ms per image: 1 thread PNG {:.3} VRS {:.3}; {} threads (wall per image) PNG {:.3}, VRS with {} reader(s) (default) {:.3}, with {} readers {:.3}, all under one mutex {:.3}; open of the recording {:.1} ms",
        sel.len(),
        1e3 * p1 / m,
        1e3 * v1 / m,
        threads,
        1e3 * pt / m,
        opened,
        1e3 * vt / m,
        r4.readers_opened(),
        1e3 * v4 / m,
        1e3 * vm / m,
        1e3 * topen
    );
    Ok(())
}

/// rgb-side <file.vrs> <out prefix> [<seq name>] : the RGB camera's side files <prefix>_rgb.csv (records) and
/// <prefix>_rgb_cal.txt (factory calibration) as rg_meta.py / rg_cal.py wrote them (srif_vrs::rgb); --json: print the
/// factory calibration JSON stored in the file instead
fn rgb_side(a: &[String]) -> Result<(), String> {
    if a.len() >= 2 && a[0] == "--json" {
        let r = Recording::open(&a[1])?;
        println!("{}", r.calib_json().unwrap_or_default());
        return Ok(());
    }
    if a.len() < 2 {
        usage();
    }
    let r = Recording::open(&a[0])?;
    let seq = a.get(2).cloned().unwrap_or_else(|| Path::new(&a[0]).file_stem().map_or(String::new(), |s| s.to_string_lossy().into_owned()));
    let csv = srif_vrs::rgb::rgb_csv(&r)?;
    let cal = srif_vrs::rgb::rgb_cal(&r, &seq)?;
    std::fs::write(format!("{}_rgb.csv", a[1]), csv).map_err(|e| e.to_string())?;
    std::fs::write(format!("{}_rgb_cal.txt", a[1]), cal).map_err(|e| e.to_string())?;
    println!("{} written", seq);
    Ok(())
}

/// prep <file.vrs> <sequence dir> [--imu1] : <sequence dir>/raw/ from the recording as tools/lamaria_vrs.py --no-images
/// (and with --imu1 tools/lamaria_imu1.py) wrote it (srif_vrs::prep, README.md section `prep`); mocap0 from
/// <sequence dir>/pgt.txt when it exists
fn prep(a: &[String]) -> Result<(), String> {
    let pos: Vec<&String> = a.iter().filter(|x| !x.starts_with("--")).collect();
    if pos.len() != 2 || a.iter().any(|x| x.starts_with("--") && x != "--imu1") {
        usage();
    }
    let t = Instant::now();
    let r = Recording::open(pos[0])?;
    let o = srif_vrs::prep::PrepOpts { imu1: a.iter().any(|x| x == "--imu1") };
    for l in srif_vrs::prep::prep(&r, Path::new(pos[1].as_str()), o)? {
        println!("{}", l);
    }
    println!("{}/raw written in {:.1} s", pos[1], t.elapsed().as_secs_f64());
    Ok(())
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    if a.len() < 2 {
        usage();
    }
    let rest = &a[1..];
    let r = match a[0].as_str() {
        "info" => info(rest),
        "dump-image" => dump_image(rest),
        "dump-imu" => dump_imu(rest),
        "dump-baro" => dump_baro(rest),
        "check-png" => check_png(rest),
        "bench" => bench(rest),
        "rgb-side" => rgb_side(rest),
        "prep" => prep(rest),
        _ => usage(),
    };
    if let Err(e) = r {
        eprintln!("srif-vrs: {}", e);
        std::process::exit(1);
    }
}
