//! The tracker kernels against the CPU functions of srif-track they replace, on real images (LaMAria R_01_easy,
//! 8-bit 640x480; TUM-VI room1, 16-bit 512x512). Every comparison is exact: equal bytes for the integer images,
//! equal bits for the corner response and the Lucas-Kanade places, equal statuses. Skipped (with a message) when
//! the data are not on disk.
use srif_gpu::track::*;
use srif_gpu::*;
use srif_track::img::{self, Gray, Pyr};
use srif_track::{corners, lk};
use std::path::{Path, PathBuf};

fn list(dir: &Path) -> Vec<PathBuf> {
    let mut v: Vec<PathBuf> = match std::fs::read_dir(dir) {
        Ok(r) => r.filter_map(|e| e.ok().map(|e| e.path())).filter(|p| p.extension().map_or(false, |e| e == "png")).collect(),
        Err(_) => vec![],
    };
    v.sort();
    v
}

fn home() -> PathBuf {
    PathBuf::from(std::env::var("HOME").unwrap())
}

/// (name, images of camera 0, images of camera 1)
fn datasets() -> Vec<(&'static str, Vec<PathBuf>, Vec<PathBuf>)> {
    let mut v = Vec::new();
    let l = home().join("data/lamaria/R_01_easy/raw");
    let t = home().join("data/tumvi/dataset-room1_512_16/mav0");
    for (name, r) in [("lamaria R_01_easy", l), ("tumvi room1", t)] {
        let (a, b) = (list(&r.join("cam0/data")), list(&r.join("cam1/data")));
        if a.len() > 400 && b.len() > 400 {
            v.push((name, a, b));
        } else {
            eprintln!("{}: images not found under {}, skipped", name, r.display());
        }
    }
    v
}

fn upload(g: &Gray, s: &Stream) -> DBuf<u8> {
    let mut d = DBuf::new();
    d.upload(&g.d, s).unwrap();
    d
}

fn gpu_eq(raw: &Gray, s: &Stream) -> DBuf<u8> {
    let d = upload(raw, s);
    let mut e = DBuf::with_len(raw.w * raw.h).unwrap();
    let mut hist = DBuf::new();
    equalize(&d, &mut e, raw.w * raw.h, &mut hist, s).unwrap();
    s.sync().unwrap();
    e
}

#[test]
fn struct_layout() {
    init(0).expect("no CUDA device");
    let (c, r) = struct_sizes();
    eprintln!("sizes (CUDA / Rust): TLevel {} {}, TPyr {} {}, TJob {} {}, TOut {} {}", c[0], r[0], c[1], r[1], c[2], r[2], c[3], r[3]);
    for i in 0..4 {
        assert_eq!(c[i] as usize, r[i]);
    }
}

/// equalization, pyramid (every level: padded image, dx, dy), corner response (block 5, and 3 and 7)
#[test]
fn images_equal() {
    init(0).expect("no CUDA device");
    let s = Stream::new().unwrap();
    let mut work = EigWork::default();
    let mut eig = DBuf::new();
    let mut cw = CandWork::default();
    for (name, c0, c1) in datasets() {
        let (mut n, mut ncand) = (0, 0);
        let picks: Vec<&PathBuf> = [0usize, 1, 97, 250, 401].iter().map(|&i| &c0[i]).chain([3usize, 300].iter().map(|&i| &c1[i])).collect();
        for p in picks {
            let raw = img::load_png(p).unwrap();
            let (w, h) = (raw.w, raw.h);
            // equalization
            let eq = img::equalize_hist(&raw);
            let deq = gpu_eq(&raw, &s);
            let geq = deq.to_vec(&s).unwrap();
            assert_eq!(geq[..w * h], eq.d[..], "{}: equalization differs", p.display());
            // pyramid
            let cp = Pyr::build(&eq, 21, 3, true);
            let gp = DevPyr::build(&deq, w, h, 21, 3, true, &s).unwrap();
            assert_eq!(gp.nlev(), cp.lv.len());
            for (l, cl) in cp.lv.iter().enumerate() {
                let (lw, lh, lb, ls, gi, gx, gy) = gp.level_host(l, &s).unwrap();
                assert_eq!((lw, lh, lb, ls), (cl.w, cl.h, cl.b, cl.stride), "level {} geometry", l);
                assert!(gi == cl.img, "{}: level {} image differs", p.display(), l);
                assert!(gx == cl.dx, "{}: level {} dx differs", p.display(), l);
                assert!(gy == cl.dy, "{}: level {} dy differs", p.display(), l);
            }
            // corner response
            for block in [5usize, 3, 7] {
                let ce = corners::min_eigen_val(&eq, block);
                min_eigen(&deq, w, h, block, &mut eig, &mut work, &s).unwrap();
                let ge = eig.to_vec(&s).unwrap();
                let bad = (0..w * h).filter(|&i| ce[i].to_bits() != ge[i].to_bits()).count();
                if bad > 0 {
                    let i = (0..w * h).find(|&i| ce[i].to_bits() != ge[i].to_bits()).unwrap();
                    panic!("{}: block {}: {} of {} responses differ (first at ({}, {}): CPU {:e} GPU {:e})", p.display(), block, bad, w * h, i % w, i / w, ce[i], ge[i]);
                }
            }
            // corner candidates on the device + selection on the host = good_features_eig, for a mask with holes
            // (all corners, and the strongest 100 with a minimum distance)
            min_eigen(&deq, w, h, 5, &mut eig, &mut work, &s).unwrap();
            let ce = corners::min_eigen_val(&eq, 5);
            let pts: Vec<[f32; 2]> = (0..40).map(|i| [(37 * i % w) as f32 + 0.5, (53 * i % h) as f32 + 0.25]).collect();
            let mask = corners::detect_mask(w, h, 10, w as f64 / 2.0, h as f64 / 2.0, 0.45 * w as f64, &pts, 22);
            let cand = corner_candidates(&eig, w, h, &mask, 0.01, &mut cw, &s, None).unwrap();
            ncand += cand.len();
            for (mc, md) in [(0usize, 0.0f64), (100, 22.0), (300, 15.0)] {
                let c = corners::good_features_eig(&ce, w, h, mc, 0.01, md, &mask);
                let g = corners::select_corners(cand.clone(), w, h, mc, md);
                assert!(c == g, "{}: corners differ ({} {}): CPU {} GPU {}", p.display(), mc, md, c.len(), g.len());
            }
            n += 1;
        }
        eprintln!(
            "{}: {} images: equalization, 4-level pyramid with derivatives, corner response (blocks 3, 5, 7), corner candidates ({} in all) identical",
            name, n, ncand
        );
    }
}

#[test]
fn remap_equal() {
    init(0).expect("no CUDA device");
    let s = Stream::new().unwrap();
    for (name, c0, _) in datasets() {
        let src = img::equalize_hist(&img::load_png(&c0[50]).unwrap());
        let (w, h) = (src.w, src.h);
        let dsrc = upload(&src, &s);
        // a rotation with scale about the centre (part of it outside the image), and a map with coordinates near and
        // beyond the border, on half-integers, and invalid (-1)
        let (cx, cy) = (w as f64 / 2.0, h as f64 / 2.0);
        let (ca, sa) = (0.3f64.cos() * 1.07, 0.3f64.sin() * 1.07);
        let mut maps: Vec<(Vec<f32>, Vec<f32>)> = Vec::new();
        let mut mx = Vec::new();
        let mut my = Vec::new();
        for i in 0..w * h {
            let (x, y) = ((i % w) as f64 - cx, (i / w) as f64 - cy);
            mx.push((cx + ca * x - sa * y + 0.3712) as f32);
            my.push((cy + sa * x + ca * y - 0.1234) as f32);
        }
        maps.push((mx, my));
        let mut mx = Vec::new();
        let mut my = Vec::new();
        let mut r = 12345u64;
        for i in 0..w * h {
            r = r.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let u = ((r >> 33) as f64) / (1u64 << 31) as f64;
            let k = i % 7;
            let (x, y) = ((i % w) as f32, (i / w) as f32);
            let (a, b) = match k {
                0 => (-1.0, -1.0),
                1 => (x - 0.5, y + 0.5),
                2 => (-0.999 + u as f32, y),
                3 => (w as f32 - 1.0 + u as f32 * 1.5, y * 0.5),
                4 => (x * 0.7 + u as f32, h as f32 - 1.2 + u as f32),
                5 => (u as f32 * w as f32, u as f32 * 1e-3),
                _ => (x + 0.25, y - 0.75),
            };
            mx.push(a);
            my.push(b);
        }
        maps.push((mx, my));
        for (k, (mx, my)) in maps.iter().enumerate() {
            let c = img::remap_linear(&src, mx, my, w, h);
            let (mut dx, mut dy) = (DBuf::new(), DBuf::new());
            dx.upload(mx, &s).unwrap();
            dy.upload(my, &s).unwrap();
            let mut out = DBuf::new();
            remap(&dsrc, w, h, &dx, &dy, &mut out, &s).unwrap();
            let g = out.to_vec(&s).unwrap();
            let bad = (0..w * h).filter(|&i| g[i] != c.d[i]).count();
            assert_eq!(bad, 0, "{}: map {}: {} pixels differ", name, k, bad);
        }
        eprintln!("{}: remap identical on 2 maps", name);
    }
}

/// points to track: the corners the tracker would detect, plus a grid reaching beyond the image (failures)
fn points(eq: &Gray) -> Vec<[f32; 2]> {
    let (w, h) = (eq.w, eq.h);
    let mask = corners::detect_mask(w, h, 10, w as f64 / 2.0, h as f64 / 2.0, 1e9, &[], 15);
    let mut c = corners::good_features(eq, 300, 0.01, 15.0, &mask, 5);
    corners::corner_subpix(eq, &mut c, 3, 20, 0.01);
    let mut y = -30.0f32;
    while y < h as f32 + 30.0 {
        let mut x = -30.0f32;
        while x < w as f32 + 30.0 {
            c.push([x + 0.37, y + 0.71]);
            x += 37.0;
        }
        y += 41.0;
    }
    c
}

/// Lucas-Kanade: for image triples (anchor R, previous P, current Q) the four searches of the tracker for each point
/// (forward, backward, anchor forward from the forward result, anchor backward), CPU lk_point against the batch
#[test]
fn lk_equal() {
    init(0).expect("no CUDA device");
    let s = Stream::new().unwrap();
    let prm = lk::LkParams::default21();
    let gprm = LkPrm { win: prm.win, max_iter: prm.max_iter, eps: prm.eps, min_eig: prm.min_eig };
    let mut batch = LkBatch::default();
    let mut hist = DBuf::new();
    for (name, c0, c1) in datasets() {
        // (anchor, previous, current): consecutive, larger motion, the other camera
        let triples: Vec<[&PathBuf; 3]> =
            vec![[&c0[95], &c0[99], &c0[100]], [&c0[200], &c0[210], &c0[211]], [&c0[300], &c0[306], &c0[312]], [&c0[100], &c0[120], &c1[120]]];
        let (mut nsearch, mut nok, mut bad) = (0usize, 0usize, 0usize);
        let (mut tc, mut tg) = (0f64, 0f64);
        for t in &triples {
            let raws: Vec<Gray> = t.iter().map(|p| img::load_png(p).unwrap()).collect();
            let eqs: Vec<Gray> = raws.iter().map(img::equalize_hist).collect();
            let cp: Vec<Pyr> = eqs.iter().map(|e| Pyr::build(e, prm.win, 3, true)).collect();
            let mut dev = Vec::new();
            for r in &raws {
                let d = upload(r, &s);
                let mut e = DBuf::with_len(r.w * r.h).unwrap();
                equalize(&d, &mut e, r.w * r.h, &mut hist, &s).unwrap();
                dev.push((d, e));
            }
            let gp: Vec<DevPyr> = dev.iter().zip(&raws).map(|((_, e), r)| DevPyr::build(e, r.w, r.h, prm.win, 3, true, &s).unwrap()).collect();
            s.sync().unwrap();
            let pts = points(&eqs[1]);
            let tab = [gp[0].desc, gp[1].desc, gp[2].desc];
            // R = 0, P = 1, Q = 2; every second job without the anchor searches
            let jobs: Vec<TJob> = pts.iter().enumerate().map(|(i, &p)| TJob::new(1, 2, if i % 2 == 0 { 0 } else { -1 }, p, [p[0] + 0.6, p[1] - 0.4])).collect();
            let c = std::time::Instant::now();
            let res = batch.run(&tab, &jobs, &gprm, &s, None).unwrap().to_vec();
            tg += c.elapsed().as_secs_f64();
            let c = std::time::Instant::now();
            for (j, o) in jobs.iter().zip(&res) {
                let (a, sa) = lk::lk_point(&cp[1], &cp[2], j.p, None, &prm);
                let (b, sb) = lk::lk_point(&cp[2], &cp[1], a, None, &prm);
                let mut cmp = vec![(a, sa, o.a, o.sa), (b, sb, o.b, o.sb)];
                if j.ri >= 0 {
                    let (cc, sc) = lk::lk_point(&cp[0], &cp[2], j.refp, Some(a), &prm);
                    let (d, sd) = lk::lk_point(&cp[2], &cp[0], cc, Some(j.refp), &prm);
                    cmp.push((cc, sc, o.c, o.sc));
                    cmp.push((d, sd, o.d, o.sd));
                }
                for (k, (pc, sc, pg, sg)) in cmp.into_iter().enumerate() {
                    nsearch += 1;
                    nok += sc as usize;
                    if pc[0].to_bits() != pg[0].to_bits() || pc[1].to_bits() != pg[1].to_bits() || sc != (sg != 0) {
                        if bad < 10 {
                            eprintln!("  mismatch: point {:?} search {}: CPU {:?} {} GPU {:?} {}", j.p, k, pc, sc, pg, sg);
                        }
                        bad += 1;
                    }
                }
            }
            tc += c.elapsed().as_secs_f64();
        }
        eprintln!(
            "{}: {} searches ({} with status 1), {} differ; CPU {:.1} ms, GPU {:.1} ms (batch: upload, kernel, download)",
            name,
            nsearch,
            nok,
            bad,
            tc * 1e3,
            tg * 1e3
        );
        assert_eq!(bad, 0);
    }
}
