//! The front-end kernels against the CPU functions of the estimator's (srif) photo module (built without the cuda feature), on
//! real images (LaMAria R_01_easy: 8-bit 640x480, both cameras; TUM-VI room1: 16-bit 512x512). Every comparison is
//! of the bits: pyramids, samples, templates, cell candidates, linearizations, eigen-decompositions, alignments, and
//! the searches (trace and stereo, with the decision logic of track.rs written out here on the CPU functions).
//! The sums of a linearization follow srif::mat::simd() (run once more with SIMD=0 for the scalar form).
use srif_gpu::Real;
use srif::mat::V2;
use srif::photo::align::{align, eig2, linearize_at, lvl, make_template, Pattern, M2};
use srif::photo::cand::cell_best;
use srif::photo::img::{decode_png16, pyramid, Img};
use srif_gpu::photo::*;
use srif_gpu::*;

const LEV: usize = 3; // pyramid levels (PHLEV 2 + 1)

fn rng(seed: u64) -> impl FnMut() -> Real {
    let mut s = seed;
    move || {
        s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((s >> 11) as Real) / ((1u64 << 53) as Real)
    }
}

fn files(dir: &str) -> Vec<String> {
    let mut v: Vec<String> = std::fs::read_dir(dir).map(|d| d.filter_map(|e| e.ok().map(|e| e.path().to_string_lossy().into_owned())).filter(|p| p.ends_with(".png")).collect()).unwrap_or_default();
    v.sort();
    v
}

/// a data set: images (path per camera) of two frames, image-circle centre and radius per camera
struct Set {
    name: &'static str,
    img: [[String; 2]; 2], // [frame][camera]
    cams: usize,
    c: [(Real, Real); 2],
    max_r: Real,
}

fn sets() -> Vec<Set> {
    let home = std::env::var("HOME").unwrap();
    let mut v = Vec::new();
    let la = format!("{}/data/lamaria/R_01_easy/raw", home);
    let (a0, a1) = (files(&format!("{}/cam0/data", la)), files(&format!("{}/cam1/data", la)));
    if a0.len() > 301 && a1.len() > 301 {
        let f = |p: &String| p.rsplit('/').next().unwrap().to_string();
        let k = 300;
        let p1 = |i: usize| format!("{}/cam1/data/{}", la, f(&a0[i]));
        v.push(Set { name: "lamaria", img: [[a0[k].clone(), p1(k)], [a0[k + 1].clone(), p1(k + 1)]], cams: 2, c: [(319.5, 239.5), (319.5, 239.5)], max_r: 300.0 });
    }
    let tu = format!("{}/data/tumvi/dataset-room1_512_16/mav0/cam0/data", home);
    let t0 = files(&tu);
    if t0.len() > 301 {
        v.push(Set { name: "tumvi", img: [[t0[300].clone(), t0[300].clone()], [t0[301].clone(), t0[301].clone()]], cams: 1, c: [(255.5, 255.5), (255.5, 255.5)], max_r: 230.0 });
    }
    assert!(!v.is_empty(), "no test images found");
    v
}

/// decoded image: (w, h, 16-bit values, 8-bit source)
fn decode(path: &str) -> (usize, usize, Vec<u16>, bool) {
    let b = std::fs::read(path).unwrap();
    let (w, h, px) = decode_png16(&b).unwrap();
    let eight = px.iter().all(|&p| p % 257 == 0);
    (w, h, px, eight)
}

fn load_cpu(px: &[u16], w: usize, h: usize, gamma: bool) -> Vec<Img> {
    let d: Vec<f32> = if gamma { px.iter().map(|&p| (p as f32).sqrt()).collect() } else { px.iter().map(|&p| p as f32 / 256.0).collect() };
    pyramid(Img { w, h, d }, LEV as i32 - 1)
}

fn upload(fr: &mut Front, c: usize, w: usize, h: usize, px: &[u16], as8: bool, gamma: bool) {
    if as8 {
        let b: Vec<u8> = px.iter().map(|&p| (p / 257) as u8).collect();
        fr.upload_image(c, w, h, 1, &b).unwrap();
        fr.build_pyr(c, w, h, 1, gamma).unwrap();
    } else {
        let b: Vec<u8> = px.iter().flat_map(|p| p.to_ne_bytes()).collect();
        fr.upload_image(c, w, h, 2, &b).unwrap();
        fr.build_pyr(c, w, h, 2, gamma).unwrap();
    }
}

fn opts() -> Opts {
    Opts { simd: srif::mat::simd(), sml: 2, floor_g: 4.0, su: 0.1, sz: 0.9, corn: 0.1 }
}

fn bits(v: &[f32]) -> Vec<u32> {
    v.iter().map(|x| x.to_bits()).collect()
}

/// pyramids (8-bit and 16-bit uploads, with and without gamma) and samples
#[test]
fn pyramid_and_samples() {
    init(0).expect("no CUDA device");
    for set in sets() {
        let mut fr = Front::new(LEV, 2, opts()).unwrap();
        for gamma in [true, false] {
            for c in 0..set.cams {
                let (w, h, px, eight) = decode(&set.img[0][c]);
                let cpu = load_cpu(&px, w, h, gamma);
                // the raw samples of the GPU path (decode_png_raw) are those of decode_png16
                let (rw, rh, bpp, raw) = srif::photo::img::decode_png_raw(&std::fs::read(&set.img[0][c]).unwrap()).unwrap();
                assert_eq!((rw, rh), (w, h));
                let p16: Vec<u16> = match bpp {
                    1 => raw.iter().map(|&v| v as u16 * 257).collect(),
                    2 => raw.chunks_exact(2).map(|q| u16::from_ne_bytes([q[0], q[1]])).collect(),
                    _ => raw.chunks_exact(2).map(|q| u16::from_be_bytes([q[0], q[1]])).collect(),
                };
                eprintln!("{} cam {}: raw samples of format {}", set.name, c, bpp);
                assert!(p16 == px, "{}: decode_png_raw differs from decode_png16", set.name);
                fr.upload_image(c, w, h, bpp, &raw).unwrap();
                fr.build_pyr(c, w, h, bpp, gamma).unwrap();
                for l in 0..LEV {
                    assert!(bits(&fr.pyr_get(c, l).unwrap()) == bits(&cpu[l].d), "{}: pyramid from the raw samples differs", set.name);
                }
                for as8 in [false, true] {
                    if as8 && !eight {
                        continue;
                    }
                    upload(&mut fr, c, w, h, &px, as8, gamma);
                    for l in 0..LEV {
                        let g = fr.pyr_get(c, l).unwrap();
                        assert_eq!((fr.dims[c][l].0, fr.dims[c][l].1), (cpu[l].w, cpu[l].h));
                        assert!(bits(&g) == bits(&cpu[l].d), "{} cam {} gamma {} 8-bit {} level {}: pyramid differs", set.name, c, gamma, as8, l);
                    }
                }
                // samples at random places inside
                let mut r = rng(7 + c as u64);
                for l in 0..LEV {
                    let im = &cpu[l];
                    let pos: Vec<[Real; 2]> = (0..20000).map(|_| [1.0 + (im.w as Real - 3.0) * r() * 0.9999, 1.0 + (im.h as Real - 3.0) * r() * 0.9999]).collect();
                    let g = fr.samp_test(c, l, &pos).unwrap();
                    for (i, p) in pos.iter().enumerate() {
                        assert!(im.inside(p[0], p[1]));
                        let (v, gx, gy) = im.samp(p[0], p[1]);
                        assert_eq!([v.to_bits(), gx.to_bits(), gy.to_bits()], [g[3 * i].to_bits(), g[3 * i + 1].to_bits(), g[3 * i + 2].to_bits()], "{} level {} sample {:?}", set.name, l, p);
                    }
                }
            }
            eprintln!("{}: pyramids (gamma {}) and samples: same bits", set.name, gamma);
        }
    }
}

fn circle_mask(w: usize, h: usize, cx: Real, cy: Real, max_r: Real) -> Vec<u8> {
    let mut m = vec![0u8; w * h];
    for y in 0..h {
        for x in 0..w {
            m[y * w + x] = ((x as Real - cx).hypot(y as Real - cy) < max_r) as u8;
        }
    }
    m
}

/// cell_best (one threshold, and per-block thresholds)
#[test]
fn cells() {
    init(0).expect("no CUDA device");
    for set in sets() {
        let mut fr = Front::new(LEV, 2, opts()).unwrap();
        for f in 0..2 {
            for c in 0..set.cams {
                let (w, h, px, _) = decode(&set.img[f][c]);
                let cpu = load_cpu(&px, w, h, true);
                upload(&mut fr, c, w, h, &px, false, true);
                let (cx, cy) = set.c[c];
                fr.set_mask(c, w, h, &circle_mask(w, h, cx, cy, set.max_r)).unwrap();
                for (cell, add, bt) in [(10, 7.0, 0), (10, 7.0, 40), (16, 3.0, 0), (8, 12.0, 64)] {
                    let want = cell_best(&cpu[0], cell, add, cx, cy, set.max_r, 14, bt);
                    fr.cells_launch(c, cell, add, 14, bt).unwrap();
                    fr.cells_download(c).unwrap();
                    fr.sync().unwrap();
                    let got = fr.cells(c);
                    assert_eq!(want.len(), got.len());
                    let mut n = 0;
                    for (a, b) in want.iter().zip(got.iter()) {
                        assert_eq!((a.x, a.y, a.g2.to_bits()), (b.x, b.y, b.g2.to_bits()), "{} cam {} cell {} add {} block {}", set.name, c, cell, add, bt);
                        n += (a.g2 > 0.0) as usize;
                    }
                    eprintln!("{} frame {} cam {}: cell {} add {} block {}: {} cells, {} with a candidate: same", set.name, f, c, cell, add, bt, want.len(), n);
                }
            }
        }
    }
}

/// candidate pixels of camera 0 of frame 0 (cell maxima), and some at the borders
fn points(set: &Set, cpu: &[Img]) -> Vec<V2> {
    let (cx, cy) = set.c[0];
    let best = cell_best(&cpu[0], 10, 7.0, cx, cy, set.max_r, 14, 0);
    let mut v: Vec<V2> = best.iter().filter(|c| c.g2 > 0.0).map(|c| V2::new(c.x as Real, c.y as Real)).collect();
    let (w, h) = (cpu[0].w as Real, cpu[0].h as Real);
    for k in 0..40 {
        let t = k as Real / 40.0;
        v.push(V2::new(2.0 + t, 3.0 + 50.0 * t));
        v.push(V2::new(w - 4.0 + t, h * t));
        v.push(V2::new(w * t, h - 4.0 + t));
        v.push(V2::new(6.0 + t, h * t));
    }
    v
}

struct Pair {
    pat: Pattern,
    c0: Vec<Img>,
    c1: Vec<Img>, // camera 0 of frame 1
    o1: Vec<Img>, // the other camera of frame 0 (stereo)
    fr: Front,
    pts: Vec<V2>,
    tm: Vec<Option<Vec<Vec<f32>>>>,
    slot: Vec<i32>,
}

/// templates of the points made on the device (NEWPT jobs without corner test or search) against make_template
fn setup(set: &Set) -> Pair {
    let mut pat = Pattern::default();
    pat.set(2);
    let ld = |p: &str| {
        let (w, h, px, _) = decode(p);
        (w, h, px)
    };
    let (w, h, a) = ld(&set.img[0][0]);
    let (_, _, b) = ld(&set.img[1][0]);
    let (_, _, o) = ld(&set.img[0][1]);
    let (c0, c1, o1) = (load_cpu(&a, w, h, true), load_cpu(&b, w, h, true), load_cpu(&o, w, h, true));
    let mut fr = Front::new(LEV, 2, opts()).unwrap();
    // camera 0: frame 0 (templates), camera 1: frame 1 for the alignments; for the stereo tests camera 1 is
    // replaced with the other camera of frame 0
    upload(&mut fr, 0, w, h, &a, false, true);
    upload(&mut fr, 1, w, h, &b, false, true);
    let pts = points(set, &c0);
    let mut jobs = Vec::new();
    let mut slot = Vec::new();
    for p in &pts {
        let s = fr.slot_alloc().unwrap();
        slot.push(s);
        jobs.push(Job { a: [1.0, 0.0, 0.0, 1.0], p: [p.x, p.y], slot: s, cam: 1, scam: 0, mode: NEWPT, flags: 0, lev: 0, ..Default::default() });
    }
    let res = fr.run_jobs(&jobs, &[]).unwrap();
    let mut tm = Vec::new();
    let (mut none, mut part) = (0, 0);
    for (i, p) in pts.iter().enumerate() {
        let want = make_template(&c0, &pat, p);
        let r = &res[i];
        match &want {
            None => {
                assert_eq!(r.tcode, 0, "{} template at {:?}: CPU none, GPU {}", set.name, p, r.tcode);
                none += 1;
            }
            Some(t) => {
                assert_eq!(r.tcode, 3);
                let g = fr.tmpl_get(slot[i]).unwrap();
                for l in 0..LEV {
                    assert_eq!(bits(&t[l]), bits(&g[l]), "{} template at {:?} level {}", set.name, p, l);
                    part += t[l].is_empty() as usize;
                }
            }
        }
        tm.push(want);
    }
    eprintln!("{}: {} templates ({} off the image, {} levels missing): same bits", set.name, pts.len(), none, part);
    Pair { pat, c0, c1, o1, fr, pts, tm, slot }
}

/// linearizations at perturbed places with random warps, eig2, alignments
#[test]
fn linearize_and_align() {
    init(0).expect("no CUDA device");
    for set in sets() {
        let mut p = setup(&set);
        let mut r = rng(3);
        // linearizations at every level
        let mut qs = Vec::new();
        let mut want = Vec::new();
        for (i, u) in p.pts.iter().enumerate() {
            let t = match &p.tm[i] {
                Some(t) => t,
                None => continue,
            };
            for l in 0..LEV {
                if t[l].is_empty() {
                    continue;
                }
                for k in 0..3 {
                    let a = if k == 0 { M2::identity() } else { M2::new(0.8 + 0.4 * r(), 0.3 * r() - 0.15, 0.3 * r() - 0.15, 0.8 + 0.4 * r()) };
                    let pl = V2::new(lvl(u.x + 6.0 * r() - 3.0, l), lvl(u.y + 6.0 * r() - 3.0, l));
                    want.push((linearize_at(&p.c1[l], &p.pat, &t[l], &a, &pl), i, l));
                    qs.push(LinQ { a: [a[(0, 0)], a[(0, 1)], a[(1, 0)], a[(1, 1)]], p: [pl.x, pl.y], cam: 1, lev: l as i32, slot: p.slot[i], pad: 0 });
                }
            }
        }
        let (got, _) = p.fr.lin_test(&qs).unwrap();
        let mut hs = Vec::new();
        let (mut nok, mut nnone) = (0, 0);
        for (k, (w, i, l)) in want.iter().enumerate() {
            let g = &got[k];
            match w {
                None => {
                    assert_eq!(g.ok, 0, "{} point {} level {}: CPU none, GPU some", set.name, i, l);
                    nnone += 1;
                }
                Some(w) => {
                    assert_eq!(g.ok, 1, "{} point {} level {}: CPU some, GPU none", set.name, i, l);
                    let c = [w.h[(0, 0)], w.h[(1, 0)], w.h[(1, 1)], w.b.x, w.b.y, w.zncc, w.rms].map(|x| x.to_bits());
                    let d = [g.h00, g.h10, g.h11, g.b0, g.b1, g.zncc, g.rms].map(|x| x.to_bits());
                    assert_eq!(c, d, "{} point {} level {}: linearization (h00 h10 h11 b0 b1 zncc rms) CPU {:?} GPU {:?}", set.name, i, l, w, g);
                    assert_eq!(w.h[(0, 1)].to_bits(), w.h[(1, 0)].to_bits());
                    hs.push([w.h[(0, 0)], w.h[(1, 0)], w.h[(1, 1)]]);
                    nok += 1;
                }
            }
        }
        eprintln!("{}: {} linearizations ({} none), sums as {}: same bits", set.name, want.len(), nnone, if srif::mat::simd() { "lin_sums_avx2" } else { "the scalar form" });
        // eig2 on these and on difficult matrices
        for _ in 0..2000 {
            let (a, b, c) = (r() - 0.5, (r() - 0.5) * 1e-9, r() * 1e-12);
            hs.push([a, b, c]);
            hs.push([a * 1e6, b, a * 1e6 * (1.0 + 1e-15)]);
        }
        hs.push([0.0, 0.0, 0.0]);
        hs.push([1.0, 0.0, 1.0]);
        hs.push([2.0, -2.0, 2.0]);
        let ge = eig2_test(&hs, &p.fr.s).unwrap();
        for (k, h) in hs.iter().enumerate() {
            let (lam, v) = eig2(&M2::new(h[0], h[1], h[1], h[2]));
            let c = [lam[0], lam[1], v[(0, 0)], v[(0, 1)], v[(1, 0)], v[(1, 1)]].map(|x| x.to_bits());
            assert_eq!(c, ge[k].map(|x| x.to_bits()), "eig2 of {:?}", h);
        }
        eprintln!("{}: {} eigen-decompositions: same bits", set.name, hs.len());
        // alignments from perturbed predictions, every start level, with warps
        let mut jobs = Vec::new();
        let mut want = Vec::new();
        for (i, u) in p.pts.iter().enumerate() {
            let t = match &p.tm[i] {
                Some(t) => t,
                None => continue,
            };
            for k in 0..4 {
                let a = if k < 2 { M2::identity() } else { M2::new(0.9 + 0.2 * r(), 0.2 * r() - 0.1, 0.2 * r() - 0.1, 0.9 + 0.2 * r()) };
                let lev = (k % 3) as i32;
                let p0 = V2::new(u.x + 8.0 * r() - 4.0, u.y + 8.0 * r() - 4.0);
                let mut q = p0;
                let out = align(&p.c1, &p.pat, t, &a, &mut q, lev, 4.0);
                want.push((out, q, i));
                jobs.push(Job { a: [a[(0, 0)], a[(0, 1)], a[(1, 0)], a[(1, 1)]], p: [p0.x, p0.y], slot: p.slot[i], cam: 1, lev, mode: ALIGN, ..Default::default() });
            }
        }
        let t0 = std::time::Instant::now();
        let res = p.fr.run_jobs(&jobs, &[]).unwrap();
        let dt = t0.elapsed().as_secs_f64() * 1e3;
        let mut nok = 0;
        for (k, (out, q, i)) in want.iter().enumerate() {
            let g = &res[k];
            match out {
                None => assert_eq!(g.ok, 0, "{} align of point {}: CPU none, GPU some", set.name, i),
                Some(o) => {
                    assert_eq!(g.ok, 1, "{} align of point {}: CPU some, GPU none", set.name, i);
                    let c = [q.x, q.y, o.h[(0, 0)], o.h[(0, 1)], o.h[(1, 0)], o.h[(1, 1)], o.zncc, o.rms].map(|x| x.to_bits());
                    let d = [g.p[0], g.p[1], g.h[0], g.h[1], g.h[2], g.h[3], g.zncc, g.rms].map(|x| x.to_bits());
                    assert_eq!(c, d, "{} align of point {}", set.name, i);
                    nok += 1;
                }
            }
        }
        eprintln!("{}: {} alignments ({} with a result): same bits ({:.2} ms for the launch with transfers)", set.name, want.len(), nok, dt);
        let _ = nok;
    }
}

/// score of track.rs (View::score) on the CPU functions
fn score(py: &[Img], pat: &Pattern, t: &[Vec<f32>], a: &M2, px: &V2, thr: Real, sml: i32) -> Option<(Real, Real)> {
    let z = linearize_at(&py[0], pat, &t[0], a, px)?.zncc;
    let mut sc = z;
    if sml > 0 && z > thr {
        let mut nl = 1;
        let mut l = 1usize;
        while l as i32 <= sml && l < py.len() {
            if !t[l].is_empty() {
                if let Some(li) = linearize_at(&py[l], pat, &t[l], a, &V2::new(lvl(px.x, l), lvl(px.y, l))) {
                    sc += li.zncc;
                    nl += 1;
                }
            }
            l += 1;
        }
        sc /= nl as Real;
    }
    Some((z, sc))
}

/// the trace of photoObs (track.rs), CPU: (traced, start, lev)
fn trace_cpu(py: &[Img], pat: &Pattern, t: &[Vec<f32>], a: &M2, pred: V2, places: &[V2], thr: Real, su: Real) -> (bool, V2) {
    let (mut bz, mut z0) = (-1.0 as Real, -1.0 as Real);
    let mut bp = pred;
    if let Some((_, z)) = score(py, pat, t, a, &pred, thr, 2) {
        z0 = z;
    }
    let mut ss: Vec<(V2, Real)> = Vec::new();
    for px in places {
        if let Some((_, z)) = score(py, pat, t, a, px, thr, 2) {
            ss.push((*px, z));
            if z > bz {
                bz = z;
                bp = *px;
            }
        }
    }
    if bz > z0 + 0.05 {
        let mut amb = false;
        for s in &ss {
            amb |= (s.0 - bp).norm() > 3.0 && s.1 > bz - su;
        }
        if !amb {
            return (true, bp);
        }
    }
    (false, pred)
}

/// the search of phStereoInit, CPU: Err(1 none, 2 ambiguous) or the best place
fn stereo_cpu(py: &[Img], pat: &Pattern, t: &[Vec<f32>], a: &M2, places: &[V2], sz: Real, su: Real) -> std::result::Result<V2, i32> {
    struct S {
        px: V2,
        z: Real,
        s: Real,
    }
    let mut ss = Vec::new();
    for px in places {
        if let Some((z, sc)) = score(py, pat, t, a, px, sz - 0.3, 2) {
            ss.push(S { px: *px, z, s: sc });
        }
    }
    let mut best: Option<usize> = None;
    for (k, s) in ss.iter().enumerate() {
        if s.z >= sz && best.map_or(true, |b| s.s > ss[b].s) {
            best = Some(k);
        }
    }
    let best = best.ok_or(1)?;
    for s in &ss {
        if (s.px - ss[best].px).norm() > 3.0 && s.s > ss[best].s - su {
            return Err(2);
        }
    }
    Ok(ss[best].px)
}

/// places of a search: a curve through q (as an epipolar curve would be), 0.3 to 1.5 px apart
fn curve(q: &V2, r: &mut impl FnMut() -> Real) -> Vec<V2> {
    let n = 20 + (r() * 180.0) as usize;
    let (dx, dy) = (0.3 + 1.2 * r(), 0.3 * r() - 0.15);
    let k0 = (r() * n as Real) as usize;
    (0..n).map(|k| V2::new(q.x + (k as Real - k0 as Real) * dx, q.y + (k as Real - k0 as Real) * dy + 0.002 * (k as Real).powi(2))).collect()
}

/// TRACE, STEREO and NEWPT (template, corner test, stereo search, alignment) jobs against the CPU logic
#[test]
fn searches() {
    init(0).expect("no CUDA device");
    let (su, sz, thr_t) = (0.1, 0.9, 0.75 - 0.3);
    for set in sets() {
        let mut p = setup(&set);
        let mut r = rng(5);
        let mut jobs = Vec::new();
        let mut places: Vec<[Real; 2]> = Vec::new();
        let mut want = Vec::new();
        // camera 1 = frame 1: traces
        for (i, u) in p.pts.iter().enumerate() {
            let t = match &p.tm[i] {
                Some(t) => t,
                None => continue,
            };
            let a = if i % 2 == 0 { M2::identity() } else { M2::new(0.95, 0.03, -0.02, 1.05) };
            let pred = V2::new(u.x + 6.0 * r() - 3.0, u.y + 6.0 * r() - 3.0);
            let pl = curve(&V2::new(u.x + 2.0 * r() - 1.0, u.y + 2.0 * r() - 1.0), &mut r);
            let (traced, st) = trace_cpu(&p.c1, &p.pat, t, &a, pred, &pl, thr_t, su);
            let mut q = st;
            let out = align(&p.c1, &p.pat, t, &a, &mut q, if traced { 0 } else { 2 }, 4.0);
            want.push((traced as i32, st, out, q, i));
            jobs.push(Job { a: [a[(0, 0)], a[(0, 1)], a[(1, 0)], a[(1, 1)]], p: [pred.x, pred.y], thr: thr_t, slot: p.slot[i], cam: 1, lev: 2, mode: TRACE, np: pl.len() as i32, p0: places.len() as i32, ..Default::default() });
            places.extend(pl.iter().map(|v| [v.x, v.y]));
        }
        let res = p.fr.run_jobs(&jobs, &places).unwrap();
        let mut ntr = 0;
        for (k, (tr, st, out, q, i)) in want.iter().enumerate() {
            let g = &res[k];
            assert_eq!((g.srch, g.st[0].to_bits(), g.st[1].to_bits()), (*tr, st.x.to_bits(), st.y.to_bits()), "{} trace of point {}", set.name, i);
            ntr += *tr;
            match out {
                None => assert_eq!(g.ok, 0),
                Some(o) => {
                    assert_eq!(g.ok, 1);
                    assert_eq!([q.x, q.y, o.h[(0, 0)], o.h[(1, 0)], o.zncc].map(|x| x.to_bits()), [g.p[0], g.p[1], g.h[0], g.h[2], g.zncc].map(|x| x.to_bits()), "{} trace align of {}", set.name, i);
                }
            }
        }
        eprintln!("{}: {} traces ({} moved to the best place): same bits", set.name, want.len(), ntr);
        // the other camera of frame 0 as camera 1: stereo searches and new points
        let (w, h) = (p.c0[0].w, p.c0[0].h);
        let (_, _, o, _) = decode(&set.img[0][1]);
        upload(&mut p.fr, 1, w, h, &o, false, true);
        let mut jobs = Vec::new();
        let mut places: Vec<[Real; 2]> = Vec::new();
        let mut want = Vec::new();
        let (mut nm, mut ncorner) = ([0; 3], 0);
        for (i, u) in p.pts.iter().enumerate() {
            let a = if i % 3 == 0 { M2::identity() } else { M2::new(0.97, 0.05, -0.04, 1.02) };
            let pl = curve(&V2::new(u.x - 4.0 * r(), u.y + 2.0 * r() - 1.0), &mut r);
            // NEWPT: template (camera 0) + corner test + stereo in camera 1, into a fresh slot
            let s = p.fr.slot_alloc().unwrap();
            let t = p.tm[i].clone();
            let tcode = match &t {
                None => 0,
                Some(t) => match linearize_at(&p.c0[0], &p.pat, &t[0], &M2::identity(), u) {
                    None => 0,
                    Some(li) => {
                        let (lam, _) = eig2(&li.h);
                        if lam[0] < 0.1 * lam[1] || lam[0] < 4.0 * 25.0 {
                            1
                        } else {
                            3
                        }
                    }
                },
            };
            ncorner += (tcode == 1) as usize;
            let mut w0 = (tcode, -1, V2::zeros(), None, V2::zeros());
            if tcode == 3 {
                let t = t.as_ref().unwrap();
                match stereo_cpu(&p.o1, &p.pat, t, &a, &pl, sz, su) {
                    Err(e) => {
                        w0.1 = e;
                        nm[e as usize] += 1;
                    }
                    Ok(b) => {
                        let mut q = b;
                        w0 = (3, 0, b, align(&p.o1, &p.pat, t, &a, &mut q, 0, 4.0), q);
                        nm[0] += 1;
                    }
                }
            }
            want.push((w0, i));
            jobs.push(Job { a: [a[(0, 0)], a[(0, 1)], a[(1, 0)], a[(1, 1)]], p: [u.x, u.y], thr: sz - 0.3, slot: s, cam: 1, scam: 0, lev: 0, mode: NEWPT, flags: 3, np: pl.len() as i32, p0: places.len() as i32 });
            places.extend(pl.iter().map(|v| [v.x, v.y]));
        }
        let res = p.fr.run_jobs(&jobs, &places).unwrap();
        for (k, ((tcode, srch, b, out, q), i)) in want.iter().enumerate() {
            let g = &res[k];
            assert_eq!(g.tcode, *tcode, "{} new point {}: corner test", set.name, i);
            if *tcode != 3 {
                continue;
            }
            assert_eq!(g.srch, *srch, "{} new point {}: stereo search", set.name, i);
            if *srch != 0 {
                continue;
            }
            assert_eq!((g.st[0].to_bits(), g.st[1].to_bits()), (b.x.to_bits(), b.y.to_bits()));
            match out {
                None => assert_eq!(g.ok, 0),
                Some(o) => {
                    assert_eq!(g.ok, 1);
                    assert_eq!([q.x, q.y, o.h[(0, 0)], o.h[(1, 1)], o.zncc].map(|x| x.to_bits()), [g.p[0], g.p[1], g.h[0], g.h[3], g.zncc].map(|x| x.to_bits()), "{} stereo align of {}", set.name, i);
                }
            }
        }
        eprintln!("{}: {} new points (not corner-like {}; stereo match {} none {} ambiguous {}): same bits", set.name, want.len(), ncorner, nm[0], nm[1], nm[2]);
    }
}
