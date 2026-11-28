//! The image primitives against values computed with OpenCV (tests/gen_ref.py writes tests/data and tests/ref).
//! `cargo test -p srif-track -- --nocapture` prints the measured differences.
use srif_track::cam::{Cam, Model};
use srif_track::corners;
use srif_track::epi;
use srif_track::img::{self, Gray, Pyr};
use srif_track::lk::{lk_point, LkParams};
use std::path::PathBuf;

fn dir(s: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests").join(s)
}

struct Arr {
    shape: Vec<usize>,
    f: Vec<f64>,
}

fn arr(name: &str) -> Arr {
    let p = dir("ref").join(format!("{}.bin", name));
    let b = std::fs::read(&p).unwrap_or_else(|_| panic!("{} missing: run tests/gen_ref.py with the OpenCV python", p.display()));
    let nl = b.iter().position(|&c| c == b'\n').unwrap();
    let head = std::str::from_utf8(&b[..nl]).unwrap();
    let mut it = head.split_whitespace();
    let dt = it.next().unwrap();
    let shape: Vec<usize> = it.map(|v| v.parse().unwrap()).collect();
    let d = &b[nl + 1..];
    let f: Vec<f64> = match dt {
        "uint8" => d.iter().map(|&v| v as f64).collect(),
        "float32" => d.chunks_exact(4).map(|c| f32::from_le_bytes(c.try_into().unwrap()) as f64).collect(),
        "float64" => d.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect(),
        _ => panic!("dtype {}", dt),
    };
    assert_eq!(f.len(), shape.iter().product::<usize>());
    Arr { shape, f }
}

fn gray(name: &str) -> Gray {
    let a = arr(name);
    Gray { w: a.shape[1], h: a.shape[0], d: a.f.iter().map(|&v| v as u8).collect() }
}

fn ndiff(a: &[u8], b: &[u8]) -> usize {
    assert_eq!(a.len(), b.len());
    a.iter().zip(b).filter(|(x, y)| x != y).count()
}

const TAGS: [&str; 2] = ["aria", "tumvi"];

#[test]
fn png_and_equalize() {
    for tag in TAGS {
        let raw = img::load_png(&dir("data").join(format!("{}0.png", tag))).unwrap();
        let r = gray(&format!("{}_raw0", tag));
        assert_eq!((raw.w, raw.h), (r.w, r.h));
        assert_eq!(ndiff(&raw.d, &r.d), 0, "{}: decoded image", tag);
        let eq = img::equalize_hist(&raw);
        let n = ndiff(&eq.d, &gray(&format!("{}_eq0", tag)).d);
        println!("{}: decoded PNG identical, equalizeHist {} of {} pixels differ", tag, n, eq.d.len());
        assert_eq!(n, 0);
    }
}

#[test]
fn pyramid() {
    for tag in TAGS {
        let mut g = gray(&format!("{}_eq0", tag));
        for l in 1..4 {
            g = img::pyr_down(&g);
            let r = gray(&format!("{}_pyr{}", tag, l));
            assert_eq!((g.w, g.h), (r.w, r.h));
            let n = ndiff(&g.d, &r.d);
            println!("{}: pyramid level {} ({} x {}): {} pixels differ", tag, l, g.w, g.h, n);
            assert_eq!(n, 0);
        }
    }
}

#[test]
fn remap() {
    for tag in TAGS {
        let src = gray(&format!("{}_eq1", tag));
        let (mx, my) = (arr(&format!("{}_mapx", tag)), arr(&format!("{}_mapy", tag)));
        let fx: Vec<f32> = mx.f.iter().map(|&v| v as f32).collect();
        let fy: Vec<f32> = my.f.iter().map(|&v| v as f32).collect();
        let out = img::remap_linear(&src, &fx, &fy, src.w, src.h);
        let r = gray(&format!("{}_remap", tag));
        let n = ndiff(&out.d, &r.d);
        let mx1 = out.d.iter().zip(&r.d).map(|(a, b)| (*a as i32 - *b as i32).abs()).max().unwrap();
        println!("{}: remap {} of {} pixels differ, largest difference {}", tag, n, out.d.len(), mx1);
        assert_eq!(n, 0);
    }
}

fn pts(a: &Arr) -> Vec<[f32; 2]> {
    a.f.chunks_exact(a.shape[1]).map(|c| [c[0] as f32, c[1] as f32]).collect()
}

#[test]
fn mask_and_corners() {
    for (tag, cu, cv, maxr) in [("aria", 322.895555772, 240.444559956, 300.0), ("tumvi", 254.93170605935475, 256.8974428996504, 230.0)] {
        let im = gray(&format!("{}_eq0", tag));
        let old = pts(&arr(&format!("{}_old", tag)));
        let mask = corners::detect_mask(im.w, im.h, 10, cu, cv, maxr, &old, 22);
        let rm = gray(&format!("{}_mask", tag));
        let n = ndiff(&mask, &rm.d);
        println!("{}: detection mask {} pixels differ", tag, n);
        assert_eq!(n, 0);
        // corner response
        let eig = corners::min_eigen_val(&im, 5);
        let re = arr(&format!("{}_eig", tag));
        let top = re.f.iter().cloned().fold(0f64, f64::max);
        let mut worst = 0f64;
        for (a, b) in eig.iter().zip(&re.f) {
            worst = worst.max((*a as f64 - b).abs());
        }
        println!("{}: corner response: largest difference {:.3e} (largest response {:.3e}, ratio {:.1e})", tag, worst, top, worst / top);
        assert!(worst / top < 1e-5);
        // selected corners
        let c = corners::good_features_eig(&eig, im.w, im.h, 100, 0.01, 22.0, &mask);
        let rc = pts(&arr(&format!("{}_gftt", tag)));
        let same = c.iter().zip(&rc).filter(|(a, b)| a == b).count();
        println!("{}: goodFeaturesToTrack {} corners (OpenCV {}), {} identical in order", tag, c.len(), rc.len(), same);
        assert_eq!(c.len(), rc.len());
        assert_eq!(same, rc.len());
        let mut cs = rc.clone();
        corners::corner_subpix(&im, &mut cs, 3, 20, 0.01);
        let rs = pts(&arr(&format!("{}_subpix", tag)));
        let mut w = 0f32;
        for (a, b) in cs.iter().zip(&rs) {
            w = w.max((a[0] - b[0]).abs()).max((a[1] - b[1]).abs());
        }
        println!("{}: cornerSubPix largest difference {:.2e} px", tag, w);
        assert!(w < 2e-3);
    }
}

#[test]
fn lucas_kanade() {
    let prm = LkParams::default21();
    for tag in TAGS {
        let p0 = Pyr::build(&gray(&format!("{}_eq0", tag)), 21, 3, true);
        let p1 = Pyr::build(&gray(&format!("{}_eq1", tag)), 21, 3, true);
        let c = pts(&arr(&format!("{}_subpix", tag)));
        let fwd = arr(&format!("{}_lk_fwd", tag));
        let back = arr(&format!("{}_lk_back", tag));
        let ini = arr(&format!("{}_lk_ini", tag));
        let init = pts(&arr(&format!("{}_lk_init", tag)));
        let mut st = [0usize; 3]; // status mismatches
        let mut d: [Vec<f32>; 3] = [vec![], vec![], vec![]];
        for i in 0..c.len() {
            let rf = &fwd.f[3 * i..3 * i + 3];
            let rb = &back.f[3 * i..3 * i + 3];
            let ri = &ini.f[3 * i..3 * i + 3];
            let (q, s) = lk_point(&p0, &p1, c[i], None, &prm);
            // the way back from OpenCV's forward result, so that the two are compared on the same input
            let (b, s2) = lk_point(&p1, &p0, [rf[0] as f32, rf[1] as f32], None, &prm);
            let (qi, s3) = lk_point(&p0, &p1, c[i], Some(init[i]), &prm);
            for (k, (p, s, r)) in [(q, s, rf), (b, s2, rb), (qi, s3, ri)].iter().enumerate() {
                if *s != (r[2] == 1.0) {
                    st[k] += 1;
                } else if *s {
                    d[k].push((p[0] - r[0] as f32).hypot(p[1] - r[1] as f32));
                }
            }
        }
        for (k, name) in ["forward", "backward", "with initial guess"].iter().enumerate() {
            d[k].sort_by(|a, b| a.partial_cmp(b).unwrap());
            let n = d[k].len();
            let rms = (d[k].iter().map(|v| (v * v) as f64).sum::<f64>() / n as f64).sqrt();
            println!("{}: LK {} on {} corners: status differs on {}, position rms {:.4} px, median {:.5}, p95 {:.4}, max {:.4}", tag, name, n, st[k], rms, d[k][n / 2], d[k][n * 95 / 100], d[k][n - 1]);
            assert_eq!(st[k], 0);
            assert!(d[k][n * 95 / 100] < 0.03 && rms < 0.03, "{} {}", tag, name);
        }
        // a regular grid: weak texture and the image border included (status semantics)
        let g = arr(&format!("{}_lk_grid", tag));
        let (mut ns, mut nb, mut n) = (0, 0, 0);
        let mut dd = vec![];
        for r in g.f.chunks_exact(5) {
            let (q, s) = lk_point(&p0, &p1, [r[0] as f32, r[1] as f32], None, &prm);
            n += 1;
            if s != (r[4] == 1.0) {
                ns += 1;
            } else if s {
                let e = (q[0] - r[2] as f32).hypot(q[1] - r[3] as f32);
                dd.push(e);
                if e > 0.1 {
                    nb += 1;
                }
            }
        }
        dd.sort_by(|a, b| a.partial_cmp(b).unwrap());
        println!("{}: LK on a grid of {} points (flat regions and border included): status differs on {}, median difference {:.5} px, farther than 0.1 px: {}", tag, n, ns, dd[dd.len() / 2], nb);
        assert!(ns * 50 <= n && nb * 10 <= n);
    }
}

/// The AVX2 loops of the search against the plain ones: the same integers, so the same floats.
#[test]
fn lucas_kanade_simd_equals_plain() {
    use srif_track::lk::{have_simd, lk_point_with};
    if !have_simd() {
        println!("no AVX2 on this machine: nothing to compare");
        return;
    }
    let prm = LkParams::default21();
    let mut n = 0;
    for tag in TAGS {
        let p0 = Pyr::build(&gray(&format!("{}_eq0", tag)), 21, 3, true);
        let p1 = Pyr::build(&gray(&format!("{}_eq1", tag)), 21, 3, true);
        let g = arr(&format!("{}_lk_grid", tag));
        for r in g.f.chunks_exact(5) {
            for d in [0.0f32, 0.31, -7.5] {
                let p = [r[0] as f32 + d, r[1] as f32 - d];
                let a = lk_point_with(&p0, &p1, p, None, &prm, false);
                let b = lk_point_with(&p0, &p1, p, None, &prm, true);
                assert!(a.0[0].to_bits() == b.0[0].to_bits() && a.0[1].to_bits() == b.0[1].to_bits() && a.1 == b.1, "{:?} {:?} {:?}", p, a, b);
                let a = lk_point_with(&p1, &p0, p, Some([p[0] + 1.3, p[1] - 0.7]), &prm, false);
                let b = lk_point_with(&p1, &p0, p, Some([p[0] + 1.3, p[1] - 0.7]), &prm, true);
                assert!(a.0[0].to_bits() == b.0[0].to_bits() && a.0[1].to_bits() == b.0[1].to_bits() && a.1 == b.1, "{:?} {:?} {:?}", p, a, b);
                n += 2;
            }
        }
    }
    println!("LK: AVX2 and plain loops bit-identical on {} searches (border and flat regions included)", n);
}

#[test]
fn kannala_brandt() {
    let cam = Cam { model: Model::Kb, fu: 190.97847715128717, fv: 190.9733070521226, cu: 254.93170605935475, cv: 256.8974428996504, d: vec![0.0034823894022493434, 0.0007150348452162257, -0.0020532361418706202, 0.00020293673591811182] };
    let (px, un) = (arr("kb_px"), arr("kb_un"));
    let mut w = 0f64;
    for (p, u) in px.f.chunks_exact(2).zip(un.f.chunks_exact(2)) {
        let v = cam.undist([p[0], p[1]]);
        w = w.max((v[0] - u[0]).abs()).max((v[1] - u[1]).abs());
    }
    println!("Kannala-Brandt undistortion: largest difference from cv2.fisheye.undistortPoints {:.2e}", w);
    assert!(w < 1e-12);
}

#[test]
fn fundamental_ransac() {
    for tag in TAGS {
        let u0 = arr(&format!("{}_f_u0", tag));
        let u1 = arr(&format!("{}_f_u1", tag));
        let m0: Vec<[f32; 2]> = u0.f.chunks_exact(2).map(|c| [c[0] as f32, c[1] as f32]).collect();
        let m1: Vec<[f32; 2]> = u1.f.chunks_exact(2).map(|c| [c[0] as f32, c[1] as f32]).collect();
        let (f, inl) = epi::find_fundamental_ransac(&m0, &m1, 2.0 / 240.0, 0.999).expect("no matrix");
        let rf = arr(&format!("{}_f_F", tag));
        let ri = arr(&format!("{}_f_inl", tag));
        let mut w = 0f64;
        for i in 0..9 {
            w = w.max((f[i / 3][i % 3] - rf.f[i]).abs());
        }
        let same = inl.iter().zip(&ri.f).filter(|(a, b)| **a == (**b != 0.0)).count();
        println!("{}: fundamental matrix: largest element difference {:.2e} (F33 = 1), inlier flags equal on {} of {} ({} inliers, OpenCV {})", tag, w, same, inl.len(), inl.iter().filter(|v| **v).count(), ri.f.iter().filter(|v| **v != 0.0).count());
        assert!(same * 100 >= inl.len() * 95);
    }
}
