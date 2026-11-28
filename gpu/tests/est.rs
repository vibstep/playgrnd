//! The estimator's dense kernels against plain CPU arithmetic: the split tall product (est::tall_nt), cuBLAS gemm,
//! the Cholesky solve and the QR of cuSOLVER. Sizes of the solve of a LaMAria run (K = 70 dense columns, 66 local
//! columns, 1570 prior rows). Tolerance: 1e-13 relative to the largest entry for the products (other summation
//! order than the CPU loop), residuals for the factorizations. Times printed with --nocapture.
use srif_gpu::Real;
/// a tolerance given for double precision, as the same multiple of the machine epsilon of `Real`
fn tol(d: f64) -> Real {
    if cfg!(feature = "f32") {
        (d * (f32::EPSILON as f64 / f64::EPSILON)) as Real
    } else {
        d as Real
    }
}
use srif_gpu::est::{self, Blas, Solver};
use srif_gpu::*;

fn rnd(s: &mut u64) -> Real {
    *s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    ((*s >> 11) as Real) / ((1u64 << 53) as Real) - 0.5
}

/// C = A B' (A m x k, B n x k, column-major)
fn cpu_nt(m: usize, n: usize, k: usize, a: &[Real], b: &[Real]) -> Vec<Real> {
    let mut c = vec![0.0; m * n];
    for j in 0..n {
        for i in 0..m {
            let mut s = 0.0;
            for q in 0..k {
                s += a[q * m + i] * b[q * n + j];
            }
            c[j * m + i] = s;
        }
    }
    c
}

fn rel(a: &[Real], b: &[Real]) -> Real {
    let mut d = 0.0 as Real;
    let mut s = 0.0 as Real;
    for (x, y) in a.iter().zip(b) {
        d = d.max((x - y).abs());
        s = s.max(y.abs());
    }
    d / s.max(1e-300)
}

#[test]
fn tall_products() {
    init(0).unwrap();
    let s = Stream::new().unwrap();
    let blas = Blas::new(&s).unwrap();
    let mut sd = 3u64;
    for &(m, n, k) in &[(70usize, 66usize, 1570usize), (70, 70, 1570), (117, 117, 2400), (5, 3, 7), (64, 64, 64)] {
        let a: Vec<Real> = (0..m * k).map(|_| rnd(&mut sd)).collect();
        let b: Vec<Real> = (0..n * k).map(|_| rnd(&mut sd)).collect();
        let c0 = cpu_nt(m, n, k, &a, &b);
        let (mut da, mut db, mut dc, mut ws) = (DBuf::new(), DBuf::new(), DBuf::with_len(m * n).unwrap(), DBuf::with_len(est::tall_ws(m, n, k)).unwrap());
        da.upload(&a, &s).unwrap();
        db.upload(&b, &s).unwrap();
        unsafe { est::tall_nt(m, n, k, da.ptr(), m, db.ptr(), n, dc.mut_ptr(), m, &mut ws, &s).unwrap() };
        let c1 = dc.to_vec(&s).unwrap();
        let e1 = rel(&c1, &c0);
        // deterministic: the same bits a second time
        unsafe { est::tall_nt(m, n, k, da.ptr(), m, db.ptr(), n, dc.mut_ptr(), m, &mut ws, &s).unwrap() };
        let c2 = dc.to_vec(&s).unwrap();
        assert!(c1.iter().zip(&c2).all(|(x, y)| x.to_bits() == y.to_bits()), "tall_nt not deterministic");
        unsafe { blas.gemm_nt(m, n, k, 1.0, da.ptr(), m, db.ptr(), n, 0.0, dc.mut_ptr(), m).unwrap() };
        let c3 = dc.to_vec(&s).unwrap();
        let e3 = rel(&c3, &c0);
        // times, the device busy (100 calls back to back)
        let (ev0, ev1) = (Event::new().unwrap(), Event::new().unwrap());
        ev0.record(&s).unwrap();
        for _ in 0..100 {
            unsafe { est::tall_nt(m, n, k, da.ptr(), m, db.ptr(), n, dc.mut_ptr(), m, &mut ws, &s).unwrap() };
        }
        ev1.record(&s).unwrap();
        s.sync().unwrap();
        let t1 = ev1.since(&ev0).unwrap() / 100.0;
        ev0.record(&s).unwrap();
        for _ in 0..100 {
            unsafe { blas.gemm_nt(m, n, k, 1.0, da.ptr(), m, db.ptr(), n, 0.0, dc.mut_ptr(), m).unwrap() };
        }
        ev1.record(&s).unwrap();
        s.sync().unwrap();
        let t3 = ev1.since(&ev0).unwrap() / 100.0;
        // and one call after an idle pause (the clocks of a lightly used device)
        std::thread::sleep(std::time::Duration::from_millis(50));
        ev0.record(&s).unwrap();
        unsafe { est::tall_nt(m, n, k, da.ptr(), m, db.ptr(), n, dc.mut_ptr(), m, &mut ws, &s).unwrap() };
        ev1.record(&s).unwrap();
        s.sync().unwrap();
        let t4 = ev1.since(&ev0).unwrap();
        eprintln!("A B' {}x{}x{}: split kernel rel. err {:.2e}, {:.1} us (after a pause {:.1} us); cuBLAS gemm rel. err {:.2e}, {:.1} us", m, n, k, e1, t1 * 1e3, t4 * 1e3, e3, t3 * 1e3);
        assert!(e1 < tol(1e-13) && e3 < tol(1e-13));
    }
}

#[test]
fn cholesky_and_qr() {
    init(0).unwrap();
    let s = Stream::new().unwrap();
    let mut sol = Solver::new(&s).unwrap();
    let mut sd = 5u64;
    for &n in &[175usize, 357] {
        // H = A A' + n I (well conditioned), b random
        let a: Vec<Real> = (0..n * n).map(|_| rnd(&mut sd)).collect();
        let mut h = cpu_nt(n, n, n, &a, &a);
        for i in 0..n {
            h[i * n + i] += n as Real;
        }
        let b: Vec<Real> = (0..n).map(|_| rnd(&mut sd)).collect();
        let (mut dh, mut dbb) = (DBuf::new(), DBuf::new());
        let t = std::time::Instant::now();
        dh.upload(&h, &s).unwrap();
        dbb.upload(&b, &s).unwrap();
        sol.chol_solve(n, &mut dh, &mut dbb, 1).unwrap();
        let x = dbb.to_vec(&s).unwrap();
        let wall = t.elapsed().as_secs_f64() * 1e3;
        let mut r = 0.0 as Real;
        for i in 0..n {
            let mut v = -b[i];
            for j in 0..n {
                v += h[j * n + i] * x[j];
            }
            r = r.max(v.abs());
        }
        eprintln!("Cholesky solve n = {}: residual {:.2e}, {:.3} ms with the transfers", n, r, wall);
        assert!(r < tol(1e-12) * n as Real);
        // QR of a tall [n + 2n] x n stack: R' R = A' A
        let m = 3 * n;
        let q: Vec<Real> = (0..m * n).map(|_| rnd(&mut sd)).collect();
        let (mut dq, mut tau) = (DBuf::new(), DBuf::new());
        dq.upload(&q, &s).unwrap();
        let t = std::time::Instant::now();
        sol.qr(m, n, &mut dq, &mut tau).unwrap();
        let rr = dq.to_vec(&s).unwrap();
        let wall = t.elapsed().as_secs_f64() * 1e3;
        // R' R against A' A on a few entries
        let mut e = 0.0 as Real;
        for &(i, j) in &[(0usize, 0usize), (n / 2, n / 3), (n - 1, n - 1), (n - 1, 0)] {
            let mut ata = 0.0;
            for k in 0..m {
                ata += q[i * m + k] * q[j * m + k];
            }
            let mut rtr = 0.0;
            for k in 0..=i.min(j) {
                rtr += rr[i * m + k] * rr[j * m + k];
            }
            e = e.max((ata - rtr).abs() / ata.abs().max(1.0));
        }
        eprintln!("QR {}x{}: R'R vs A'A {:.2e}, {:.3} ms", m, n, e, wall);
        assert!(e < tol(1e-12));
    }
    // the sizes of the slide (rows joining a dense block of K = 100: stacks of 1500 and 400 rows, 101 columns; the
    // dense block itself 100 x 101), device time per call, repeated
    let (e0, e1) = (Event::new().unwrap(), Event::new().unwrap());
    for &(m, n) in &[(1500usize, 101usize), (400, 101), (100, 101)] {
        let q: Vec<Real> = (0..m * n).map(|_| rnd(&mut sd)).collect();
        let (mut dq, mut tau) = (DBuf::new(), DBuf::new());
        dq.upload(&q, &s).unwrap();
        sol.qr(m, n, &mut dq, &mut tau).unwrap();
        s.sync().unwrap();
        e0.record(&s).unwrap();
        for _ in 0..20 {
            dq.upload_at(0, &q, &s).unwrap();
            sol.qr(m, n, &mut dq, &mut tau).unwrap();
        }
        e1.record(&s).unwrap();
        s.sync().unwrap();
        eprintln!("QR {}x{} (cuSOLVER geqrf, upload included): {:.3} ms per call", m, n, e1.since(&e0).unwrap() / 20.0);
    }
}
