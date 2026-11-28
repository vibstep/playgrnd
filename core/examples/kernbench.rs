//! Test aid: times of the dense kernels (kern.rs) against the plain ones (qr.rs) on the sizes the estimator has.
//!   cargo run --release -p srif --example kernbench
use srif::Real;
use srif::kern::*;
use srif::mat::*;
use srif::qr::tri_qr_in_place;
use std::time::Instant;

fn rnd(m: usize, n: usize, seed: u64) -> M {
    let mut s = seed;
    M::from_fn(m, n, |_, _| {
        s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((s >> 11) as Real) / ((1u64 << 53) as Real) - 0.5
    })
}
fn time<F: FnMut()>(reps: usize, mut f: F) -> f64 {
    let mut best = f64::INFINITY;
    for _ in 0..5 {
        let t = Instant::now();
        for _ in 0..reps {
            f();
        }
        best = best.min(t.elapsed().as_secs_f64() / reps as f64);
    }
    best * 1e6
}

fn main() {
    println!("triangularization, microseconds (plain / blocked):");
    for &(m, n) in &[(787usize, 88usize), (288, 45), (115, 116), (250, 251), (600, 46), (2300, 45), (103, 89)] {
        let s = rnd(m, n, (m * n) as u64);
        let reps = (20_000_000 / (m * n * n)).max(1);
        let t1 = time(reps, || {
            let mut a = s.clone();
            tri_qr_in_place(&mut a);
            std::hint::black_box(&a);
        });
        let mut ws = QrWs::default();
        let t2 = time(reps, || {
            let mut a = s.clone();
            qr_blocked(a.as_mut_slice(), m, m, n, m.min(n), &mut ws);
            std::hint::black_box(&a);
        });
        println!("  {:5} x {:4}: {:9.1} {:9.1}  ratio {:.2}", m, n, t1, t2, t1 / t2);
    }
    println!("rows added to a triangular factor, microseconds (plain on the stack / blocked on the stack / qr_add_rows):");
    for &(k, np) in &[(88usize, 15usize), (88, 48), (88, 150), (88, 700), (150, 15), (150, 300)] {
        let mut top = rnd(k + 5, k + 1, 3);
        tri_qr_in_place(&mut top);
        let top = blk(&top, 0, 0, k, k + 1);
        let rows = rnd(np, k + 1, 4);
        let mut st = M::zeros(k + np, k + 1);
        set_blk(&mut st, 0, 0, &top);
        set_blk(&mut st, k, 0, &rows);
        let reps = (20_000_000 / ((k + np) * k * k)).max(1);
        let t1 = time(reps, || {
            let mut a = st.clone();
            tri_qr_in_place(&mut a);
            std::hint::black_box(&a);
        });
        let mut ws = QrWs::default();
        let t2 = time(reps, || {
            let mut a = st.clone();
            qr_blocked(a.as_mut_slice(), k + np, k + np, k + 1, k, &mut ws);
            std::hint::black_box(&a);
        });
        let t3 = time(reps, || {
            let (mut r, mut p) = (top.clone(), rows.clone());
            qr_add_rows(r.as_mut_slice(), k, k, k + 1, p.as_mut_slice(), np, np);
            std::hint::black_box(&r);
        });
        println!("  K {:4} rows {:4}: {:9.1} {:9.1} {:9.1}", k, np, t1, t2, t3);
    }
    println!("products, microseconds (and Gflop/s):");
    for &(k, m, n) in &[(90usize, 1400usize, 68usize), (90, 1400, 90), (120, 2200, 80), (45, 288, 45)] {
        let (a, b) = (rnd(k, m, 5), rnd(n, m, 6));
        let mut c = vec![0.0; k * n];
        let t = time(20, || {
            gemm_nt(k, m, n, 1.0, a.as_slice(), k, b.as_slice(), n, 0.0, &mut c, k);
            std::hint::black_box(&c);
        });
        println!("  A ({} x {}) B' ({} x {}): {:9.1}  {:.1}", k, m, m, n, t, 2.0 * (k * m * n) as f64 / t * 1e-3);
        if k == n {
            let mut l = vec![0.0; k * k];
            let t = time(20, || {
                l.iter_mut().for_each(|x| *x = 0.0);
                lower_rows_nt(k, m, a.as_slice(), k, b.as_slice(), n, 0, k, &mut l);
                std::hint::black_box(&l);
            });
            println!("    lower triangle only: {:9.1}", t);
        }
    }
}
