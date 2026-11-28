//! `srif selftest`: the elimination of a dense scalar against dense algebra (recipe, section 9), for every policy,
//! with all points coupled to the scalar and with one only.
use crate::Real;
use crate::brk::Brk;
use crate::config::Config;
use crate::fmt::g6;
use crate::mat::*;
use crate::nav::Inertial;
use crate::points::{Data, Pt};
use crate::qr::{partial_qr, sym_eigen, tri_qr};
use crate::rng::{Mt19937, Normal};

/// returns the number of failed checks
pub fn selftest() -> i32 {
    let mut d = Data::default();
    d.p0 = M::identity(15, 15);
    let mut fail = 0;
    for pol in [0, 3, 4, 1, 2] {
        for single in 0..2 {
            let mut gen = Mt19937::new((7 + pol) as u32);
            let mut nd = Normal::new();
            let (n, kd, j) = (5usize, 7usize, 2usize);
            let dd = 3 * n + kd;
            let mut cfg = Config::defaults();
            cfg.pol = pol;
            let mut e = Brk::new(&d, cfg, Inertial::new(9.81));
            e.w.k = kd;
            let mut lam = M::zeros(dd, dd);
            let mut eta = V::zeros(dd);
            let mut pend: Vec<M> = Vec::new();
            for k in 0..n {
                let mut t = M::zeros(6, 3 + kd + 1);
                for a in t.as_mut_slice().iter_mut() {
                    *a = nd.draw(&mut gen) as Real;
                }
                if single == 1 && k > 0 {
                    for i in 0..6 {
                        t[(i, 3 + j)] = 0.0;
                    }
                }
                let mut f = M::zeros(6, dd);
                set_blk_from(&mut f, 0, 3 * k, &t, 0, 0, 6, 3);
                set_blk_from(&mut f, 0, dd - kd, &t, 0, 3, 6, kd);
                lam += f.tr_mul(&f);
                eta += f.tr_mul(&col(&t, 3 + kd));
                let piv = partial_qr(&mut t, 3, crate::prec!(1e-11, 1e-5));
                let p = Pt { a: blk(&t, 0, 0, piv, 3 + kd), d: V::from_fn(piv, |i, _| t[(i, 3 + kd)]), ..Default::default() };
                e.pt.insert(k as i32, p);
                pend.push(blk(&t, piv, 3, 6 - piv, kd + 1));
            }
            let mut dn = M::zeros(12 + 3 * n, kd + 1);
            for r in 0..12 {
                for c in 0..=kd {
                    dn[(r, c)] = nd.draw(&mut gen) as Real;
                }
            }
            for k in 0..n {
                set_blk(&mut dn, 12 + 3 * k, 0, &pend[k]);
            }
            {
                let mut f = M::zeros(12, dd);
                set_blk_from(&mut f, 0, dd - kd, &dn, 0, 0, 12, kd);
                lam += f.tr_mul(&f);
                eta += f.tr_mul(&V::from_fn(12, |i, _| dn[(i, kd)]));
            }
            let r = tri_qr(&dn);
            e.rx = blk(&r, 0, 0, kd, kd);
            e.dx = V::from_fn(kd, |i, _| r[(i, kd)]);
            let assemble = |e: &Brk, kc: usize| -> (M, V) {
                let dc = 3 * n + kc;
                let mut l = M::zeros(dc, dc);
                let mut h = V::zeros(dc);
                for k in 0..n {
                    let p = &e.pt[&(k as i32)];
                    let m = p.a.nrows();
                    let mut f = M::zeros(m, dc);
                    set_blk_from(&mut f, 0, 3 * k, &p.a, 0, 0, m, 3);
                    set_blk_from(&mut f, 0, dc - kc, &p.a, 0, 3, m, kc);
                    l += f.tr_mul(&f);
                    h += f.tr_mul(&p.d);
                }
                let mut f = M::zeros(kc, dc);
                set_blk(&mut f, 0, dc - kc, &e.rx);
                l += f.tr_mul(&f);
                h += f.tr_mul(&e.dx);
                (l, h)
            };
            let (l0, _h0) = assemble(&e, kd);
            let e0 = (&l0 - &lam).norm() / lam.norm();
            // exact marginal over dense column j
            let jj = 3 * n + j;
            let keep: Vec<usize> = (0..dd).filter(|&a| a != jj).collect();
            let mut lm = M::zeros(dd - 1, dd - 1);
            let mut hm = V::zeros(dd - 1);
            for a in 0..dd - 1 {
                hm[a] = eta[keep[a]] - lam[(keep[a], jj)] * eta[jj] / lam[(jj, jj)];
                for b in 0..dd - 1 {
                    lm[(a, b)] = lam[(keep[a], keep[b])] - lam[(keep[a], jj)] * lam[(jj, keep[b])] / lam[(jj, jj)];
                }
            }
            e.elim_scalar(j, 0);
            let (l1, h1) = assemble(&e, kd - 1);
            let nan = |n: usize| M::from_element(n, n, Real::NAN);
            let se = lm.clone().try_inverse().unwrap_or_else(|| nan(dd - 1));
            let s1 = l1.clone().try_inverse().unwrap_or_else(|| nan(dd - 1));
            let (me, m1) = (&se * &hm, &s1 * &h1);
            let df = &s1 - &se;
            let (ev, _) = sym_eigen(&(0.5 * (&df + df.transpose())));
            let dmean = (&m1 - &me).norm() / me.norm();
            let dinfo = (&l1 - &lm).norm() / lm.norm();
            let emin = ev.min() / se.norm();
            let emax = ev.max() / se.norm();
            // (single precision: the square roots of the double tolerances)
            let (t10, t9) = (crate::prec!(1e-10, 1e-5), crate::prec!(1e-9, 3e-5));
            let mut ok = e0 < t10;
            let what;
            if single == 1 && pol != 2 {
                ok = ok && dinfo < t9;
                what = "one coupled point: must equal the exact marginal";
            } else if pol == 0 || pol == 3 || pol == 4 {
                ok = ok && dmean < t9 && emin > -t9;
                what = "weighted copies: same mean, covariance not below the exact one";
            } else if pol == 1 {
                ok = ok && dmean < t9 && emin < -1e-6 && emax > 1e-6;
                what = "full copies: same mean, covariance difference indefinite";
            } else {
                ok = ok && emax < t9;
                what = "scalar taken as known: covariance not above the exact one (over-confident)";
            }
            println!(
                "selftest pol {}{}: blocks vs rows {}, mean diff {}, info diff {}, eig(cov - exact)/|exact| in [{}, {}]  {}  ({})",
                pol,
                if single == 1 { " single" } else { " all   " },
                g6(e0),
                g6(dmean),
                g6(dinfo),
                g6(emin),
                g6(emax),
                if ok { "OK" } else { "FAIL" },
                what
            );
            fail += !ok as i32;
        }
    }
    fail
}
