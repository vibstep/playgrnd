// The linearization of the bundle adjustment on the device (core/src/linearize.rs: `reduce`, the class sums,
// `flush_class`, the products; `cost`; the step of the points in optimize.rs). Scalar `real` (real.h); the arithmetic of
// every point follows the CPU code operation by operation (obs4.rs `model4` per observation, `rank2`, `Ldlt3`,
// `sub3`), compiled without contraction (-fmad=false), so the per-point results are those of the CPU up to the
// library functions (sqrt, division: IEEE in both). What differs: the order in which the local blocks of the points
// are summed (per point, then per class, then over classes; the CPU sums per class within fixed chunks of points),
// and the three products (cuBLAS against matrixmultiply).
#include <cuda_runtime.h>
#include <cublas_v2.h>
#include <cusolverDn.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include "real.h"

// ---- tables (see gpu/src/est.rs for the host side)
// point i32 (PI_N per point)
enum { PI_M = 0, PI_ZO, PI_NL, PI_UO, PI_GO0, PI_GO1, PI_RO0, PI_RO1, PI_HO, PI_HI, PI_HCAM, PI_LOGR, PI_LHO, PI_LGO, PI_HMO, PI_N };
// point f64 (PF_N per point): ra (column-major), ca, lin
enum { PF_RA = 0, PF_CA = 9, PF_LIN = 12, PF_N = 16 };
// per prior row: a0 a1 a2 d
// group i32: lo co n fo
// observation i32: fi cam lo ; f64: z0 z1 w
// frame f64 (FR_N per frame): A = Rc' R' for the three cameras (row-major 3x3 each), position, attitude (col-major)
enum { FR_A = 0, FR_P = 27, FR_R = 30, FR_N = 39 };
// window constants f64: rct[3] (row-major), tcc[3], rc[3] (row-major), tc[3], sigma, huber, lam
enum { WC_RCT = 0, WC_TCC = 27, WC_RC = 36, WC_TC = 63, WC_SIGMA = 72, WC_HUBER = 73, WC_LAM = 74, WC_N = 75 };
// window constants i32: cal_col[3], cal_t[3]
// point out f64 (PO_N): minv (col-major), bp, c0, sr
enum { PO_MINV = 0, PO_BP = 9, PO_C0 = 12, PO_SR = 13, PO_N = 16 };

struct Tabs {
    int np, kc, nlc, nf;
    const int* pi;
    const real* pf;
    const real* f;   // 3 per point
    const real* rp;  // 4 per prior row
    const int* grp;    // 4 per group
    const int* oi;     // 3 per observation
    const real* of;  // 3 per observation
    const real* fr;  // FR_N per frame
    const real* wc;  // WC_N
    const int* wi;     // 6
    const real* ct;  // kc x rows
    const real* cdl; // per prior row
};

__device__ __forceinline__ real hub(real h, real n) { return (h > ((real)0.0) && n > h) ? h * n - ((real)0.5) * h * h : ((real)0.5) * n * n; }

// atan4 of obs4.rs for one lane
__device__ __forceinline__ real atan_c(real x) {
    const real T3P8 = ((real)2.414213562373095);
    const real MORE = ((real)6.123233995736765886130e-17);
    const real P0 = -((real)8.750608600031904122785e-1), P1 = -((real)1.615753718733365076637e1), P2 = -((real)7.500855792314704667340e1), P3 = -((real)1.228866684490136173410e2),
                 P4 = -((real)6.485021904942025371773e1);
    const real Q0 = ((real)2.485846490142306297962e1), Q1 = ((real)1.650270098316988542046e2), Q2 = ((real)4.328810604912902668951e2), Q3 = ((real)4.853903996359136964868e2),
                 Q4 = ((real)1.945506571482613964425e2);
    bool big = x > T3P8, mid = x > ((real)0.66);
    real num = big ? -((real)1.0) : (mid ? x - ((real)1.0) : x);
    real den = big ? x : (mid ? x + ((real)1.0) : ((real)1.0));
    real y0 = big ? ((real)1.5707963267948966) : (mid ? ((real)0.7853981633974483) : ((real)0.0));
    real mb = big ? MORE : (mid ? ((real)0.5) * MORE : ((real)0.0));
    real xr = num / den;
    real z = xr * xr;
    real p = (((P0 * z + P1) * z + P2) * z + P3) * z + P4;
    real q = ((((z + Q0) * z + Q1) * z + Q2) * z + Q3) * z + Q4;
    real t = z * p / q;
    return y0 + ((xr * t + xr) + mb);
}

// row vector times matrix (row-major m): r m
__device__ __forceinline__ void vm(const real* r, const real* m, real* o) {
    o[0] = r[0] * m[0] + r[1] * m[3] + r[2] * m[6];
    o[1] = r[0] * m[1] + r[1] * m[4] + r[2] * m[7];
    o[2] = r[0] * m[2] + r[1] * m[5] + r[2] * m[8];
}
__device__ __forceinline__ void cross(const real* a, const real* b, real* o) {
    o[0] = a[1] * b[2] - a[2] * b[1];
    o[1] = a[2] * b[0] - a[0] * b[2];
    o[2] = a[0] * b[1] - a[1] * b[0];
}

struct Blk {
    int o, n;
    real j[2][6];
};
struct Blks {
    int n;
    Blk b[5];
    __device__ void add(int o, int n_, const real* r0, const real* r1) {
        for (int x = 0; x < n; x++)
            if (b[x].o == o) {
                for (int q = 0; q < n_; q++) {
                    b[x].j[0][q] += r0[q];
                    b[x].j[1][q] += r1[q];
                }
                return;
            }
        Blk& c = b[n];
        c.o = o;
        c.n = n_;
        for (int q = 0; q < 6; q++) {
            c.j[0][q] = q < n_ ? r0[q] : ((real)0.0);
            c.j[1][q] = q < n_ ? r1[q] : ((real)0.0);
        }
        n++;
    }
};

// What the model gives for one observation (model4 of obs4.rs for one lane; the scalar model `obs_blocks` on the
// camera axis). Returns 0 behind the camera, 1 otherwise; `n` the norm of the residual before the Huber weight.
struct Obs {
    real r[2], jf[2][3], po[2][6], ph[2][6], kr[2][3], kt[2][3], kh[2][3], n;
};

// point quantities shared by its observations
struct PtQ {
    real ra[9];  // column-major
    real f[3];
    real ca[3];
    bool hosted;
    real hr[9];  // host attitude, column-major
    real lever[3];
};

__device__ int model1(const Tabs& T, const PtQ& p, int fi, int cam, real z0, real z1, real w, bool jac, Obs& o) {
    const real* fr = T.fr + (size_t)fi * FR_N;
    const real* A = fr + FR_A + 9 * cam;  // row-major
    const real* xp = fr + FR_P;
    const real* rct = T.wc + WC_RCT + 9 * cam;
    const real* rc = T.wc + WC_RC + 9 * cam;
    const real* tcc = T.wc + WC_TCC + 3 * cam;
    real sigma = T.wc[WC_SIGMA], huber = T.wc[WC_HUBER];
    real rho = p.f[2];
    // ra as rows (row-major) for vm
    real ram[9] = {p.ra[0], p.ra[3], p.ra[6], p.ra[1], p.ra[4], p.ra[7], p.ra[2], p.ra[5], p.ra[8]};
    real ara[3][3];
    vm(A + 0, ram, ara[0]);
    vm(A + 3, ram, ara[1]);
    vm(A + 6, ram, ara[2]);
    real d[3] = {-(xp[0] - p.ca[0]), -(xp[1] - p.ca[1]), -(xp[2] - p.ca[2])};
    real ad[3];
    for (int i = 0; i < 3; i++) ad[i] = A[3 * i] * d[0] + A[3 * i + 1] * d[1] + A[3 * i + 2] * d[2];
    real e[3] = {ad[0] - tcc[0], ad[1] - tcc[1], ad[2] - tcc[2]};
    real q[3];
    for (int c = 0; c < 3; c++) q[c] = (ara[c][0] * p.f[0] + ara[c][1] * p.f[1] + ara[c][2]) + e[c] * rho;
    real qn = sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]);
    real x = q[0], y = q[1], z = q[2];
    real r2 = x * x + y * y;
    real r = sqrt(r2);
    bool behind = !(z > ((real)1e-4) * qn);
    if (behind) return 0;
    real k = ((real)300.0) / sigma;
    real pi[2][3];
    real res[2];
    real sw = ((real)1.0);
    if (r < ((real)1e-10)) {
        // the camera axis: the scalar model (Camera::project, kb, r < 1e-10)
        real out0 = ((real)300.0) * (x / z) / sigma, out1 = ((real)300.0) * (y / z) / sigma;
        res[0] = w * (out0 - z0);
        res[1] = w * (out1 - z1);
        real n = sqrt(res[0] * res[0] + res[1] * res[1]);
        o.n = n;
        if (!jac) return 1;
        if (huber > ((real)0.0) && n > huber) sw = sqrt(huber / n);
        real jz = ((real)300.0) / z / sigma;
        pi[0][0] = jz * w * sw; pi[0][1] = ((real)0.0); pi[0][2] = ((real)0.0);
        pi[1][0] = ((real)0.0); pi[1][1] = jz * w * sw; pi[1][2] = ((real)0.0);
        res[0] *= sw;
        res[1] *= sw;
    } else {
        real t = atan_c(r / z);
        real t2 = t * t;
        real g = t * ((t2 * ((real)0.01) + ((real)1.0)) - t2 * t2 * ((real)0.002));
        real s = g / r;
        real out0 = s * x * k, out1 = s * y * k;
        res[0] = (out0 - z0) * w;
        res[1] = (out1 - z1) * w;
        real n = sqrt(res[0] * res[0] + res[1] * res[1]);
        o.n = n;
        if (!jac) return 1;
        if (huber > ((real)0.0) && n > huber) sw = sqrt(huber / n);
        res[0] = res[0] * sw;
        res[1] = res[1] * sw;
        real dg = (t2 * ((real)0.03) + ((real)1.0)) - t2 * t2 * ((real)0.01);
        real rz = r2 + z * z;
        real dtdr = z / rz, dtdz = -(r / rz);
        real dsdr = dg * dtdr / r - g / r2;
        real dsdz = dg * dtdz / r;
        real c = dsdr / r;
        real f = w * sw * k;
        pi[0][0] = (s + c * x * x) * f; pi[0][1] = c * x * y * f; pi[0][2] = dsdz * x * f;
        pi[1][0] = c * x * y * f; pi[1][1] = (s + c * y * y) * f; pi[1][2] = dsdz * y * f;
    }
    o.r[0] = res[0];
    o.r[1] = res[1];
    for (int a = 0; a < 2; a++) {
        for (int b = 0; b < 2; b++) o.jf[a][b] = pi[a][0] * ara[0][b] + pi[a][1] * ara[1][b] + pi[a][2] * ara[2][b];
        o.jf[a][2] = pi[a][0] * e[0] + pi[a][1] * e[1] + pi[a][2] * e[2];
    }
    real qb[3] = {q[0] + tcc[0] * rho, q[1] + tcc[1] * rho, q[2] + tcc[2] * rho};
    real b[3];
    for (int i = 0; i < 3; i++) b[i] = rc[3 * i] * qb[0] + rc[3 * i + 1] * qb[1] + rc[3 * i + 2] * qb[2];
    real pa[2][3], pr[2][3];
    for (int a = 0; a < 2; a++) {
        vm(pi[a], A, pa[a]);
        vm(pi[a], rct, pr[a]);
        real cr[3];
        cross(pr[a], b, cr);
        o.po[a][0] = -(pa[a][0] * rho); o.po[a][1] = -(pa[a][1] * rho); o.po[a][2] = -(pa[a][2] * rho);
        o.po[a][3] = cr[0]; o.po[a][4] = cr[1]; o.po[a][5] = cr[2];
        cross(pi[a], q, o.kr[a]);
        o.kt[a][0] = -(pr[a][0] * rho); o.kt[a][1] = -(pr[a][1] * rho); o.kt[a][2] = -(pr[a][2] * rho);
    }
    if (p.hosted) {
        real hrm[9] = {p.hr[0], p.hr[3], p.hr[6], p.hr[1], p.hr[4], p.hr[7], p.hr[2], p.hr[5], p.hr[8]};
        for (int a = 0; a < 2; a++) {
            real pah[3], h[3];
            vm(pa[a], hrm, pah);
            cross(p.lever, pah, h);
            o.ph[a][0] = pa[a][0] * rho; o.ph[a][1] = pa[a][1] * rho; o.ph[a][2] = pa[a][2] * rho;
            o.ph[a][3] = h[0]; o.ph[a][4] = h[1]; o.ph[a][5] = h[2];
            o.kh[a][0] = pah[0] * rho; o.kh[a][1] = pah[1] * rho; o.kh[a][2] = pah[2] * rho;
        }
    }
    return 1;
}

__device__ void load_pt(const Tabs& T, int a, const int* pi, PtQ& p) {
    const real* pf = T.pf + (size_t)a * PF_N;
    for (int i = 0; i < 9; i++) p.ra[i] = pf[PF_RA + i];
    for (int i = 0; i < 3; i++) {
        p.f[i] = T.f[3 * a + i];
        p.ca[i] = pf[PF_CA + i];
    }
    p.hosted = pi[PI_HO] >= 0;
    if (p.hosted) {
        const real* h = T.fr + (size_t)pi[PI_HI] * FR_N;
        int hc = pi[PI_HCAM];
        const real* tc = T.wc + WC_TC + 3 * hc;
        for (int i = 0; i < 9; i++) p.hr[i] = h[FR_R + i];
        // ca = h.p + h.r tc (nalgebra: column combination)
        for (int i = 0; i < 3; i++) p.ca[i] = h[FR_P + i] + ((p.hr[i] * tc[0] + p.hr[3 + i] * tc[1]) + p.hr[6 + i] * tc[2]);
        for (int i = 0; i < 3; i++) p.lever[i] = p.f[2] * tc[i];
    }
}

// the deviation of the point from its linearization point and d dev[2] / d rho (points.rs pdev, pdev_j)
__device__ void pdev(const real* pf, const real* f, bool logr, real* dev, real* s) {
    const real* lin = pf + PF_LIN;
    dev[0] = f[0] - lin[0];
    dev[1] = f[1] - lin[1];
    dev[2] = f[2] - lin[2];
    *s = ((real)1.0);
    if (logr) {
        dev[2] = lin[2] * log(fmax(f[2], ((real)1e-6) * lin[2]) / lin[2]);
        *s = lin[2] / fmax(f[2], ((real)1e-6) * lin[2]);
    }
}

// Ldlt3 of qr.rs (ldlt_factor / ldlt_solve with n = 3) and the inverse, column by column (`inverse3`)
__device__ void ldlt3_inv(const real* hpp, real* mi) {
    // Ldlt3 (qr.rs ldlt_factor / ldlt_solve, n = 3) and its inverse
    real mat[9];
    int tr[3];
    for (int i = 0; i < 9; i++) mat[i] = hpp[i];
    {
        const int n = 3;
        real temp[3];
        for (int j = 0; j < n; j++) tr[j] = j;
        for (int k = 0; k < n; k++) {
            int big = k;
            real bv = fabs(mat[k * n + k]);
            for (int i = k + 1; i < n; i++) {
                real v = fabs(mat[i * n + i]);
                if (v > bv) {
                    bv = v;
                    big = i;
                }
            }
            tr[k] = big;
            if (k != big) {
                real tt;
                for (int j = 0; j < k; j++) { tt = mat[j * n + k]; mat[j * n + k] = mat[j * n + big]; mat[j * n + big] = tt; }
                for (int i = big + 1; i < n; i++) { tt = mat[k * n + i]; mat[k * n + i] = mat[big * n + i]; mat[big * n + i] = tt; }
                tt = mat[k * n + k]; mat[k * n + k] = mat[big * n + big]; mat[big * n + big] = tt;
                for (int i = k + 1; i < big; i++) { tt = mat[k * n + i]; mat[k * n + i] = mat[i * n + big]; mat[i * n + big] = tt; }
            }
            int rs = n - k - 1;
            if (k > 0) {
                real s = ((real)0.0);
                for (int j = 0; j < k; j++) {
                    temp[j] = mat[j * n + j] * mat[j * n + k];
                    s += mat[j * n + k] * temp[j];
                }
                mat[k * n + k] -= s;
                if (rs > 0) {
                    // (k < 4: one column at a time, axpy)
                    for (int j = 0; j < k; j++) {
                        real t = temp[j];
                        if (t != ((real)0.0))
                            for (int i = k + 1; i < n; i++) mat[k * n + i] += -t * mat[j * n + i];
                    }
                }
            }
            real akk = mat[k * n + k];
            bool valid = fabs(akk) > ((real)0.0);
            if (k == 0 && !valid) {
                for (int j = 0; j < n; j++) tr[j] = j;
                break;
            }
            if (rs > 0 && valid)
                for (int i = k + 1; i < n; i++) mat[k * n + i] /= akk;
        }
    }
    for (int c = 0; c < 3; c++) {
        real x[3] = {0, 0, 0};
        x[c] = ((real)1.0);
        const int n = 3;
        for (int k = 0; k < n; k++)
            if (tr[k] != k) { real tt = x[k]; x[k] = x[tr[k]]; x[tr[k]] = tt; }
        for (int i = 0; i < n; i++) {
            real t = x[i];
            if (t != ((real)0.0))
                for (int j = i + 1; j < n; j++) x[j] += -t * mat[i * n + j];
        }
        for (int i = 0; i < n; i++) {
            real d = mat[i * n + i];
            if (fabs(d) > PREC(2.2250738585072014e-308, 1.17549435082228751e-38)) x[i] /= d;
            else x[i] = ((real)0.0);
        }
        for (int i = n - 1; i >= 0; i--) {
            real s = ((real)0.0);
            for (int j = i + 1; j < n; j++) s += mat[i * n + j] * x[j];
            x[i] -= s;
        }
        for (int k = n - 1; k >= 0; k--)
            if (tr[k] != k) { real tt = x[k]; x[k] = x[tr[k]]; x[tr[k]] = tt; }
        for (int i = 0; i < 3; i++) mi[c * 3 + i] = x[i];
    }
}

// ---- `reduce`, one thread per point
__global__ void k_reduce(Tabs T, real* U, real* PO, real* LH, real* LG, real* HM, real* XCT, real* WZ, real* GY) {
    int a = blockIdx.x * blockDim.x + threadIdx.x;
    if (a >= T.np) return;
    const int* pi = T.pi + (size_t)a * PI_N;
    const int m = pi[PI_M], nl = pi[PI_NL], nq = m + nl, zo = pi[PI_ZO];
    const int kc = T.kc, nlc = T.nlc;
    real* u = U + pi[PI_UO];
    real* hm = HM + pi[PI_HMO];
    real* ch = LH + pi[PI_LHO];
    real* cg = LG + pi[PI_LGO];
    const int* grp = T.grp + 4 * pi[PI_GO0];
    const int ng = pi[PI_GO1] - pi[PI_GO0];
    for (int i = 0; i < 3 * nq; i++) u[i] = ((real)0.0);
    for (int i = 0; i < nq * m; i++) hm[i] = ((real)0.0);
    for (int i = 0; i < nl * nl; i++) ch[i] = ((real)0.0);
    for (int i = 0; i < nl; i++) cg[i] = ((real)0.0);
    real gm[16];
    real hpp[9] = {0};  // column-major
    real bp[3] = {0, 0, 0};
    real c0 = ((real)0.0);
    const real huber = T.wc[WC_HUBER];
    const real* pf = T.pf + (size_t)a * PF_N;
    PtQ p;
    load_pt(T, a, pi, p);
    if (m > 0) {
        real dev[3], s;
        pdev(pf, p.f, pi[PI_LOGR] != 0, dev, &s);
        real rp[16][3];
        const real* cdl = T.cdl + zo;
        for (int i = 0; i < m; i++) {
            const real* r = T.rp + 4 * (size_t)(zo + i);
            real e = (r[0] * dev[0] + r[1] * dev[1] + r[2] * dev[2]) + cdl[i] - r[3];
            rp[i][0] = r[0];
            rp[i][1] = r[1];
            rp[i][2] = r[2] * s;
            hm[i * nq + i] = ((real)1.0);
            gm[i] = e;
        }
        real t = ((real)0.0);
        for (int i = 0; i < m; i++) t += gm[i] * gm[i];
        c0 += ((real)0.5) * t;
        for (int c = 0; c < 3; c++) {
            for (int b = 0; b < 3; b++) {
                real t = ((real)0.0);
                for (int i = 0; i < m; i++) t += rp[i][b] * rp[i][c];
                hpp[c * 3 + b] += t;
            }
            real t = ((real)0.0);
            for (int i = 0; i < m; i++) {
                t += rp[i][c] * gm[i];
                u[c * nq + i] = rp[i][c];
            }
            bp[c] += t;
        }
    }
    const int* cal_col = T.wi;
    const int* cal_t = T.wi + 3;
    const int lh = pi[PI_HO];
    for (int o = pi[PI_RO0]; o < pi[PI_RO1]; o++) {
        const int* oi = T.oi + 3 * (size_t)o;
        const real* of = T.of + 3 * (size_t)o;
        int fi = oi[0], cam = oi[1], lo = oi[2];
        Obs ob;
        if (!model1(T, p, fi, cam, of[0], of[1], of[2], true, ob)) {
            c0 += hub(huber, ((real)10.0));
            continue;
        }
        Blks bl;
        bl.n = 0;
        bl.add(lo, 6, ob.po[0], ob.po[1]);
        if (lh >= 0) bl.add(lh, 6, ob.ph[0], ob.ph[1]);
        if (cal_col[cam] >= 0) bl.add(cal_col[cam], 3, ob.kr[0], ob.kr[1]);
        if (cal_t[cam] >= 0) bl.add(cal_t[cam], 3, ob.kt[0], ob.kt[1]);
        if (lh >= 0 && cal_t[pi[PI_HCAM]] >= 0) bl.add(cal_t[pi[PI_HCAM]], 3, ob.kh[0], ob.kh[1]);
        c0 += hub(huber, ob.n);
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) hpp[j * 3 + i] += ob.jf[0][i] * ob.jf[0][j] + ob.jf[1][i] * ob.jf[1][j];
        for (int i = 0; i < 3; i++) bp[i] += ob.jf[0][i] * ob.r[0] + ob.jf[1][i] * ob.r[1];
        for (int x = 0; x < bl.n; x++) {
            const Blk& bx = bl.b[x];
            int oa = bx.o, na = bx.n;
            for (int c = 0; c < 3; c++) {
                real* d = u + c * nq + m + oa;
                real fa = ob.jf[0][c], fb = ob.jf[1][c];
                for (int q = 0; q < na; q++) d[q] += bx.j[0][q] * fa + bx.j[1][q] * fb;
            }
            for (int q = 0; q < na; q++) cg[oa + q] += bx.j[0][q] * ob.r[0] + bx.j[1][q] * ob.r[1];
            for (int y = 0; y < bl.n; y++) {
                const Blk& by = bl.b[y];
                if (by.o > oa) continue;
                for (int b = 0; b < by.n; b++) {
                    real* d = ch + (by.o + b) * nl + oa;
                    real fa = by.j[0][b], fb = by.j[1][b];
                    for (int q = 0; q < na; q++) d[q] += bx.j[0][q] * fa + bx.j[1][q] * fb;
                }
            }
        }
    }
    const real lam = T.wc[WC_LAM];
    for (int c = 0; c < 3; c++) hpp[c * 4] += lam * hpp[c * 4] + PREC(1e-12, 1e-6);
    real mi[9];
    ldlt3_inv(hpp, mi);
    real* po = PO + (size_t)a * PO_N;
    for (int i = 0; i < 9; i++) po[PO_MINV + i] = mi[i];
    for (int i = 0; i < 3; i++) po[PO_BP + i] = bp[i];
    po[PO_C0] = c0;
    po[PO_SR] = sqrt(fmax(mi[8], ((real)0.0)));
    // the point eliminated. U Minv, column by column, is formed on the fly (um_c[i] = u0[i] m0c + u1[i] m1c + u2[i] m2c)
    const real* u0 = u;
    const real* u1 = u + nq;
    const real* u2 = u + 2 * nq;
    #define UM(c, i) (u0[i] * mi[(c) * 3 + 0] + u1[i] * mi[(c) * 3 + 1] + u2[i] * mi[(c) * 3 + 2])
    for (int j = 0; j < m; j++) {
        real a0 = u[j], a1 = u[nq + j], a2 = u[2 * nq + j];
        real* h = hm + j * nq;
        for (int i = j; i < nq; i++) h[i] -= UM(0, i) * a0 + UM(1, i) * a1 + UM(2, i) * a2;
        gm[j] -= UM(0, j) * bp[0] + UM(1, j) * bp[1] + UM(2, j) * bp[2];
    }
    for (int j = 0; j < nl; j++) {
        int q = m + j;
        real a0 = u[q], a1 = u[nq + q], a2 = u[2 * nq + q];
        real* h = ch + j * nl;
        for (int i = j; i < nl; i++) h[i] -= UM(0, m + i) * a0 + UM(1, m + i) * a1 + UM(2, m + i) * a2;
        cg[j] -= UM(0, q) * bp[0] + UM(1, q) * bp[1] + UM(2, q) * bp[2];
    }
    #undef UM
    if (m > 0) {
        const real* ct = T.ct + (size_t)kc * zo;
        for (int b = 0; b < m; b++) {
            GY[zo + b] = gm[b];
            real* xb = XCT + (size_t)(zo + b) * nlc;
            for (int g = 0; g < ng; g++) {
                const int* gg = grp + 4 * g;
                for (int q = 0; q < gg[2]; q++) xb[gg[1] + q] = hm[b * nq + m + gg[0] + q];
            }
            real* wb = WZ + (size_t)(zo + b) * kc;
            for (int c = 0; c < m; c++) {
                real s = c >= b ? hm[b * nq + c] : hm[c * nq + b];
                const real* cc = ct + (size_t)c * kc;
                if (c == 0)
                    for (int r = 0; r < kc; r++) wb[r] = s * cc[r];
                else
                    for (int r = 0; r < kc; r++) wb[r] += s * cc[r];
            }
        }
    }
}

// ---- `reduce`, one warp per point (the default). The same operations as the thread-per-point kernel, entry by
// entry in the same order: the observations' models in parallel (a lane per observation, in batches of 32, into
// shared memory), then their contributions observation after observation, the entries one observation touches
// spread over the lanes (they are distinct: each entry gets at most one term per observation), so every entry is
// summed in the CPU's order. The 3x3 part and the cost on lane 0, in order.
// (observations per batch and points (warps) per block: shared memory of a batch is about 600 bytes per observation,
// so that with 8 observations and 4 points a block takes 20 KB and three blocks fit on a multiprocessor)
#ifndef OB_BATCH
#define OB_BATCH 4
#endif
#define WPB 4
struct ObsSh {
    Blks bl;
    real jf[2][3];
    real r[2];
    real n;
    int ok;
};

__global__ void __launch_bounds__(32 * WPB) k_reduce_w(Tabs T, real* U, real* PO, real* LH, real* LG, real* HM, real* XCT, real* WZ, real* GY, int nqmax) {
    __shared__ ObsSh sh_all[WPB][OB_BATCH];
    extern __shared__ real dyn[];
    __shared__ real s_all[WPB][40];
    const int wq = threadIdx.x / 32;
    ObsSh* sh = sh_all[wq];
    real* s_hpp = s_all[wq];
    real* s_bp = s_hpp + 9;
    real* s_mi = s_bp + 3;
    real* s_gm = s_mi + 9;
    real& s_c0 = s_gm[16];
    const int a = blockIdx.x * WPB + wq;
    const int lane = threadIdx.x % 32;
    if (a >= T.np) return;
    const int* pi = T.pi + (size_t)a * PI_N;
    const int m = pi[PI_M], nl = pi[PI_NL], nq = m + nl, zo = pi[PI_ZO];
    const int kc = T.kc, nlc = T.nlc;
    real* u = U + pi[PI_UO];
    real* hm = HM + pi[PI_HMO];
    real* ch = LH + pi[PI_LHO];
    real* cg = LG + pi[PI_LGO];
    const int* grp = T.grp + 4 * pi[PI_GO0];
    const int ng = pi[PI_GO1] - pi[PI_GO0];
    for (int i = lane; i < 3 * nq; i += 32) u[i] = ((real)0.0);
    for (int i = lane; i < nq * m; i += 32) hm[i] = ((real)0.0);
    for (int i = lane; i < nl * nl; i += 32) ch[i] = ((real)0.0);
    for (int i = lane; i < nl; i += 32) cg[i] = ((real)0.0);
    const real huber = T.wc[WC_HUBER];
    const real* pf = T.pf + (size_t)a * PF_N;
    PtQ p;
    load_pt(T, a, pi, p);
    __syncwarp();
    if (lane == 0) {
        for (int i = 0; i < 9; i++) s_hpp[i] = ((real)0.0);
        s_bp[0] = s_bp[1] = s_bp[2] = ((real)0.0);
        s_c0 = ((real)0.0);
        if (m > 0) {
            real dev[3], s;
            pdev(pf, p.f, pi[PI_LOGR] != 0, dev, &s);
            real rp[16][3];
            const real* cdl = T.cdl + zo;
            for (int i = 0; i < m; i++) {
                const real* r = T.rp + 4 * (size_t)(zo + i);
                real e = (r[0] * dev[0] + r[1] * dev[1] + r[2] * dev[2]) + cdl[i] - r[3];
                rp[i][0] = r[0];
                rp[i][1] = r[1];
                rp[i][2] = r[2] * s;
                hm[i * nq + i] = ((real)1.0);
                s_gm[i] = e;
            }
            real t = ((real)0.0);
            for (int i = 0; i < m; i++) t += s_gm[i] * s_gm[i];
            s_c0 += ((real)0.5) * t;
            for (int c = 0; c < 3; c++) {
                for (int b = 0; b < 3; b++) {
                    real t = ((real)0.0);
                    for (int i = 0; i < m; i++) t += rp[i][b] * rp[i][c];
                    s_hpp[c * 3 + b] += t;
                }
                real t = ((real)0.0);
                for (int i = 0; i < m; i++) {
                    t += rp[i][c] * s_gm[i];
                    u[c * nq + i] = rp[i][c];
                }
                s_bp[c] += t;
            }
        }
    }
    __syncwarp();
    const int* cal_col = T.wi;
    const int* cal_t = T.wi + 3;
    const int lh = pi[PI_HO];
    const int ro0 = pi[PI_RO0], ro1 = pi[PI_RO1];
    for (int ob0 = ro0; ob0 < ro1; ob0 += OB_BATCH) {
        int nb = min(OB_BATCH, ro1 - ob0);
        if (lane < nb) {
            int o = ob0 + lane;
            const int* oi = T.oi + 3 * (size_t)o;
            const real* of = T.of + 3 * (size_t)o;
            int fi = oi[0], cam = oi[1], lo = oi[2];
            Obs ob;
            ObsSh& S = sh[lane];
            S.ok = model1(T, p, fi, cam, of[0], of[1], of[2], true, ob);
            if (S.ok) {
                Blks& bl = S.bl;
                bl.n = 0;
                bl.add(lo, 6, ob.po[0], ob.po[1]);
                if (lh >= 0) bl.add(lh, 6, ob.ph[0], ob.ph[1]);
                if (cal_col[cam] >= 0) bl.add(cal_col[cam], 3, ob.kr[0], ob.kr[1]);
                if (cal_t[cam] >= 0) bl.add(cal_t[cam], 3, ob.kt[0], ob.kt[1]);
                if (lh >= 0 && cal_t[pi[PI_HCAM]] >= 0) bl.add(cal_t[pi[PI_HCAM]], 3, ob.kh[0], ob.kh[1]);
                for (int x = 0; x < 2; x++)
                    for (int y = 0; y < 3; y++) S.jf[x][y] = ob.jf[x][y];
                S.r[0] = ob.r[0];
                S.r[1] = ob.r[1];
                S.n = ob.n;
            }
        }
        __syncwarp();
        if (lane == 0) {
            for (int l = 0; l < nb; l++) {
                const ObsSh& S = sh[l];
                if (!S.ok) {
                    s_c0 += hub(huber, ((real)10.0));
                    continue;
                }
                s_c0 += hub(huber, S.n);
                for (int i = 0; i < 3; i++)
                    for (int j = 0; j < 3; j++) s_hpp[j * 3 + i] += S.jf[0][i] * S.jf[0][j] + S.jf[1][i] * S.jf[1][j];
                for (int i = 0; i < 3; i++) s_bp[i] += S.jf[0][i] * S.r[0] + S.jf[1][i] * S.r[1];
            }
        }
        for (int l = 0; l < nb; l++) {
            const ObsSh& S = sh[l];
            if (!S.ok) continue;
            const Blks& bl = S.bl;
            for (int x = 0; x < bl.n; x++) {
                const Blk& bx = bl.b[x];
                const int oa = bx.o, na = bx.n;
                for (int e = lane; e < 4 * na; e += 32) {
                    int c = e / na, q = e % na;
                    if (c < 3) u[c * nq + m + oa + q] += bx.j[0][q] * S.jf[0][c] + bx.j[1][q] * S.jf[1][c];
                    else cg[oa + q] += bx.j[0][q] * S.r[0] + bx.j[1][q] * S.r[1];
                }
                for (int y = 0; y < bl.n; y++) {
                    const Blk& by = bl.b[y];
                    if (by.o > oa) continue;
                    for (int e = lane; e < by.n * na; e += 32) {
                        int b = e / na, q = e % na;
                        ch[(by.o + b) * nl + oa + q] += bx.j[0][q] * by.j[0][b] + bx.j[1][q] * by.j[1][b];
                    }
                }
            }
            __syncwarp();
        }
        __syncwarp();
    }
    if (lane == 0) {
        const real lam = T.wc[WC_LAM];
        for (int c = 0; c < 3; c++) s_hpp[c * 4] += lam * s_hpp[c * 4] + PREC(1e-12, 1e-6);
        real mi[9];
        ldlt3_inv(s_hpp, mi);
        for (int i = 0; i < 9; i++) s_mi[i] = mi[i];
        real* po = PO + (size_t)a * PO_N;
        for (int i = 0; i < 9; i++) po[PO_MINV + i] = mi[i];
        for (int i = 0; i < 3; i++) po[PO_BP + i] = s_bp[i];
        po[PO_C0] = s_c0;
        po[PO_SR] = sqrt(fmax(mi[8], ((real)0.0)));
    }
    __syncwarp();
    const real* mi = s_mi;
    const real bp0 = s_bp[0], bp1 = s_bp[1], bp2 = s_bp[2];
    // U Minv (`um` of the CPU, the same expression), in shared memory
    real* um = dyn + (size_t)wq * 3 * nqmax;
    for (int e = lane; e < 3 * nq; e += 32) {
        int c = e / nq, i = e % nq;
        um[e] = u[i] * mi[c * 3 + 0] + u[nq + i] * mi[c * 3 + 1] + u[2 * nq + i] * mi[c * 3 + 2];
    }
    __syncwarp();
    #define UM(c, i) (um[(c) * nq + (i)])
    // the markers' columns (entries over the lanes), then their gradient (lane j)
    for (int j = 0; j < m; j++) {
        real a0 = u[j], a1 = u[nq + j], a2 = u[2 * nq + j];
        real* h = hm + j * nq;
        for (int i = j + lane; i < nq; i += 32) h[i] -= UM(0, i) * a0 + UM(1, i) * a1 + UM(2, i) * a2;
    }
    if (lane < m) s_gm[lane] -= UM(0, lane) * bp0 + UM(1, lane) * bp1 + UM(2, lane) * bp2;
    // the local columns: the lower triangle, entries over the lanes
    for (int j = 0; j < nl; j++) {
        int q = m + j;
        real a0 = u[q], a1 = u[nq + q], a2 = u[2 * nq + q];
        real* h = ch + j * nl;
        for (int i = j + lane; i < nl; i += 32) h[i] -= UM(0, m + i) * a0 + UM(1, m + i) * a1 + UM(2, m + i) * a2;
    }
    for (int j = lane; j < nl; j += 32) {
        int q = m + j;
        cg[j] -= UM(0, q) * bp0 + UM(1, q) * bp1 + UM(2, q) * bp2;
    }
    #undef UM
    __syncwarp();
    if (m > 0) {
        const real* ct = T.ct + (size_t)kc * zo;
        for (int b = 0; b < m; b++) {
            if (lane == 0) GY[zo + b] = s_gm[b];
            real* xb = XCT + (size_t)(zo + b) * nlc;
            for (int g = 0; g < ng; g++) {
                const int* gg = grp + 4 * g;
                for (int q = lane; q < gg[2]; q += 32) xb[gg[1] + q] = hm[b * nq + m + gg[0] + q];
            }
            real* wb = WZ + (size_t)(zo + b) * kc;
            for (int r = lane; r < kc; r += 32) {
                real v = ((real)0.0);
                for (int c = 0; c < m; c++) {
                    real s = c >= b ? hm[b * nq + c] : hm[c * nq + b];
                    if (c == 0) v = s * ct[(size_t)c * kc + r];
                    else v += s * ct[(size_t)c * kc + r];
                }
                wb[r] = v;
            }
        }
    }
}

// ---- the cost, one warp per point: the observations' norms in parallel, summed on lane 0 in order
__global__ void __launch_bounds__(32 * WPB) k_cost_w(Tabs T, real* C0) {
    __shared__ real sn_all[WPB][32];
    __shared__ int sok_all[WPB][32];
    const int wq = threadIdx.x / 32;
    real* sn = sn_all[wq];
    int* sok = sok_all[wq];
    const int a = blockIdx.x * WPB + wq;
    const int lane = threadIdx.x % 32;
    if (a >= T.np) return;
    const int* pi = T.pi + (size_t)a * PI_N;
    const int m = pi[PI_M], zo = pi[PI_ZO];
    const real* pf = T.pf + (size_t)a * PF_N;
    const real huber = T.wc[WC_HUBER];
    PtQ p;
    load_pt(T, a, pi, p);
    real s = ((real)0.0);
    if (lane == 0 && m > 0) {
        real dev[3], sj;
        pdev(pf, p.f, pi[PI_LOGR] != 0, dev, &sj);
        real t = ((real)0.0);
        for (int i = 0; i < m; i++) {
            const real* r = T.rp + 4 * (size_t)(zo + i);
            real e = (r[0] * dev[0] + r[1] * dev[1] + r[2] * dev[2]) + T.cdl[zo + i] - r[3];
            t += e * e;
        }
        s += ((real)0.5) * t;
    }
    const int ro0 = pi[PI_RO0], ro1 = pi[PI_RO1];
    for (int ob0 = ro0; ob0 < ro1; ob0 += 32) {
        int nb = min(32, ro1 - ob0);
        if (lane < nb) {
            const int* oi = T.oi + 3 * (size_t)(ob0 + lane);
            const real* of = T.of + 3 * (size_t)(ob0 + lane);
            Obs ob;
            sok[lane] = model1(T, p, oi[0], oi[1], of[0], of[1], of[2], false, ob);
            sn[lane] = ob.n;
        }
        __syncwarp();
        if (lane == 0)
            for (int l = 0; l < nb; l++) s += hub(huber, sok[l] ? sn[l] : ((real)10.0));
        __syncwarp();
    }
    if (lane == 0) C0[a] = s;
}

// ---- the class sums to the compact columns with a map per class (cmap[c * nlc + i]: local column, -1: none)
__global__ void k_class_scatter_m(int ncls, int nlc, const int* cmap, const int* cls, const int* PI, const real* CH, const real* CG, const int* cho, real* HL,
                                  real* GL) {
    int e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e >= nlc * nlc + nlc) return;
    bool grad = e >= nlc * nlc;
    int i, j;
    if (grad) {
        i = e - nlc * nlc;
        j = i;
    } else {
        j = e / nlc;
        i = e % nlc;
        if (i < j) {
            HL[e] = ((real)0.0);
            return;
        }
    }
    real s = ((real)0.0);
    for (int c = 0; c < ncls; c++) {
        int li = cmap[c * nlc + i], lj = cmap[c * nlc + j];
        if (li < 0 || lj < 0) continue;
        if (grad) s += CG[cho[2 * c + 1] + li];
        else s += CH[cho[2 * c] + lj * PI[(size_t)cls[2 * c] * PI_N + PI_NL] + li];
    }
    if (grad) GL[i] = s;
    else HL[e] = s;
}

// ---- the class sums: one block per class, threads over the entries of its nl x nl lower triangle and gradient;
// the points of the class (consecutive in the order of the solve) summed in order
__global__ void k_class_sum(int ncls, const int* cls, const int* PI, const real* LH, const real* LG, real* CH, real* CG, const int* cho) {
    int c = blockIdx.x;
    if (c >= ncls) return;
    int p0 = cls[2 * c], p1 = cls[2 * c + 1];
    const int* pi0 = PI + (size_t)p0 * PI_N;
    int nl = pi0[PI_NL];
    real* out = CH + cho[2 * c];
    real* og = CG + cho[2 * c + 1];
    // (blocks along y: chunks of the entries)
    for (int e = blockIdx.y * blockDim.x + threadIdx.x; e < nl * nl + nl; e += blockDim.x * gridDim.y) {
        real s = ((real)0.0);
        if (e < nl * nl) {
            int j = e / nl, i = e % nl;
            if (i < j) continue;
            for (int a = p0; a < p1; a++) s += LH[PI[(size_t)a * PI_N + PI_LHO] + e];
            out[e] = s;
        } else {
            int i = e - nl * nl;
            for (int a = p0; a < p1; a++) s += LG[PI[(size_t)a * PI_N + PI_LGO] + i];
            og[i] = s;
        }
    }
}

// ---- the classes to the compact local columns (lower triangle hl[j * nlc + i], i >= j; gradient gl), classes in
// order. Thread per entry (j, i) of the square (the upper part is left zero), plus nlc threads for the gradient.
__global__ void k_class_scatter(int ncls, int nlc, const int* cls, const int* PI, const int* GRP, const real* CH, const real* CG, const int* cho, real* HL,
                                real* GL) {
    int e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e >= nlc * nlc + nlc) return;
    bool grad = e >= nlc * nlc;
    int i, j;
    if (grad) {
        i = e - nlc * nlc;
        j = i;
    } else {
        j = e / nlc;
        i = e % nlc;
        if (i < j) {
            HL[e] = ((real)0.0);
            return;
        }
    }
    real s = ((real)0.0);
    for (int c = 0; c < ncls; c++) {
        const int* pi0 = PI + (size_t)cls[2 * c] * PI_N;
        int nl = pi0[PI_NL];
        const int* g = GRP + 4 * pi0[PI_GO0];
        int ng = pi0[PI_GO1] - pi0[PI_GO0];
        int li = -1, lj = -1;
        for (int x = 0; x < ng; x++) {
            const int* gg = g + 4 * x;
            if (i >= gg[1] && i < gg[1] + gg[2]) li = gg[0] + i - gg[1];
            if (j >= gg[1] && j < gg[1] + gg[2]) lj = gg[0] + j - gg[1];
        }
        if (li < 0 || lj < 0) continue;
        if (grad) s += CG[cho[2 * c + 1] + li];
        else s += CH[cho[2 * c] + lj * nl + li];
    }
    if (grad) GL[i] = s;
    else HL[e] = s;
}

// ---- the cost of every point at the present estimates (linearize.rs `cost`: the residual as `reduce` computes it)
__global__ void k_cost(Tabs T, real* C0) {
    int a = blockIdx.x * blockDim.x + threadIdx.x;
    if (a >= T.np) return;
    const int* pi = T.pi + (size_t)a * PI_N;
    const int m = pi[PI_M], zo = pi[PI_ZO];
    const real* pf = T.pf + (size_t)a * PF_N;
    const real huber = T.wc[WC_HUBER];
    PtQ p;
    load_pt(T, a, pi, p);
    real s = ((real)0.0);
    if (m > 0) {
        real dev[3], sj;
        pdev(pf, p.f, pi[PI_LOGR] != 0, dev, &sj);
        real t = ((real)0.0);
        for (int i = 0; i < m; i++) {
            const real* r = T.rp + 4 * (size_t)(zo + i);
            real e = (r[0] * dev[0] + r[1] * dev[1] + r[2] * dev[2]) + T.cdl[zo + i] - r[3];
            t += e * e;
        }
        s += ((real)0.5) * t;
    }
    for (int o = pi[PI_RO0]; o < pi[PI_RO1]; o++) {
        const int* oi = T.oi + 3 * (size_t)o;
        const real* of = T.of + 3 * (size_t)o;
        Obs ob;
        if (!model1(T, p, oi[0], oi[1], of[0], of[1], of[2], false, ob)) s += hub(huber, ((real)10.0));
        else s += hub(huber, ob.n);
    }
    C0[a] = s;
}

// ---- the points follow a step of the frames: dp = -Minv (bp + U' dq), dq = [C dx | dx of the local columns]
__global__ void k_points_step(int np, const int* PI, const int* GRP, const real* U, const real* PO, const real* cdx, const real* ds, real rho_min,
                              real rho_max, real* F) {
    int a = blockIdx.x * blockDim.x + threadIdx.x;
    if (a >= np) return;
    const int* pi = PI + (size_t)a * PI_N;
    int m = pi[PI_M], nq = m + pi[PI_NL], zo = pi[PI_ZO];
    const real* u = U + pi[PI_UO];
    real ud[3];
    for (int c = 0; c < 3; c++) {
        const real* uc = u + c * nq;
        real t = ((real)0.0);
        for (int i = 0; i < m; i++) t += uc[i] * cdx[zo + i];
        for (int g = pi[PI_GO0]; g < pi[PI_GO1]; g++) {
            const int* gg = GRP + 4 * g;
            for (int q = 0; q < gg[2]; q++) t += uc[m + gg[0] + q] * ds[gg[3] + q];
        }
        ud[c] = t;
    }
    const real* po = PO + (size_t)a * PO_N;
    real v[3] = {po[PO_BP] + ud[0], po[PO_BP + 1] + ud[1], po[PO_BP + 2] + ud[2]};
    for (int i = 0; i < 3; i++) {
        real mv = (po[PO_MINV + i] * v[0] + po[PO_MINV + 3 + i] * v[1]) + po[PO_MINV + 6 + i] * v[2];
        F[3 * a + i] -= mv;
    }
    F[3 * a + 2] = fmax(rho_min, fmin(rho_max, F[3 * a + 2]));
}

// ---- C (m x n) = A B' for a long inner dimension (A m x K, B n x K, column-major): split over K (chunks of TK),
// each split a 32 x 32 tile per block into a partial; the partials summed in order (deterministic; cuBLAS's syrkx
// used 4 blocks for 70 x 70 x 1600 and took 2.8 ms)
#define TT 32
#define TKS 16
__global__ void __launch_bounds__(256) k_tall_nt_part(int m, int n, int K, int tk, int lower, const real* A, int lda, const real* B, int ldb, real* P) {
    __shared__ real As[TKS][TT], Bs[TKS][TT];
    int i0 = blockIdx.x * TT, j0 = blockIdx.y * TT, sp = blockIdx.z;
    if (lower && j0 > i0 + TT - 1) return;  // (a tile above the diagonal: not wanted)
    int k0 = sp * tk, k1 = min(K, k0 + tk);
    int t = threadIdx.x, tx = t % 16, ty = t / 16;  // outputs rows tx + 16 a, columns ty + 16 b
    real acc[2][2] = {{((real)0.0), ((real)0.0)}, {((real)0.0), ((real)0.0)}};
    for (int kb = k0; kb < k1; kb += TKS) {
        for (int e = t; e < TKS * TT; e += 256) {
            int kk = e / TT, r = e % TT;
            int k = kb + kk;
            As[kk][r] = (k < k1 && i0 + r < m) ? A[(size_t)k * lda + i0 + r] : ((real)0.0);
            Bs[kk][r] = (k < k1 && j0 + r < n) ? B[(size_t)k * ldb + j0 + r] : ((real)0.0);
        }
        __syncthreads();
        int kn = min(TKS, k1 - kb);
        for (int kk = 0; kk < kn; kk++) {
            real av[2], bv[2];
            for (int x = 0; x < 2; x++) av[x] = As[kk][tx + 16 * x];
            for (int y = 0; y < 2; y++) bv[y] = Bs[kk][ty + 16 * y];
            for (int x = 0; x < 2; x++)
                for (int y = 0; y < 2; y++) acc[x][y] += av[x] * bv[y];
        }
        __syncthreads();
    }
    for (int x = 0; x < 2; x++)
        for (int y = 0; y < 2; y++) {
            int i = i0 + tx + 16 * x, j = j0 + ty + 16 * y;
            if (i < m && j < n) P[((size_t)sp * n + j) * m + i] = acc[x][y];
        }
}
__global__ void k_tall_sum(int m, int n, int ns, const real* P, real* C, int ldc) {
    int e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e >= m * n) return;
    int i = e % m, j = e / m;
    real s = ((real)0.0);
    for (int sp = 0; sp < ns; sp++) s += P[((size_t)sp * n + j) * m + i];
    C[(size_t)j * ldc + i] = s;
}

// ---- `mat::dot` of the CPU, operation by operation: with AVX2 + FMA and n >= 32 sixteen running sums with fused
// multiply-add (`dot_fma`), otherwise four running sums (`dot_scalar`)
__device__ real dot_cpu(const real* a, const real* b, int n, int simd) {
    if (simd && n >= 32) {
        real s[16];
        for (int l = 0; l < 16; l++) s[l] = ((real)0.0);
        int i = 0;
        for (; i + 16 <= n; i += 16)
            for (int l = 0; l < 16; l++) s[l] = fma(a[i + l], b[i + l], s[l]);
        for (; i + 4 <= n; i += 4)
            for (int l = 0; l < 4; l++) s[l] = fma(a[i + l], b[i + l], s[l]);
        real v[4];
        for (int l = 0; l < 4; l++) v[l] = (s[l] + s[4 + l]) + (s[8 + l] + s[12 + l]);
        real t = (v[0] + v[1]) + (v[2] + v[3]);
        for (; i < n; i++) t += a[i] * b[i];
        return t;
    }
    real s0 = ((real)0.0), s1 = ((real)0.0), s2 = ((real)0.0), s3 = ((real)0.0);
    int i = 0;
    for (; i + 4 <= n; i += 4) {
        s0 += a[i] * b[i];
        s1 += a[i + 1] * b[i + 1];
        s2 += a[i + 2] * b[i + 2];
        s3 += a[i + 3] * b[i + 3];
    }
    real t = (s0 + s1) + (s2 + s3);
    for (; i < n; i++) t += a[i] * b[i];
    return t;
}
// y (n) = A' x, A m x n (lda): `kern::gemv_t`, one thread per entry of y
__global__ void k_gemv_t_cpu(int m, int n, const real* A, int lda, const real* x, real* y, int simd) {
    int j = blockIdx.x * blockDim.x + threadIdx.x;
    if (j < n) y[j] = dot_cpu(A + (size_t)j * lda, x, m, simd);
}
// y (m) = A x, A m x n: `kern::gemv_add` on y = 0 (columns in order, those with x[j] = 0 skipped)
__global__ void k_gemv_cpu(int m, int n, const real* A, int lda, const real* x, real* y) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= m) return;
    real t = ((real)0.0);
    for (int j = 0; j < n; j++)
        if (x[j] != ((real)0.0)) t += x[j] * A[(size_t)j * lda + i];
    y[i] = t;
}

// y (m) = A x, A m x n (lda): 32 entries of y per block, 32 lanes over the columns of A, summed in shared memory
// (another summation order than the CPU's)
__global__ void __launch_bounds__(1024) k_gemv_par(int m, int n, const real* A, int lda, const real* x, real* y) {
    __shared__ real part[32][33];
    int li = threadIdx.x & 31, lj = threadIdx.x >> 5;
    int i = blockIdx.x * 32 + li;
    real t = ((real)0.0);
    if (i < m)
        for (int j = lj; j < n; j += 32) t += x[j] * A[(size_t)j * lda + i];
    part[lj][li] = t;
    __syncthreads();
    if (lj == 0 && i < m) {
        real s = ((real)0.0);
        for (int q = 0; q < 32; q++) s += part[q][li];
        y[i] = s;
    }
}
extern "C" int gp_gemv_par(int m, int n, const real* A, int lda, const real* x, real* y, void* s) {
    if (m == 0) return 0;
    k_gemv_par<<<(m + 31) / 32, 1024, 0, (cudaStream_t)s>>>(m, n, A, lda, x, y);
    return cudaGetLastError();
}

// ---- host entry points (all asynchronous on stream s)
extern "C" int gp_gemv_t_cpu(int m, int n, const real* A, int lda, const real* x, real* y, int simd, void* s) {
    if (n == 0) return 0;
    k_gemv_t_cpu<<<(n + 15) / 16, 16, 0, (cudaStream_t)s>>>(m, n, A, lda, x, y, simd);
    return cudaGetLastError();
}
extern "C" int gp_gemv_cpu(int m, int n, const real* A, int lda, const real* x, real* y, void* s) {
    if (m == 0) return 0;
    k_gemv_cpu<<<(m + 7) / 8, 8, 0, (cudaStream_t)s>>>(m, n, A, lda, x, y);
    return cudaGetLastError();
}
extern "C" {

struct GpTabs {
    int np, kc, nlc, nf;
    const int* pi;
    const real* pf;
    const real* f;
    const real* rp;
    const int* grp;
    const int* oi;
    const real* of;
    const real* fr;
    const real* wc;
    const int* wi;
    const real* ct;
    const real* cdl;
};

static Tabs tabs(const GpTabs* t) {
    Tabs T;
    T.np = t->np; T.kc = t->kc; T.nlc = t->nlc; T.nf = t->nf;
    T.pi = t->pi; T.pf = t->pf; T.f = t->f; T.rp = t->rp; T.grp = t->grp; T.oi = t->oi; T.of = t->of;
    T.fr = t->fr; T.wc = t->wc; T.wi = t->wi; T.ct = t->ct; T.cdl = t->cdl;
    return T;
}

int gp_est_reduce(const GpTabs* t, real* U, real* PO, real* LH, real* LG, real* HM, real* XCT, real* WZ, real* GY, int nqmax, void* s) {
    if (t->np == 0) return 0;
    static int thread = -1;
    if (thread < 0) {
        const char* v = getenv("GPUREDUCE");
        thread = v && v[0] == 't';
    }
    if (thread) k_reduce<<<(t->np + 63) / 64, 64, 0, (cudaStream_t)s>>>(tabs(t), U, PO, LH, LG, HM, XCT, WZ, GY);
    else {
        // (U Minv in dynamic shared memory: 3 nqmax doubles per point; above what a block can have, the
        // thread-per-point kernel, which keeps it in registers per entry)
        size_t sm = sizeof(real) * WPB * 3 * nqmax;
        if (sm > 48 * 1024) k_reduce<<<(t->np + 63) / 64, 64, 0, (cudaStream_t)s>>>(tabs(t), U, PO, LH, LG, HM, XCT, WZ, GY);
        else k_reduce_w<<<(t->np + WPB - 1) / WPB, 32 * WPB, sm, (cudaStream_t)s>>>(tabs(t), U, PO, LH, LG, HM, XCT, WZ, GY, nqmax);
    }
    return cudaGetLastError();
}

int gp_est_class(int ncls, int nlc, const int* cls, const int* PI, const int* GRP, const real* LH, const real* LG, real* CH, real* CG, const int* cho, real* HL,
                 real* GL, const int* cmap, int nlmax, void* s) {
    if (ncls == 0 || nlc == 0) return 0;
    dim3 gs(ncls, (nlmax * nlmax + nlmax + 127) / 128);
    k_class_sum<<<gs, 128, 0, (cudaStream_t)s>>>(ncls, cls, PI, LH, LG, CH, CG, cho);
    int n = nlc * nlc + nlc;
    if (cmap) k_class_scatter_m<<<(n + 127) / 128, 128, 0, (cudaStream_t)s>>>(ncls, nlc, cmap, cls, PI, CH, CG, cho, HL, GL);
    else k_class_scatter<<<(n + 127) / 128, 128, 0, (cudaStream_t)s>>>(ncls, nlc, cls, PI, GRP, CH, CG, cho, HL, GL);
    return cudaGetLastError();
}

// C (m x n, ldc) = A B' (A m x K, B n x K): `P` holds ns = ceil(K / tk) partials of m x n
int gp_tall_nt(int m, int n, int K, int tk, int lower, const real* A, int lda, const real* B, int ldb, real* C, int ldc, real* P, void* s) {
    if (m == 0 || n == 0) return 0;
    int ns = (K + tk - 1) / tk;
    if (ns == 0) {
        cudaMemsetAsync(C, 0, sizeof(real) * (size_t)ldc * n, (cudaStream_t)s);
        return cudaGetLastError();
    }
    dim3 gs((m + TT - 1) / TT, (n + TT - 1) / TT, ns);
    k_tall_nt_part<<<gs, 256, 0, (cudaStream_t)s>>>(m, n, K, tk, lower, A, lda, B, ldb, P);
    k_tall_sum<<<(m * n + 127) / 128, 128, 0, (cudaStream_t)s>>>(m, n, ns, P, C, ldc);
    return cudaGetLastError();
}

int gp_est_cost(const GpTabs* t, real* C0, void* s) {
    if (t->np == 0) return 0;
    k_cost_w<<<(t->np + WPB - 1) / WPB, 32 * WPB, 0, (cudaStream_t)s>>>(tabs(t), C0);
    return cudaGetLastError();
}

int gp_est_points_step(int np, const int* PI, const int* GRP, const real* U, const real* PO, const real* cdx, const real* ds, real rho_min, real rho_max,
                       real* F, void* s) {
    if (np == 0) return 0;
    k_points_step<<<(np + 7) / 8, 8, 0, (cudaStream_t)s>>>(np, PI, GRP, U, PO, cdx, ds, rho_min, rho_max, F);
    return cudaGetLastError();
}

// ---- cuBLAS / cuSOLVER handles and the dense operations
int gp_blas_create(void** h, void* s) {
    cublasHandle_t b;
    if (cublasCreate(&b) != CUBLAS_STATUS_SUCCESS) return 1001;
    cublasSetStream(b, (cudaStream_t)s);
    // results must not depend on the run: no atomics in the reductions
    cublasSetAtomicsMode(b, CUBLAS_ATOMICS_NOT_ALLOWED);
    *h = b;
    return 0;
}
int gp_blas_destroy(void* h) { return cublasDestroy((cublasHandle_t)h) == CUBLAS_STATUS_SUCCESS ? 0 : 1001; }

// C (m x n, col-major, ldc) = alpha A B' + beta C, A m x k (lda), B n x k (ldb)
int gp_dgemm_nt(void* h, int m, int n, int k, real alpha, const real* A, int lda, const real* B, int ldb, real beta, real* C, int ldc) {
    if (m == 0 || n == 0) return 0;
    return RL_GEMM((cublasHandle_t)h, CUBLAS_OP_N, CUBLAS_OP_T, m, n, k, &alpha, A, lda, B, ldb, &beta, C, ldc) == CUBLAS_STATUS_SUCCESS ? 0 : 1002;
}
// C (m x n) = alpha A' B + beta C, A k x m (lda), B k x n (ldb)
int gp_dgemm_tn(void* h, int m, int n, int k, real alpha, const real* A, int lda, const real* B, int ldb, real beta, real* C, int ldc) {
    if (m == 0 || n == 0) return 0;
    return RL_GEMM((cublasHandle_t)h, CUBLAS_OP_T, CUBLAS_OP_N, m, n, k, &alpha, A, lda, B, ldb, &beta, C, ldc) == CUBLAS_STATUS_SUCCESS ? 0 : 1002;
}
// C (m x n) = alpha A B + beta C
int gp_dgemm_nn(void* h, int m, int n, int k, real alpha, const real* A, int lda, const real* B, int ldb, real beta, real* C, int ldc) {
    if (m == 0 || n == 0) return 0;
    return RL_GEMM((cublasHandle_t)h, CUBLAS_OP_N, CUBLAS_OP_N, m, n, k, &alpha, A, lda, B, ldb, &beta, C, ldc) == CUBLAS_STATUS_SUCCESS ? 0 : 1002;
}
// lower triangle of C (n x n) = alpha A B' + beta C, A, B n x k
int gp_dsyrkx_lower(void* h, int n, int k, real alpha, const real* A, int lda, const real* B, int ldb, real beta, real* C, int ldc) {
    if (n == 0) return 0;
    return RL_SYRKX((cublasHandle_t)h, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N, n, k, &alpha, A, lda, B, ldb, &beta, C, ldc) == CUBLAS_STATUS_SUCCESS ? 0 : 1003;
}
// y (m) = alpha A x + beta y (trans = 0) or y (n) = alpha A' x + beta y (trans = 1), A m x n
int gp_dgemv(void* h, int trans, int m, int n, real alpha, const real* A, int lda, const real* x, real beta, real* y) {
    if (m == 0 || n == 0) return 0;
    return RL_GEMV((cublasHandle_t)h, trans ? CUBLAS_OP_T : CUBLAS_OP_N, m, n, &alpha, A, lda, x, 1, &beta, y, 1) == CUBLAS_STATUS_SUCCESS ? 0 : 1004;
}

int gp_solver_create(void** h, void* s) {
    cusolverDnHandle_t c;
    if (cusolverDnCreate(&c) != CUSOLVER_STATUS_SUCCESS) return 1011;
    cusolverDnSetStream(c, (cudaStream_t)s);
    *h = c;
    return 0;
}
int gp_solver_destroy(void* h) { return cusolverDnDestroy((cusolverDnHandle_t)h) == CUSOLVER_STATUS_SUCCESS ? 0 : 1011; }
// workspace (doubles) of the Cholesky factorization of an n x n matrix
int gp_potrf_ws(void* h, int n, real* A, int lda, int* lwork) {
    return RL_POTRF_WS((cusolverDnHandle_t)h, CUBLAS_FILL_MODE_LOWER, n, A, lda, lwork) == CUSOLVER_STATUS_SUCCESS ? 0 : 1012;
}
// A = L L' (lower), then B = A^-1 B (nrhs columns); info on the device
int gp_potrf_solve(void* h, int n, real* A, int lda, real* ws, int lwork, real* B, int ldb, int nrhs, int* info) {
    if (RL_POTRF((cusolverDnHandle_t)h, CUBLAS_FILL_MODE_LOWER, n, A, lda, ws, lwork, info) != CUSOLVER_STATUS_SUCCESS) return 1013;
    if (RL_POTRS((cusolverDnHandle_t)h, CUBLAS_FILL_MODE_LOWER, n, nrhs, A, lda, B, ldb, info) != CUSOLVER_STATUS_SUCCESS) return 1014;
    return 0;
}
// QR of an m x n matrix (Householder, LAPACK convention): R in the upper triangle
int gp_geqrf_ws(void* h, int m, int n, real* A, int lda, int* lwork) {
    return RL_GEQRF_WS((cusolverDnHandle_t)h, m, n, A, lda, lwork) == CUSOLVER_STATUS_SUCCESS ? 0 : 1015;
}
int gp_geqrf(void* h, int m, int n, real* A, int lda, real* tau, real* ws, int lwork, int* info) {
    return RL_GEQRF((cusolverDnHandle_t)h, m, n, A, lda, tau, ws, lwork, info) == CUSOLVER_STATUS_SUCCESS ? 0 : 1016;
}
}
