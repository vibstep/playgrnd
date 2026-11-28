// Kernels of the photometric front end (srif core/src/photo): image conversion and pyramid, candidate pixels
// (cell_best), templates, linearization of a patch, alignment, the epipolar searches (trace of a point of unknown
// depth, stereo match of a new point) and the corner test of a new point.
//
// Every function reproduces the operations of the Rust code in the same order and precision, so that the results
// are the same bits (unit tests gpu/tests/photo.rs):
//  - images, samples, templates, gradients of cell_best: single precision, no fused multiply-add (-fmad=false);
//    sample positions in double, as Img::samp / sample_avx2;
//  - sums of a linearization: simd = 1 as lin_sums_avx2 (four running sums per quantity, sample k into sum k mod 4,
//    fused multiply-add for the second moments, the four sums added as (s0 + s1) + (s2 + s3), then the samples
//    behind the last multiple of four added one by one with separate multiply and add); simd = 0 as the scalar form
//    of linearize_in (sequential sums, two passes);
//  - eig2: Eigen's SelfAdjointEigenSolver<Matrix2d> operation by operation, as align.rs;
//  - the median of cell_best: the value that std::nth_element leaves at n/2 (a radix selection on the bits of the
//    non-negative floats; the order of the values does not matter).
// The camera models are not here: the places of the searches, predictions and warps come from the host.
#include <cuda_runtime.h>
#include <stdint.h>
#include "real.h"

#define PH_NMAX 64   // samples of a pattern (2R+1)^2: R <= 3
#define PH_LMAX 6    // pyramid levels
#define PH_NW 8      // warps of a block
#define PH_PMAX 208  // places of a search (200 at most, +1: the prediction of a trace)
#define FULL 0xffffffffu

struct PhImg {
    float* d;
    int w, h;
};

struct PhPar {
    PhImg py[2][PH_LMAX];  // pyramids of the newest frame, per camera
    float* tmpl;           // template store: slot s, level l at tmpl + (s * npyr + l) * n
    int* tval;             // level l of slot s exists: tval[s * npyr + l]
    int npyr;              // levels of a pyramid (PHLEV + 1), also levels of a template
    int r, n;              // pattern radius, samples
    int simd;              // sums as lin_sums_avx2 (1) or as the scalar form (0)
    int sml;               // PHSML
    int nslot;
    real floor_g;        // PHFLOOR
    real su, sz, corn;   // PHSU, PHSZ, PHCORN
};

// a job: modes 0 alignment from p; 1 trace (search of the places for the best score, then alignment); 2 stereo
// search of the places, then alignment at level 0 from the best one; 3 new point: template of slot `slot` from camera
// `scam` at p, corner test (flags & 1), then (flags & 2) the search and alignment of mode 2 in camera `cam`
struct PhJob {
    real a[4];  // warp of the pattern, row major
    real p[2];  // start (prediction), or the pixel of a new point
    real thr;   // score threshold (above it the coarser levels are averaged in: PHSML)
    int slot, cam, lev, mode;
    int np, p0;   // places of the search: places[p0 .. p0 + np]
    int scam, flags;
};
struct PhRes {
    real p[2];   // aligned position (level 0)
    real st[2];  // start of the alignment: prediction after the trace, best place of a stereo search
    real h[4];   // AlignOut.h, row major
    real zncc, rms;
    int ok;        // the alignment gave a result
    int srch;      // trace: 1 moved to the best place, 0 not; stereo: 0 match, 1 none, 2 ambiguous; -1 no search
    int tcode;     // mode 3: 0 no template (or no corner linearization), 1 not corner-like, 3 ok
    int pad;
};

// per-warp scratch
struct PhWs {
    float iv[PH_NMAX], gx[PH_NMAX], gy[PH_NMAX], t[PH_NMAX];
    real c[4][PH_NMAX];  // centred values (iv, t, gx, gy minus their means), as the sums use them
    real m[16];          // means 0..3 (iv, t, gx, gy), sums 4..
};

struct PhLin {
    real h00, h10, h11, b0, b1, zncc, rms;
};

__device__ __forceinline__ real ph_lvl(real x, int l) { return (x + ((real)0.5)) / (real)(1u << l) - ((real)0.5); }
__device__ __forceinline__ real ph_unlvl(real x, int l) { return (x + ((real)0.5)) * (real)(1u << l) - ((real)0.5); }

__device__ __forceinline__ bool ph_inside(const PhImg& im, real x, real y) {
    return x >= ((real)1.0) && y >= ((real)1.0) && x < (real)im.w - ((real)2.0) && y < (real)im.h - ((real)2.0);
}

// Img::samp
__device__ __forceinline__ void ph_samp(const PhImg& im, real x, real y, float& v, float& gx, float& gy) {
    int ix = (int)x, iy = (int)y;
    float fx = (float)(x - (real)ix);
    float fy = (float)(y - (real)iy);
    const float* p = im.d + (size_t)iy * im.w + ix;
    float a = p[0], b = p[1], c = p[im.w], e = p[im.w + 1];
    v = (1.0f - fy) * ((1.0f - fx) * a + fx * b) + fy * ((1.0f - fx) * c + fx * e);
    gx = (1.0f - fy) * (b - a) + fy * (e - c);
    gy = (1.0f - fx) * (c - a) + fx * (e - b);
}

// the samples of the pattern at pl + a (offset) into ws; false if one is not inside
__device__ bool ph_samples(const PhPar& P, const PhImg& im, const real* a, real plx, real ply, PhWs& ws, int lane) {
    const int w2 = 2 * P.r + 1;
    bool ok = true;
    for (int k = lane; k < P.n; k += 32) {
        real ox = (real)(k % w2 - P.r), oy = (real)(k / w2 - P.r);
        real sx = plx + (a[0] * ox + a[1] * oy);
        real sy = ply + (a[2] * ox + a[3] * oy);
        if (!ph_inside(im, sx, sy)) {
            ok = false;
            continue;
        }
        ph_samp(im, sx, sy, ws.iv[k], ws.gx[k], ws.gy[k]);
    }
    ok = __all_sync(FULL, ok);
    __syncwarp();
    return ok;
}

__device__ void ph_load_t(const PhPar& P, int slot, int l, PhWs& ws, int lane) {
    const float* t = P.tmpl + ((size_t)slot * P.npyr + l) * P.n;
    for (int k = lane; k < P.n; k += 32) ws.t[k] = t[k];
    __syncwarp();
}

// the centred values of the first nq quantities (iv, t, gx, gy) into ws.c (the means are in ws.m)
__device__ __forceinline__ void ph_center(int n, PhWs& ws, int lane, int nq) {
    for (int k = lane; k < n; k += 32) {
        ws.c[0][k] = (real)ws.iv[k] - ws.m[0];
        ws.c[1][k] = (real)ws.t[k] - ws.m[1];
        if (nq > 2) {
            ws.c[2][k] = (real)ws.gx[k] - ws.m[2];
            ws.c[3][k] = (real)ws.gy[k] - ws.m[3];
        }
    }
    __syncwarp();
}

// the quantities whose product second moment s sums: aa, at, tt, g00, g01, g11, g0a, g0t, g1a, g1t
__device__ __forceinline__ void ph_pairq(int s, int& qa, int& qb) {
    switch (s) {
        case 0: qa = 0; qb = 0; break;
        case 1: qa = 0; qb = 1; break;
        case 2: qa = 1; qb = 1; break;
        case 3: qa = 2; qb = 2; break;
        case 4: qa = 2; qb = 3; break;
        case 5: qa = 3; qb = 3; break;
        case 6: qa = 2; qb = 0; break;
        case 7: qa = 2; qb = 1; break;
        case 8: qa = 3; qb = 0; break;
        default: qa = 3; qb = 1; break;
    }
}

// lin_sums_avx2: means into ws.m[0..4], the first nm second moments into ws.m[4..4+nm]
__device__ void ph_sums_simd(int n, PhWs& ws, int lane, int nm) {
    const int n4 = n / 4 * 4;
    {
        const int q = (lane >> 2) & 3, j = lane & 3;
        const float* x = q == 0 ? ws.iv : q == 1 ? ws.t : q == 2 ? ws.gx : ws.gy;
        real s = ((real)0.0);
        if (lane < 16)
            for (int k = j; k < n4; k += 4) s = s + (real)x[k];
        real s01 = s + __shfl_down_sync(FULL, s, 1);
        real o2 = __shfl_down_sync(FULL, s01, 2);
        if (lane < 16 && j == 0) {
            real m = s01 + o2;
            for (int k = n4; k < n; k++) m = m + (real)x[k];
            ws.m[q] = m / (real)n;
        }
    }
    __syncwarp();
    ph_center(n, ws, lane, nm > 3 ? 4 : 2);
    for (int h = 0; h < 2; h++) {
        const int p = lane + 32 * h, s = p >> 2, j = p & 3;
        int qa, qb;
        ph_pairq(s, qa, qb);
        const real* xa = ws.c[qa];
        const real* xb = ws.c[qb];
        real acc = ((real)0.0);
        if (s < nm)
            for (int k = j; k < n4; k += 4) acc = fma(xa[k], xb[k], acc);
        real s01 = acc + __shfl_down_sync(FULL, acc, 1);
        real o2 = __shfl_down_sync(FULL, s01, 2);
        if (s < nm && j == 0) {
            real m = s01 + o2;
            for (int k = n4; k < n; k++) m = m + xa[k] * xb[k];
            ws.m[4 + s] = m;
        }
    }
    __syncwarp();
}

// the scalar sums of linearize_in: means, pass 1 (sii, sit, stt) and, when `full` and the patch has contrast, pass 2
// (h00, h10, h11, b0, b1, rr) into ws.m[4..7], ws.m[7..13]
__device__ void ph_sums_scalar(int n, PhWs& ws, int lane, bool full) {
    const real nf = (real)n;
    if (lane < 4) {
        const float* x = lane == 0 ? ws.iv : lane == 1 ? ws.t : lane == 2 ? ws.gx : ws.gy;
        real s = ((real)0.0);
        for (int k = 0; k < n; k++) s = s + (real)x[k];
        ws.m[lane] = s / nf;
    }
    __syncwarp();
    ph_center(n, ws, lane, full ? 4 : 2);
    if (lane < 3) {
        real s = ((real)0.0);
        for (int k = 0; k < n; k++) {
            real av = ws.c[0][k], tv = ws.c[1][k];
            s = s + (lane == 0 ? av * av : lane == 1 ? av * tv : tv * tv);
        }
        ws.m[4 + lane] = s;
    }
    __syncwarp();
    const real sii = ws.m[4], stt = ws.m[6], sit = ws.m[5];
    if (!full || sii < ((real)1e-3) * nf || stt < ((real)1e-3) * nf) return;
    const real al = fmin(fmax(sit / sii, ((real)0.5)), ((real)2.0));
    if (lane < 6) {
        real s = ((real)0.0);
        for (int k = 0; k < n; k++) {
            real r = al * ws.c[0][k] - ws.c[1][k];
            real j0 = al * ws.c[2][k];
            real j1 = al * ws.c[3][k];
            real v;
            switch (lane) {
                case 0: v = j0 * j0; break;
                case 1: v = j1 * j0; break;
                case 2: v = j1 * j1; break;
                case 3: v = j0 * r; break;
                case 4: v = j1 * r; break;
                default: v = r * r; break;
            }
            s = s + v;
        }
        ws.m[7 + lane] = s;
    }
    __syncwarp();
}

// linearize_at (full: H, b, zncc, rms; otherwise zncc only); false: a sample outside, or no contrast. The template
// of the level is in ws.t.
__device__ bool ph_lin(const PhPar& P, const PhImg& im, const real* a, real plx, real ply, PhWs& ws, int lane, bool full, PhLin& L) {
    if (!ph_samples(P, im, a, plx, ply, ws, lane)) return false;
    const real nf = (real)P.n;
    if (P.simd) {
        ph_sums_simd(P.n, ws, lane, full ? 10 : 3);
        const real sii = ws.m[4], sit = ws.m[5], stt = ws.m[6];
        if (sii < ((real)1e-3) * nf || stt < ((real)1e-3) * nf) return false;
        L.zncc = sit / sqrt(sii * stt);
        if (full) {
            const real al = fmin(fmax(sit / sii, ((real)0.5)), ((real)2.0));
            const real al2 = al * al;
            const real rr = fmax(al2 * sii - ((real)2.0) * al * sit + stt, ((real)0.0));
            L.h00 = al2 * ws.m[7];
            L.h10 = al2 * ws.m[8];
            L.h11 = al2 * ws.m[9];
            L.b0 = al * (al * ws.m[10] - ws.m[11]);
            L.b1 = al * (al * ws.m[12] - ws.m[13]);
            L.rms = sqrt(rr / nf);
        }
        return true;
    }
    ph_sums_scalar(P.n, ws, lane, full);
    const real sii = ws.m[4], sit = ws.m[5], stt = ws.m[6];
    if (sii < ((real)1e-3) * nf || stt < ((real)1e-3) * nf) return false;
    L.zncc = sit / sqrt(sii * stt);
    if (full) {
        L.h00 = ws.m[7];
        L.h10 = ws.m[8];
        L.h11 = ws.m[9];
        L.b0 = ws.m[10];
        L.b1 = ws.m[11];
        L.rms = sqrt(ws.m[12] / nf);
    }
    return true;
}

// eig2 of align.rs: eigenvalues ascending, eigenvectors in the columns of v (row major)
__device__ void ph_eig2(real m00, real m10, real m11, real lam[2], real v[4]) {
    real scale = fabs(m00);
    if (fabs(m10) > scale) scale = fabs(m10);
    if (((real)0.0) > scale) scale = ((real)0.0);
    if (fabs(m11) > scale) scale = fabs(m11);
    if (scale == ((real)0.0)) scale = ((real)1.0);
    real d0 = m00 / scale, d1 = m11 / scale;
    real e = m10 / scale;
    real q00 = ((real)1.0), q01 = ((real)0.0), q10 = ((real)0.0), q11 = ((real)1.0);
    const real consider_as_zero = PREC(2.2250738585072014e-308, 1.17549435082228751e-38);  // f64::MIN_POSITIVE
    const real precision_inv = ((real)1.0) / PREC(2.220446049250313e-16, 1.1920928955078125e-7);  // 1 / f64::EPSILON
    int iter = 0;
    bool ok = true;
    while (true) {
        if (fabs(e) < consider_as_zero) {
            e = ((real)0.0);
        } else {
            real s = precision_inv * e;
            if (s * s <= fabs(d0) + fabs(d1)) e = ((real)0.0);
        }
        if (e == ((real)0.0)) break;
        iter += 1;
        if (iter > 30 * 2) {
            ok = false;
            break;
        }
        real td = (d0 - d1) * ((real)0.5);
        real mu = d1;
        if (td == ((real)0.0)) {
            mu -= fabs(e);
        } else if (e != ((real)0.0)) {
            real e2 = e * e;
            real ax = fabs(td), ay = fabs(e);
            real p = ax < ay ? ay : ax;
            real hy;
            if (p == ((real)0.0)) {
                hy = ((real)0.0);
            } else {
                real qp = (ax < ay ? ax : ay) / p;
                hy = p * sqrt(((real)1.0) + qp * qp);
            }
            if (e2 == ((real)0.0))
                mu -= e / ((td + (td > ((real)0.0) ? hy : -hy)) / e);
            else
                mu -= e2 / (td + (td > ((real)0.0) ? hy : -hy));
        }
        real x = d0 - mu;
        real z = e;
        if (z != ((real)0.0)) {
            real c, s;
            if (x == ((real)0.0)) {
                c = ((real)0.0);
                s = z < ((real)0.0) ? ((real)1.0) : -((real)1.0);
            } else if (fabs(x) > fabs(z)) {
                real t = z / x;
                real u = sqrt(((real)1.0) + t * t);
                if (x < ((real)0.0)) u = -u;
                c = ((real)1.0) / u;
                s = -t * c;
            } else {
                real t = x / z;
                real u = sqrt(((real)1.0) + t * t);
                if (z < ((real)0.0)) u = -u;
                s = -((real)1.0) / u;
                c = -t * s;
            }
            real sdk = s * d0 + c * e;
            real dkp1 = s * e + c * d1;
            real nd0 = c * (c * d0 - s * e) - s * (c * e - s * d1);
            real nd1 = s * sdk + c * dkp1;
            e = c * sdk - s * dkp1;
            d0 = nd0;
            d1 = nd1;
            if (!(c == ((real)1.0) && s == ((real)0.0))) {
                real xi = q00, yi = q01;
                q00 = c * xi - s * yi;
                q01 = s * xi + c * yi;
                xi = q10;
                yi = q11;
                q10 = c * xi - s * yi;
                q11 = s * xi + c * yi;
            }
        }
    }
    if (ok && d1 < d0) {
        real t = d0;
        d0 = d1;
        d1 = t;
        t = q00;
        q00 = q01;
        q01 = t;
        t = q10;
        q10 = q11;
        q11 = t;
    }
    lam[0] = d0 * scale;
    lam[1] = d1 * scale;
    v[0] = q00;
    v[1] = q01;
    v[2] = q10;
    v[3] = q11;
}

__device__ __forceinline__ bool ph_tv(const PhPar& P, int slot, int l) { return P.tval[(size_t)slot * P.npyr + l] != 0; }

// align of align.rs (one warp); (px, py) in and out. False: None.
__device__ bool ph_align(const PhPar& P, int cam, int slot, const real* a, real& px, real& py, int max_level, PhWs& ws, int lane, real* hout, real& zncc, real& rms) {
    const real n = (real)P.n;
    int l = min(max_level, P.npyr - 1);
    while (l >= 0) {
        const int lu = l;
        l -= 1;
        if (!ph_tv(P, slot, lu)) continue;
        ph_load_t(P, slot, lu, ws, lane);
        const PhImg& im = P.py[cam][lu];
        real plx = ph_lvl(px, lu), ply = ph_lvl(py, lu);
        bool ok = true;
        for (int it = 0; it < 12; it++) {
            PhLin L;
            if (!ph_lin(P, im, a, plx, ply, ws, lane, true, L)) {
                ok = false;
                break;
            }
            real lam[2], v[4];
            ph_eig2(L.h00, L.h10, L.h11, lam, v);
            real stx = ((real)0.0), sty = ((real)0.0);
            for (int j = 0; j < 2; j++) {
                if (lam[j] - P.floor_g * n > ((real)0.0) && lam[j] > ((real)1e-3) * lam[1]) {
                    real s = (v[j] * L.b0 + v[2 + j] * L.b1) / lam[j];
                    stx = stx - v[j] * s;
                    sty = sty - v[2 + j] * s;
                }
            }
            real sn = sqrt(stx * stx + sty * sty);
            if (sn > ((real)1.0)) {
                stx = stx / sn;
                sty = sty / sn;
            }
            plx = plx + stx;
            ply = ply + sty;
            if (sn < ((real)0.01)) break;
        }
        if (!ok) {
            if (lu == 0) return false;
            continue;
        }
        px = ph_unlvl(plx, lu);
        py = ph_unlvl(ply, lu);
    }
    ph_load_t(P, slot, 0, ws, lane);
    PhLin L;
    if (!ph_lin(P, P.py[cam][0], a, px, py, ws, lane, true, L)) return false;
    real lam[2], v[4];
    ph_eig2(L.h00, L.h10, L.h11, lam, v);
    real h00 = ((real)0.0), h01 = ((real)0.0), h10 = ((real)0.0), h11 = ((real)0.0);
    for (int j = 0; j < 2; j++) {
        real s = fmax(lam[j] - P.floor_g * n, ((real)0.0));
        real sv0 = s * v[j], sv1 = s * v[2 + j];
        h00 = h00 + sv0 * v[j];
        h10 = h10 + sv1 * v[j];
        h01 = h01 + sv0 * v[2 + j];
        h11 = h11 + sv1 * v[2 + j];
    }
    hout[0] = h00;
    hout[1] = h01;
    hout[2] = h10;
    hout[3] = h11;
    zncc = L.zncc;
    rms = L.rms;
    return true;
}

// View::score: zncc at level 0 (z), averaged with the coarser levels up to PHSML when above thr (sc)
__device__ bool ph_score(const PhPar& P, int cam, int slot, const real* a, real px, real py, real thr, PhWs& ws, int lane, real& z, real& sc) {
    PhLin L;
    ph_load_t(P, slot, 0, ws, lane);
    if (!ph_lin(P, P.py[cam][0], a, px, py, ws, lane, false, L)) return false;
    z = L.zncc;
    sc = z;
    if (P.sml > 0 && z > thr) {
        int nl = 1;
        for (int l = 1; l <= P.sml && l < P.npyr; l++) {
            if (!ph_tv(P, slot, l)) continue;
            ph_load_t(P, slot, l, ws, lane);
            if (ph_lin(P, P.py[cam][l], a, ph_lvl(px, l), ph_lvl(py, l), ws, lane, false, L)) {
                sc = sc + L.zncc;
                nl += 1;
            }
        }
        sc = sc / (real)nl;
    }
    return true;
}

// make_template into slot (one warp): false when it leaves the image at level 0
__device__ bool ph_make_t(const PhPar& P, int cam, int slot, real ux, real uy, int lane) {
    const int w2 = 2 * P.r + 1;
    for (int l = 0; l < P.npyr; l++) {
        const PhImg& im = P.py[cam][l];
        const real x = ph_lvl(ux, l), y = ph_lvl(uy, l);
        float* t = P.tmpl + ((size_t)slot * P.npyr + l) * P.n;
        bool ok = true;
        for (int k = lane; k < P.n; k += 32) {
            real sx = x + (real)(k % w2 - P.r), sy = y + (real)(k / w2 - P.r);
            if (!ph_inside(im, sx, sy)) {
                ok = false;
                continue;
            }
            float v, gx, gy;
            ph_samp(im, sx, sy, v, gx, gy);
            t[k] = v;
        }
        ok = __all_sync(FULL, ok);
        if (lane == 0) P.tval[(size_t)slot * P.npyr + l] = ok ? 1 : 0;
        if (!ok && l == 0) {
            if (lane == 0)
                for (int m = 1; m < P.npyr; m++) P.tval[(size_t)slot * P.npyr + m] = 0;
            __syncwarp();
            return false;
        }
    }
    __syncwarp();
    return true;
}

// The jobs: blocks [0, nbp) take PH_NW jobs of mode 0 each (one warp per job: jobs[0 .. nplain]); the following
// blocks one job with a search each (jobs[nplain ..]).
__global__ void ph_jobs_k(PhPar P, const PhJob* __restrict__ jobs, const real2* __restrict__ places, PhRes* res, int nplain, int nbp, int njobs) {
    __shared__ PhWs ws_all[PH_NW];
    __shared__ real s_x[PH_PMAX], s_y[PH_PMAX], s_z[PH_PMAX], s_s[PH_PMAX];
    __shared__ int s_ok[PH_PMAX];
    __shared__ int s_t;
    const int wid = threadIdx.x >> 5, lane = threadIdx.x & 31;
    PhWs& ws = ws_all[wid];
    if ((int)blockIdx.x < nbp) {
        const int j = blockIdx.x * PH_NW + wid;
        if (j >= nplain) return;
        const PhJob J = jobs[j];
        PhRes R;
        R.srch = -1;
        R.tcode = 3;
        if (J.mode == 4) {
            // (nothing to align: the point was lost before, ph_pre_k)
            R.pad = 0;
            R.ok = 0;
            R.zncc = R.rms = ((real)0.0);
            R.p[0] = R.st[0] = J.p[0];
            R.p[1] = R.st[1] = J.p[1];
            R.h[0] = R.h[1] = R.h[2] = R.h[3] = ((real)0.0);
            if (lane == 0) res[j] = R;
            return;
        }
        R.pad = 0;
        R.st[0] = J.p[0];
        R.st[1] = J.p[1];
        real px = J.p[0], py = J.p[1];
        R.zncc = R.rms = ((real)0.0);
        R.h[0] = R.h[1] = R.h[2] = R.h[3] = ((real)0.0);
        R.ok = ph_align(P, J.cam, J.slot, J.a, px, py, J.lev, ws, lane, R.h, R.zncc, R.rms) ? 1 : 0;
        R.p[0] = px;
        R.p[1] = py;
        if (lane == 0) res[j] = R;
        return;
    }
    const int j = nplain + (blockIdx.x - nbp);
    if (j >= njobs) return;
    const PhJob J = jobs[j];
    if (J.mode == 4) {
        if (threadIdx.x == 0) {
            PhRes R;
            R.srch = -1;
            R.tcode = 3;
            R.pad = 0;
            R.ok = 0;
            R.zncc = R.rms = ((real)0.0);
            R.p[0] = R.st[0] = J.p[0];
            R.p[1] = R.st[1] = J.p[1];
            R.h[0] = R.h[1] = R.h[2] = R.h[3] = ((real)0.0);
            res[j] = R;
        }
        return;
    }
    int tcode = 3;
    if (J.mode == 3) {
        // template and corner test (warp 0)
        if (wid == 0) {
            if (!ph_make_t(P, J.scam, J.slot, J.p[0], J.p[1], lane)) {
                tcode = 0;
            } else if (J.flags & 1) {
                ph_load_t(P, J.slot, 0, ws, lane);
                const real I[4] = {((real)1.0), ((real)0.0), ((real)0.0), ((real)1.0)};
                PhLin L;
                if (!ph_lin(P, P.py[J.scam][0], I, J.p[0], J.p[1], ws, lane, true, L)) {
                    tcode = 0;
                } else {
                    real lam[2], v[4];
                    ph_eig2(L.h00, L.h10, L.h11, lam, v);
                    if (lam[0] < P.corn * lam[1] || lam[0] < P.floor_g * (real)P.n) tcode = 1;
                }
            }
            if (lane == 0) s_t = tcode;
        }
        __syncthreads();
        tcode = s_t;
    }
    const bool search = J.mode == 1 || J.mode == 2 || (J.mode == 3 && tcode == 3 && (J.flags & 2));
    PhRes R;
    R.srch = -1;
    R.tcode = tcode;
    R.pad = 0;
    R.ok = 0;
    R.zncc = R.rms = ((real)0.0);
    R.h[0] = R.h[1] = R.h[2] = R.h[3] = ((real)0.0);
    R.st[0] = J.p[0];
    R.st[1] = J.p[1];
    R.p[0] = J.p[0];
    R.p[1] = J.p[1];
    if (J.mode == 3 && !search) {
        if (threadIdx.x == 0) res[j] = R;
        return;
    }
    const int np = min(J.np, PH_PMAX - 1);
    const int ne = np + (J.mode == 1 ? 1 : 0);  // trace: the prediction is scored too (last entry)
    for (int i = wid; i < ne; i += PH_NW) {
        real x = i < np ? places[J.p0 + i].x : J.p[0];
        real y = i < np ? places[J.p0 + i].y : J.p[1];
        real z = ((real)0.0), sc = ((real)0.0);
        bool ok = ph_score(P, J.cam, J.slot, J.a, x, y, J.thr, ws, lane, z, sc);
        if (lane == 0) {
            s_x[i] = x;
            s_y[i] = y;
            s_z[i] = z;
            s_s[i] = sc;
            s_ok[i] = ok ? 1 : 0;
        }
    }
    __syncthreads();
    if (wid != 0) return;
    real px = J.p[0], py = J.p[1];
    int lev = J.lev;
    bool go = true;
    if (J.mode == 1) {
        // the trace of photoObs
        real z0 = s_ok[np] ? s_s[np] : -((real)1.0);
        real bz = -((real)1.0), bx = J.p[0], by = J.p[1];
        for (int i = 0; i < np; i++)
            if (s_ok[i] && s_s[i] > bz) {
                bz = s_s[i];
                bx = s_x[i];
                by = s_y[i];
            }
        R.srch = 0;
        if (bz > z0 + ((real)0.05)) {
            bool amb = false;
            for (int i = 0; i < np; i++) {
                if (!s_ok[i]) continue;
                real dx = s_x[i] - bx, dy = s_y[i] - by;
                amb |= sqrt(dx * dx + dy * dy) > ((real)3.0) && s_s[i] > bz - P.su;
            }
            if (!amb) {
                px = bx;
                py = by;
                lev = 0;
                R.srch = 1;
            }
        }
    } else {
        // the stereo search of phStereoInit
        int best = -1;
        for (int i = 0; i < np; i++)
            if (s_ok[i] && s_z[i] >= P.sz && (best < 0 || s_s[i] > s_s[best])) best = i;
        if (best < 0) {
            R.srch = 1;
            go = false;
        } else {
            R.srch = 0;
            for (int i = 0; i < np; i++) {
                if (!s_ok[i]) continue;
                real dx = s_x[i] - s_x[best], dy = s_y[i] - s_y[best];
                if (sqrt(dx * dx + dy * dy) > ((real)3.0) && s_s[i] > s_s[best] - P.su) {
                    R.srch = 2;
                    go = false;
                    break;
                }
            }
            px = s_x[best];
            py = s_y[best];
            lev = 0;
        }
    }
    R.st[0] = px;
    R.st[1] = py;
    if (go) R.ok = ph_align(P, J.cam, J.slot, J.a, px, py, lev, ws, lane, R.h, R.zncc, R.rms) ? 1 : 0;
    R.p[0] = px;
    R.p[1] = py;
    if (lane == 0) res[j] = R;
}

// ---- images

// 8- or 16-bit grey values to intensities (bpp 1: 8-bit v standing for 257 v; 2: 16-bit native; 3: 16-bit big-endian):
// gamma: sqrt, otherwise / 256
__global__ void ph_conv_k(const void* src, int bpp, int gamma, float* dst, int npx) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= npx) return;
    const uint8_t* b = (const uint8_t*)src;
    unsigned v = bpp == 1 ? (unsigned)b[i] * 257u : bpp == 2 ? (unsigned)((const uint16_t*)src)[i] : ((unsigned)b[2 * i] << 8) | b[2 * i + 1];
    float f = (float)v;
    dst[i] = gamma ? sqrtf(f) : f / 256.0f;
}

// level l+1: means of the 2x2 blocks of level l
__global__ void ph_half_k(const float* s, int sw, float* d, int tw, int th) {
    int x = blockIdx.x * blockDim.x + threadIdx.x, y = blockIdx.y * blockDim.y + threadIdx.y;
    if (x >= tw || y >= th) return;
    const float* r0 = s + (size_t)(2 * y) * sw;
    const float* r1 = r0 + sw;
    d[(size_t)y * tw + x] = 0.25f * (r0[2 * x] + r0[2 * x + 1] + r1[2 * x] + r1[2 * x + 1]);
}

// ---- candidates (cell_best)

__global__ void ph_g2_k(const float* d, int w, int h, int border, float* g2) {
    int x = blockIdx.x * blockDim.x + threadIdx.x, y = blockIdx.y * blockDim.y + threadIdx.y;
    if (x >= w || y >= h) return;
    size_t i = (size_t)y * w + x;
    if (x < border || x >= w - border || y < border || y >= h - border) {
        g2[i] = 0.0f;
        return;
    }
    float gx = 0.5f * (d[i + 1] - d[i - 1]);
    float gy = 0.5f * (d[i + w] - d[i - w]);
    g2[i] = gx * gx + gy * gy;
}

// The value at rank n/2 of a set of pixels of g2 (radix selection on the bits; non-negative floats order as their
// bits), and the threshold (sqrt(median) + add)^2 of cell_best. Block 0: the global set (x, y multiples of 4, inside
// the circle); block b > 0: threshold block b - 1 (x, y = border + even, inside the block). One block of 1024
// threads per set; out: count[b], thr[b].
__global__ void ph_median_k(const float* g2, const uint8_t* mask, int w, int h, int border, int bt, int bw, real add, int* count, float* thr) {
    __shared__ unsigned hist[256];
    __shared__ unsigned s_tot, s_rank, s_prefix;
    const int b = blockIdx.x;
    // the lattice of the set: block 0 x, y multiples of 4 in [border, w - border) x [border, h - border) (inside the
    // circle: mask); block b > 0 x, y with (x - border), (y - border) even inside the block
    int x0, x1, y0, y1, step;
    if (b == 0) {
        x0 = (border + 3) & ~3; x1 = w - border; y0 = (border + 3) & ~3; y1 = h - border; step = 4;
    } else {
        int bi = b - 1, by = bi / bw, bx = bi % bw;
        x0 = max(border, bx * bt); x1 = min(w - border, (bx + 1) * bt);
        y0 = max(border, by * bt); y1 = min(h - border, (by + 1) * bt);
        x0 += (x0 - border) & 1;
        y0 += (y0 - border) & 1;
        step = 2;
    }
    const int nx = max(0, (x1 - x0 + step - 1) / step), ny = max(0, (y1 - y0 + step - 1) / step);
    const int tot = nx * ny;
#define PH_SEL(x, y) (b == 0 ? mask[(size_t)(y) * w + (x)] != 0 : true)
    if (threadIdx.x == 0) {
        s_tot = 0;
        s_prefix = 0;
    }
    __syncthreads();
    unsigned c = 0;
    for (int i = threadIdx.x; i < tot; i += blockDim.x) {
        int x = x0 + step * (i % nx), y = y0 + step * (i / nx);
        c += PH_SEL(x, y) ? 1 : 0;
    }
    atomicAdd(&s_tot, c);
    __syncthreads();
    const unsigned n = s_tot;
    if (n == 0) {
        if (threadIdx.x == 0) {
            count[b] = 0;
            thr[b] = 0.0f;
        }
        return;
    }
    if (threadIdx.x == 0) s_rank = n / 2;
    for (int pass = 0; pass < 4; pass++) {
        const int sh = 24 - 8 * pass;
        for (int k = threadIdx.x; k < 256; k += blockDim.x) hist[k] = 0;
        __syncthreads();
        const unsigned pre = s_prefix;
        const unsigned hm = pass == 0 ? 0u : (0xffffffffu << (sh + 8));
        for (int i = threadIdx.x; i < tot; i += blockDim.x) {
            int x = x0 + step * (i % nx), y = y0 + step * (i / nx);
            if (!PH_SEL(x, y)) continue;
            unsigned u = __float_as_uint(g2[(size_t)y * w + x]);
            if ((u & hm) != pre) continue;
            atomicAdd(&hist[(u >> sh) & 255u], 1u);
        }
        __syncthreads();
        if (threadIdx.x == 0) {
            unsigned r = s_rank, k = 0;
            while (hist[k] <= r) {
                r -= hist[k];
                k++;
            }
            s_rank = r;
            s_prefix = pre | (k << sh);
        }
        __syncthreads();
    }
#undef PH_SEL
    if (threadIdx.x == 0) {
        float med = __uint_as_float(s_prefix);
        float t = (float)((real)sqrtf(med) + add);
        count[b] = (int)n;
        thr[b] = t * t;
    }
}

struct PhCand {
    int x, y;
    float g2;
};

// the best pixel of every cell (cell_best); one thread per cell
__global__ void ph_cells_k(const float* d, const float* g2, const uint8_t* mask, int w, int h, int cell, int border, int bt, int bw, const int* count, const float* thr, PhCand* out) {
    const int cw = (w + cell - 1) / cell, ch = (h + cell - 1) / cell;
    const int ci = blockIdx.x * blockDim.x + threadIdx.x;
    if (ci >= cw * ch) return;
    PhCand best;
    best.x = 0;
    best.y = 0;
    best.g2 = 0.0f;
    if (count[0] > 0) {
        const int cx = ci % cw, cy = ci / cw;
        const int ya = max(border, cy * cell), yb = min(h - border, (cy + 1) * cell);
        const int xa = max(border, cx * cell), xb = min(w - border, (cx + 1) * cell);
        for (int y = ya; y < yb; y++)
            for (int x = xa; x < xb; x++) {
                size_t i = (size_t)y * w + x;
                float g = g2[i];
                if (d[i] > 250.0f) continue;
                float t = thr[0];
                if (bt > 0) {
                    int bi = (y / bt) * bw + x / bt;
                    if (count[1 + bi] > 8) t = thr[1 + bi];
                }
                if (g < t || !mask[i]) continue;
                if (g > best.g2) {
                    best.x = x;
                    best.y = y;
                    best.g2 = g;
                }
            }
    }
    out[ci] = best;
}

// ---- test kernels: samples and linearizations at given places

struct PhLinQ {
    real a[4];
    real p[2];
    int cam, lev, slot, pad;
};
struct PhLinR {
    real h00, h10, h11, b0, b1, zncc, rms;
    int ok, pad;
};

__global__ void ph_lin_test_k(PhPar P, const PhLinQ* q, PhLinR* r, float* samp, int nq) {
    __shared__ PhWs ws_all[PH_NW];
    const int wid = threadIdx.x >> 5, lane = threadIdx.x & 31;
    const int j = blockIdx.x * PH_NW + wid;
    if (j >= nq) return;
    PhWs& ws = ws_all[wid];
    const PhLinQ Q = q[j];
    ph_load_t(P, Q.slot, Q.lev, ws, lane);
    PhLin L;
    L.h00 = L.h10 = L.h11 = L.b0 = L.b1 = L.zncc = L.rms = ((real)0.0);
    bool ok = ph_lin(P, P.py[Q.cam][Q.lev], Q.a, Q.p[0], Q.p[1], ws, lane, true, L);
    // the samples (as ph_samples left them; only meaningful when all were inside)
    for (int k = lane; k < P.n; k += 32) {
        samp[((size_t)j * 3 + 0) * P.n + k] = ws.iv[k];
        samp[((size_t)j * 3 + 1) * P.n + k] = ws.gx[k];
        samp[((size_t)j * 3 + 2) * P.n + k] = ws.gy[k];
    }
    if (lane == 0) {
        PhLinR R;
        R.h00 = L.h00; R.h10 = L.h10; R.h11 = L.h11; R.b0 = L.b0; R.b1 = L.b1; R.zncc = L.zncc; R.rms = L.rms;
        R.ok = ok ? 1 : 0;
        R.pad = 0;
        r[j] = R;
    }
}

// Img::samp at given positions of one image (no inside check: the caller gives inside positions)
__global__ void ph_samp_test_k(PhImg im, const real2* pos, float* out, int np) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= np) return;
    float v, gx, gy;
    ph_samp(im, pos[i].x, pos[i].y, v, gx, gy);
    out[3 * i] = v;
    out[3 * i + 1] = gx;
    out[3 * i + 2] = gy;
}

__global__ void ph_eig2_test_k(const real* h, real* out, int nh) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= nh) return;
    real lam[2], v[4];
    ph_eig2(h[3 * i], h[3 * i + 1], h[3 * i + 2], lam, v);
    for (int k = 0; k < 2; k++) out[6 * i + k] = lam[k];
    for (int k = 0; k < 4; k++) out[6 * i + 2 + k] = v[k];
}

extern "C" {

int gp_ph_sizes(int* job, int* res, int* par, int* cand, int* linq, int* linr) {
    *job = sizeof(PhJob);
    *res = sizeof(PhRes);
    *par = sizeof(PhPar);
    *cand = sizeof(PhCand);
    *linq = sizeof(PhLinQ);
    *linr = sizeof(PhLinR);
    return 0;
}

int gp_ph_conv(const void* src, int bpp, int gamma, float* dst, int npx, void* s) {
    if (npx <= 0) return 0;
    ph_conv_k<<<(npx + 255) / 256, 256, 0, (cudaStream_t)s>>>(src, bpp, gamma, dst, npx);
    return cudaGetLastError();
}

int gp_ph_half(const float* src, int sw, float* dst, int tw, int th, void* s) {
    if (tw <= 0 || th <= 0) return 0;
    dim3 b(32, 8), g((tw + 31) / 32, (th + 7) / 8);
    ph_half_k<<<g, b, 0, (cudaStream_t)s>>>(src, sw, dst, tw, th);
    return cudaGetLastError();
}

// cell_best of one image: g2 (w * h floats), count / thr (1 + number of threshold blocks), out (cells)
int gp_ph_cells(const float* d, const uint8_t* mask, int w, int h, int cell, real add, int border, int bt, float* g2, int* count, float* thr, void* out, void* s) {
    cudaStream_t st = (cudaStream_t)s;
    dim3 b(32, 8), g((w + 31) / 32, (h + 7) / 8);
    ph_g2_k<<<g, b, 0, st>>>(d, w, h, border, g2);
    int bw = 1, nb = 0;
    if (bt > 0) {
        bw = (w + bt - 1) / bt;
        nb = bw * ((h + bt - 1) / bt);
    }
    ph_median_k<<<1 + nb, 1024, 0, st>>>(g2, mask, w, h, border, bt, bw, add, count, thr);
    const int nc = ((w + cell - 1) / cell) * ((h + cell - 1) / cell);
    ph_cells_k<<<(nc + 127) / 128, 128, 0, st>>>(d, g2, mask, w, h, cell, border, bt, bw, count, thr, (PhCand*)out);
    return cudaGetLastError();
}

int gp_ph_jobs(const PhPar* P, const void* jobs, const void* places, void* res, int nplain, int nsearch, void* s) {
    const int nbp = (nplain + PH_NW - 1) / PH_NW;
    const int nb = nbp + nsearch;
    if (nb == 0) return 0;
    ph_jobs_k<<<nb, 32 * PH_NW, 0, (cudaStream_t)s>>>(*P, (const PhJob*)jobs, (const real2*)places, (PhRes*)res, nplain, nbp, nplain + nsearch);
    return cudaGetLastError();
}

int gp_ph_lin_test(const PhPar* P, const void* q, void* r, float* samp, int nq, void* s) {
    if (nq <= 0) return 0;
    ph_lin_test_k<<<(nq + PH_NW - 1) / PH_NW, 32 * PH_NW, 0, (cudaStream_t)s>>>(*P, (const PhLinQ*)q, (PhLinR*)r, samp, nq);
    return cudaGetLastError();
}

int gp_ph_samp_test(const float* d, int w, int h, const real* pos, float* out, int np, void* s) {
    if (np <= 0) return 0;
    PhImg im;
    im.d = (float*)d;
    im.w = w;
    im.h = h;
    ph_samp_test_k<<<(np + 127) / 128, 128, 0, (cudaStream_t)s>>>(im, (const real2*)pos, out, np);
    return cudaGetLastError();
}

int gp_ph_eig2_test(const real* h, real* out, int nh, void* s) {
    if (nh <= 0) return 0;
    ph_eig2_test_k<<<(nh + 127) / 128, 128, 0, (cudaStream_t)s>>>(h, out, nh);
    return cudaGetLastError();
}
}

// ======================================================================================================================
// What `View::obs` computes before the alignment (fe_gpu.rs `obs_pre`), on the device: the prediction of the point in
// the camera, the warp of its pattern, the test against the image circle, the places of the epipolar trace; the job of
// the alignment is written directly (mode 4: nothing to align, the point is lost). One thread per (point, camera).
// The camera models (Kannala-Brandt, Aria Fisheye624) as photo::Kb::proj (another rounding than the host's).
// ======================================================================================================================
struct PhCamM {
    real fx, fy, cx, cy;
    real ak[6], ap[2], as_[4], k[4];
    real th_max;
    real rct[9];  // Rc' (row-major)
    real tc[3];
    int aria, pad;
};
struct PhPreQ {
    real pw[3], w;
    real rh[9];   // host camera attitude, column-major
    real ph[3];
    real ray[9];  // the three rays of the template, ray j at 3 j
    real thr;
    int c, trace, slot, pad;
};
struct PhPreR {
    real pred[2];
    real a[4];
    int st;  // 0 ok, 1 + k: lost for reason k
    int np;
};
#define PH_SKIP 4

__device__ bool ph_kb_proj(const PhCamM& K, real qx, real qy, real qz, real& u, real& v) {
    real r = hypot(qx, qy);
    real th = atan2(r, qz);
    real t2 = th * th;
    if (K.aria) {
        real a = ((real)1.0), p = t2;
        for (int i = 0; i < 6; i++) {
            a += K.ak[i] * p;
            p *= t2;
        }
        real s = r > ((real)1e-12) ? th * a / r : ((real)0.0);
        real x = s * qx, y = s * qy;
        real rr = x * x + y * y, r4 = rr * rr;
        real tp = ((real)2.0) * (x * K.ap[0] + y * K.ap[1]);
        real dx = x + tp * x + rr * K.ap[0] + K.as_[0] * rr + K.as_[1] * r4;
        real dy = y + tp * y + rr * K.ap[1] + K.as_[2] * rr + K.as_[3] * r4;
        u = K.fx * dx + K.cx;
        v = K.fy * dy + K.cy;
        return th < K.th_max;
    }
    real dd = th * (((real)1.0) + t2 * (K.k[0] + t2 * (K.k[1] + t2 * (K.k[2] + t2 * K.k[3]))));
    real s = r > ((real)1e-12) ? dd / r : ((real)0.0);
    u = K.fx * s * qx + K.cx;
    v = K.fy * s * qy + K.cy;
    return th < ((real)1.75);
}
// pixel of the homogeneous world point (p, w) in camera K of the frame (R column-major, position xp)
__device__ bool ph_proj(const PhCamM& K, const real* R, const real* xp, const real* p, real w, real& u, real& v) {
    real d[3] = {p[0] - w * xp[0], p[1] - w * xp[1], p[2] - w * xp[2]};
    real b[3];
    for (int i = 0; i < 3; i++) b[i] = (R[3 * i] * d[0] + R[3 * i + 1] * d[1] + R[3 * i + 2] * d[2]) - w * K.tc[i];
    real q[3];
    for (int i = 0; i < 3; i++) q[i] = K.rct[3 * i] * b[0] + K.rct[3 * i + 1] * b[1] + K.rct[3 * i + 2] * b[2];
    bool ok = ph_kb_proj(K, q[0], q[1], q[2], u, v);
    real qn = sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]);
    return ok && q[2] > ((real)1e-3) * qn;
}

__global__ void ph_pre_k(const PhPreQ* Q, int nq, const PhCamM* cams, const real* xs, real max_r, real rho_max, int lev, real phd, PhJob* jobs, real2* places, PhPreR* out) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= nq) return;
    const PhPreQ q = Q[i];
    const PhCamM& K = cams[q.c];
    const real* R = xs;
    const real* xp = xs + 9;
    PhPreR o;
    o.st = 0;
    o.np = 0;
    o.a[0] = o.a[1] = o.a[2] = o.a[3] = ((real)0.0);
    real pu = ((real)0.0), pv = ((real)0.0);
    PhJob J;
    J.thr = q.thr;
    J.slot = q.slot;
    J.cam = q.c;
    J.scam = q.c;
    J.lev = lev;
    J.flags = 0;
    J.np = 0;
    J.p0 = i * PH_PMAX;
    J.mode = PH_SKIP;
    if (!ph_proj(K, R, xp, q.pw, q.w, pu, pv)) o.st = 1;
    if (o.st == 0) {
        // the warp: three rays of the template at the point's distance from the host
        real d[3] = {q.pw[0] - q.w * q.ph[0], q.pw[1] - q.w * q.ph[1], q.pw[2] - q.w * q.ph[2]};
        real qh[3];
        for (int r = 0; r < 3; r++) qh[r] = q.rh[3 * r] * d[0] + q.rh[3 * r + 1] * d[1] + q.rh[3 * r + 2] * d[2];
        real qn = sqrt(qh[0] * qh[0] + qh[1] * qh[1] + qh[2] * qh[2]);
        real rh = qn > ((real)1e-12) ? q.w / qn : ((real)0.0);
        real px[3], py[3];
        for (int j = 0; j < 3 && o.st == 0; j++) {
            real p[3];
            for (int r = 0; r < 3; r++) p[r] = (q.rh[r] * q.ray[3 * j] + q.rh[3 + r] * q.ray[3 * j + 1] + q.rh[6 + r] * q.ray[3 * j + 2]) + rh * q.ph[r];
            if (!ph_proj(K, R, xp, p, rh, px[j], py[j])) o.st = 1;
        }
        if (o.st == 0) {
            real c0x = (px[1] - px[0]) / phd, c0y = (py[1] - py[0]) / phd;
            real c1x = (px[2] - px[0]) / phd, c1y = (py[2] - py[0]) / phd;
            real det = c0x * c1y - c1x * c0y;
            real nrm = sqrt(c0x * c0x + c1x * c1x + c0y * c0y + c1y * c1y);
            o.a[0] = c0x;
            o.a[1] = c1x;
            o.a[2] = c0y;
            o.a[3] = c1y;
            if (!(det > ((real)0.25) && det < ((real)4.0) && nrm < ((real)3.0))) o.st = 1;
        }
    }
    if (o.st == 0 && hypot(pu - K.cx, pv - K.cy) > max_r + ((real)10.0)) o.st = 2;
    if (o.st == 0) {
        J.mode = q.trace ? 1 : 0;
        if (q.trace) {
            real rho = ((real)0.0);
            int k = 0;
            real2* pl = places + (size_t)i * PH_PMAX;
            while (k < 200 && rho <= rho_max) {
                real p1[3], p2[3];
                for (int r = 0; r < 3; r++) {
                    real b = q.rh[r] * q.ray[0] + q.rh[3 + r] * q.ray[1] + q.rh[6 + r] * q.ray[2];
                    p1[r] = b + rho * q.ph[r];
                    p2[r] = b + (rho + ((real)1e-3)) * q.ph[r];
                }
                real u1, v1, u2, v2;
                if (!ph_proj(K, R, xp, p1, rho, u1, v1)) break;
                if (!ph_proj(K, R, xp, p2, rho + ((real)1e-3), u2, v2)) break;
                pl[k] = make_real2(u1, v1);
                rho += ((real)0.75) * ((real)1e-3) / fmax(hypot(u2 - u1, v2 - v1), ((real)1e-6));
                k++;
            }
            J.np = k;
            o.np = k;
        }
    }
    o.pred[0] = pu;
    o.pred[1] = pv;
    J.a[0] = o.a[0];
    J.a[1] = o.a[1];
    J.a[2] = o.a[2];
    J.a[3] = o.a[3];
    J.p[0] = pu;
    J.p[1] = pv;
    jobs[i] = J;
    out[i] = o;
}
extern "C" int gp_ph_pre_sizes(int* q, int* r, int* c) {
    *q = (int)sizeof(PhPreQ);
    *r = (int)sizeof(PhPreR);
    *c = (int)sizeof(PhCamM);
    return 0;
}
extern "C" int gp_ph_pre(const void* q, int nq, const void* cams, const real* xs, real max_r, real rho_max, int lev, real phd, void* jobs, void* places, void* out, void* s) {
    if (nq <= 0) return 0;
    ph_pre_k<<<(nq + 63) / 64, 64, 0, (cudaStream_t)s>>>((const PhPreQ*)q, nq, (const PhCamM*)cams, xs, max_r, rho_max, lev, phd, (PhJob*)jobs, (real2*)places, (PhPreR*)out);
    return cudaGetLastError();
}


// ======================================================================================================================
// The geometry of new-point candidates (fe_gpu.rs `new_batch`) on the device: the rays of the template (pixel and two
// neighbours unprojected), the horizon test, the estimator coordinates, and the stereo search's warp and places in the
// other camera; the NEWPT job is written directly. One thread per candidate.
// ======================================================================================================================
struct PhNewQ {
    real u[2];
    int slot, pad;
};
struct PhNewR {
    real ray[9];  // the three rays
    real z[2];    // estimator coordinates
    real i2[4];   // stereo warp (row-major)
    int ok;       // the candidate passed the horizon test and has estimator coordinates
    int st;       // stereo search: 0 none (no stereo), 1 searched, 2 + k: not searched, reason k
    int np, pad;
};
struct PhNewPar {
    real xr[9];       // frame attitude, column-major
    real hor_sin;     // sin of the horizon elevation (hor_on: the test is made)
    real sigma;       // whitening of the estimator's camera model
    real rho_max, thr, phd;
    int hc, hor_on, stereo, swarp, corn, kbe;  // kbe: the estimator's camera is Kannala-Brandt
};

// photo::Kb::unproj (Aria: Newton on the tangential and thin-prism part, then on the radial polynomial; KB: Newton on
// the polynomial), unit ray
__device__ void ph_kb_unproj(const PhCamM& K, real px, real py, real* ray) {
    if (K.aria) {
        real ux = (px - K.cx) / K.fx, uy = (py - K.cy) / K.fy;
        real x = ux, y = uy;
        for (int it = 0; it < 20; it++) {
            real r2 = x * x + y * y, r4 = r2 * r2;
            real tp = ((real)2.0) * (x * K.ap[0] + y * K.ap[1]);
            real ex = (x + tp * x + r2 * K.ap[0] + K.as_[0] * r2 + K.as_[1] * r4) - ux;
            real ey = (y + tp * y + r2 * K.ap[1] + K.as_[2] * r2 + K.as_[3] * r4) - uy;
            real dx = ((real)2.0) * x, dy = ((real)2.0) * y;
            real j00 = ((real)1.0) + tp + ((real)2.0) * K.ap[0] * x + dx * (K.ap[0] + K.as_[0] + ((real)2.0) * K.as_[1] * r2);
            real j01 = ((real)2.0) * K.ap[1] * x + dy * (K.ap[0] + K.as_[0] + ((real)2.0) * K.as_[1] * r2);
            real j10 = ((real)2.0) * K.ap[0] * y + dx * (K.ap[1] + K.as_[2] + ((real)2.0) * K.as_[3] * r2);
            real j11 = ((real)1.0) + tp + ((real)2.0) * K.ap[1] * y + dy * (K.ap[1] + K.as_[2] + ((real)2.0) * K.as_[3] * r2);
            real invdet = ((real)1.0) / (j00 * j11 - j10 * j01);
            x -= (j11 * invdet) * ex + (-j01 * invdet) * ey;
            y -= (-j10 * invdet) * ex + (j00 * invdet) * ey;
            if (ex * ex + ey * ey < PREC(1e-28, 1e-13)) break;
        }
        real rd = sqrt(x * x + y * y);
        if (rd < ((real)1e-12)) {
            ray[0] = ray[1] = ((real)0.0);
            ray[2] = ((real)1.0);
            return;
        }
        real th = rd;
        for (int it = 0; it < 20; it++) {
            real t2 = th * th, a = ((real)1.0), da = ((real)1.0), p = t2;
            for (int i = 0; i < 6; i++) {
                a += K.ak[i] * p;
                da += (real)(2 * i + 3) * K.ak[i] * p;
                p *= t2;
            }
            real f = th * a - rd;
            th -= f / da;
            if (fabs(f) < PREC(1e-15, 1e-7)) break;
        }
        ray[0] = sin(th) * x / rd;
        ray[1] = sin(th) * y / rd;
        ray[2] = cos(th);
        return;
    }
    real mx = (px - K.cx) / K.fx, my = (py - K.cy) / K.fy;
    real rd = hypot(mx, my);
    real th = rd;
    for (int it = 0; it < 10; it++) {
        real t2 = th * th;
        real f = th * (((real)1.0) + t2 * (K.k[0] + t2 * (K.k[1] + t2 * (K.k[2] + t2 * K.k[3])))) - rd;
        real df = ((real)1.0) + t2 * (((real)3.0) * K.k[0] + t2 * (((real)5.0) * K.k[1] + t2 * (((real)7.0) * K.k[2] + t2 * ((real)9.0) * K.k[3])));
        th -= f / df;
    }
    if (rd < ((real)1e-12)) {
        ray[0] = ray[1] = ((real)0.0);
        ray[2] = ((real)1.0);
        return;
    }
    ray[0] = sin(th) * mx / rd;
    ray[1] = sin(th) * my / rd;
    ray[2] = cos(th);
}

__global__ void ph_newgeo_k(const PhNewQ* Q, int nq, const PhCamM* cams, PhNewPar P, PhJob* jobs, real2* places, PhNewR* out) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= nq) return;
    const PhNewQ q = Q[i];
    const PhCamM& K = cams[P.hc];
    const PhCamM& O = cams[1 - P.hc];
    PhNewR o;
    for (int e = 0; e < 9; e++) o.ray[e] = ((real)0.0);
    o.z[0] = o.z[1] = ((real)0.0);
    o.i2[0] = ((real)1.0); o.i2[1] = ((real)0.0); o.i2[2] = ((real)0.0); o.i2[3] = ((real)1.0);
    o.ok = 0;
    o.st = 0;
    o.np = 0;
    o.pad = 0;
    PhJob J;
    J.a[0] = ((real)1.0); J.a[1] = ((real)0.0); J.a[2] = ((real)0.0); J.a[3] = ((real)1.0);
    J.p[0] = q.u[0];
    J.p[1] = q.u[1];
    J.thr = P.thr;
    J.slot = q.slot;
    J.cam = 1 - P.hc;
    J.scam = P.hc;
    J.lev = 0;
    J.mode = 3;
    J.flags = P.corn ? 1 : 0;
    J.np = 0;
    J.p0 = i * PH_PMAX;
    ph_kb_unproj(K, q.u[0], q.u[1], o.ray);
    bool ok = true;
    if (P.hor_on) {
        // dw = R (Rc ray): Rc = rct'
        real cr[3];
        for (int a = 0; a < 3; a++) cr[a] = K.rct[a] * o.ray[0] + K.rct[3 + a] * o.ray[1] + K.rct[6 + a] * o.ray[2];
        real dw[3];
        for (int a = 0; a < 3; a++) dw[a] = P.xr[a] * cr[0] + P.xr[3 + a] * cr[1] + P.xr[6 + a] * cr[2];
        if (dw[2] > P.hor_sin * sqrt(dw[0] * dw[0] + dw[1] * dw[1] + dw[2] * dw[2])) ok = false;
    }
    if (ok) {
        // to_est: the estimator's coordinates of the pixel (cam.rs Camera::project of the ray at z = 1)
        real rn = sqrt(o.ray[0] * o.ray[0] + o.ray[1] * o.ray[1] + o.ray[2] * o.ray[2]);
        if (!(o.ray[2] > ((real)0.05) * rn)) ok = false;
        else {
            real x = o.ray[0] / o.ray[2], y = o.ray[1] / o.ray[2];
            if (P.kbe) {
                real r = hypot(x, y);
                if (r < ((real)1e-10)) {
                    o.z[0] = ((real)300.0) * x / P.sigma;
                    o.z[1] = ((real)300.0) * y / P.sigma;
                } else {
                    real t = atan2(r, ((real)1.0)), t2 = t * t;
                    real g = t * (((real)1.0) + ((real)0.01) * t2 - ((real)0.002) * t2 * t2);
                    real s = g / r;
                    o.z[0] = ((real)300.0) * s * x / P.sigma;
                    o.z[1] = ((real)300.0) * s * y / P.sigma;
                }
            } else {
                o.z[0] = ((real)300.0) * x / P.sigma;
                o.z[1] = ((real)300.0) * y / P.sigma;
            }
        }
    }
    if (ok) {
        ph_kb_unproj(K, q.u[0] + P.phd, q.u[1], o.ray + 3);
        ph_kb_unproj(K, q.u[0], q.u[1] + P.phd, o.ray + 6);
        o.ok = 1;
        if (P.stereo) {
            // stereo_pre: the rays in the other camera (r10 = Rc_o' Rc_h, t10 = Rc_o' (tc_h - tc_o))
            real r10[9];
            for (int a = 0; a < 3; a++)
                for (int b = 0; b < 3; b++) r10[3 * a + b] = O.rct[3 * a] * K.rct[3 * b] + O.rct[3 * a + 1] * K.rct[3 * b + 1] + O.rct[3 * a + 2] * K.rct[3 * b + 2];
            real dt[3] = {K.tc[0] - O.tc[0], K.tc[1] - O.tc[1], K.tc[2] - O.tc[2]};
            real t10[3];
            for (int a = 0; a < 3; a++) t10[a] = O.rct[3 * a] * dt[0] + O.rct[3 * a + 1] * dt[1] + O.rct[3 * a + 2] * dt[2];
            int st = 1;
            if (P.swarp) {
                real px[3], py[3];
                for (int j = 0; j < 3 && st == 1; j++) {
                    const real* r = o.ray + 3 * j;
                    real v[3];
                    for (int a = 0; a < 3; a++) v[a] = r10[3 * a] * r[0] + r10[3 * a + 1] * r[1] + r10[3 * a + 2] * r[2];
                    if (!ph_kb_proj(O, v[0], v[1], v[2], px[j], py[j])) st = 3;
                }
                if (st == 1) {
                    real c0x = (px[1] - px[0]) / P.phd, c0y = (py[1] - py[0]) / P.phd;
                    real c1x = (px[2] - px[0]) / P.phd, c1y = (py[2] - py[0]) / P.phd;
                    o.i2[0] = c0x; o.i2[1] = c1x; o.i2[2] = c0y; o.i2[3] = c1y;
                    real det = c0x * c1y - c1x * c0y;
                    real nrm = sqrt(c0x * c0x + c1x * c1x + c0y * c0y + c1y * c1y);
                    if (!(det > ((real)0.25) && det < ((real)4.0) && nrm < ((real)3.0))) st = 3;
                }
            }
            if (st == 1) {
                real b[3];
                for (int a = 0; a < 3; a++) b[a] = r10[3 * a] * o.ray[0] + r10[3 * a + 1] * o.ray[1] + r10[3 * a + 2] * o.ray[2];
                real rho = ((real)0.0);
                int k = 0;
                real2* pl = places + (size_t)i * PH_PMAX;
                while (k < 200 && rho <= P.rho_max) {
                    real u1, v1, u2, v2;
                    if (!ph_kb_proj(O, b[0] + rho * t10[0], b[1] + rho * t10[1], b[2] + rho * t10[2], u1, v1)) break;
                    real r2 = rho + ((real)1e-3);
                    if (!ph_kb_proj(O, b[0] + r2 * t10[0], b[1] + r2 * t10[1], b[2] + r2 * t10[2], u2, v2)) break;
                    pl[k] = make_real2(u1, v1);
                    rho += ((real)0.75) * ((real)1e-3) / fmax(hypot(u2 - u1, v2 - v1), ((real)1e-6));
                    k++;
                }
                o.np = k;
                J.a[0] = o.i2[0]; J.a[1] = o.i2[1]; J.a[2] = o.i2[2]; J.a[3] = o.i2[3];
                J.flags |= 2;
                J.np = k;
            }
            o.st = st;
        }
    }
    jobs[i] = J;
    out[i] = o;
}
extern "C" int gp_ph_newgeo_sizes(int* q, int* r, int* p) {
    *q = (int)sizeof(PhNewQ);
    *r = (int)sizeof(PhNewR);
    *p = (int)sizeof(PhNewPar);
    return 0;
}
extern "C" int gp_ph_newgeo(const void* q, int nq, const void* cams, const PhNewPar* P, void* jobs, void* places, void* out, void* s) {
    if (nq <= 0) return 0;
    ph_newgeo_k<<<(nq + 63) / 64, 64, 0, (cudaStream_t)s>>>((const PhNewQ*)q, nq, (const PhCamM*)cams, *P, (PhJob*)jobs, (real2*)places, (PhNewR*)out);
    return cudaGetLastError();
}

