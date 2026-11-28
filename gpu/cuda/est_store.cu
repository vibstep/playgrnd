// The point store resident on the device (core/src/dstore.rs): the rows of every point that has rows, kept on the
// device across frames, and the operations of the slide and of the solve on them.
//
// Layout: a point owns a slot; its rows (at most 3 once reduced) are rows 0..m-1 of the slot, each a row of W
// scalars: [point (LD) | dense (KCAP) | rhs], row (slot, r) at A + (3 slot + r) W, the rhs in column W - 1. The dense
// columns K..KCAP-1 of the rows in use are zero. Rows r >= m of a slot are not read.
//
// Kernels: one block per slot (or per group of slots), threads over the columns; reductions over rows in shared
// memory; no operation-order reproduction of the CPU (results agree with it to rounding).
#include <cuda_runtime.h>
#include <math.h>
#include <stdint.h>
#include "real.h"

#define RW(A, W, s, r) ((A) + ((size_t)(s) * 3 + (r)) * (W))

// ---- columns: new[x] = old[map[x]] (map -1: zero) for x < W - 1 (the rhs stays), on the rows in use of the slots
__global__ void k_store_map_cols(real* A, const int* M, int W, const int* slots, int ns, const int* map) {
    extern __shared__ unsigned char sh_raw[];
    real* row = (real*)sh_raw;
    int si = blockIdx.x;
    if (si >= ns) return;
    int s = slots[si], m = M[s];
    for (int r = 0; r < m; r++) {
        real* a = RW(A, W, s, r);
        for (int x = threadIdx.x; x < W - 1; x += blockDim.x) row[x] = a[x];
        __syncthreads();
        for (int x = threadIdx.x; x < W - 1; x += blockDim.x) {
            int o = map[x];
            a[x] = o >= 0 ? row[o] : ((real)0.0);
        }
        __syncthreads();
    }
}

// ---- the Gram matrix of the columns c0 .. c0+l-1 over the rows in use of the slots, in double: per block a partial
// (lower triangle, l x l row-major) into P[blockIdx.x]; the partials are summed in order by k_sum_partials

// the lower triangle of the Gram matrix of nr rows (double, in shared memory, row stride n) into out (n x n row-major,
// entries above the diagonal written 0); 2 x 2 tiles per thread
__device__ void gram_tiles(const double* blk, int nr, int n, double* out) {
    const int nt = (n + 1) / 2;
    for (int e = threadIdx.x; e < nt * nt; e += blockDim.x) {
        int ti = e / nt, tj = e % nt;
        int i0 = 2 * ti, j0 = 2 * tj;
        double s00 = 0.0, s01 = 0.0, s10 = 0.0, s11 = 0.0;
        if (tj <= ti) {
            bool i1 = i0 + 1 < n, j1 = j0 + 1 < n;
            for (int r = 0; r < nr; r++) {
                const double* b = blk + (size_t)r * n;
                double a0 = b[i0], a1 = i1 ? b[i0 + 1] : 0.0, c0 = b[j0], c1 = j1 ? b[j0 + 1] : 0.0;
                s00 += a0 * c0;
                s01 += a0 * c1;
                s10 += a1 * c0;
                s11 += a1 * c1;
            }
        }
        if (i0 < n && j0 < n) out[(size_t)i0 * n + j0] = tj <= ti ? s00 : 0.0;
        if (i0 < n && j0 + 1 < n) out[(size_t)i0 * n + j0 + 1] = (tj < ti) ? s01 : 0.0;
        if (i0 + 1 < n && j0 < n) out[(size_t)(i0 + 1) * n + j0] = tj <= ti ? s10 : 0.0;
        if (i0 + 1 < n && j0 + 1 < n) out[(size_t)(i0 + 1) * n + j0 + 1] = tj <= ti ? s11 : 0.0;
    }
}
#define GR_SLOTS 8
__global__ void k_store_gram(const real* A, const int* M, int W, const int* slots, int ns, int c0, int l, double* P) {
    extern __shared__ double shd[];
    int s0 = blockIdx.x * GR_SLOTS;
    int nr = 0;
    for (int q = 0; q < GR_SLOTS && s0 + q < ns; q++) {
        int s = slots[s0 + q], m = M[s];
        for (int r = 0; r < m; r++) {
            const real* a = RW(A, W, s, r) + c0;
            for (int x = threadIdx.x; x < l; x += blockDim.x) shd[nr * l + x] = (double)a[x];
            nr++;
        }
    }
    __syncthreads();
    gram_tiles(shd, nr, l, P + (size_t)blockIdx.x * l * l);
}
__global__ void k_sum_partials(const double* P, int nb, int n, double* out) {
    int e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e >= n) return;
    double acc = 0.0;
    for (int b = 0; b < nb; b++) acc += P[(size_t)b * n + e];
    out[e] = acc;
}

// ---- the columns c0 .. c0+l-1 of the rows in use times X (l x l, row-major: new_j = sum_q a_q X[q][j])
__global__ void k_store_rot(real* A, const int* M, int W, const int* slots, int ns, int c0, int l, const real* X) {
    extern __shared__ unsigned char sh_raw[];
    real* xs = (real*)sh_raw;
    real* v = xs + l * l;
    for (int e = threadIdx.x; e < l * l; e += blockDim.x) xs[e] = X[e];
    __syncthreads();
    int si = blockIdx.x;
    if (si >= ns) return;
    int s = slots[si], m = M[s];
    for (int r = 0; r < m; r++) {
        real* a = RW(A, W, s, r) + c0;
        for (int x = threadIdx.x; x < l; x += blockDim.x) v[x] = a[x];
        __syncthreads();
        for (int j = threadIdx.x; j < l; j += blockDim.x) {
            real acc = ((real)0.0);
            for (int q = 0; q < l; q++) acc += v[q] * xs[q * l + j];
            a[j] = acc;
        }
        __syncthreads();
    }
}

// ---- the solve's tables: per prior row (in the order of the solve) a0 a1 a2 d (rp) and its dense part as a column
// of CT (K x rows); one block per point
__global__ void k_store_gather(const real* A, const int* M, int W, int ld, int K, const int* slots, const int* zo, int np, real* rp, real* ct) {
    int a = blockIdx.x;
    if (a >= np) return;
    int s = slots[a], m = M[s], z = zo[a];
    for (int r = 0; r < m; r++) {
        const real* row = RW(A, W, s, r);
        if (threadIdx.x < 3) rp[4 * (size_t)(z + r) + threadIdx.x] = row[threadIdx.x];
        if (threadIdx.x == 3) rp[4 * (size_t)(z + r) + 3] = row[W - 1];
        for (int c = threadIdx.x; c < K; c += blockDim.x) ct[(size_t)(z + r) * K + c] = row[ld + c];
    }
}

// ---- rows of slots to a compact buffer and back: per slot 3 rows of W (out[q * 3 W ...])
__global__ void k_store_get(const real* A, int W, const int* slots, int ns, real* out) {
    int si = blockIdx.x;
    if (si >= ns) return;
    const real* a = RW(A, W, slots[si], 0);
    for (int x = threadIdx.x; x < 3 * W; x += blockDim.x) out[(size_t)si * 3 * W + x] = a[x];
}
__global__ void k_store_put(real* A, int* M, int W, const int* slots, const int* ms, int ns, const real* in) {
    int si = blockIdx.x;
    if (si >= ns) return;
    real* a = RW(A, W, slots[si], 0);
    for (int x = threadIdx.x; x < 3 * W; x += blockDim.x) a[x] = in[(size_t)si * 3 * W + x];
    if (threadIdx.x == 0) M[slots[si]] = ms[si];
}
// a store of another width: the old rows into the new layout (dense columns 0..K-1 and the rhs)
__global__ void k_store_widen(const real* A0, int W0, real* A1, int W1, int ld, int K, int nslot) {
    int s = blockIdx.x;
    if (s >= nslot) return;
    for (int r = 0; r < 3; r++) {
        const real* a = RW(A0, W0, s, r);
        real* b = RW(A1, W1, s, r);
        for (int x = threadIdx.x; x < W1; x += blockDim.x) {
            real v = ((real)0.0);
            if (x < ld + K) v = a[x];
            else if (x == W1 - 1) v = a[W0 - 1];
            b[x] = v;
        }
    }
}

// =====================================================================================================================
// Ingestion of observations (slide.rs `ingest_ob` for every wanted observation of a point, then `reduce_blocks`)
// =====================================================================================================================
// frame table (FT_N per frame): A = Rc' R' per camera (row-major 3x3 each), p, R (column-major), for the current
// estimate (offset 0) and for the linearization point (offset FS_LIN); then df6 = boxminus(x, lin)[0..6]
enum { FS_A = 0, FS_P = 27, FS_R = 30, FS_N = 39 };
enum { FT_X = 0, FT_LIN = FS_N, FT_DF = 2 * FS_N, FT_N = 2 * FS_N + 6 };
// frame ints: col, blk
// window constants: rct (3 x 9 row-major), tcc (3 x 3), rc (3 x 9), tc (3 x 3), caldelta (3 x 3), dtc (3 x 3), sigma,
// gate, huber, tol
enum { IW_RCT = 0, IW_TCC = 27, IW_RC = 36, IW_TC = 63, IW_CD = 72, IW_DTC = 81, IW_SIGMA = 90, IW_GATE = 91, IW_HUBER = 92, IW_TOL = 93, IW_N = 94 };
// window ints: cal_col[3], cal_t[3], fej, ld, K, W
enum { II_CC = 0, II_CT = 3, II_FEJ = 6, II_LD = 7, II_K = 8, II_W = 9, II_N = 10 };
// point ints: slot, m_old, o0, o1, hi, hcam, scr (offset of its scratch, in rows of W), pend (offset of its rows to the
// dense block, in rows of K + 1)
enum { IP_SLOT = 0, IP_M, IP_O0, IP_O1, IP_HI, IP_HCAM, IP_SCR, IP_PEND, IP_N };
// point reals: f (3), lin (3), ra (9, column-major), ca (3)
enum { RP_F = 0, RP_LIN = 3, RP_RA = 6, RP_CA = 15, RP_N = 18 };
// results per point (ints): new m, behind, gated, ingested, rows to the dense block
enum { IO_M = 0, IO_BEHIND, IO_GATE, IO_ING, IO_PEND, IO_N };

struct IngArgs {
    int np, pad;
    const int* ip;
    const real* rp;
    const int* oi;   // per observation: fi, cam
    const real* of;  // per observation: z0, z1, w
    const real* ft;
    const int* fi;   // per frame: col, blk
    const real* wc;
    const int* wi;
    real* A;
    int* M;
    real* scr;
    real* pend;
    int* out;
};

__device__ __forceinline__ void vm3(const real* r, const real* m, real* o) {
    o[0] = r[0] * m[0] + r[1] * m[3] + r[2] * m[6];
    o[1] = r[0] * m[1] + r[1] * m[4] + r[2] * m[7];
    o[2] = r[0] * m[2] + r[1] * m[5] + r[2] * m[8];
}
__device__ __forceinline__ void cross3(const real* a, const real* b, real* o) {
    o[0] = a[1] * b[2] - a[2] * b[1];
    o[1] = a[2] * b[0] - a[0] * b[2];
    o[2] = a[0] * b[1] - a[1] * b[0];
}

// The camera model of cam.rs (whitened ideal coordinates; KB=1 the equidistant-like polynomial) with its Jacobian
// (times w), as `Camera::project`. Returns false behind the camera.
__device__ bool project_kb(const real* q, real sigma, real w, real z0, real z1, real* res, real pi[2][3], bool jac) {
    real x = q[0], y = q[1], z = q[2];
    real qn = sqrt(x * x + y * y + z * z);
    if (!(z > ((real)1e-4) * qn)) return false;
    real r2 = x * x + y * y, r = sqrt(r2);
    real k = ((real)300.0) / sigma;
    if (r < ((real)1e-10)) {
        res[0] = w * (k * (x / z) - z0);
        res[1] = w * (k * (y / z) - z1);
        if (jac) {
            real jz = k / z * w;
            pi[0][0] = jz; pi[0][1] = 0; pi[0][2] = 0;
            pi[1][0] = 0; pi[1][1] = jz; pi[1][2] = 0;
        }
        return true;
    }
    real t = atan2(r, z);
    real t2 = t * t;
    real g = t * ((t2 * ((real)0.01) + ((real)1.0)) - t2 * t2 * ((real)0.002));
    real s = g / r;
    res[0] = (s * x * k - z0) * w;
    res[1] = (s * y * k - z1) * w;
    if (jac) {
        real dg = (t2 * ((real)0.03) + ((real)1.0)) - t2 * t2 * ((real)0.01);
        real rz = r2 + z * z;
        real dtdr = z / rz, dtdz = -(r / rz);
        real dsdr = dg * dtdr / r - g / r2;
        real dsdz = dg * dtdz / r;
        real c = dsdr / r;
        real f = w * k;
        pi[0][0] = (s + c * x * x) * f; pi[0][1] = c * x * y * f; pi[0][2] = dsdz * x * f;
        pi[1][0] = c * x * y * f; pi[1][1] = (s + c * y * y) * f; pi[1][2] = dsdz * y * f;
    }
    return true;
}

// q = Rc' (R' (Rw m + rho (ca - p)) - rho tc) for the observer frame table fo (FS layout), the chart ra (column-major),
// the origin ca; and what the Jacobians need
struct Geo {
    real q[3], ara[3][3], e[3], b[3];
};
__device__ void geo(const real* fo, int cam, const real* wc, const real* ra, const real* f, const real* ca, Geo& g) {
    const real* A = fo + FS_A + 9 * cam;
    const real* xp = fo + FS_P;
    const real* tcc = wc + IW_TCC + 3 * cam;
    const real* rc = wc + IW_RC + 9 * cam;
    real ram[9] = {ra[0], ra[3], ra[6], ra[1], ra[4], ra[7], ra[2], ra[5], ra[8]};
    vm3(A + 0, ram, g.ara[0]);
    vm3(A + 3, ram, g.ara[1]);
    vm3(A + 6, ram, g.ara[2]);
    real d[3] = {ca[0] - xp[0], ca[1] - xp[1], ca[2] - xp[2]};
    for (int i = 0; i < 3; i++) g.e[i] = (A[3 * i] * d[0] + A[3 * i + 1] * d[1] + A[3 * i + 2] * d[2]) - tcc[i];
    real rho = f[2];
    for (int c = 0; c < 3; c++) g.q[c] = (g.ara[c][0] * f[0] + g.ara[c][1] * f[1] + g.ara[c][2]) + g.e[c] * rho;
    // b = Rc (q + rho Rc' tc): rho x the point in the body frame
    real qb[3] = {g.q[0] + tcc[0] * rho, g.q[1] + tcc[1] * rho, g.q[2] + tcc[2] * rho};
    for (int i = 0; i < 3; i++) g.b[i] = rc[3 * i] * qb[0] + rc[3 * i + 1] * qb[1] + rc[3 * i + 2] * qb[2];
}
// the origin of a point: hosted, the camera hcam of the host frame table h; else ca of the point
__device__ void origin(const real* h, int hcam, const real* wc, const real* ca_pt, real* ca) {
    if (!h) {
        for (int i = 0; i < 3; i++) ca[i] = ca_pt[i];
        return;
    }
    const real* hr = h + FS_R;
    const real* tc = wc + IW_TC + 3 * hcam;
    for (int i = 0; i < 3; i++) ca[i] = h[FS_P + i] + ((hr[i] * tc[0] + hr[3 + i] * tc[1]) + hr[6 + i] * tc[2]);
}

#define ING_T 128
#define ING_MAXOBS 64

// one block per point: the rows of its observations (thread per observation), stacked under its old rows in its
// scratch, then the partial triangularization on the point's columns; rows kept back into the store, the others to
// the dense block
__global__ void __launch_bounds__(ING_T) k_ingest(IngArgs G) {
    int a = blockIdx.x;
    if (a >= G.np) return;
    const int* ip = G.ip + (size_t)a * IP_N;
    const real* pr = G.rp + (size_t)a * RP_N;
    const int ld = G.wi[II_LD], K = G.wi[II_K], W = G.wi[II_W];
    const int slot = ip[IP_SLOT], m0 = ip[IP_M], o0 = ip[IP_O0], o1 = ip[IP_O1], hi = ip[IP_HI], hcam = ip[IP_HCAM];
    const bool fej = G.wi[II_FEJ] != 0;
    real* T = G.scr + (size_t)ip[IP_SCR] * W;
    __shared__ int ok[ING_MAXOBS];
    __shared__ int pos[ING_MAXOBS + 1];
    __shared__ int cnt[3];
    const int no = o1 - o0;
    // old rows to the scratch
    for (int r = 0; r < m0; r++) {
        const real* src = RW(G.A, W, slot, r);
        for (int x = threadIdx.x; x < W; x += blockDim.x) T[(size_t)r * W + x] = src[x];
    }
    if (threadIdx.x < 3) cnt[threadIdx.x] = 0;
    __syncthreads();
    // per observation (thread): residual at the current estimates, Jacobians at the linearization points
    for (int j = threadIdx.x; j < no && j < ING_MAXOBS; j += blockDim.x) {
        int o = o0 + j;
        int fi = G.oi[2 * o], cam = G.oi[2 * o + 1];
        real z0 = G.of[3 * o], z1 = G.of[3 * o + 1], w = G.of[3 * o + 2];
        const real* fx = G.ft + (size_t)fi * FT_N + FT_X;
        const real* fl = G.ft + (size_t)fi * FT_N + FT_LIN;
        const real* hx = hi >= 0 ? G.ft + (size_t)hi * FT_N + FT_X : nullptr;
        const real* hl = hi >= 0 ? G.ft + (size_t)hi * FT_N + ((fej && G.fi[2 * hi + 1]) ? FT_LIN : FT_X) : nullptr;
        real sigma = G.wc[IW_SIGMA];
        // residual at the current estimates
        real ca[3];
        origin(hx, hcam, G.wc, pr + RP_CA, ca);
        Geo gc;
        geo(fx, cam, G.wc, pr + RP_RA, pr + RP_F, ca, gc);
        real r[2], pi[2][3];
        int st = 0;
        if (!project_kb(gc.q, sigma, w, z0, z1, r, pi, false)) st = 1;
        real n = sqrt(r[0] * r[0] + r[1] * r[1]);
        // Jacobians at the linearization points (FEJ) or at the current estimates
        const real* fo = fej ? fl : fx;
        const real* pf = fej ? pr + RP_LIN : pr + RP_F;
        real cal[3];
        origin(hl, hcam, G.wc, pr + RP_CA, cal);
        Geo gl;
        geo(fo, cam, G.wc, pr + RP_RA, pf, cal, gl);
        real r2[2];
        if (st == 0 && !project_kb(gl.q, sigma, w, z0, z1, r2, pi, true)) st = 1;
        if (st == 0 && G.wc[IW_GATE] > ((real)0.0) && n > G.wc[IW_GATE]) st = 2;
        ok[j] = st == 0;
        if (st == 1) atomicAdd(&cnt[0], 1);
        if (st == 2) atomicAdd(&cnt[1], 1);
        if (st != 0) continue;
        real huber = G.wc[IW_HUBER];
        real sw = (huber > ((real)0.0) && n > huber) ? sqrt(huber / n) : ((real)1.0);
        real rho = pf[2];
        const real* A = fo + FS_A + 9 * cam;
        const real* rct = G.wc + IW_RCT + 9 * cam;
        real jf[2][3], jx[2][6], jc[2][3], jt[2][3], jh[2][6], jth[2][3];
        for (int q = 0; q < 2; q++) {
            for (int c = 0; c < 2; c++) jf[q][c] = pi[q][0] * gl.ara[0][c] + pi[q][1] * gl.ara[1][c] + pi[q][2] * gl.ara[2][c];
            jf[q][2] = pi[q][0] * gl.e[0] + pi[q][1] * gl.e[1] + pi[q][2] * gl.e[2];
            real pa[3], prc[3], cr[3];
            vm3(pi[q], A, pa);
            vm3(pi[q], rct, prc);
            cross3(prc, gl.b, cr);
            for (int c = 0; c < 3; c++) {
                jx[q][c] = -(pa[c] * rho);
                jx[q][3 + c] = cr[c];
                jt[q][c] = -(prc[c] * rho);
            }
            cross3(pi[q], gl.q, jc[q]);
            if (hl) {
                const real* hr = hl + FS_R;
                real hrm[9] = {hr[0], hr[3], hr[6], hr[1], hr[4], hr[7], hr[2], hr[5], hr[8]};
                const real* tch = G.wc + IW_TC + 3 * hcam;
                real lever[3] = {rho * tch[0], rho * tch[1], rho * tch[2]};
                real pah[3], h[3];
                vm3(pa, hrm, pah);
                cross3(lever, pah, h);
                for (int c = 0; c < 3; c++) {
                    jh[q][c] = pa[c] * rho;
                    jh[q][3 + c] = h[c];
                    jth[q][c] = pah[c] * rho;
                }
            }
        }
        // the right-hand side: J (estimate - linearization point) - r
        const real* df = G.ft + (size_t)fi * FT_N + FT_DF;
        real rhs[2];
        for (int q = 0; q < 2; q++) {
            real v = (jf[q][0] * (pr[RP_F] - pr[RP_LIN]) + jf[q][1] * (pr[RP_F + 1] - pr[RP_LIN + 1])) + jf[q][2] * (pr[RP_F + 2] - pr[RP_LIN + 2]);
            for (int c = 0; c < 6; c++) v += jx[q][c] * df[c];
            v -= r[q];
            if (hl) {
                const real* dh = G.ft + (size_t)hi * FT_N + FT_DF;
                for (int c = 0; c < 6; c++) v += jh[q][c] * dh[c];
            }
            if (G.wi[II_CC + cam] >= 0)
                for (int c = 0; c < 3; c++) v += jc[q][c] * G.wc[IW_CD + 3 * cam + c];
            if (G.wi[II_CT + cam] >= 0)
                for (int c = 0; c < 3; c++) v += jt[q][c] * G.wc[IW_DTC + 3 * cam + c];
            if (hl && G.wi[II_CT + hcam] >= 0)
                for (int c = 0; c < 3; c++) v += jth[q][c] * G.wc[IW_DTC + 3 * hcam + c];
            rhs[q] = v;
        }
        // the two rows, at their place after the old rows and the rows of the observations before this one that
        // are used (counted after the loop: written to a provisional place j, compacted below)
        real* R0 = T + (size_t)(m0 + 2 * j) * W;
        real* R1 = R0 + W;
        for (int x = 0; x < W; x++) {
            R0[x] = ((real)0.0);
            R1[x] = ((real)0.0);
        }
        int fc = ld + G.fi[2 * fi];
        for (int c = 0; c < 3; c++) {
            R0[c] = sw * jf[0][c];
            R1[c] = sw * jf[1][c];
        }
        for (int c = 0; c < 6; c++) {
            R0[fc + c] = sw * jx[0][c];
            R1[fc + c] = sw * jx[1][c];
        }
        if (hl) {
            int hc = ld + G.fi[2 * hi];
            for (int c = 0; c < 6; c++) {
                R0[hc + c] += sw * jh[0][c];
                R1[hc + c] += sw * jh[1][c];
            }
        }
        if (G.wi[II_CC + cam] >= 0) {
            int cc = ld + G.wi[II_CC + cam];
            for (int c = 0; c < 3; c++) {
                R0[cc + c] = sw * jc[0][c];
                R1[cc + c] = sw * jc[1][c];
            }
        }
        if (G.wi[II_CT + cam] >= 0) {
            int ct = ld + G.wi[II_CT + cam];
            for (int c = 0; c < 3; c++) {
                R0[ct + c] += sw * jt[0][c];
                R1[ct + c] += sw * jt[1][c];
            }
        }
        if (hl && G.wi[II_CT + hcam] >= 0) {
            int ct = ld + G.wi[II_CT + hcam];
            for (int c = 0; c < 3; c++) {
                R0[ct + c] += sw * jth[0][c];
                R1[ct + c] += sw * jth[1][c];
            }
        }
        R0[W - 1] = sw * rhs[0];
        R1[W - 1] = sw * rhs[1];
    }
    __syncthreads();
    // compaction of the rows of the observations used, in their order
    if (threadIdx.x == 0) {
        int p = 0;
        for (int j = 0; j < no && j < ING_MAXOBS; j++) {
            pos[j] = p;
            p += ok[j];
        }
        pos[no < ING_MAXOBS ? no : ING_MAXOBS] = p;
        cnt[2] = p;
    }
    __syncthreads();
    const int nu = cnt[2];
    for (int j = 0; j < no && j < ING_MAXOBS; j++) {
        if (!ok[j] || pos[j] == j) continue;  // (pos[j] <= j: moving rows up in order is safe)
        for (int q = 0; q < 2; q++) {
            const real* src = T + (size_t)(m0 + 2 * j + q) * W;
            real* dst = T + (size_t)(m0 + 2 * pos[j] + q) * W;
            for (int x = threadIdx.x; x < W; x += blockDim.x) dst[x] = src[x];
        }
        __syncthreads();
    }
    const int m = m0 + 2 * nu;
    int* out = G.out + (size_t)a * IO_N;
    if (threadIdx.x == 0) {
        out[IO_BEHIND] = cnt[0];
        out[IO_GATE] = cnt[1];
        out[IO_ING] = nu;
    }
    // reduce_blocks (min_rows 3): m <= 3 stays as it is
    if (m <= 3) {
        for (int r = m0; r < m; r++) {
            real* dst = RW(G.A, W, slot, r);
            for (int x = threadIdx.x; x < W; x += blockDim.x) dst[x] = T[(size_t)r * W + x];
        }
        if (threadIdx.x == 0) {
            G.M[slot] = m;
            out[IO_M] = m;
            out[IO_PEND] = 0;
        }
        return;
    }
    // partial_qr(T, ld, tol): Householder on the point's columns, rank decided against the largest entry there
    __shared__ real red[ING_T];
    __shared__ real sc[4];
    real lmax = ((real)0.0);
    for (int e = threadIdx.x; e < m * ld; e += blockDim.x) {
        real y = fabs(T[(size_t)(e / ld) * W + (e % ld)]);
        if (y > lmax) lmax = y;
    }
    red[threadIdx.x] = lmax;
    __syncthreads();
    for (int s = blockDim.x / 2; s > 0; s >>= 1) {
        if (threadIdx.x < s) red[threadIdx.x] = fmax(red[threadIdx.x], red[threadIdx.x + s]);
        __syncthreads();
    }
    const real scale = red[0];
    __syncthreads();
    const real tol = G.wc[IW_TOL];
    int piv = 0;
    for (int c = 0; c < ld && piv < m; c++) {
        // norm of the column below piv
        real acc = ((real)0.0);
        for (int r = piv + threadIdx.x; r < m; r += blockDim.x) {
            real v = T[(size_t)r * W + c];
            acc += v * v;
        }
        red[threadIdx.x] = acc;
        __syncthreads();
        for (int s = blockDim.x / 2; s > 0; s >>= 1) {
            if (threadIdx.x < s) red[threadIdx.x] += red[threadIdx.x + s];
            __syncthreads();
        }
        real nrm = sqrt(red[0]);
        __syncthreads();
        if (!(nrm > tol * scale) || nrm == ((real)0.0)) {
            for (int r = piv + threadIdx.x; r < m; r += blockDim.x) T[(size_t)r * W + c] = ((real)0.0);
            __syncthreads();
            continue;
        }
        if (m - piv > 1) {
            // v = column below piv with v0 - alpha; kk = 2 / |v|^2
            if (threadIdx.x == 0) {
                real v0 = T[(size_t)piv * W + c];
                real alpha = v0 > ((real)0.0) ? -nrm : nrm;
                real vn2 = red[0] - v0 * v0 + (v0 - alpha) * (v0 - alpha);
                sc[0] = alpha;
                sc[1] = v0 - alpha;
                sc[2] = vn2 > ((real)0.0) ? ((real)2.0) / vn2 : ((real)0.0);
            }
            __syncthreads();
            const real alpha = sc[0], v0 = sc[1], kk = sc[2];
            // every column j > c: cj -= kk (v . cj) v (column c itself becomes alpha e_piv)
            for (int j = c + 1 + threadIdx.x; j < W; j += blockDim.x) {
                real dot = v0 * T[(size_t)piv * W + j];
                for (int r = piv + 1; r < m; r++) dot += T[(size_t)r * W + c] * T[(size_t)r * W + j];
                real wv = kk * dot;
                T[(size_t)piv * W + j] -= wv * v0;
                for (int r = piv + 1; r < m; r++) T[(size_t)r * W + j] -= wv * T[(size_t)r * W + c];
            }
            __syncthreads();
            if (threadIdx.x == 0) T[(size_t)piv * W + c] = alpha;
            for (int r = piv + 1 + threadIdx.x; r < m; r += blockDim.x) T[(size_t)r * W + c] = ((real)0.0);
            __syncthreads();
        }
        piv++;
    }
    // rows 0..piv-1 to the store; the others ([dense | rhs]) to the dense block
    for (int r = 0; r < piv; r++) {
        real* dst = RW(G.A, W, slot, r);
        for (int x = threadIdx.x; x < W; x += blockDim.x) dst[x] = T[(size_t)r * W + x];
    }
    real* P = G.pend + (size_t)ip[IP_PEND] * (K + 1);
    for (int r = piv; r < m; r++) {
        for (int x = threadIdx.x; x <= K; x += blockDim.x) P[(size_t)(r - piv) * (K + 1) + x] = x < K ? T[(size_t)r * W + ld + x] : T[(size_t)r * W + W - 1];
    }
    if (threadIdx.x == 0) {
        G.M[slot] = piv;
        out[IO_M] = piv;
        out[IO_PEND] = m - piv;
    }
}

// ---- the value of points from their 3 rows (no raw observations): R_kk (3 x 3, row-major) and d - C dl
__global__ void k_store_values(const real* A, int W, int ld, int K, const int* slots, int ns, const real* dl, real* out) {
    int si = blockIdx.x;
    if (si >= ns) return;
    int s = slots[si];
    __shared__ real red[3][64];
    for (int r = 0; r < 3; r++) {
        const real* row = RW(A, W, s, r);
        real acc = ((real)0.0);
        for (int c = threadIdx.x; c < K; c += blockDim.x) acc += row[ld + c] * dl[c];
        red[r][threadIdx.x] = acc;
    }
    __syncthreads();
    if (threadIdx.x < 3) {
        int r = threadIdx.x;
        const real* row = RW(A, W, s, r);
        real acc = ((real)0.0);
        for (int t = 0; t < blockDim.x; t++) acc += red[r][t];
        real* o = out + (size_t)si * 12;
        o[9 + r] = row[W - 1] - acc;
        for (int c = 0; c < 3; c++) o[3 * r + c] = row[c];
    }
}


// ---- the Gram matrix (double, lower triangle in row-major n x n) of the rows of a dense matrix P (np x n, row-major):
// per block of GD_ROWS rows a partial into P[blockIdx.x]; summed in order by k_sum_partials
// (rows per block: 24, fewer when the rows are long; shared memory 40 kB at most)
__host__ __device__ inline int gd_rows(int n) { return max(1, min(40, 5000 / max(n, 1))); }
__global__ void k_gram_dense(const real* Pm, int np, int n, double* part) {
    extern __shared__ double shd[];
    int rpb = gd_rows(n);
    int r0 = blockIdx.x * rpb, nr = min(rpb, np - r0);
    for (int e = threadIdx.x; e < nr * n; e += blockDim.x) shd[e] = (double)Pm[(size_t)r0 * n + e];
    __syncthreads();
    gram_tiles(shd, nr, n, part + (size_t)blockIdx.x * n * n);
}

// the rows the points gave up, compacted in the order of the points (deterministic): offsets by a scan (one thread),
// then a block per point copies its rows; the number of rows in cnt[0]
__global__ void k_pend_scan(const int* out, int np, int* off, int* cnt) {
    // (one block of 1024: each thread sums a run of consecutive points, the runs are scanned in shared memory)
    __shared__ int part[1024];
    int per = (np + blockDim.x - 1) / blockDim.x;
    int a = threadIdx.x * per, b = min(np, a + per);
    int sum = 0;
    for (int q = a; q < b; q++) sum += out[(size_t)q * IO_N + IO_PEND];
    part[threadIdx.x] = sum;
    __syncthreads();
    for (int d = 1; d < blockDim.x; d <<= 1) {
        int v = threadIdx.x >= d ? part[threadIdx.x - d] : 0;
        __syncthreads();
        part[threadIdx.x] += v;
        __syncthreads();
    }
    int r = part[threadIdx.x] - sum;
    for (int q = a; q < b; q++) {
        off[q] = r;
        r += out[(size_t)q * IO_N + IO_PEND];
    }
    if (threadIdx.x == blockDim.x - 1) cnt[0] = part[threadIdx.x];
}
__global__ void k_pend_compact(const real* pend, const int* ip, const int* out, const int* off, int np, int n, real* dst) {
    int q = blockIdx.x;
    if (q >= np) return;
    int nr = out[(size_t)q * IO_N + IO_PEND];
    const real* src = pend + (size_t)ip[(size_t)q * IP_N + IP_PEND] * n;
    real* d = dst + (size_t)off[q] * n;
    for (int e = threadIdx.x; e < nr * n; e += blockDim.x) d[e] = src[e];
}
__global__ void k_gram_dense_c(const real* Pm, const int* cnt, int n, double* part) {
    extern __shared__ double shd[];
    int rpb = gd_rows(n);
    int r0 = blockIdx.x * rpb, nr = max(0, min(rpb, cnt[0] - r0));
    for (int e = threadIdx.x; e < nr * n; e += blockDim.x) shd[e] = (double)Pm[(size_t)r0 * n + e];
    __syncthreads();
    gram_tiles(shd, nr, n, part + (size_t)blockIdx.x * n * n);
}

// ---- change of host (slide.rs `rehost`, the rows of a point whose host frame leaves): per point (RH_N reals) the
// Jacobian of the old parameters by the new (pf, 3 x 3 row-major), the blocks C = pc J on the columns of the old host,
// of the new host and of the camera position (3 x 6, 3 x 6, 3 x 3 row-major: the rows gain ap C), the deviations of the
// point before and after (3 + 3); ints: slot, first column of the old host, of the new host, of the camera position
// (-1: none). The rhs keeps the residual of every row. One warp per point.
enum { RH_PF = 0, RH_CO = 9, RH_CF = 27, RH_CT = 45, RH_DO = 54, RH_DN = 57, RH_N = 60 };
__global__ void k_store_rehost(real* A, const int* M, int W, int ld, int K, int np, const int* ip, const real* rp, const real* dl) {
    int lane = threadIdx.x & 31, a = blockIdx.x * 4 + (threadIdx.x >> 5);
    if (a >= np) return;
    const int* q = ip + 4 * a;
    const real* g = rp + (size_t)a * RH_N;
    int s = q[0], oc = ld + q[1], fc = ld + q[2], tc = q[3] >= 0 ? ld + q[3] : -1;
    int m = M[s];
    for (int r = 0; r < m; r++) {
        real* row = A + ((size_t)s * 3 + r) * W;
        real ap[3] = {row[0], row[1], row[2]};
        // the residual of the row: ap dev_old + C dl - d
        real acc = ((real)0.0);
        for (int c = lane; c < K; c += 32) acc += row[ld + c] * dl[c];
        for (int o = 16; o > 0; o >>= 1) acc += __shfl_xor_sync(0xffffffffu, acc, o);
        real eold = ((ap[0] * g[RH_DO] + ap[1] * g[RH_DO + 1]) + ap[2] * g[RH_DO + 2]) + acc - row[W - 1];
        __syncwarp();
        // the columns of the two hosts and of the camera position
        if (lane < 6) {
            row[oc + lane] += (ap[0] * g[RH_CO + lane] + ap[1] * g[RH_CO + 6 + lane]) + ap[2] * g[RH_CO + 12 + lane];
        }
        __syncwarp();
        if (lane < 6) {
            row[fc + lane] -= (ap[0] * g[RH_CF + lane] + ap[1] * g[RH_CF + 6 + lane]) + ap[2] * g[RH_CF + 12 + lane];
        }
        __syncwarp();
        if (tc >= 0 && lane < 3) {
            row[tc + lane] += (ap[0] * g[RH_CT + lane] + ap[1] * g[RH_CT + 3 + lane]) + ap[2] * g[RH_CT + 6 + lane];
        }
        __syncwarp();
        real an[3];
        for (int c = 0; c < 3; c++) an[c] = (ap[0] * g[RH_PF + c] + ap[1] * g[RH_PF + 3 + c]) + ap[2] * g[RH_PF + 6 + c];
        if (lane < 3) row[lane] = an[lane];
        acc = ((real)0.0);
        for (int c = lane; c < K; c += 32) acc += row[ld + c] * dl[c];
        for (int o = 16; o > 0; o >>= 1) acc += __shfl_xor_sync(0xffffffffu, acc, o);
        __syncwarp();
        if (lane == 0) row[W - 1] = ((an[0] * g[RH_DN] + an[1] * g[RH_DN + 1]) + an[2] * g[RH_DN + 2]) + acc - eold;
        __syncwarp();
    }
}

extern "C" {
static cudaStream_t S(void* s) { return (cudaStream_t)s; }
int gp_store_map_cols(real* A, const int* M, int W, const int* slots, int ns, const int* map, void* s) {
    if (ns == 0) return 0;
    k_store_map_cols<<<ns, 128, (size_t)W * sizeof(real), S(s)>>>(A, M, W, slots, ns, map);
    return cudaGetLastError();
}
int gp_store_gram(const real* A, const int* M, int W, const int* slots, int ns, int c0, int l, double* P, double* out, void* s) {
    int nb = (ns + GR_SLOTS - 1) / GR_SLOTS;
    if (nb == 0) return cudaMemsetAsync(out, 0, sizeof(double) * l * l, S(s));
    k_store_gram<<<nb, 256, (size_t)3 * GR_SLOTS * l * sizeof(double), S(s)>>>(A, M, W, slots, ns, c0, l, P);
    k_sum_partials<<<(l * l + 127) / 128, 128, 0, S(s)>>>(P, nb, l * l, out);
    return cudaGetLastError();
}
int gp_store_gram_blocks(int ns) { return (ns + GR_SLOTS - 1) / GR_SLOTS; }
int gp_store_rot(real* A, const int* M, int W, const int* slots, int ns, int c0, int l, const real* X, void* s) {
    if (ns == 0) return 0;
    k_store_rot<<<ns, 64, (size_t)(l * l + l) * sizeof(real), S(s)>>>(A, M, W, slots, ns, c0, l, X);
    return cudaGetLastError();
}
int gp_store_gather(const real* A, const int* M, int W, int ld, int K, const int* slots, const int* zo, int np, real* rp, real* ct, void* s) {
    if (np == 0) return 0;
    k_store_gather<<<np, 64, 0, S(s)>>>(A, M, W, ld, K, slots, zo, np, rp, ct);
    return cudaGetLastError();
}
int gp_store_get(const real* A, int W, const int* slots, int ns, real* out, void* s) {
    if (ns == 0) return 0;
    k_store_get<<<ns, 128, 0, S(s)>>>(A, W, slots, ns, out);
    return cudaGetLastError();
}
int gp_store_put(real* A, int* M, int W, const int* slots, const int* ms, int ns, const real* in, void* s) {
    if (ns == 0) return 0;
    k_store_put<<<ns, 128, 0, S(s)>>>(A, M, W, slots, ms, ns, in);
    return cudaGetLastError();
}
int gp_store_widen(const real* A0, int W0, real* A1, int W1, int ld, int K, int nslot, void* s) {
    if (nslot == 0) return 0;
    k_store_widen<<<nslot, 128, 0, S(s)>>>(A0, W0, A1, W1, ld, K, nslot);
    return cudaGetLastError();
}
int gp_store_ingest(const IngArgs* g, void* s) {
    if (g->np == 0) return 0;
    k_ingest<<<g->np, ING_T, 0, S(s)>>>(*g);
    return cudaGetLastError();
}
int gp_store_values(const real* A, int W, int ld, int K, const int* slots, int ns, const real* dl, real* out, void* s) {
    if (ns == 0) return 0;
    k_store_values<<<ns, 64, 0, S(s)>>>(A, W, ld, K, slots, ns, dl, out);
    return cudaGetLastError();
}
int gp_ing_sizes() { return (int)sizeof(IngArgs); }
int gp_store_rehost(real* A, const int* M, int W, int ld, int K, int np, const int* ip, const real* rp, const real* dl, void* s) {
    if (np == 0) return 0;
    k_store_rehost<<<(np + 3) / 4, 128, 0, S(s)>>>(A, M, W, ld, K, np, ip, rp, dl);
    return cudaGetLastError();
}
// the Gram matrix of the rows given up by an ingestion (pend: at most `maxrows` rows of n at the points' offsets)
int gp_gram_pend(const real* pend, const int* ip, const int* out, int np, int maxrows, int n, int* off, int* cnt, real* comp, double* part, double* res, void* s) {
    int nb = (maxrows + gd_rows(n) - 1) / gd_rows(n);
    if (np == 0 || nb == 0) return cudaMemsetAsync(res, 0, sizeof(double) * n * n, S(s));
    k_pend_scan<<<1, 1024, 0, S(s)>>>(out, np, off, cnt);
    k_pend_compact<<<np, 128, 0, S(s)>>>(pend, ip, out, off, np, n, comp);
    k_gram_dense_c<<<nb, 256, (size_t)gd_rows(n) * n * sizeof(double), S(s)>>>(comp, cnt, n, part);
    k_sum_partials<<<(n * n + 127) / 128, 128, 0, S(s)>>>(part, nb, n * n, res);
    return cudaGetLastError();
}
int gp_gram_dense_blocks(int np, int n) { return (np + gd_rows(n) - 1) / gd_rows(n); }
int gp_gram_dense(const real* Pm, int np, int n, double* part, double* out, void* s) {
    int nb = (np + gd_rows(n) - 1) / gd_rows(n);
    if (nb == 0) return cudaMemsetAsync(out, 0, sizeof(double) * n * n, S(s));
    k_gram_dense<<<nb, 256, (size_t)gd_rows(n) * n * sizeof(double), S(s)>>>(Pm, np, n, part);
    k_sum_partials<<<(n * n + 127) / 128, 128, 0, S(s)>>>(part, nb, n * n, out);
    return cudaGetLastError();
}
}
