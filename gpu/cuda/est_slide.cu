// The elimination of dense scalars on the device (core/src/elim.rs, `elim_scalars_block` when all the scalars
// go in one pass over the points): the census of the points (`first_coupled`), and per coupled point the small store
// (`init_store`), the reflections scalar after scalar with the coupling test (`StepJob::point`, `apply`), and the new
// rows (`combine`). One thread per point, the CPU's arithmetic operation by operation (including `mat::dot` of short
// vectors: four running sums; compiled without contraction): the new rows are the CPU's bits.
#include <cuda_runtime.h>
#include <math.h>
#include <stdint.h>
#include "real.h"

struct ElimArgs {
    int ne, ld, k, nco, pol, npts, ncp, pad;
    // all the points with rows: rows (column-major m x (ld + k)) at aoff, rhs at doff, m
    const real* A;
    const real* D;
    const long long* aoff;
    const int* doff;
    const int* m;
    // census out: first coupled scalar, largest entry on the columns that stay, bits
    int* t1;
    real* a0;
    unsigned long long* alone;
    // eliminated columns (ne), flags (k), the columns that stay (k - ne)
    const int* ecols;
    const int* is_e;
    const int* keep;
    // coupled points: index in the set of all, known flag; the tables of the scalars
    const int* cp;
    const int* known;
    const real* tab_s;  // ne x ne
    const real* tab_f;  // ne x ne
    const real* par;    // ne x 4: wk, sw, fmax, rmax
    const real* rvv;    // ne
    const real* rrows;  // ne x (nco + 1)
    const real* rsmax;  // ne
    // scratch and results per coupled point: the store (m x nc at soff), the new rows (m x (nco + 1) at ooff),
    // statistics (ne x 2), void flag
    real* store;
    const long long* soff;
    real* out;
    const long long* ooff;
    real* stat;
    int* bad;
};

__device__ __forceinline__ real amax_r(const real* x, int n, int stride) {
    real m = ((real)0.0);
    for (int i = 0; i < n; i++) {
        real y = fabs(x[(size_t)i * stride]);
        if (y > m) m = y;
    }
    return m;
}

// `mat::dot` for vectors shorter than 32 (dot_scalar: four running sums)
__device__ __forceinline__ real dot_s(const real* a, const real* b, int n) {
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

// The rows of a point: column-major m x (ld + k) and the rhs apart (the uploaded rows), or rows of the resident
// store (est_store.cu: row r at base + r W, the rhs in column W - 1)
struct ColMajor {
    const real* a;
    const real* d;
    int m;
    __device__ __forceinline__ real at(int r, int c) const { return a[(size_t)c * m + r]; }
    __device__ __forceinline__ real rhs(int r) const { return d[r]; }
};
struct StoreRows {
    const real* b;
    int W;
    __device__ __forceinline__ real at(int r, int c) const { return b[(size_t)r * W + c]; }
    __device__ __forceinline__ real rhs(int r) const { return b[(size_t)r * W + W - 1]; }
};

// ---- census: per point (thread)
template <class R>
__device__ void census1(const ElimArgs& E, int i, int m, const R& a) {
    int ld = E.ld, ne = E.ne;
    real rest = ((real)0.0);
    for (int c = 0; c < ld; c++)
        for (int r = 0; r < m; r++) {
            real y = fabs(a.at(r, c));
            if (y > rest) rest = y;
        }
    for (int c = 0; c < E.k; c++) {
        if (E.is_e[c]) continue;
        for (int r = 0; r < m; r++) {
            real y = fabs(a.at(r, ld + c));
            if (y > rest) rest = y;
        }
    }
    real live = rest;
    int first = ne;
    unsigned long long alone = 0;
    for (int t = ne - 1; t >= 0; t--) {
        real ce = ((real)0.0);
        for (int r = 0; r < m; r++) {
            real y = fabs(a.at(r, ld + E.ecols[t]));
            if (y > ce) ce = y;
        }
        if (ce > live) live = ce;
        if (ce > PREC(1e-13, 1e-10) * live) {
            first = t;
            if (t < 64) alone |= 1ull << t;
        }
    }
    E.t1[i] = first;
    E.a0[i] = rest;
    E.alone[i] = alone;
}
__global__ void k_census(ElimArgs E) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= E.npts) return;
    census1(E, i, E.m[i], ColMajor{E.A + E.aoff[i], E.D + E.doff[i], E.m[i]});
}
// (resident store: E.A the store, E.m the rows per slot, E.cp unused here; slots of the points in E.aoff as slot
//  numbers, W in E.pad)
__global__ void k_census_s(ElimArgs E, const int* slots) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= E.npts) return;
    int s = slots[i];
    census1(E, i, E.m[s], StoreRows{E.A + (size_t)s * 3 * E.pad, E.pad});
}

struct WP {
    int m, base, cpl, t1, known;
    real ub, a0;
    unsigned long long alone;
};

// the rows of a point as they are now, on the columns that stay [point | dense | rhs] (`combine`), into o
template <class R>
__device__ void combine(const ElimArgs& E, const real* rows, const WP& p, const R& a, real* o) {
    const int ne = E.ne, ld = E.ld, m = p.m, nc = 2 * ne + ld + m, w1 = E.nco + 1;
    for (int i = 0; i < m; i++) {
        const real* pr = rows + (size_t)((p.base + i) % m) * nc;
        real* oi = o + (size_t)i * w1;
        for (int x = 0; x < w1; x++) oi[x] = ((real)0.0);
        for (int j = 0; j < m; j++) {
            real c = pr[ne + ld + j];
            if (c != ((real)0.0)) {
                for (int x = 0; x < w1; x++) {
                    real sv = x < ld ? a.at(j, x) : (x < E.nco ? a.at(j, ld + E.keep[x - ld]) : a.rhs(j));
                    oi[x] += c * sv;
                }
            }
        }
        for (int s = 0; s < ne; s++) {
            real c = pr[ne + ld + m + s];
            if (c != ((real)0.0)) {
                const real* rr = E.rrows + (size_t)s * w1;
                for (int x = 0; x < w1; x++) oi[x] += c * rr[x];
            }
        }
    }
}

#define VMAX 17
#define WMAX 160

// `apply` of scalar t: the point's rows take its copy of the dense row (statistics into st[t])
__device__ void apply(const ElimArgs& E, int t, real* rows, WP& p, real* st, real* app) {
    const int ne = E.ne, ld = E.ld, m = p.m, nc = 2 * ne + ld + m;
    const int st_col = ne + ld + m + t;
    const real rvv = E.rvv[t];
    int ph[16];
    for (int i = 0; i < m; i++) ph[i] = ((p.base + i) % m) * nc;
    real v[VMAX];
    for (int i = 0; i < m; i++) v[i] = rows[ph[i] + t];
    real ca = ((real)0.0);
    for (int i = 0; i < m; i++) {
        real y = fabs(v[i]);
        if (y > ca) ca = y;
    }
    real c2 = ((real)0.0);
    for (int i = 0; i < m; i++) c2 += v[i] * v[i];
    real coup = c2 / (rvv * rvv);
    const real* par = E.par + 4 * t;
    if (E.pol == 2 || p.known) {
        const real* f = E.tab_f + (size_t)t * ne;
        for (int i = 0; i < m; i++) {
            for (int c = t + 1; c < ne; c++) rows[ph[i] + c] += v[i] * f[c];
            rows[ph[i] + st_col] += -(v[i] / rvv);
        }
        p.ub = (p.ub + par[2] * ca) * (((real)1.0) + PREC(1e-9, 1e-5));
        st[2 * t] = ((real)1.0);
        st[2 * t + 1] = coup;
        return;
    }
    const real* srow = E.tab_s + (size_t)t * ne;
    for (int c = t; c < ne; c++) app[c] = srow[c];
    app[st_col] = par[1];
    v[m] = app[t];
    real nrm = sqrt(dot_s(v, v, m + 1));
    real kk = ((real)0.0);
    if (nrm > ((real)0.0)) {
        real alpha = v[0] > ((real)0.0) ? -nrm : nrm;
        v[0] -= alpha;
        real vn2 = dot_s(v, v, m + 1);
        if (vn2 > ((real)0.0)) kk = ((real)2.0) / vn2;
    }
    const int c0 = t + 1, c1 = st_col + 1, l = m + 1, wd = c1 - c0;
    real w[WMAX];
    #define ROW(i) ((i) < m ? rows + ph[i] + c0 : app + c0)
    if (l == 4) {
        const real *x0 = ROW(0), *x1 = ROW(1), *x2 = ROW(2), *x3 = ROW(3);
        for (int c = 0; c < wd; c++) w[c] = kk * ((v[0] * x0[c] + v[1] * x1[c]) + (v[2] * x2[c] + v[3] * x3[c]));
    } else {
        int nch = l / 4;
        for (int c = 0; c < wd; c++) w[c] = ((real)0.0);
        if (nch > 0) {
            for (int c = 0; c < wd; c++) {
                real acc[4] = {((real)0.0), ((real)0.0), ((real)0.0), ((real)0.0)};
                for (int ch = 0; ch < nch; ch++)
                    for (int q = 0; q < 4; q++) acc[q] += v[4 * ch + q] * ROW(4 * ch + q)[c];
                w[c] = (acc[0] + acc[1]) + (acc[2] + acc[3]);
            }
        }
        for (int i = 4 * nch; i < l; i++) {
            const real* x = ROW(i);
            for (int c = 0; c < wd; c++) w[c] += v[i] * x[c];
        }
        for (int c = 0; c < wd; c++) w[c] *= kk;
    }
    for (int i = 1; i < m; i++) {
        real vi = v[i];
        real* r = rows + ph[i] + c0;
        for (int c = 0; c < wd; c++) r[c] += -w[c] * vi;
    }
    {
        real vm = v[m];
        real* r = rows + ph[0] + c0;
        const real* sr = app + c0;
        for (int c = 0; c < wd; c++) r[c] = sr[c] + -w[c] * vm;
    }
    #undef ROW
    app[st_col] = ((real)0.0);
    p.base = (p.base + 1) % m;
    p.ub = sqrt((real)m * p.ub * p.ub + par[3] * par[3]) * (((real)1.0) + PREC(1e-9, 1e-5));
    st[2 * t] = par[0] / (par[0] + coup);
    st[2 * t + 1] = coup;
}

// ---- the coupled points, one thread each: store, all the scalars, new rows
template <class R>
__device__ void elim_point(const ElimArgs& E, int q, int i, int mi, const R& a) {
    const int ne = E.ne, ld = E.ld;
    WP p;
    p.m = mi;
    p.t1 = E.t1[i];
    p.a0 = E.a0[i];
    p.alone = E.alone[i];
    p.known = E.known[q];
    const int m = p.m, nc = 2 * ne + ld + m;
    real* rows = E.store + E.soff[q];
    real* st = E.stat + (size_t)q * 2 * ne;
    for (int t = 0; t < ne; t++) {
        st[2 * t] = -((real)1.0);
        st[2 * t + 1] = ((real)0.0);
    }
    // init_store
    real ub = p.a0;
    for (int r = 0; r < m; r++) {
        real* row = rows + (size_t)r * nc;
        for (int c = 0; c < nc; c++) row[c] = ((real)0.0);
        for (int t = 0; t < ne; t++) row[t] = a.at(r, ld + E.ecols[t]);
        for (int c = 0; c < ld; c++) row[ne + c] = a.at(r, c);
        row[ne + ld + r] = ((real)1.0);
        for (int t = p.t1; t < ne; t++) {
            real y = fabs(row[t]);
            if (y > ub) ub = y;
        }
    }
    p.ub = ub;
    p.base = 0;
    p.cpl = 1;
    real app[2 * 64 + 3 + 16];
    for (int c = 0; c < nc; c++) app[c] = ((real)0.0);
    real* o = E.out + E.ooff[q];
    const int w1 = E.nco + 1;
    for (int t = p.t1; t < ne; t++) {
        if (p.cpl != (int)((p.alone >> t) & 1ull)) {
            atomicExch(E.bad, 1);
            return;
        }
        // StepJob::point
        if (p.cpl) apply(E, t, rows, p, st, app);
        if (t + 1 >= ne) continue;
        int t2 = t + 1;
        real ca = ((real)0.0), e_live = ((real)0.0), lb = ((real)0.0), ubt = ((real)0.0);
        for (int r = 0; r < m; r++) {
            real y = fabs(rows[(size_t)r * nc + t2]);
            if (y > ca) ca = y;
        }
        p.cpl = ca > PREC(1e-13, 1e-10) * p.ub;
        if (p.cpl) continue;
        for (int r = 0; r < m; r++) {
            const real* row = rows + (size_t)r * nc;
            real x = amax_r(row + t2, ne - t2, 1);
            if (x > e_live) e_live = x;
            x = amax_r(row + ne, ld, 1);
            if (x > lb) lb = x;
            real b = ((real)0.0);
            for (int j = 0; j < m; j++) b += fabs(row[ne + ld + j]) * p.a0;
            for (int s = 0; s <= t; s++) b += fabs(row[ne + ld + m + s]) * E.rsmax[s];
            if (b > ubt) ubt = b;
        }
        ubt = fmax(e_live, ubt * (((real)1.0) + PREC(1e-9, 1e-5)));
        lb = fmax(lb, e_live);
        p.ub = ubt;
        if (ca > PREC(1e-13, 1e-10) * ubt) p.cpl = 1;
        else if (ca > PREC(1e-13, 1e-10) * lb) {
            combine(E, rows, p, a, o);
            real ex = e_live;
            for (int r = 0; r < m; r++) {
                real x = amax_r(o + (size_t)r * w1, E.nco, 1);
                if (x > ex) ex = x;
            }
            p.ub = ex;
            p.cpl = ca > PREC(1e-13, 1e-10) * ex;
        }
    }
    // the new rows
    combine(E, rows, p, a, o);
}
__global__ void k_elim_points(ElimArgs E) {
    int q = blockIdx.x * blockDim.x + threadIdx.x;
    if (q >= E.ncp) return;
    const int i = E.cp[q];
    elim_point(E, q, i, E.m[i], ColMajor{E.A + E.aoff[i], E.D + E.doff[i], E.m[i]});
}
__global__ void k_elim_points_s(ElimArgs E, const int* slots) {
    int q = blockIdx.x * blockDim.x + threadIdx.x;
    if (q >= E.ncp) return;
    const int i = E.cp[q];
    int s = slots[i];
    elim_point(E, q, i, E.m[s], StoreRows{E.A + (size_t)s * 3 * E.pad, E.pad});
}
// the new rows of the coupled points into the store: [point | dense kept | rhs] -> columns 0..nco-1, W-1; zero between
__global__ void k_elim_write_s(ElimArgs E, const int* slots, real* A) {
    int q = blockIdx.x;
    if (q >= E.ncp) return;
    int i = E.cp[q], s = slots[i], W = E.pad;
    int m = E.m[s];
    const int w1 = E.nco + 1;
    const real* o = E.out + E.ooff[q];
    for (int r = 0; r < m; r++) {
        real* row = A + ((size_t)s * 3 + r) * W;
        for (int x = threadIdx.x; x < W; x += blockDim.x) row[x] = x < E.nco ? o[(size_t)r * w1 + x] : (x == W - 1 ? o[(size_t)r * w1 + E.nco] : ((real)0.0));
    }
}

// ======================================================================================================================
// The scalars one by one on the resident store (elim.rs, the passes "scalar by scalar": the number of points coupled
// to scalar t is counted as the pass reaches it, from the points' state after the scalars before it). Every point with
// rows takes part (t1 = ne: never coupled, its columns are only removed). Per scalar: k_es_countfill (one block: the
// count, then the tables of the scalar as `fill`), k_es_step (thread per point: `StepJob::point`). No host round trip
// between the scalars; the statistics come down at the end.
// ======================================================================================================================
struct WPg {
    int m, base, cpl, t1, known, pad;
    real ub, a0;
};
#define ES_NC(E, m) (2 * (E).ne + (E).ld + (m))
#define ES_SMAX(E) (3 * ES_NC(E, 3))

__global__ void k_es_init(ElimArgs E, const int* slots, WPg* wp) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= E.npts) return;
    const int ne = E.ne, ld = E.ld;
    int s = slots[i];
    StoreRows a{E.A + (size_t)s * 3 * E.pad, E.pad};
    WPg p;
    p.m = E.m[s];
    p.t1 = E.t1[i];
    p.a0 = E.a0[i];
    p.known = E.known ? E.known[i] : 0;
    p.base = 0;
    p.cpl = 1;
    p.pad = 0;
    const int m = p.m, nc = ES_NC(E, m);
    real* rows = E.store + (size_t)i * ES_SMAX(E);
    real* st = E.stat + (size_t)i * 2 * ne;
    for (int t = 0; t < ne; t++) {
        st[2 * t] = -((real)1.0);
        st[2 * t + 1] = ((real)0.0);
    }
    real ub = p.a0;
    if (p.t1 < ne)
        for (int r = 0; r < m; r++) {
            real* row = rows + (size_t)r * nc;
            for (int c = 0; c < nc; c++) row[c] = ((real)0.0);
            for (int t = 0; t < ne; t++) row[t] = a.at(r, ld + E.ecols[t]);
            for (int c = 0; c < ld; c++) row[ne + c] = a.at(r, c);
            row[ne + ld + r] = ((real)1.0);
            for (int t = p.t1; t < ne; t++) {
                real y = fabs(row[t]);
                if (y > ub) ub = y;
            }
        }
    p.ub = ub;
    wp[i] = p;
}

// the count of the points coupled to scalar t now (n, nk of them taking it as known) and the tables of scalar t;
// S: the rows of the eliminated scalars of the triangularized dense block, ne x (k + 1); one block of 256
__global__ void k_es_countfill(ElimArgs E, const WPg* wp, int t, const real* S, int known_pol, real* tab_s, real* tab_f, real* par, int* nt) {
    __shared__ int cn[256], ck[256];
    __shared__ real fm[256], rm[256];
    __shared__ real wks[2];
    int n = 0, nk = 0;
    for (int i = threadIdx.x; i < E.npts; i += blockDim.x) {
        const WPg& p = wp[i];
        if (p.t1 <= t && p.t1 < E.ne && p.cpl) {
            n++;
            nk += p.known;
        }
    }
    cn[threadIdx.x] = n;
    ck[threadIdx.x] = nk;
    __syncthreads();
    for (int s = blockDim.x / 2; s > 0; s >>= 1) {
        if (threadIdx.x < s) {
            cn[threadIdx.x] += cn[threadIdx.x + s];
            ck[threadIdx.x] += ck[threadIdx.x + s];
        }
        __syncthreads();
    }
    const int ne = E.ne, k = E.k;
    if (threadIdx.x == 0) {
        int N = cn[0], NK = ck[0];
        nt[t] = N;
        real wk = ((real)1.0);
        if (E.pol == 0) {
            real w = ((real)1.0) / (real)N;
            wk = w;
            if (known_pol) {
                real sl = ((real)0.0);
                for (int q = 0; q < N - NK; q++) sl += w;
                wk = !(sl > ((real)0.0)) ? ((real)0.0) : w / sl;
            }
        }
        wks[0] = wk;
        wks[1] = sqrt(wk);
    }
    __syncthreads();
    const real wk = wks[0], sw = wks[1];
    const real* srow = S + (size_t)t * (k + 1);
    const real rvv = srow[t];
    real vf = ((real)0.0), vr = ((real)0.0);
    for (int c = t + threadIdx.x; c <= k; c += blockDim.x) {
        real v = srow[c];
        if (c < ne) {
            tab_s[t * ne + c] = sw * v;
            tab_f[t * ne + c] = -(v / rvv);
        }
        if (c > t && c < k) {
            vf = fmax(vf, fabs(v / rvv));
            vr = fmax(vr, fabs(sw * v));
        }
    }
    fm[threadIdx.x] = vf;
    rm[threadIdx.x] = vr;
    __syncthreads();
    for (int s = blockDim.x / 2; s > 0; s >>= 1) {
        if (threadIdx.x < s) {
            fm[threadIdx.x] = fmax(fm[threadIdx.x], fm[threadIdx.x + s]);
            rm[threadIdx.x] = fmax(rm[threadIdx.x], rm[threadIdx.x + s]);
        }
        __syncthreads();
    }
    if (threadIdx.x == 0) {
        par[4 * t] = wk;
        par[4 * t + 1] = sw;
        par[4 * t + 2] = fm[0];
        par[4 * t + 3] = rm[0];
    }
}

// `StepJob::point` of scalar t for every point that has reached it
__global__ void k_es_step(ElimArgs E, const int* slots, WPg* wp, int t) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= E.npts) return;
    WPg pg = wp[i];
    if (!(pg.t1 <= t && pg.t1 < E.ne)) return;
    const int ne = E.ne, ld = E.ld;
    int s = slots[i];
    StoreRows a{E.A + (size_t)s * 3 * E.pad, E.pad};
    WP p;
    p.m = pg.m;
    p.base = pg.base;
    p.cpl = pg.cpl;
    p.t1 = pg.t1;
    p.known = pg.known;
    p.ub = pg.ub;
    p.a0 = pg.a0;
    p.alone = 0;
    const int m = p.m, nc = ES_NC(E, m), w1 = E.nco + 1;
    real* rows = E.store + (size_t)i * ES_SMAX(E);
    real* st = E.stat + (size_t)i * 2 * ne;
    real* o = E.out + (size_t)i * 3 * w1;
    real app[2 * 64 + 3 + 16];
    for (int c = 0; c < nc; c++) app[c] = ((real)0.0);
    if (p.cpl) apply(E, t, rows, p, st, app);
    if (t + 1 < ne) {
        int t2 = t + 1;
        real ca = ((real)0.0), e_live = ((real)0.0), lb = ((real)0.0), ubt = ((real)0.0);
        for (int r = 0; r < m; r++) {
            real y = fabs(rows[(size_t)r * nc + t2]);
            if (y > ca) ca = y;
        }
        p.cpl = ca > PREC(1e-13, 1e-10) * p.ub;
        if (!p.cpl) {
            for (int r = 0; r < m; r++) {
                const real* row = rows + (size_t)r * nc;
                real x = amax_r(row + t2, ne - t2, 1);
                if (x > e_live) e_live = x;
                x = amax_r(row + ne, ld, 1);
                if (x > lb) lb = x;
                real b = ((real)0.0);
                for (int j = 0; j < m; j++) b += fabs(row[ne + ld + j]) * p.a0;
                for (int q = 0; q <= t; q++) b += fabs(row[ne + ld + m + q]) * E.rsmax[q];
                if (b > ubt) ubt = b;
            }
            ubt = fmax(e_live, ubt * (((real)1.0) + PREC(1e-9, 1e-5)));
            lb = fmax(lb, e_live);
            p.ub = ubt;
            if (ca > PREC(1e-13, 1e-10) * ubt) p.cpl = 1;
            else if (ca > PREC(1e-13, 1e-10) * lb) {
                combine(E, rows, p, a, o);
                real ex = e_live;
                for (int r = 0; r < m; r++) {
                    real x = amax_r(o + (size_t)r * w1, E.nco, 1);
                    if (x > ex) ex = x;
                }
                p.ub = ex;
                p.cpl = ca > PREC(1e-13, 1e-10) * ex;
            }
        }
    }
    pg.base = p.base;
    pg.cpl = p.cpl;
    pg.ub = p.ub;
    wp[i] = pg;
}

// the new rows (`combine`) of the points that took part, into `out`
__global__ void k_es_combine(ElimArgs E, const int* slots, const WPg* wp) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= E.npts) return;
    WPg pg = wp[i];
    if (!(pg.t1 < E.ne)) return;
    int s = slots[i];
    StoreRows a{E.A + (size_t)s * 3 * E.pad, E.pad};
    WP p;
    p.m = pg.m;
    p.base = pg.base;
    const int w1 = E.nco + 1;
    combine(E, E.store + (size_t)i * ES_SMAX(E), p, a, E.out + (size_t)i * 3 * w1);
}
// into the store: the new rows of the points that took part, the others without the eliminated columns
// (block per point; the old rows are read into shared memory first)
__global__ void k_es_write(ElimArgs E, const int* slots, const WPg* wp, real* A) {
    extern __shared__ unsigned char sh_raw[];
    real* row = (real*)sh_raw;
    int i = blockIdx.x;
    if (i >= E.npts) return;
    int s = slots[i], W = E.pad, m = E.m[s];
    const int w1 = E.nco + 1, ld = E.ld;
    bool took = wp[i].t1 < E.ne;
    for (int r = 0; r < m; r++) {
        real* dst = A + ((size_t)s * 3 + r) * W;
        if (took) {
            const real* o = E.out + (size_t)i * 3 * w1 + (size_t)r * w1;
            for (int x = threadIdx.x; x < W; x += blockDim.x) dst[x] = x < E.nco ? o[x] : (x == W - 1 ? o[E.nco] : ((real)0.0));
        } else {
            for (int x = threadIdx.x; x < W - 1; x += blockDim.x) row[x] = dst[x];
            __syncthreads();
            for (int x = threadIdx.x; x < W - 1; x += blockDim.x) dst[x] = x < ld ? row[x] : (x < E.nco ? row[ld + E.keep[x - ld]] : ((real)0.0));
            __syncthreads();
        }
    }
}

// ---- the same, one warp per point: the point's small store and the copy of the dense row in shared memory, the
// lanes over the columns (every column of a reflection is independent of the others); the per-point scalars (at most
// 4 values: m <= 3 rows and the dense row) are computed by every lane alike. Sums in another order than the
// thread-per-point form (rounding).
#define ESW 4
#define ES_NCMAX (2 * 64 + 3 + 3)
__device__ __forceinline__ real wmax(real v) {
    for (int o = 16; o > 0; o >>= 1) v = fmax(v, __shfl_xor_sync(0xffffffffu, v, o));
    return v;
}
__device__ __forceinline__ real wsum(real v) {
    for (int o = 16; o > 0; o >>= 1) v += __shfl_xor_sync(0xffffffffu, v, o);
    return v;
}

// `combine` of one point by a warp: o[i][x] = sum_j T_ij (rows, rhs)_j[x] + sum_s S_is rrows_s[x]
__device__ void combine_w(const ElimArgs& E, const real* rows, int m, int base, const StoreRows& a, real* o, int lane) {
    const int ne = E.ne, ld = E.ld, nc = 2 * ne + ld + m, w1 = E.nco + 1;
    for (int i = 0; i < m; i++) {
        const real* pr = rows + (size_t)((base + i) % m) * nc;
        for (int x = lane; x < w1; x += 32) {
            real acc = ((real)0.0);
            for (int j = 0; j < m; j++) {
                real c = pr[ne + ld + j];
                if (c != ((real)0.0)) {
                    real sv = x < ld ? a.at(j, x) : (x < E.nco ? a.at(j, ld + E.keep[x - ld]) : a.rhs(j));
                    acc += c * sv;
                }
            }
            for (int s = 0; s < ne; s++) {
                real c = pr[ne + ld + m + s];
                if (c != ((real)0.0)) acc += c * E.rrows[(size_t)s * w1 + x];
            }
            o[(size_t)i * w1 + x] = acc;
        }
    }
}

__global__ void __launch_bounds__(32 * ESW) k_esw_init(ElimArgs E, const int* slots, WPg* wp) {
    int lane = threadIdx.x & 31, i = blockIdx.x * ESW + (threadIdx.x >> 5);
    if (i >= E.npts) return;
    const int ne = E.ne, ld = E.ld;
    int s = slots[i];
    StoreRows a{E.A + (size_t)s * 3 * E.pad, E.pad};
    int m = E.m[s], t1 = E.t1[i];
    const int nc = ES_NC(E, m);
    real* rows = E.store + (size_t)i * ES_SMAX(E);
    real* st = E.stat + (size_t)i * 2 * ne;
    for (int t = lane; t < ne; t += 32) {
        st[2 * t] = -((real)1.0);
        st[2 * t + 1] = ((real)0.0);
    }
    real ub = ((real)0.0);
    if (t1 < ne)
        for (int r = 0; r < m; r++) {
            real* row = rows + (size_t)r * nc;
            for (int c = lane; c < nc; c += 32) {
                real v = ((real)0.0);
                if (c < ne) {
                    v = a.at(r, ld + E.ecols[c]);
                    if (c >= t1) ub = fmax(ub, fabs(v));
                } else if (c < ne + ld) v = a.at(r, c - ne);
                else if (c == ne + ld + r) v = ((real)1.0);
                row[c] = v;
            }
        }
    ub = wmax(ub);
    if (lane == 0) {
        WPg p;
        p.m = m;
        p.t1 = t1;
        p.a0 = E.a0[i];
        p.known = E.known ? E.known[i] : 0;
        p.base = 0;
        p.cpl = 1;
        p.pad = 0;
        p.ub = fmax(p.a0, ub);
        wp[i] = p;
    }
}

__global__ void __launch_bounds__(32 * ESW) k_esw_step(ElimArgs E, const int* slots, WPg* wp, int t) {
    __shared__ real sh_rows[ESW][3 * ES_NCMAX];
    __shared__ real sh_app[ESW][ES_NCMAX];
    int warp = threadIdx.x >> 5, lane = threadIdx.x & 31, i = blockIdx.x * ESW + warp;
    if (i >= E.npts) return;
    WPg p = wp[i];
    if (!(p.t1 <= t && p.t1 < E.ne)) return;
    const int ne = E.ne, ld = E.ld, m = p.m, nc = ES_NC(E, m), w1 = E.nco + 1;
    real* gro = E.store + (size_t)i * ES_SMAX(E);
    real* rows = sh_rows[warp];
    real* app = sh_app[warp];
    for (int x = lane; x < m * nc; x += 32) rows[x] = gro[x];
    __syncwarp();
    real* st = E.stat + (size_t)i * 2 * ne;
    if (p.cpl) {
        // `apply` of scalar t
        const int st_col = ne + ld + m + t;
        const real rvv = E.rvv[t];
        int ph[3];
        real v[4];
        for (int q = 0; q < m; q++) {
            ph[q] = ((p.base + q) % m) * nc;
            v[q] = rows[ph[q] + t];
        }
        real ca = ((real)0.0), c2 = ((real)0.0);
        for (int q = 0; q < m; q++) {
            ca = fmax(ca, fabs(v[q]));
            c2 += v[q] * v[q];
        }
        real coup = c2 / (rvv * rvv);
        const real* par = E.par + 4 * t;
        if (E.pol == 2 || p.known) {
            const real* f = E.tab_f + (size_t)t * ne;
            for (int c = t + 1 + lane; c < ne; c += 32)
                for (int q = 0; q < m; q++) rows[ph[q] + c] += v[q] * f[c];
            if (lane == 0)
                for (int q = 0; q < m; q++) rows[ph[q] + st_col] += -(v[q] / rvv);
            p.ub = (p.ub + par[2] * ca) * (((real)1.0) + PREC(1e-9, 1e-5));
            if (lane == 0) {
                st[2 * t] = ((real)1.0);
                st[2 * t + 1] = coup;
            }
        } else {
            const real* srow = E.tab_s + (size_t)t * ne;
            for (int c = lane; c < nc; c += 32) app[c] = c >= t && c < ne ? srow[c] : (c == st_col ? par[1] : ((real)0.0));
            __syncwarp();
            v[m] = srow[t];
            real nn = ((real)0.0);
            for (int q = 0; q <= m; q++) nn += v[q] * v[q];
            real nrm = sqrt(nn), kk = ((real)0.0);
            if (nrm > ((real)0.0)) {
                real alpha = v[0] > ((real)0.0) ? -nrm : nrm;
                v[0] -= alpha;
                real vn2 = ((real)0.0);
                for (int q = 0; q <= m; q++) vn2 += v[q] * v[q];
                if (vn2 > ((real)0.0)) kk = ((real)2.0) / vn2;
            }
            // every column c0 .. st_col: w = kk v . (rows, app)[c]; rows -= w v; the first row = app - w v_m
            for (int c = t + 1 + lane; c <= st_col; c += 32) {
                real acc = v[m] * app[c];
                for (int q = 0; q < m; q++) acc += v[q] * rows[ph[q] + c];
                real wv = kk * acc;
                for (int q = 1; q < m; q++) rows[ph[q] + c] += -wv * v[q];
                rows[ph[0] + c] = app[c] + -wv * v[m];
            }
            p.base = (p.base + 1) % m;
            p.ub = sqrt((real)m * p.ub * p.ub + par[3] * par[3]) * (((real)1.0) + PREC(1e-9, 1e-5));
            if (lane == 0) {
                st[2 * t] = par[0] / (par[0] + coup);
                st[2 * t + 1] = coup;
            }
        }
        __syncwarp();
    }
    if (t + 1 < ne) {
        const int t2 = t + 1;
        real ca = ((real)0.0);
        for (int r = 0; r < m; r++) ca = fmax(ca, fabs(rows[(size_t)r * nc + t2]));
        p.cpl = ca > PREC(1e-13, 1e-10) * p.ub;
        if (!p.cpl) {
            real e_live = ((real)0.0), lb = ((real)0.0), ubt = ((real)0.0);
            for (int r = 0; r < m; r++) {
                const real* row = rows + (size_t)r * nc;
                real el = ((real)0.0), l = ((real)0.0), b = ((real)0.0);
                for (int c = lane; c < nc; c += 32) {
                    real y = fabs(row[c]);
                    if (c >= t2 && c < ne) el = fmax(el, y);
                    else if (c >= ne && c < ne + ld) l = fmax(l, y);
                    else if (c >= ne + ld && c < ne + ld + m) b += y * p.a0;
                    else if (c >= ne + ld + m && c <= ne + ld + m + t) b += y * E.rsmax[c - ne - ld - m];
                }
                e_live = fmax(e_live, wmax(el));
                lb = fmax(lb, wmax(l));
                ubt = fmax(ubt, wsum(b));
            }
            ubt = fmax(e_live, ubt * (((real)1.0) + PREC(1e-9, 1e-5)));
            lb = fmax(lb, e_live);
            p.ub = ubt;
            if (ca > PREC(1e-13, 1e-10) * ubt) p.cpl = 1;
            else if (ca > PREC(1e-13, 1e-10) * lb) {
                int s = slots[i];
                StoreRows a{E.A + (size_t)s * 3 * E.pad, E.pad};
                real* o = E.out + (size_t)i * 3 * w1;
                combine_w(E, rows, m, p.base, a, o, lane);
                __syncwarp();
                real ex = ((real)0.0);
                for (int r = 0; r < m; r++)
                    for (int x = lane; x < E.nco; x += 32) ex = fmax(ex, fabs(o[(size_t)r * w1 + x]));
                ex = fmax(e_live, wmax(ex));
                p.ub = ex;
                p.cpl = ca > PREC(1e-13, 1e-10) * ex;
            }
        }
    }
    __syncwarp();
    for (int x = lane; x < m * nc; x += 32) gro[x] = rows[x];
    if (lane == 0) wp[i] = p;
}

__global__ void __launch_bounds__(32 * ESW) k_esw_combine(ElimArgs E, const int* slots, const WPg* wp) {
    int lane = threadIdx.x & 31, i = blockIdx.x * ESW + (threadIdx.x >> 5);
    if (i >= E.npts) return;
    WPg p = wp[i];
    if (!(p.t1 < E.ne)) return;
    int s = slots[i];
    StoreRows a{E.A + (size_t)s * 3 * E.pad, E.pad};
    combine_w(E, E.store + (size_t)i * ES_SMAX(E), p.m, p.base, a, E.out + (size_t)i * 3 * (E.nco + 1), lane);
}

extern "C" {
int gp_es_wp_size() { return (int)sizeof(WPg); }
int gp_es_smax(int ne, int ld) { return 3 * (2 * ne + ld + 3); }
// the whole elimination of the scalars on the store, after the census (E.t1, E.a0 set): queued, no wait
int gp_es_run(const ElimArgs* e, const int* slots, void* wp, const real* S, int known_pol, int* nt, real* A, int warp, void* s) {
    cudaStream_t st = (cudaStream_t)s;
    const ElimArgs& E = *e;
    if (E.npts == 0) return 0;
    if (E.ne > 64 || 2 * E.ne + E.ld + 16 > 2 * 64 + 3 + 16 || E.ne + E.ld + 16 > WMAX) return 1;
    int nb = (E.npts + 31) / 32, nw = (E.npts + ESW - 1) / ESW;
    if (warp) k_esw_init<<<nw, 32 * ESW, 0, st>>>(E, slots, (WPg*)wp);
    else k_es_init<<<nb, 32, 0, st>>>(E, slots, (WPg*)wp);
    for (int t = 0; t < E.ne; t++) {
        k_es_countfill<<<1, 256, 0, st>>>(E, (const WPg*)wp, t, S, known_pol, (real*)E.tab_s, (real*)E.tab_f, (real*)E.par, nt);
        if (warp) k_esw_step<<<nw, 32 * ESW, 0, st>>>(E, slots, (WPg*)wp, t);
        else k_es_step<<<nb, 32, 0, st>>>(E, slots, (WPg*)wp, t);
    }
    if (warp) k_esw_combine<<<nw, 32 * ESW, 0, st>>>(E, slots, (const WPg*)wp);
    else k_es_combine<<<nb, 32, 0, st>>>(E, slots, (const WPg*)wp);
    k_es_write<<<E.npts, 128, (size_t)E.pad * sizeof(real), st>>>(E, slots, (const WPg*)wp, A);
    return cudaGetLastError();
}
}

extern "C" {
int gp_elim_sizes() { return (int)sizeof(ElimArgs); }
int gp_elim_census_s(const ElimArgs* e, const int* slots, void* s) {
    if (e->npts == 0) return 0;
    k_census_s<<<(e->npts + 127) / 128, 128, 0, (cudaStream_t)s>>>(*e, slots);
    return cudaGetLastError();
}
int gp_elim_points_s(const ElimArgs* e, const int* slots, real* A, void* s) {
    if (e->ncp == 0) return 0;
    if (e->ne > 64 || 2 * e->ne + e->ld + 16 > 2 * 64 + 3 + 16 || e->ne + e->ld + 16 > WMAX) return 1;
    k_elim_points_s<<<(e->ncp + 3) / 4, 4, 0, (cudaStream_t)s>>>(*e, slots);
    return cudaGetLastError();
}
int gp_elim_write_s(const ElimArgs* e, const int* slots, real* A, void* s) {
    if (e->ncp == 0) return 0;
    k_elim_write_s<<<e->ncp, 128, 0, (cudaStream_t)s>>>(*e, slots, A);
    return cudaGetLastError();
}
int gp_elim_census(const ElimArgs* e, void* s) {
    if (e->npts == 0) return 0;
    k_census<<<(e->npts + 127) / 128, 128, 0, (cudaStream_t)s>>>(*e);
    return cudaGetLastError();
}
int gp_elim_points(const ElimArgs* e, void* s) {
    if (e->ncp == 0) return 0;
    if (e->ne > 64 || 2 * e->ne + e->ld + 16 > 2 * 64 + 3 + 16 || e->ne + e->ld + 16 > WMAX) return 1;
    // (few threads per block: the points spread over all the multiprocessors, each of which does only two double
    // operations per clock)
    k_elim_points<<<(e->ncp + 3) / 4, 4, 0, (cudaStream_t)s>>>(*e);
    return cudaGetLastError();
}
}
