// Kernels of the corner tracker (srif/track): histogram equalization, the padded pyramid with Scharr derivatives,
// the minimum-eigenvalue corner response, bilinear remap, and pyramidal Lucas-Kanade for a batch of searches.
// Every kernel reproduces the arithmetic of the Rust code (srif/track/src/img.rs, corners.rs, lk.rs) operation by
// operation: integer operations are exact; single and double precision use the explicitly rounded intrinsics
// (__fadd_rn, __fmul_rn, ...) in the order of the Rust expressions, so that no contraction or reassociation can
// change a bit (the file is also compiled with -fmad=false). Conversions float <-> int: rintf (ties to even) and
// the C casts (truncation; out-of-range and NaN saturate as Rust's `as`). sqrtf and float division are IEEE
// (no --use_fast_math).
#include <cuda_runtime.h>
#include <stdint.h>

#define TRK_MAXLEV 6
#define TRK_MAXWIN 31
#define TRK_WARPS 2

struct TLevel {
    const uint8_t* img;
    const int16_t* dx;
    const int16_t* dy;
    int w, h, b, stride;
};
struct TPyr {
    TLevel lv[TRK_MAXLEV];
    int nlev;
    int pad_[3];
};
struct TJob {
    int P, Q, R, pad_;
    float p[2];
    float refp[2];
};
struct TOut {
    float a[2], b[2], c[2], d[2];
    int sa, sb, sc, sd;
};

static __device__ __forceinline__ int refl101(int i, int n) {
    if (n == 1) return 0;
    for (;;) {
        if (i < 0)
            i = -i;
        else if (i >= n)
            i = 2 * n - 2 - i;
        else
            return i;
    }
}

// ---------------------------------------------------------------- histogram equalization (cv::equalizeHist)

__global__ void trk_hist_k(const uint8_t* src, int n, int* hist) {
    __shared__ int h[256];
    for (int i = threadIdx.x; i < 256; i += blockDim.x) h[i] = 0;
    __syncthreads();
    for (int i = blockIdx.x * blockDim.x + threadIdx.x; i < n; i += gridDim.x * blockDim.x) atomicAdd(&h[src[i]], 1);
    __syncthreads();
    for (int i = threadIdx.x; i < 256; i += blockDim.x)
        if (h[i]) atomicAdd(&hist[i], h[i]);
}

// every block builds the look-up table from the histogram (thread 0, the loop of img.rs::equalize_hist), then maps
__global__ void trk_eq_apply_k(const uint8_t* src, uint8_t* dst, int n, const int* hist) {
    __shared__ uint8_t lut[256];
    if (threadIdx.x == 0) {
        int total = n;
        int i = 0;
        while (i < 256 && hist[i] == 0) i++;
        for (int j = 0; j < 256; j++) lut[j] = 0;
        if (i < 256) {
            if (hist[i] == total) {
                for (int j = 0; j < 256; j++) lut[j] = (uint8_t)i;
            } else {
                float scale = __fdiv_rn(255.0f, (float)(total - hist[i]));
                int sum = 0;
                for (int j = i + 1; j < 256; j++) {
                    sum += hist[j];
                    float v = rintf(__fmul_rn((float)sum, scale));
                    v = fminf(fmaxf(v, 0.0f), 255.0f);
                    lut[j] = (uint8_t)v;
                }
            }
        }
    }
    __syncthreads();
    for (int i = blockIdx.x * blockDim.x + threadIdx.x; i < n; i += gridDim.x * blockDim.x) dst[i] = lut[src[i]];
}

// ---------------------------------------------------------------- pyramid

// cv::pyrDown (8 bit): 5x5 binomial, reflected border, (sum + 128) >> 8; the integer sum in any order is the same
__global__ void trk_pyrdown_k(const uint8_t* src, int w, int h, uint8_t* dst, int w2, int h2) {
    int x = blockIdx.x * blockDim.x + threadIdx.x, y = blockIdx.y * blockDim.y + threadIdx.y;
    if (x >= w2 || y >= h2) return;
    const int k[5] = {1, 4, 6, 4, 1};
    int xs[5];
    for (int j = 0; j < 5; j++) xs[j] = refl101(2 * x + j - 2, w);
    int sum = 0;
    for (int i = 0; i < 5; i++) {
        const uint8_t* r = src + (size_t)refl101(2 * y + i - 2, h) * w;
        int s = 0;
        for (int j = 0; j < 5; j++) s += k[j] * r[xs[j]];
        sum += k[i] * s;
    }
    dst[(size_t)y * w2 + x] = (uint8_t)((sum + 128) >> 8);
}

// one padded level: the image reflected into a border of b pixels, Scharr derivatives (x32) inside, zero in the border
__global__ void trk_pad_k(const uint8_t* src, int w, int h, int b, int stride, uint8_t* img, int16_t* dx, int16_t* dy, int deriv) {
    int X = blockIdx.x * blockDim.x + threadIdx.x, Y = blockIdx.y * blockDim.y + threadIdx.y;
    if (X >= stride || Y >= h + 2 * b) return;
    size_t o = (size_t)Y * stride + X;
    img[o] = src[(size_t)refl101(Y - b, h) * w + refl101(X - b, w)];
    if (!deriv) return;
    if (X < b || X >= b + w || Y < b || Y >= b + h) {
        dx[o] = 0;
        dy[o] = 0;
        return;
    }
    int x = X - b, y = Y - b;
    const uint8_t* r0 = src + (size_t)refl101(y - 1, h) * w;
    const uint8_t* r1 = src + (size_t)y * w;
    const uint8_t* r2 = src + (size_t)refl101(y + 1, h) * w;
    int xl = refl101(x - 1, w), xr = refl101(x + 1, w);
    int t0l = ((int)r0[xl] + (int)r2[xl]) * 3 + (int)r1[xl] * 10;
    int t0r = ((int)r0[xr] + (int)r2[xr]) * 3 + (int)r1[xr] * 10;
    int t1l = (int)r2[xl] - (int)r0[xl];
    int t1c = (int)r2[x] - (int)r0[x];
    int t1r = (int)r2[xr] - (int)r0[xr];
    dx[o] = (int16_t)(t0r - t0l);
    dy[o] = (int16_t)((t1r + t1l) * 3 + t1c * 10);
}

// ---------------------------------------------------------------- corner response (cv::cornerMinEigenVal, Sobel 3)

// horizontal difference / smoothing of row r at column x (corners.rs: hd, hs)
static __device__ __forceinline__ float eig_hd(const uint8_t* s, int w, int x) {
    if (x == 0 || x == w - 1) return 0.0f;
    return __fsub_rn((float)s[x + 1], (float)s[x - 1]);
}
static __device__ __forceinline__ float eig_hs(const uint8_t* s, int w, int x, float k0, float k1) {
    int xl = x == 0 ? 1 : x - 1;
    int xr = x == w - 1 ? w - 2 : x + 1;
    return __fadd_rn(__fmul_rn((float)s[x], k0), __fmul_rn(__fadd_rn((float)s[xl], (float)s[xr]), k1));
}

// the products dx*dx, dx*dy, dy*dy at every pixel (3 planes of w*h)
__global__ void trk_eig_prod_k(const uint8_t* src, int w, int h, float k0, float k1, float* prod) {
    int x = blockIdx.x * blockDim.x + threadIdx.x, y = blockIdx.y * blockDim.y + threadIdx.y;
    if (x >= w || y >= h) return;
    const uint8_t* s0 = src + (size_t)refl101(y - 1, h) * w;
    const uint8_t* s1 = src + (size_t)y * w;
    const uint8_t* s2 = src + (size_t)refl101(y + 1, h) * w;
    float d0 = eig_hd(s0, w, x), d1 = eig_hd(s1, w, x), d2 = eig_hd(s2, w, x);
    float h0 = eig_hs(s0, w, x, k0, k1), h2 = eig_hs(s2, w, x, k0, k1);
    float dxv = __fadd_rn(__fmul_rn(__fadd_rn(d0, d2), k1), __fmul_rn(d1, k0));
    float dyv = __fsub_rn(h2, h0);
    size_t n = (size_t)w * h, o = (size_t)y * w + x;
    prod[o] = __fmul_rn(dxv, dxv);
    prod[n + o] = __fmul_rn(dxv, dyv);
    prod[2 * n + o] = __fmul_rn(dyv, dyv);
}

// horizontal block sums in double, left to right (columns x - r .. x + r reflected)
__global__ void trk_eig_rows_k(const float* prod, int w, int h, int block, double* rows) {
    int x = blockIdx.x * blockDim.x + threadIdx.x, y = blockIdx.y * blockDim.y + threadIdx.y;
    if (x >= w || y >= h) return;
    int r = block / 2;
    size_t n = (size_t)w * h;
    for (int c = 0; c < 3; c++) {
        const float* p = prod + c * n + (size_t)y * w;
        double s = (double)p[refl101(x - r, w)];
        for (int k = 1; k < block; k++) s = __dadd_rn(s, (double)p[refl101(x - r + k, w)]);
        rows[c * n + (size_t)y * w + x] = s;
    }
}

// vertical block sums (rows y - r .. y + r reflected, top to bottom), then the smaller eigenvalue in single precision
__global__ void trk_eig_cols_k(const double* rows, int w, int h, int block, float* out) {
    int x = blockIdx.x * blockDim.x + threadIdx.x, y = blockIdx.y * blockDim.y + threadIdx.y;
    if (x >= w || y >= h) return;
    int r = block / 2;
    size_t n = (size_t)w * h;
    double acc[3];
    for (int c = 0; c < 3; c++) {
        const double* p = rows + c * n + x;
        double s = p[(size_t)refl101(y - r, h) * w];
        for (int k = 1; k < block; k++) s = __dadd_rn(s, p[(size_t)refl101(y - r + k, h) * w]);
        acc[c] = s;
    }
    float a = __fmul_rn(__double2float_rn(acc[0]), 0.5f);
    float b = __double2float_rn(acc[1]);
    float c = __fmul_rn(__double2float_rn(acc[2]), 0.5f);
    float amc = __fsub_rn(a, c);
    out[(size_t)y * w + x] = __fsub_rn(__fadd_rn(a, c), __fsqrt_rn(__fadd_rn(__fmul_rn(amc, amc), __fmul_rn(b, b))));
}

// ---------------------------------------------------------------- corner candidates (corners.rs::good_features_eig)

// floats as ints of the same order (for atomicMax)
static __device__ __forceinline__ int ford(float f) {
    int i = __float_as_int(f);
    return i >= 0 ? i : i ^ 0x7fffffff;
}
static __device__ __forceinline__ float iford(int i) { return __int_as_float(i >= 0 ? i : i ^ 0x7fffffff); }

__global__ void trk_cand_init_k(int* mx, int* count) {
    *mx = ford(-INFINITY);
    *count = 0;
}

// the largest response where the mask allows
__global__ void trk_cand_max_k(const float* eig, const uint8_t* mask, int n, int* mx) {
    int best = ford(-INFINITY);
    for (int i = blockIdx.x * blockDim.x + threadIdx.x; i < n; i += gridDim.x * blockDim.x)
        if (mask[i] != 0) best = max(best, ford(eig[i]));
    for (int o = 16; o > 0; o >>= 1) best = max(best, __shfl_xor_sync(0xffffffffu, best, o));
    if ((threadIdx.x & 31) == 0) atomicMax(mx, best);
}

// local maxima of the response thresholded at quality x the largest (in any order; the host sorts them)
__global__ void trk_cand_k(const float* eig, const uint8_t* mask, int w, int h, const int* mx, double quality, int* count, uint2* out, int cap) {
    int x = blockIdx.x * blockDim.x + threadIdx.x, y = blockIdx.y * blockDim.y + threadIdx.y;
    if (x < 1 || y < 1 || x >= w - 1 || y >= h - 1) return;
    float maxv = iford(*mx);
    if (!(maxv > -INFINITY)) return;
    float thr = __double2float_rn(__dmul_rn((double)maxv, quality));
    int i = y * w + x;
    float e = eig[i];
    float v = e > thr ? e : 0.0f;
    if (v == 0.0f || mask[i] == 0) return;
    float m = v;
    for (int dy = -1; dy <= 1; dy++) {
        int j = i + dy * w;
        m = fmaxf(fmaxf(fmaxf(m, eig[j - 1]), eig[j]), eig[j + 1]);
    }
    if (v == m) {
        int k = atomicAdd(count, 1);
        if (k < cap) out[k] = make_uint2(__float_as_uint(v), (unsigned)i);
    }
}

// ---------------------------------------------------------------- remap (INTER_LINEAR, BORDER_CONSTANT 0)

__global__ void trk_remap_k(const uint8_t* src, int sw, int sh, const float* mapx, const float* mapy, int n, uint8_t* dst) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    float mx = mapx[i], my = mapy[i];
    if (!(mx > -1.0f && my > -1.0f && mx < (float)sw && my < (float)sh)) {
        dst[i] = 0;
        return;
    }
    float x0 = floorf(mx), y0 = floorf(my);
    float fx = __fsub_rn(mx, x0), fy = __fsub_rn(my, y0);
    int ix = (int)x0, iy = (int)y0;
    float p00, p01, p10, p11;
    if (ix >= 0 && iy >= 0 && ix + 1 < sw && iy + 1 < sh) {
        const uint8_t* r = src + (size_t)iy * sw + ix;
        p00 = (float)r[0];
        p01 = (float)r[1];
        p10 = (float)r[sw];
        p11 = (float)r[sw + 1];
    } else {
        auto px = [&](int x, int y) -> float { return (x < 0 || y < 0 || x >= sw || y >= sh) ? 0.0f : (float)src[(size_t)y * sw + x]; };
        p00 = px(ix, iy);
        p01 = px(ix + 1, iy);
        p10 = px(ix, iy + 1);
        p11 = px(ix + 1, iy + 1);
    }
    float omx = __fsub_rn(1.0f, fx), omy = __fsub_rn(1.0f, fy);
    float top = __fadd_rn(__fmul_rn(p00, omx), __fmul_rn(p01, fx));
    float bot = __fadd_rn(__fmul_rn(p10, omx), __fmul_rn(p11, fx));
    float v = __fadd_rn(__fmul_rn(top, omy), __fmul_rn(bot, fy));
    v = fminf(fmaxf(rintf(v), 0.0f), 255.0f);
    dst[i] = (uint8_t)v;
}

// ---------------------------------------------------------------- pyramidal Lucas-Kanade (lk.rs::lk_point)

struct LkPrm {
    int win, max_iter;
    float eps, min_eig;
};

static __device__ __forceinline__ long long warp_sum(long long v) {
    for (int o = 16; o > 0; o >>= 1) v += __shfl_xor_sync(0xffffffffu, v, o);
    return v;
}

static __device__ __forceinline__ void lk_weights(float a, float b, int* w) {
    const float s = 16384.0f;
    float oma = __fsub_rn(1.0f, a), omb = __fsub_rn(1.0f, b);
    w[0] = (int)rintf(__fmul_rn(__fmul_rn(oma, omb), s));
    w[1] = (int)rintf(__fmul_rn(__fmul_rn(a, omb), s));
    w[2] = (int)rintf(__fmul_rn(__fmul_rn(oma, b), s));
    w[3] = 16384 - w[0] - w[1] - w[2];
}

// One search, done by the 32 lanes of a warp together: every lane takes the window pixels lane, lane + 32, ...
// (its part of the patch stays in shared memory, read back only by the same lane), the exact integer sums are
// reduced over the warp, and every lane does the same scalar arithmetic (the branches are uniform).
static __device__ void lk_dev(const TPyr* P, const TPyr* Q, float p0, float p1, bool has_init, float i0, float i1, const LkPrm& prm, int16_t* siw,
                              int16_t* sdx, int16_t* sdy, int lane, float* res, int* st) {
    const int win = prm.win;
    const int n = win * win;
    int nlev = min(P->nlev, Q->nlev);
    float half = __fmul_rn(__fsub_rn((float)win, 1.0f), 0.5f);
    float eps2 = __fmul_rn(prm.eps, prm.eps);
    bool status = true;
    float np0 = 0.0f, np1 = 0.0f;
    const float FLT_SCALE = 1.0f / (float)(1u << 20);
    for (int level = nlev - 1; level >= 0; level--) {
        const TLevel li = P->lv[level];
        const TLevel lj = Q->lv[level];
        float sc = (float)(1.0 / (double)(1u << level));
        float pp0 = __fmul_rn(p0, sc), pp1 = __fmul_rn(p1, sc);
        if (level == nlev - 1) {
            if (has_init) {
                np0 = __fmul_rn(i0, sc);
                np1 = __fmul_rn(i1, sc);
            } else {
                np0 = pp0;
                np1 = pp1;
            }
        } else {
            np0 = __fmul_rn(np0, 2.0f);
            np1 = __fmul_rn(np1, 2.0f);
        }
        pp0 = __fsub_rn(pp0, half);
        pp1 = __fsub_rn(pp1, half);
        int ipx = (int)floorf(pp0), ipy = (int)floorf(pp1);
        if (ipx < -win || ipx >= li.w || ipy < -win || ipy >= li.h) {
            if (level == 0) status = false;
            continue;
        }
        int wi[4];
        lk_weights(__fsub_rn(pp0, (float)ipx), __fsub_rn(pp1, (float)ipy), wi);
        // template: values (x32) and derivatives of the window in the first image
        int s11 = 0, s12 = 0, s22 = 0;
        {
            const int b = li.b, s = li.stride;
            for (int i = lane; i < n; i += 32) {
                int y = i / win, x = i - y * win;
                size_t o = (size_t)(y + ipy + b) * s + (ipx + b) + x;
                const uint8_t* r0 = li.img + o;
                const int16_t* x0 = li.dx + o;
                const int16_t* y0 = li.dy + o;
                int iv = ((int)r0[0] * wi[0] + (int)r0[1] * wi[1] + (int)r0[s] * wi[2] + (int)r0[s + 1] * wi[3] + (1 << 8)) >> 9;
                int gx = ((int)x0[0] * wi[0] + (int)x0[1] * wi[1] + (int)x0[s] * wi[2] + (int)x0[s + 1] * wi[3] + (1 << 13)) >> 14;
                int gy = ((int)y0[0] * wi[0] + (int)y0[1] * wi[1] + (int)y0[s] * wi[2] + (int)y0[s + 1] * wi[3] + (1 << 13)) >> 14;
                siw[i] = (int16_t)iv;
                sdx[i] = (int16_t)gx;
                sdy[i] = (int16_t)gy;
                s11 += gx * gx;
                s12 += gx * gy;
                s22 += gy * gy;
            }
        }
        long long A11 = warp_sum(s11), A12 = warp_sum(s12), A22 = warp_sum(s22);
        float a11 = __fmul_rn((float)A11, FLT_SCALE);
        float a12 = __fmul_rn((float)A12, FLT_SCALE);
        float a22 = __fmul_rn((float)A22, FLT_SCALE);
        float d = __fsub_rn(__fmul_rn(a11, a22), __fmul_rn(a12, a12));
        float amd = __fsub_rn(a11, a22);
        float disc = __fadd_rn(__fmul_rn(amd, amd), __fmul_rn(__fmul_rn(4.0f, a12), a12));
        float min_eig = __fdiv_rn(__fsub_rn(__fadd_rn(a22, a11), __fsqrt_rn(disc)), (float)(2 * win * win));
        if (min_eig < prm.min_eig || d < 1.1920929e-07f) {
            if (level == 0) status = false;
            continue;
        }
        d = __fdiv_rn(1.0f, d);
        float nx = __fsub_rn(np0, half), ny = __fsub_rn(np1, half);
        float pd0 = 0.0f, pd1 = 0.0f;
        for (int j = 0; j < prm.max_iter; j++) {
            int inx = (int)floorf(nx), iny = (int)floorf(ny);
            if (inx < -win || inx >= lj.w || iny < -win || iny >= lj.h) {
                if (level == 0) status = false;
                break;
            }
            int wj[4];
            lk_weights(__fsub_rn(nx, (float)inx), __fsub_rn(ny, (float)iny), wj);
            int t1 = 0, t2 = 0;
            {
                const int b = lj.b, s = lj.stride;
                for (int i = lane; i < n; i += 32) {
                    int y = i / win, x = i - y * win;
                    size_t o = (size_t)(y + iny + b) * s + (inx + b) + x;
                    const uint8_t* r0 = lj.img + o;
                    int jv = ((int)r0[0] * wj[0] + (int)r0[1] * wj[1] + (int)r0[s] * wj[2] + (int)r0[s + 1] * wj[3] + (1 << 8)) >> 9;
                    int diff = jv - (int)siw[i];
                    t1 += diff * (int)sdx[i];
                    t2 += diff * (int)sdy[i];
                }
            }
            long long B1 = warp_sum(t1), B2 = warp_sum(t2);
            float b1 = __fmul_rn((float)B1, FLT_SCALE);
            float b2 = __fmul_rn((float)B2, FLT_SCALE);
            float d0 = __fmul_rn(__fsub_rn(__fmul_rn(a12, b2), __fmul_rn(a22, b1)), d);
            float d1 = __fmul_rn(__fsub_rn(__fmul_rn(a12, b1), __fmul_rn(a11, b2)), d);
            nx = __fadd_rn(nx, d0);
            ny = __fadd_rn(ny, d1);
            np0 = __fadd_rn(nx, half);
            np1 = __fadd_rn(ny, half);
            double dd = __dadd_rn(__dmul_rn((double)d0, (double)d0), __dmul_rn((double)d1, (double)d1));
            if (dd <= (double)eps2) break;
            if (j > 0 && fabsf(__fadd_rn(d0, pd0)) < 0.01f && fabsf(__fadd_rn(d1, pd1)) < 0.01f) {
                np0 = __fsub_rn(np0, __fmul_rn(d0, 0.5f));
                np1 = __fsub_rn(np1, __fmul_rn(d1, 0.5f));
                break;
            }
            pd0 = d0;
            pd1 = d1;
        }
        if (status && level == 0) {
            int ix = (int)floorf(__fsub_rn(np0, half)), iy = (int)floorf(__fsub_rn(np1, half));
            if (ix < -win || ix >= lj.w || iy < -win || iy >= lj.h) status = false;
        }
    }
    res[0] = np0;
    res[1] = np1;
    *st = status ? 1 : 0;
}

// One warp per job: A = lk(P -> Q, p), B = lk(Q -> P, A); with R >= 0 also C = lk(R -> Q, refp, start A),
// D = lk(Q -> R, C, start refp) (the frame-to-frame search both ways and the anchor search both ways of klt.rs).
__global__ void __launch_bounds__(32 * TRK_WARPS) trk_lk_k(const TPyr* tab, const TJob* jobs, TOut* out, int n, LkPrm prm) {
    __shared__ int16_t patch[TRK_WARPS][3][TRK_MAXWIN * TRK_MAXWIN];
    int wp = threadIdx.x >> 5, lane = threadIdx.x & 31;
    int j = blockIdx.x * TRK_WARPS + wp;
    if (j >= n) return;
    TJob jb = jobs[j];
    int16_t* siw = patch[wp][0];
    int16_t* sdx = patch[wp][1];
    int16_t* sdy = patch[wp][2];
    TOut o;
    lk_dev(tab + jb.P, tab + jb.Q, jb.p[0], jb.p[1], false, 0.0f, 0.0f, prm, siw, sdx, sdy, lane, o.a, &o.sa);
    lk_dev(tab + jb.Q, tab + jb.P, o.a[0], o.a[1], false, 0.0f, 0.0f, prm, siw, sdx, sdy, lane, o.b, &o.sb);
    if (jb.R >= 0) {
        lk_dev(tab + jb.R, tab + jb.Q, jb.refp[0], jb.refp[1], true, o.a[0], o.a[1], prm, siw, sdx, sdy, lane, o.c, &o.sc);
        lk_dev(tab + jb.Q, tab + jb.R, o.c[0], o.c[1], true, jb.refp[0], jb.refp[1], prm, siw, sdx, sdy, lane, o.d, &o.sd);
    } else {
        o.c[0] = o.c[1] = o.d[0] = o.d[1] = 0.0f;
        o.sc = o.sd = 0;
    }
    if (lane == 0) out[j] = o;
}

// ---------------------------------------------------------------- C entry points (return the cudaError_t code)

extern "C" {

int gp_trk_equalize(const uint8_t* src, uint8_t* dst, int n, int* hist, void* s) {
    cudaStream_t st = (cudaStream_t)s;
    cudaError_t e = cudaMemsetAsync(hist, 0, 256 * sizeof(int), st);
    if (e != cudaSuccess) return e;
    int nb = (n + 4095) / 4096;
    if (nb > 128) nb = 128;
    if (nb < 1) nb = 1;
    trk_hist_k<<<nb, 256, 0, st>>>(src, n, hist);
    trk_eq_apply_k<<<nb, 256, 0, st>>>(src, dst, n, hist);
    return cudaGetLastError();
}

int gp_trk_pyrdown(const uint8_t* src, int w, int h, uint8_t* dst, void* s) {
    int w2 = (w + 1) / 2, h2 = (h + 1) / 2;
    dim3 b(32, 8), g((w2 + 31) / 32, (h2 + 7) / 8);
    trk_pyrdown_k<<<g, b, 0, (cudaStream_t)s>>>(src, w, h, dst, w2, h2);
    return cudaGetLastError();
}

int gp_trk_pad(const uint8_t* src, int w, int h, int bd, int stride, uint8_t* img, int16_t* dx, int16_t* dy, int deriv, void* s) {
    dim3 b(32, 8), g((stride + 31) / 32, (h + 2 * bd + 7) / 8);
    trk_pad_k<<<g, b, 0, (cudaStream_t)s>>>(src, w, h, bd, stride, img, dx, dy, deriv);
    return cudaGetLastError();
}

// prod: 3 w h floats, rows: 3 w h doubles (work arrays), out: w h floats
int gp_trk_min_eig(const uint8_t* src, int w, int h, int block, float k0, float k1, float* prod, double* rows, float* out, void* s) {
    cudaStream_t st = (cudaStream_t)s;
    dim3 b(32, 8), g((w + 31) / 32, (h + 7) / 8);
    trk_eig_prod_k<<<g, b, 0, st>>>(src, w, h, k0, k1, prod);
    trk_eig_rows_k<<<g, b, 0, st>>>(prod, w, h, block, rows);
    trk_eig_cols_k<<<g, b, 0, st>>>(rows, w, h, block, out);
    return cudaGetLastError();
}

// candidates of good_features_eig: mx, count (one int each), out (cap pairs of response bits, pixel index)
int gp_trk_cand(const float* eig, const uint8_t* mask, int w, int h, double quality, int* mx, int* count, void* out, int cap, void* s) {
    cudaStream_t st = (cudaStream_t)s;
    trk_cand_init_k<<<1, 1, 0, st>>>(mx, count);
    int n = w * h;
    int nb = (n + 2047) / 2048;
    if (nb > 256) nb = 256;
    trk_cand_max_k<<<nb, 256, 0, st>>>(eig, mask, n, mx);
    dim3 b(32, 8), g((w + 31) / 32, (h + 7) / 8);
    trk_cand_k<<<g, b, 0, st>>>(eig, mask, w, h, mx, quality, count, (uint2*)out, cap);
    return cudaGetLastError();
}

int gp_trk_remap(const uint8_t* src, int sw, int sh, const float* mapx, const float* mapy, int n, uint8_t* dst, void* s) {
    if (n <= 0) return 0;
    trk_remap_k<<<(n + 255) / 256, 256, 0, (cudaStream_t)s>>>(src, sw, sh, mapx, mapy, n, dst);
    return cudaGetLastError();
}

int gp_trk_lk(const void* tab, const void* jobs, void* out, int n, int win, int max_iter, float eps, float min_eig, void* s) {
    if (n <= 0) return 0;
    if (win > TRK_MAXWIN || win < 1) return cudaErrorInvalidValue;
    LkPrm prm{win, max_iter, eps, min_eig};
    int nb = (n + TRK_WARPS - 1) / TRK_WARPS;
    trk_lk_k<<<nb, 32 * TRK_WARPS, 0, (cudaStream_t)s>>>((const TPyr*)tab, (const TJob*)jobs, (TOut*)out, n, prm);
    return cudaGetLastError();
}

// sizes of the structures, to check the Rust declarations
int gp_trk_sizes(int* v) {
    v[0] = sizeof(TLevel);
    v[1] = sizeof(TPyr);
    v[2] = sizeof(TJob);
    v[3] = sizeof(TOut);
    return 0;
}
}
