// The CUDA runtime as the Rust side uses it: plain C functions returning the cudaError_t code (0 = success).
#include <cuda_runtime.h>
#include <cstdio>
#include <cstring>

extern "C" {

const char* gp_errstr(int e) { return cudaGetErrorString((cudaError_t)e); }

int gp_init(int dev, char* name, int len, size_t* free_b, size_t* total_b, int* cc) {
    cudaError_t e = cudaSetDevice(dev);
    if (e != cudaSuccess) return e;
    cudaDeviceProp p;
    e = cudaGetDeviceProperties(&p, dev);
    if (e != cudaSuccess) return e;
    if (name && len > 0) {
        strncpy(name, p.name, len - 1);
        name[len - 1] = 0;
    }
    *cc = p.major * 10 + p.minor;
    return cudaMemGetInfo(free_b, total_b);
}

int gp_mem_info(size_t* free_b, size_t* total_b) { return cudaMemGetInfo(free_b, total_b); }

int gp_malloc(void** p, size_t n) { return cudaMalloc(p, n == 0 ? 1 : n); }
int gp_free(void* p) { return cudaFree(p); }
int gp_host_alloc(void** p, size_t n) { return cudaMallocHost(p, n == 0 ? 1 : n); }
int gp_host_free(void* p) { return cudaFreeHost(p); }

int gp_stream_create(void** s) { return cudaStreamCreateWithFlags((cudaStream_t*)s, cudaStreamNonBlocking); }
int gp_stream_destroy(void* s) { return cudaStreamDestroy((cudaStream_t)s); }
int gp_stream_sync(void* s) { return cudaStreamSynchronize((cudaStream_t)s); }

int gp_h2d(void* dst, const void* src, size_t n, void* s) { return n ? cudaMemcpyAsync(dst, src, n, cudaMemcpyHostToDevice, (cudaStream_t)s) : 0; }
int gp_d2h(void* dst, const void* src, size_t n, void* s) { return n ? cudaMemcpyAsync(dst, src, n, cudaMemcpyDeviceToHost, (cudaStream_t)s) : 0; }
int gp_d2d(void* dst, const void* src, size_t n, void* s) { return n ? cudaMemcpyAsync(dst, src, n, cudaMemcpyDeviceToDevice, (cudaStream_t)s) : 0; }
int gp_memset(void* dst, int v, size_t n, void* s) { return n ? cudaMemsetAsync(dst, v, n, (cudaStream_t)s) : 0; }

int gp_event_create(void** e) { return cudaEventCreate((cudaEvent_t*)e); }
int gp_event_destroy(void* e) { return cudaEventDestroy((cudaEvent_t)e); }
int gp_event_record(void* e, void* s) { return cudaEventRecord((cudaEvent_t)e, (cudaStream_t)s); }
int gp_event_sync(void* e) { return cudaEventSynchronize((cudaEvent_t)e); }
int gp_event_elapsed(void* a, void* b, float* ms) { return cudaEventElapsedTime(ms, (cudaEvent_t)a, (cudaEvent_t)b); }
int gp_stream_wait_event(void* s, void* e) { return cudaStreamWaitEvent((cudaStream_t)s, (cudaEvent_t)e, 0); }

int gp_last_error() { return cudaGetLastError(); }

// an empty kernel: the cost of a launch (tests, measurements)
__global__ void gp_empty_k() {}
int gp_empty(void* s) {
    gp_empty_k<<<1, 32, 0, (cudaStream_t)s>>>();
    return cudaGetLastError();
}

// y[i] = a * x[i] + y[i] in double: the self-test of the build
__global__ void gp_axpy_k(int n, double a, const double* x, double* y) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) y[i] = a * x[i] + y[i];
}
int gp_axpy(int n, double a, const double* x, double* y, void* s) {
    if (n <= 0) return 0;
    gp_axpy_k<<<(n + 255) / 256, 256, 0, (cudaStream_t)s>>>(n, a, x, y);
    return cudaGetLastError();
}
}

// throughput check: every thread runs `it` iterations of 4 fused multiply-adds (double or single)
__global__ void gp_fma_k(int it, double* out) {
    double a = threadIdx.x * 1e-3, b = 1.0000001, c = 0.999999, d = 0.5, e = 0.25;
    for (int i = 0; i < it; i++) {
        a = fma(a, b, c);
        d = fma(d, b, c);
        e = fma(e, b, c);
        c = fma(c, b, a);
    }
    if (a + d + e + c == 1.2345) out[0] = a;
}
__global__ void gp_fma_kf(int it, double* out) {
    float a = threadIdx.x * 1e-3f, b = 1.0000001f, c = 0.999999f, d = 0.5f, e = 0.25f;
    for (int i = 0; i < it; i++) {
        a = fmaf(a, b, c);
        d = fmaf(d, b, c);
        e = fmaf(e, b, c);
        c = fmaf(c, b, a);
    }
    if (a + d + e + c == 1.2345f) out[0] = a;
}
extern "C" int gp_fma_bench(int dbl, int blocks, int threads, int it, double* out, void* s) {
    if (dbl) gp_fma_k<<<blocks, threads, 0, (cudaStream_t)s>>>(it, out);
    else gp_fma_kf<<<blocks, threads, 0, (cudaStream_t)s>>>(it, out);
    return cudaGetLastError();
}
