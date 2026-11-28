// The scalar type of the estimator and front-end kernels: double, or float when the crate is built with the feature
// `f32` (build.rs passes -DSRIF_F32), as the type `Real` of the Rust side. The tracker kernels (track.cu) and the
// throughput test of rt.cu keep their own types. RL_*: the cuBLAS / cuSOLVER routines of that precision.
#pragma once
// PREC(d, s): a threshold or regularization constant that assumes the precision (as prec! of the Rust side)
#ifdef SRIF_F32
typedef float real;
typedef float2 real2;
#define make_real2 make_float2
#define PREC(d, s) ((real)(s))
#define RL_GEMM cublasSgemm
#define RL_SYRKX cublasSsyrkx
#define RL_GEMV cublasSgemv
#define RL_POTRF_WS cusolverDnSpotrf_bufferSize
#define RL_POTRF cusolverDnSpotrf
#define RL_POTRS cusolverDnSpotrs
#define RL_GEQRF_WS cusolverDnSgeqrf_bufferSize
#define RL_GEQRF cusolverDnSgeqrf
#else
typedef double real;
typedef double2 real2;
#define make_real2 make_double2
#define PREC(d, s) ((real)(d))
#define RL_GEMM cublasDgemm
#define RL_SYRKX cublasDsyrkx
#define RL_GEMV cublasDgemv
#define RL_POTRF_WS cusolverDnDpotrf_bufferSize
#define RL_POTRF cusolverDnDpotrf
#define RL_POTRS cusolverDnDpotrs
#define RL_GEQRF_WS cusolverDnDgeqrf_bufferSize
#define RL_GEQRF cusolverDnDgeqrf
#endif
