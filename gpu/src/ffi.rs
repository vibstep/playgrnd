//! The C functions of cuda/*.cu (each returns a cudaError_t code, 0 = success). Raw pointers: device pointers are
//! `*mut c_void` / typed pointers obtained from `DBuf`, streams and events are opaque handles.
#![allow(dead_code)]
use std::os::raw::{c_char, c_int, c_void};

pub type Handle = *mut c_void;

extern "C" {
    // rt.cu
    pub fn gp_errstr(e: c_int) -> *const c_char;
    pub fn gp_init(dev: c_int, name: *mut c_char, len: c_int, free_b: *mut usize, total_b: *mut usize, cc: *mut c_int) -> c_int;
    pub fn gp_mem_info(free_b: *mut usize, total_b: *mut usize) -> c_int;
    pub fn gp_malloc(p: *mut *mut c_void, n: usize) -> c_int;
    pub fn gp_free(p: *mut c_void) -> c_int;
    pub fn gp_host_alloc(p: *mut *mut c_void, n: usize) -> c_int;
    pub fn gp_host_free(p: *mut c_void) -> c_int;
    pub fn gp_stream_create(s: *mut Handle) -> c_int;
    pub fn gp_stream_destroy(s: Handle) -> c_int;
    pub fn gp_stream_sync(s: Handle) -> c_int;
    pub fn gp_h2d(dst: *mut c_void, src: *const c_void, n: usize, s: Handle) -> c_int;
    pub fn gp_d2h(dst: *mut c_void, src: *const c_void, n: usize, s: Handle) -> c_int;
    pub fn gp_d2d(dst: *mut c_void, src: *const c_void, n: usize, s: Handle) -> c_int;
    pub fn gp_memset(dst: *mut c_void, v: c_int, n: usize, s: Handle) -> c_int;
    pub fn gp_event_create(e: *mut Handle) -> c_int;
    pub fn gp_event_destroy(e: Handle) -> c_int;
    pub fn gp_event_record(e: Handle, s: Handle) -> c_int;
    pub fn gp_event_sync(e: Handle) -> c_int;
    pub fn gp_event_elapsed(a: Handle, b: Handle, ms: *mut f32) -> c_int;
    pub fn gp_stream_wait_event(s: Handle, e: Handle) -> c_int;
    pub fn gp_last_error() -> c_int;
    pub fn gp_empty(s: Handle) -> c_int;
    pub fn gp_axpy(n: c_int, a: f64, x: *const f64, y: *mut f64, s: Handle) -> c_int;
    pub fn gp_fma_bench(dbl: c_int, blocks: c_int, threads: c_int, it: c_int, out: *mut f64, s: Handle) -> c_int;
}
