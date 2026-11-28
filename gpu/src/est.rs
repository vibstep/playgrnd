//! The estimator's kernels (cuda/est_solve.cu, cuda/est_slide.cu) and the cuBLAS / cuSOLVER handles. The tables
//! are built by the estimator (core/src/gsolve.rs); their layouts are the enums at the head of est_solve.cu.
use crate::Real;
use crate::rt::{check, DBuf, Result, Stream};
use std::os::raw::{c_int, c_void};

pub const PI_N: usize = 15;
pub const PF_N: usize = 16;
pub const FR_N: usize = 39;
pub const WC_N: usize = 75;
pub const PO_N: usize = 16;

/// the tables of a linearization (device pointers), as the kernels read them
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Tabs {
    pub np: c_int,
    pub kc: c_int,
    pub nlc: c_int,
    pub nf: c_int,
    pub pi: *const i32,
    pub pf: *const Real,
    pub f: *const Real,
    pub rp: *const Real,
    pub grp: *const i32,
    pub oi: *const i32,
    pub of: *const Real,
    pub fr: *const Real,
    pub wc: *const Real,
    pub wi: *const i32,
    pub ct: *const Real,
    pub cdl: *const Real,
}

extern "C" {
    fn gp_est_reduce(t: *const Tabs, u: *mut Real, po: *mut Real, lh: *mut Real, lg: *mut Real, hm: *mut Real, xct: *mut Real, wz: *mut Real, gy: *mut Real, nqmax: c_int, s: *mut c_void) -> c_int;
    fn gp_est_class(ncls: c_int, nlc: c_int, cls: *const i32, pi: *const i32, grp: *const i32, lh: *const Real, lg: *const Real, ch: *mut Real, cg: *mut Real, cho: *const i32, hl: *mut Real, gl: *mut Real, cmap: *const i32, nlmax: c_int, s: *mut c_void) -> c_int;
    fn gp_tall_nt(m: c_int, n: c_int, k: c_int, tk: c_int, lower: c_int, a: *const Real, lda: c_int, b: *const Real, ldb: c_int, c: *mut Real, ldc: c_int, p: *mut Real, s: *mut c_void) -> c_int;
    fn gp_est_cost(t: *const Tabs, c0: *mut Real, s: *mut c_void) -> c_int;
    fn gp_est_points_step(np: c_int, pi: *const i32, grp: *const i32, u: *const Real, po: *const Real, cdx: *const Real, ds: *const Real, rho_min: Real, rho_max: Real, f: *mut Real, s: *mut c_void) -> c_int;
    fn gp_gemv_t_cpu(m: c_int, n: c_int, a: *const Real, lda: c_int, x: *const Real, y: *mut Real, simd: c_int, s: *mut c_void) -> c_int;
    fn gp_gemv_cpu(m: c_int, n: c_int, a: *const Real, lda: c_int, x: *const Real, y: *mut Real, s: *mut c_void) -> c_int;
    fn gp_gemv_par(m: c_int, n: c_int, a: *const Real, lda: c_int, x: *const Real, y: *mut Real, s: *mut c_void) -> c_int;
    fn gp_blas_create(h: *mut *mut c_void, s: *mut c_void) -> c_int;
    fn gp_blas_destroy(h: *mut c_void) -> c_int;
    fn gp_dgemm_nt(h: *mut c_void, m: c_int, n: c_int, k: c_int, alpha: Real, a: *const Real, lda: c_int, b: *const Real, ldb: c_int, beta: Real, c: *mut Real, ldc: c_int) -> c_int;
    fn gp_dgemm_tn(h: *mut c_void, m: c_int, n: c_int, k: c_int, alpha: Real, a: *const Real, lda: c_int, b: *const Real, ldb: c_int, beta: Real, c: *mut Real, ldc: c_int) -> c_int;
    fn gp_dgemm_nn(h: *mut c_void, m: c_int, n: c_int, k: c_int, alpha: Real, a: *const Real, lda: c_int, b: *const Real, ldb: c_int, beta: Real, c: *mut Real, ldc: c_int) -> c_int;
    fn gp_dsyrkx_lower(h: *mut c_void, n: c_int, k: c_int, alpha: Real, a: *const Real, lda: c_int, b: *const Real, ldb: c_int, beta: Real, c: *mut Real, ldc: c_int) -> c_int;
    fn gp_dgemv(h: *mut c_void, trans: c_int, m: c_int, n: c_int, alpha: Real, a: *const Real, lda: c_int, x: *const Real, beta: Real, y: *mut Real) -> c_int;
    fn gp_solver_create(h: *mut *mut c_void, s: *mut c_void) -> c_int;
    fn gp_solver_destroy(h: *mut c_void) -> c_int;
    fn gp_potrf_ws(h: *mut c_void, n: c_int, a: *mut Real, lda: c_int, lwork: *mut c_int) -> c_int;
    fn gp_potrf_solve(h: *mut c_void, n: c_int, a: *mut Real, lda: c_int, ws: *mut Real, lwork: c_int, b: *mut Real, ldb: c_int, nrhs: c_int, info: *mut c_int) -> c_int;
    fn gp_geqrf_ws(h: *mut c_void, m: c_int, n: c_int, a: *mut Real, lda: c_int, lwork: *mut c_int) -> c_int;
    fn gp_geqrf(h: *mut c_void, m: c_int, n: c_int, a: *mut Real, lda: c_int, tau: *mut Real, ws: *mut Real, lwork: c_int, info: *mut c_int) -> c_int;
}

fn sh(s: &Stream) -> *mut c_void {
    s.handle()
}

/// `reduce` of every point (one thread per point)
#[allow(clippy::too_many_arguments)]
pub fn reduce(t: &Tabs, u: &mut DBuf<Real>, po: &mut DBuf<Real>, lh: &mut DBuf<Real>, lg: &mut DBuf<Real>, hm: &mut DBuf<Real>, xct: &mut DBuf<Real>, wz: &mut DBuf<Real>, gy: &mut DBuf<Real>, nqmax: usize, s: &Stream) -> Result<()> {
    check(unsafe { gp_est_reduce(t, u.mut_ptr(), po.mut_ptr(), lh.mut_ptr(), lg.mut_ptr(), hm.mut_ptr(), xct.mut_ptr(), wz.mut_ptr(), gy.mut_ptr(), nqmax as c_int, sh(s)) }, "est reduce")
}
/// the class sums and their scatter to the compact local columns (`cmap`: per class the local column of every
/// compact one, -1 none; None: found from the groups)
#[allow(clippy::too_many_arguments)]
pub fn class_sums(ncls: usize, nlc: usize, cls: &DBuf<i32>, pi: &DBuf<i32>, grp: &DBuf<i32>, lh: &DBuf<Real>, lg: &DBuf<Real>, ch: &mut DBuf<Real>, cg: &mut DBuf<Real>, cho: &DBuf<i32>, hl: &mut DBuf<Real>, gl: &mut DBuf<Real>, cmap: Option<&DBuf<i32>>, nlmax: usize, s: &Stream) -> Result<()> {
    let cm = cmap.map_or(std::ptr::null(), |c| c.ptr());
    check(unsafe { gp_est_class(ncls as c_int, nlc as c_int, cls.ptr(), pi.ptr(), grp.ptr(), lh.ptr(), lg.ptr(), ch.mut_ptr(), cg.mut_ptr(), cho.ptr(), hl.mut_ptr(), gl.mut_ptr(), cm, nlmax as c_int, sh(s)) }, "est class sums")
}

/// split of the inner dimension of `tall_nt`
pub const TALL_TK: usize = 32;
/// doubles of workspace `tall_nt` needs
pub fn tall_ws(m: usize, n: usize, k: usize) -> usize {
    ((k + TALL_TK - 1) / TALL_TK).max(1) * m * n
}
/// `tall_nt` for a symmetric result (m = n): only the tiles on and below the diagonal are computed (the lower
/// triangle of C is right, the upper part is not defined)
#[allow(clippy::too_many_arguments)]
pub unsafe fn tall_nt_lower(n: usize, k: usize, a: *const Real, lda: usize, b: *const Real, ldb: usize, c: *mut Real, ldc: usize, p: &mut DBuf<Real>, s: &Stream) -> Result<()> {
    check(gp_tall_nt(n as c_int, n as c_int, k as c_int, TALL_TK as c_int, 1, a, lda.max(1) as c_int, b, ldb.max(1) as c_int, c, ldc.max(1) as c_int, p.mut_ptr(), sh(s)), "tall product (lower)")
}
/// C (m x n, ldc) = A B' with A m x K (lda), B n x K (ldb), all on the device: split over K, the partials summed in
/// a fixed order (deterministic); `p`: workspace of `tall_ws(m, n, k)` doubles
#[allow(clippy::too_many_arguments)]
pub unsafe fn tall_nt(m: usize, n: usize, k: usize, a: *const Real, lda: usize, b: *const Real, ldb: usize, c: *mut Real, ldc: usize, p: &mut DBuf<Real>, s: &Stream) -> Result<()> {
    check(gp_tall_nt(m as c_int, n as c_int, k as c_int, TALL_TK as c_int, 0, a, lda.max(1) as c_int, b, ldb.max(1) as c_int, c, ldc.max(1) as c_int, p.mut_ptr(), sh(s)), "tall product")
}
pub fn cost(t: &Tabs, c0: &mut DBuf<Real>, s: &Stream) -> Result<()> {
    check(unsafe { gp_est_cost(t, c0.mut_ptr(), sh(s)) }, "est cost")
}
#[allow(clippy::too_many_arguments)]
pub fn points_step(np: usize, pi: &DBuf<i32>, grp: &DBuf<i32>, u: &DBuf<Real>, po: &DBuf<Real>, cdx: &DBuf<Real>, ds: &DBuf<Real>, rho_min: Real, rho_max: Real, f: &mut DBuf<Real>, s: &Stream) -> Result<()> {
    check(unsafe { gp_est_points_step(np as c_int, pi.ptr(), grp.ptr(), u.ptr(), po.ptr(), cdx.ptr(), ds.ptr(), rho_min, rho_max, f.mut_ptr(), sh(s)) }, "est points step")
}

/// y (n) = A' x (A m x n, lda) as `kern::gemv_t` of the CPU computes it (`mat::dot` per entry: with `simd`, sixteen
/// running sums with fused multiply-add for m >= 32): the same bits
pub unsafe fn gemv_t_cpu(m: usize, n: usize, a: *const Real, lda: usize, x: *const Real, y: *mut Real, simd: bool, s: &Stream) -> Result<()> {
    check(gp_gemv_t_cpu(m as c_int, n as c_int, a, lda.max(1) as c_int, x, y, simd as c_int, sh(s)), "gemv_t (CPU order)")
}
/// y (m) = A x (A m x n) as `kern::gemv_add` on a zero y: the same bits
pub unsafe fn gemv_cpu(m: usize, n: usize, a: *const Real, lda: usize, x: *const Real, y: *mut Real, s: &Stream) -> Result<()> {
    check(gp_gemv_cpu(m as c_int, n as c_int, a, lda.max(1) as c_int, x, y, sh(s)), "gemv (CPU order)")
}

/// y (m) = A x (A m x n, lda): 32 entries per block, the columns over 32 lanes (another order than the CPU's)
/// # Safety
/// device pointers of the sizes given
pub unsafe fn gemv_par(m: usize, n: usize, a: *const Real, lda: usize, x: *const Real, y: *mut Real, s: &Stream) -> Result<()> {
    check(gp_gemv_par(m as c_int, n as c_int, a, lda.max(1) as c_int, x, y, sh(s)), "gemv")
}

/// a cuBLAS handle bound to a stream (no atomics: the results do not depend on the run)
pub struct Blas {
    h: *mut c_void,
}
unsafe impl Send for Blas {}
unsafe impl Sync for Blas {}
impl Blas {
    pub fn new(s: &Stream) -> Result<Blas> {
        let mut h = std::ptr::null_mut();
        check(unsafe { gp_blas_create(&mut h, sh(s)) }, "cublas create")?;
        Ok(Blas { h })
    }
    /// C (m x n) = alpha A B' + beta C; A m x k, B n x k (column-major, leading dimensions)
    #[allow(clippy::too_many_arguments)]
    pub unsafe fn gemm_nt(&self, m: usize, n: usize, k: usize, alpha: Real, a: *const Real, lda: usize, b: *const Real, ldb: usize, beta: Real, c: *mut Real, ldc: usize) -> Result<()> {
        check(gp_dgemm_nt(self.h, m as c_int, n as c_int, k as c_int, alpha, a, lda.max(1) as c_int, b, ldb.max(1) as c_int, beta, c, ldc.max(1) as c_int), "dgemm nt")
    }
    /// C (m x n) = alpha A' B + beta C; A k x m, B k x n
    #[allow(clippy::too_many_arguments)]
    pub unsafe fn gemm_tn(&self, m: usize, n: usize, k: usize, alpha: Real, a: *const Real, lda: usize, b: *const Real, ldb: usize, beta: Real, c: *mut Real, ldc: usize) -> Result<()> {
        check(gp_dgemm_tn(self.h, m as c_int, n as c_int, k as c_int, alpha, a, lda.max(1) as c_int, b, ldb.max(1) as c_int, beta, c, ldc.max(1) as c_int), "dgemm tn")
    }
    /// C (m x n) = alpha A B + beta C; A m x k, B k x n
    #[allow(clippy::too_many_arguments)]
    pub unsafe fn gemm_nn(&self, m: usize, n: usize, k: usize, alpha: Real, a: *const Real, lda: usize, b: *const Real, ldb: usize, beta: Real, c: *mut Real, ldc: usize) -> Result<()> {
        check(gp_dgemm_nn(self.h, m as c_int, n as c_int, k as c_int, alpha, a, lda.max(1) as c_int, b, ldb.max(1) as c_int, beta, c, ldc.max(1) as c_int), "dgemm nn")
    }
    /// lower triangle of C (n x n) = alpha A B' + beta C; A, B n x k
    #[allow(clippy::too_many_arguments)]
    pub unsafe fn syrkx_lower(&self, n: usize, k: usize, alpha: Real, a: *const Real, lda: usize, b: *const Real, ldb: usize, beta: Real, c: *mut Real, ldc: usize) -> Result<()> {
        check(gp_dsyrkx_lower(self.h, n as c_int, k as c_int, alpha, a, lda.max(1) as c_int, b, ldb.max(1) as c_int, beta, c, ldc.max(1) as c_int), "dsyrkx")
    }
    /// y = alpha op(A) x + beta y; A m x n; trans: A'
    #[allow(clippy::too_many_arguments)]
    pub unsafe fn gemv(&self, trans: bool, m: usize, n: usize, alpha: Real, a: *const Real, lda: usize, x: *const Real, beta: Real, y: *mut Real) -> Result<()> {
        check(gp_dgemv(self.h, trans as c_int, m as c_int, n as c_int, alpha, a, lda.max(1) as c_int, x, beta, y), "dgemv")
    }
}
impl Drop for Blas {
    fn drop(&mut self) {
        unsafe {
            gp_blas_destroy(self.h);
        }
    }
}

/// a cuSOLVER (dense) handle bound to a stream, with its workspace
pub struct Solver {
    h: *mut c_void,
    ws: DBuf<Real>,
    info: DBuf<i32>,
}
unsafe impl Send for Solver {}
unsafe impl Sync for Solver {}
impl Solver {
    pub fn new(s: &Stream) -> Result<Solver> {
        let mut h = std::ptr::null_mut();
        check(unsafe { gp_solver_create(&mut h, sh(s)) }, "cusolver create")?;
        Ok(Solver { h, ws: DBuf::new(), info: DBuf::with_len(1)? })
    }
    /// A (n x n, lower triangle read) = L L', then B (n x nrhs) = A^-1 B, in place on the device. The info value
    /// (0: success, i > 0: not positive definite at column i) is left in `info_buf` (download it to check).
    pub fn chol_solve(&mut self, n: usize, a: &mut DBuf<Real>, b: &mut DBuf<Real>, nrhs: usize) -> Result<()> {
        let mut lw: c_int = 0;
        check(unsafe { gp_potrf_ws(self.h, n as c_int, a.mut_ptr(), n.max(1) as c_int, &mut lw) }, "potrf workspace")?;
        self.ws.resize((lw as usize).max(1))?;
        check(unsafe { gp_potrf_solve(self.h, n as c_int, a.mut_ptr(), n.max(1) as c_int, self.ws.mut_ptr(), lw, b.mut_ptr(), n.max(1) as c_int, nrhs as c_int, self.info.mut_ptr()) }, "potrf/potrs")
    }
    /// Householder QR of A (m x n, column-major, lda = m) in place: R in the upper triangle (LAPACK signs)
    pub fn qr(&mut self, m: usize, n: usize, a: &mut DBuf<Real>, tau: &mut DBuf<Real>) -> Result<()> {
        let mut lw: c_int = 0;
        check(unsafe { gp_geqrf_ws(self.h, m as c_int, n as c_int, a.mut_ptr(), m.max(1) as c_int, &mut lw) }, "geqrf workspace")?;
        self.ws.resize((lw as usize).max(1))?;
        tau.resize(m.min(n).max(1))?;
        check(unsafe { gp_geqrf(self.h, m as c_int, n as c_int, a.mut_ptr(), m.max(1) as c_int, tau.mut_ptr(), self.ws.mut_ptr(), lw, self.info.mut_ptr()) }, "geqrf")
    }
    pub fn info_buf(&self) -> &DBuf<i32> {
        &self.info
    }
}
impl Drop for Solver {
    fn drop(&mut self) {
        unsafe {
            gp_solver_destroy(self.h);
        }
    }
}
