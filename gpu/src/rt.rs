//! Runtime wrappers: device selection, streams, events, device and pinned host buffers.
use crate::ffi::{self, Handle};
use std::ffi::CStr;
use std::marker::PhantomData;
use std::os::raw::{c_char, c_void};
use std::ptr;

#[derive(Debug, Clone)]
pub struct GpuError(pub String);

impl std::fmt::Display for GpuError {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "CUDA: {}", self.0)
    }
}
impl std::error::Error for GpuError {}

pub type Result<T> = std::result::Result<T, GpuError>;

/// a CUDA error code as a Result (with what was being done)
pub fn check(code: i32, what: &str) -> Result<()> {
    if code == 0 {
        Ok(())
    } else {
        let s = unsafe { CStr::from_ptr(ffi::gp_errstr(code)) }.to_string_lossy().into_owned();
        Err(GpuError(format!("{}: {} (code {})", what, s, code)))
    }
}

/// the device as `init` found it
#[derive(Debug, Clone)]
pub struct Device {
    pub name: String,
    pub cc: i32,
    pub free: usize,
    pub total: usize,
}

/// Selects device `dev` (creates the context: the first call takes some 100 ms).
pub fn init(dev: i32) -> Result<Device> {
    let mut name = [0 as c_char; 256];
    let (mut free, mut total, mut cc) = (0usize, 0usize, 0i32);
    check(unsafe { ffi::gp_init(dev, name.as_mut_ptr(), 256, &mut free, &mut total, &mut cc) }, "init")?;
    let name = unsafe { CStr::from_ptr(name.as_ptr()) }.to_string_lossy().into_owned();
    Ok(Device { name, cc, free, total })
}

/// (free, total) bytes of device memory
pub fn mem_info() -> Result<(usize, usize)> {
    let (mut f, mut t) = (0usize, 0usize);
    check(unsafe { ffi::gp_mem_info(&mut f, &mut t) }, "mem_info")?;
    Ok((f, t))
}

/// An error left by a kernel launch, if any.
pub fn last_error(what: &str) -> Result<()> {
    check(unsafe { ffi::gp_last_error() }, what)
}

/// A non-blocking stream.
pub struct Stream {
    pub(crate) h: Handle,
}
unsafe impl Send for Stream {}
unsafe impl Sync for Stream {}

impl Stream {
    pub fn new() -> Result<Stream> {
        let mut h = ptr::null_mut();
        check(unsafe { ffi::gp_stream_create(&mut h) }, "stream create")?;
        Ok(Stream { h })
    }
    pub fn sync(&self) -> Result<()> {
        check(unsafe { ffi::gp_stream_sync(self.h) }, "stream sync")
    }
    pub fn handle(&self) -> Handle {
        self.h
    }
    /// the following work of this stream waits for `e`
    pub fn wait(&self, e: &Event) -> Result<()> {
        check(unsafe { ffi::gp_stream_wait_event(self.h, e.h) }, "stream wait")
    }
    /// an empty kernel (launch cost)
    pub fn empty_kernel(&self) -> Result<()> {
        check(unsafe { ffi::gp_empty(self.h) }, "empty kernel")
    }
}
impl Drop for Stream {
    fn drop(&mut self) {
        unsafe {
            ffi::gp_stream_destroy(self.h);
        }
    }
}

/// An event (timing on the device, ordering between streams).
pub struct Event {
    h: Handle,
}
unsafe impl Send for Event {}
unsafe impl Sync for Event {}

impl Event {
    pub fn new() -> Result<Event> {
        let mut h = ptr::null_mut();
        check(unsafe { ffi::gp_event_create(&mut h) }, "event create")?;
        Ok(Event { h })
    }
    pub fn record(&self, s: &Stream) -> Result<()> {
        check(unsafe { ffi::gp_event_record(self.h, s.h) }, "event record")
    }
    pub fn sync(&self) -> Result<()> {
        check(unsafe { ffi::gp_event_sync(self.h) }, "event sync")
    }
    /// milliseconds from `a` to this one (both recorded and completed)
    pub fn since(&self, a: &Event) -> Result<f32> {
        let mut ms = 0f32;
        check(unsafe { ffi::gp_event_elapsed(a.h, self.h, &mut ms) }, "event elapsed")?;
        Ok(ms)
    }
}
impl Drop for Event {
    fn drop(&mut self) {
        unsafe {
            ffi::gp_event_destroy(self.h);
        }
    }
}

/// A device buffer of `len` values of T (plain data). Grows with `reserve`; never shrinks.
pub struct DBuf<T: Copy> {
    p: *mut T,
    len: usize,
    cap: usize,
    _m: PhantomData<T>,
}
unsafe impl<T: Copy> Send for DBuf<T> {}
unsafe impl<T: Copy> Sync for DBuf<T> {}

impl<T: Copy> Default for DBuf<T> {
    fn default() -> Self {
        DBuf { p: ptr::null_mut(), len: 0, cap: 0, _m: PhantomData }
    }
}

impl<T: Copy> DBuf<T> {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn with_len(n: usize) -> Result<Self> {
        let mut b = Self::default();
        b.resize(n)?;
        Ok(b)
    }
    pub fn len(&self) -> usize {
        self.len
    }
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }
    pub fn bytes(&self) -> usize {
        self.cap * std::mem::size_of::<T>()
    }
    /// sets the length to n, reallocating (contents lost) when the capacity is too small
    pub fn resize(&mut self, n: usize) -> Result<()> {
        if n > self.cap {
            let cap = n.max(self.cap + self.cap / 2).max(16);
            if !self.p.is_null() {
                unsafe { ffi::gp_free(self.p as *mut c_void) };
                self.p = ptr::null_mut();
                self.cap = 0;
            }
            let mut q: *mut c_void = ptr::null_mut();
            check(unsafe { ffi::gp_malloc(&mut q, cap * std::mem::size_of::<T>()) }, "malloc")?;
            self.p = q as *mut T;
            self.cap = cap;
        }
        self.len = n;
        Ok(())
    }
    pub fn ptr(&self) -> *const T {
        self.p
    }
    pub fn mut_ptr(&mut self) -> *mut T {
        self.p
    }
    /// pointer to element i (no check beyond debug)
    pub fn at(&self, i: usize) -> *const T {
        debug_assert!(i <= self.len);
        unsafe { self.p.add(i) }
    }
    pub fn at_mut(&mut self, i: usize) -> *mut T {
        debug_assert!(i <= self.len);
        unsafe { self.p.add(i) }
    }
    /// asynchronous copy of `src` into the buffer from element `off` (the buffer must be long enough). With a
    /// pageable `src` the call returns when the data is staged; with an `HBuf` it returns at once.
    pub fn upload_at(&mut self, off: usize, src: &[T], s: &Stream) -> Result<()> {
        assert!(off + src.len() <= self.len, "upload beyond the buffer");
        check(unsafe { ffi::gp_h2d(self.p.add(off) as *mut c_void, src.as_ptr() as *const c_void, std::mem::size_of_val(src), s.h) }, "upload")
    }
    /// resize to src.len() and copy
    pub fn upload(&mut self, src: &[T], s: &Stream) -> Result<()> {
        self.resize(src.len())?;
        self.upload_at(0, src, s)
    }
    /// asynchronous copy of elements off.. into `dst` (complete after the stream's sync)
    pub fn download_at(&self, off: usize, dst: &mut [T], s: &Stream) -> Result<()> {
        assert!(off + dst.len() <= self.len, "download beyond the buffer");
        check(unsafe { ffi::gp_d2h(dst.as_mut_ptr() as *mut c_void, self.p.add(off) as *const c_void, std::mem::size_of_val(dst), s.h) }, "download")
    }
    /// the whole buffer into a vector (synchronizes the stream)
    pub fn to_vec(&self, s: &Stream) -> Result<Vec<T>> {
        let mut v: Vec<T> = Vec::with_capacity(self.len);
        unsafe {
            check(ffi::gp_d2h(v.as_mut_ptr() as *mut c_void, self.p as *const c_void, self.len * std::mem::size_of::<T>(), s.h), "download")?;
            s.sync()?;
            v.set_len(self.len);
        }
        Ok(v)
    }
    /// bytes set to zero from element off, n elements
    pub fn zero(&mut self, off: usize, n: usize, s: &Stream) -> Result<()> {
        assert!(off + n <= self.len);
        check(unsafe { ffi::gp_memset(self.p.add(off) as *mut c_void, 0, n * std::mem::size_of::<T>(), s.h) }, "memset")
    }
    /// device-to-device copy from `src` (n elements from `so` to `off`)
    pub fn copy_from(&mut self, off: usize, src: &DBuf<T>, so: usize, n: usize, s: &Stream) -> Result<()> {
        assert!(off + n <= self.len && so + n <= src.len);
        check(unsafe { ffi::gp_d2d(self.p.add(off) as *mut c_void, src.p.add(so) as *const c_void, n * std::mem::size_of::<T>(), s.h) }, "d2d")
    }
}
impl<T: Copy> Drop for DBuf<T> {
    fn drop(&mut self) {
        if !self.p.is_null() {
            unsafe { ffi::gp_free(self.p as *mut c_void) };
        }
    }
}

/// A pinned (page-locked) host buffer: transfers from and to it are asynchronous and at full bus speed.
pub struct HBuf<T: Copy> {
    p: *mut T,
    len: usize,
    cap: usize,
}
unsafe impl<T: Copy> Send for HBuf<T> {}
unsafe impl<T: Copy> Sync for HBuf<T> {}

impl<T: Copy> Default for HBuf<T> {
    fn default() -> Self {
        HBuf { p: ptr::null_mut(), len: 0, cap: 0 }
    }
}

impl<T: Copy + Default> HBuf<T> {
    /// sets the length to n (new or reallocated contents: T::default())
    pub fn resize(&mut self, n: usize) -> Result<()> {
        if n > self.cap {
            let cap = n.max(self.cap + self.cap / 2).max(16);
            let mut q: *mut c_void = ptr::null_mut();
            check(unsafe { ffi::gp_host_alloc(&mut q, cap * std::mem::size_of::<T>()) }, "host alloc")?;
            let q = q as *mut T;
            unsafe {
                for i in 0..cap {
                    q.add(i).write(T::default());
                }
                if !self.p.is_null() {
                    ptr::copy_nonoverlapping(self.p, q, self.len);
                    ffi::gp_host_free(self.p as *mut c_void);
                }
            }
            self.p = q;
            self.cap = cap;
        }
        self.len = n;
        Ok(())
    }
}
impl<T: Copy> HBuf<T> {
    pub fn len(&self) -> usize {
        self.len
    }
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }
}
impl<T: Copy> std::ops::Deref for HBuf<T> {
    type Target = [T];
    fn deref(&self) -> &[T] {
        if self.p.is_null() {
            &[]
        } else {
            unsafe { std::slice::from_raw_parts(self.p, self.len) }
        }
    }
}
impl<T: Copy> std::ops::DerefMut for HBuf<T> {
    fn deref_mut(&mut self) -> &mut [T] {
        if self.p.is_null() {
            &mut []
        } else {
            unsafe { std::slice::from_raw_parts_mut(self.p, self.len) }
        }
    }
}
impl<T: Copy> Drop for HBuf<T> {
    fn drop(&mut self) {
        if !self.p.is_null() {
            unsafe { ffi::gp_host_free(self.p as *mut c_void) };
        }
    }
}

/// y = a x + y on the device (the self-test of the build)
pub fn axpy(a: f64, x: &DBuf<f64>, y: &mut DBuf<f64>, s: &Stream) -> Result<()> {
    assert_eq!(x.len(), y.len());
    check(unsafe { ffi::gp_axpy(x.len() as i32, a, x.ptr(), y.mut_ptr(), s.h) }, "axpy")
}
