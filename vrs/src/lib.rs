//! srif-vrs: Meta Aria recordings (.vrs) read with Meta's VRS library (C++; `cpp/shim.cpp`, built by
//! `build_vrs.sh`). Images are decoded by VRS itself (`vrs::utils::PixelFrame`: libjpeg-turbo, libjpeg's defaults),
//! so they are the pixels that projectaria_tools gives (and that our PNG folders hold): see README.md.
//!
//! A `Recording` may be used from several threads at once: each call takes one of its VRS readers (one open file
//! each, with its own copy of the file index) from a pool and puts it back afterwards; JPEG images are only read under
//! the reader and decoded outside it (one decoder per thread), so one reader serves several threads. By default the
//! pool holds one reader (the reads are serialized, the decoding is parallel); `set_max_readers(n)` lets it open up
//! to n (a new one when all are busy), at the memory of one index each (README.md: times and memory).
/// the RGB camera's side data (records of camera-rgb, factory calibration as the estimator's calibration-file text),
/// made from the recording
pub mod rgb;
/// the raw/ folder of a LaMAria recording made from the .vrs alone (`srif-vrs prep`; replaces tools/lamaria_vrs.py
/// --no-images and tools/lamaria_imu1.py, README.md section `prep`)
pub mod prep;

use std::collections::HashMap;
use std::ffi::{c_char, CString};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Condvar, Mutex};

mod ffi {
    use std::ffi::c_char;
    #[repr(C)]
    pub struct SvReader {
        _p: [u8; 0],
    }
    #[repr(C)]
    pub struct SvDecoder {
        _p: [u8; 0],
    }
    #[repr(C)]
    #[derive(Default, Clone, Copy)]
    pub struct SvImageMeta {
        pub record_time: f64,
        pub capture_ns: i64,
        pub exposure_s: f64,
        pub gain: f64,
        pub temperature: f64,
        pub frame_number: i64,
        pub width: u32,
        pub height: u32,
        pub channels: u32,
        pub format: u32,
        pub image_format: u32,
        pub encoded_bytes: u32,
    }
    #[repr(C)]
    #[derive(Default, Clone, Copy)]
    pub struct SvImu {
        pub record_time: f64,
        pub capture_ns: i64,
        pub accel: [f32; 3],
        pub gyro: [f32; 3],
        pub temperature: f64,
        pub accel_valid: i32,
        pub gyro_valid: i32,
    }
    #[repr(C)]
    #[derive(Default, Clone, Copy)]
    pub struct SvBaro {
        pub record_time: f64,
        pub capture_ns: i64,
        pub pressure: f64,
        pub temperature: f64,
    }
    extern "C" {
        pub fn sv_open(path: *const c_char, err: *mut c_char, errlen: usize) -> *mut SvReader;
        pub fn sv_close(r: *mut SvReader);
        pub fn sv_stream_count(r: *const SvReader) -> i32;
        pub fn sv_stream_info(
            r: *const SvReader,
            i: i32,
            type_id: *mut u16,
            instance: *mut u16,
            n_data: *mut u32,
            n_config: *mut u32,
            name: *mut c_char,
            namelen: usize,
        ) -> usize;
        pub fn sv_data_times(r: *const SvReader, type_id: u16, instance: u16, out: *mut f64, n: usize) -> i64;
        pub fn sv_file_tag(r: *const SvReader, name: *const c_char, out: *mut c_char, len: usize) -> i64;
        pub fn sv_stream_tag(r: *const SvReader, type_id: u16, instance: u16, name: *const c_char, out: *mut c_char, len: usize) -> i64;
        pub fn sv_read_image(r: *mut SvReader, type_id: u16, instance: u16, index: u32, meta: *mut SvImageMeta, decode: i32) -> i32;
        pub fn sv_pixels(r: *const SvReader, size: *mut usize) -> *const u8;
        pub fn sv_encoded(r: *const SvReader, size: *mut usize) -> *const u8;
        pub fn sv_decoder_new() -> *mut SvDecoder;
        pub fn sv_decoder_free(d: *mut SvDecoder);
        pub fn sv_decode_jpeg(d: *mut SvDecoder, buf: *const u8, n: usize, w: *mut u32, h: *mut u32, channels: *mut u32, format: *mut u32) -> i32;
        pub fn sv_decoder_pixels(d: *const SvDecoder, size: *mut usize) -> *const u8;
        pub fn sv_read_imu(r: *mut SvReader, type_id: u16, instance: u16, start: u32, n: u32, out: *mut SvImu) -> i64;
        pub fn sv_read_baro(r: *mut SvReader, type_id: u16, instance: u16, start: u32, n: u32, out: *mut SvBaro) -> i64;
        pub fn sv_layout_text(r: *mut SvReader, type_id: u16, instance: u16, index: u32, config: i32, out: *mut c_char, len: usize) -> i64;
    }
}

/// A VRS stream: recordable type id and instance ("1201-1").
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct StreamId {
    pub type_id: u16,
    pub instance: u16,
}

impl StreamId {
    pub const SLAM_LEFT: StreamId = StreamId { type_id: 1201, instance: 1 };
    pub const SLAM_RIGHT: StreamId = StreamId { type_id: 1201, instance: 2 };
    pub const RGB: StreamId = StreamId { type_id: 214, instance: 1 };
    pub const IMU_RIGHT: StreamId = StreamId { type_id: 1202, instance: 1 };
    pub const IMU_LEFT: StreamId = StreamId { type_id: 1202, instance: 2 };
    pub const BARO: StreamId = StreamId { type_id: 247, instance: 1 };
    /// "1201-1"
    pub fn parse(s: &str) -> Option<StreamId> {
        let (a, b) = s.split_once('-')?;
        Some(StreamId { type_id: a.parse().ok()?, instance: b.parse().ok()? })
    }
    /// projectaria_tools' label of the stream (its default mapping of Aria stream ids)
    pub fn label(&self) -> Option<&'static str> {
        LABELS.iter().find(|l| l.0 == self.type_id && l.1 == self.instance).map(|l| l.2)
    }
    pub fn from_label(label: &str) -> Option<StreamId> {
        LABELS.iter().find(|l| l.2 == label).map(|l| StreamId { type_id: l.0, instance: l.1 })
    }
}

impl std::fmt::Display for StreamId {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "{}-{}", self.type_id, self.instance)
    }
}

/// projectaria_tools' labels of the Aria streams (StreamIdLabelMapper)
const LABELS: &[(u16, u16, &str)] = &[
    (1201, 1, "camera-slam-left"),
    (1201, 2, "camera-slam-right"),
    (214, 1, "camera-rgb"),
    (211, 1, "camera-et"),
    (1202, 1, "imu-right"),
    (1202, 2, "imu-left"),
    (1203, 1, "mag0"),
    (247, 1, "baro0"),
    (231, 1, "mic"),
    (281, 1, "gps"),
    (282, 1, "wps"),
    (283, 1, "bluetooth"),
];

#[derive(Clone, Debug)]
pub struct StreamInfo {
    pub id: StreamId,
    /// VRS name of the recordable type (e.g. "Camera Data (SLAM)")
    pub name: String,
    pub n_data: usize,
    pub n_config: usize,
}

/// The metadata of an image record (Aria's image DataLayout).
#[derive(Clone, Copy, Debug, Default)]
pub struct ImageMeta {
    /// the record's time in the file index (s)
    pub record_time: f64,
    pub capture_timestamp_ns: i64,
    /// exposure (s)
    pub exposure: f64,
    pub gain: f64,
    /// sensor temperature (degC)
    pub temperature: f64,
    pub frame_number: i64,
    /// size of the encoded image in the file (bytes), and its VRS ImageFormat (2: JPEG)
    pub encoded_bytes: u32,
    pub image_format: u32,
}

/// A decoded image: `channels` bytes per pixel (1: 8-bit grey, 3: RGB), rows packed.
#[derive(Clone, Debug)]
pub struct Image {
    pub w: usize,
    pub h: usize,
    pub channels: usize,
    pub d: Vec<u8>,
    pub meta: ImageMeta,
}

/// One IMU sample as recorded (no calibration applied).
#[derive(Clone, Copy, Debug, Default)]
pub struct ImuSample {
    pub record_time: f64,
    pub capture_timestamp_ns: i64,
    /// m/s^2
    pub accel: [f32; 3],
    /// rad/s
    pub gyro: [f32; 3],
    /// degC (NaN when the record carries none)
    pub temperature: f64,
    pub accel_valid: bool,
    pub gyro_valid: bool,
}

/// One barometer sample as recorded.
#[derive(Clone, Copy, Debug, Default)]
pub struct BaroSample {
    pub record_time: f64,
    pub capture_timestamp_ns: i64,
    /// Pa
    pub pressure: f64,
    /// degC (NaN when the record carries none)
    pub temperature: f64,
}

struct Handle(*mut ffi::SvReader);
// A reader is used by one thread at a time (taken from the pool under the mutex); VRS readers have no affinity to
// the thread that opened them.
unsafe impl Send for Handle {}
impl Drop for Handle {
    fn drop(&mut self) {
        unsafe { ffi::sv_close(self.0) }
    }
}

/// a JPEG decoder (vrs::utils::PixelFrame) per thread
struct Decoder(*mut ffi::SvDecoder);
impl Drop for Decoder {
    fn drop(&mut self) {
        unsafe { ffi::sv_decoder_free(self.0) }
    }
}
thread_local! {
    static DECODER: Decoder = Decoder(unsafe { ffi::sv_decoder_new() });
}

fn open_handle(path: &str) -> Result<Handle, String> {
    let c = CString::new(path).map_err(|e| e.to_string())?;
    let mut err = vec![0 as c_char; 1024];
    let p = unsafe { ffi::sv_open(c.as_ptr(), err.as_mut_ptr(), err.len()) };
    if p.is_null() {
        let msg: Vec<u8> = err.iter().take_while(|&&b| b != 0).map(|&b| b as u8).collect();
        return Err(String::from_utf8_lossy(&msg).into_owned());
    }
    Ok(Handle(p))
}

fn string_of(f: impl Fn(*mut c_char, usize) -> i64) -> Option<String> {
    let n = f(std::ptr::null_mut(), 0);
    if n < 0 {
        return None;
    }
    let mut b = vec![0u8; n as usize];
    f(b.as_mut_ptr() as *mut c_char, b.len());
    Some(String::from_utf8_lossy(&b).into_owned())
}

pub struct Recording {
    path: String,
    streams: Vec<StreamInfo>,
    /// capture times (ns) of the data records of each stream from the index: round(index time * 1e9)
    times: HashMap<StreamId, Vec<i64>>,
    pool: Mutex<Vec<Handle>>,
    freed: Condvar,
    opened: AtomicUsize,
    max_readers: AtomicUsize,
}

/// Nearest-time tolerance of the image lookup by time stamp (ns): our file names are the left camera's capture
/// times, the right camera's images carry the left one's time when they are within 1 ms of it (lamaria_vrs.py).
pub const NAME_TOL_NS: i64 = 1_000_000;

impl Recording {
    pub fn open(path: &str) -> Result<Recording, String> {
        let h = open_handle(path)?;
        let n = unsafe { ffi::sv_stream_count(h.0) };
        let mut streams = Vec::new();
        let mut times = HashMap::new();
        for i in 0..n {
            let (mut t, mut ins, mut nd, mut nc) = (0u16, 0u16, 0u32, 0u32);
            let mut name = vec![0u8; 256];
            let len = unsafe { ffi::sv_stream_info(h.0, i, &mut t, &mut ins, &mut nd, &mut nc, name.as_mut_ptr() as *mut c_char, name.len()) };
            name.truncate(len.min(256));
            let id = StreamId { type_id: t, instance: ins };
            let mut tv = vec![0f64; nd as usize];
            unsafe { ffi::sv_data_times(h.0, t, ins, tv.as_mut_ptr(), tv.len()) };
            times.insert(id, tv.iter().map(|&s| (s * 1e9).round() as i64).collect());
            streams.push(StreamInfo { id, name: String::from_utf8_lossy(&name).into_owned(), n_data: nd as usize, n_config: nc as usize });
        }
        Ok(Recording { path: path.to_string(), streams, times, pool: Mutex::new(vec![h]), freed: Condvar::new(), opened: 1.into(), max_readers: 1.into() })
    }

    pub fn path(&self) -> &str {
        &self.path
    }

    pub fn streams(&self) -> &[StreamInfo] {
        &self.streams
    }

    pub fn stream(&self, id: StreamId) -> Option<&StreamInfo> {
        self.streams.iter().find(|s| s.id == id)
    }

    /// number of VRS readers opened so far (one per thread that read at the same time)
    pub fn readers_opened(&self) -> usize {
        self.opened.load(Ordering::Relaxed)
    }

    /// At most n readers (default 1: the file reads are serialized on one reader, the JPEG decoding is not; more
    /// readers also read in parallel, each holding its own copy of the index).
    pub fn set_max_readers(&self, n: usize) {
        self.max_readers.store(n.max(1), Ordering::Relaxed);
    }

    /// runs `f` with a reader of the pool (a new one if all are in use and the limit allows, else waits for one)
    fn with<R>(&self, f: impl FnOnce(*mut ffi::SvReader) -> R) -> Result<R, String> {
        let h = {
            let mut pool = self.pool.lock().unwrap();
            loop {
                if let Some(h) = pool.pop() {
                    break Some(h);
                }
                if self.opened.load(Ordering::Relaxed) < self.max_readers.load(Ordering::Relaxed) {
                    self.opened.fetch_add(1, Ordering::Relaxed);
                    break None;
                }
                pool = self.freed.wait(pool).unwrap();
            }
        };
        let h = match h {
            Some(h) => h,
            None => match open_handle(&self.path) {
                Ok(h) => h,
                Err(e) => {
                    self.opened.fetch_sub(1, Ordering::Relaxed);
                    self.freed.notify_one();
                    return Err(e);
                }
            },
        };
        let r = f(h.0);
        self.pool.lock().unwrap().push(h);
        self.freed.notify_one();
        Ok(r)
    }

    /// The data-record times of a stream from the file index, ns (for the Aria streams the capture time stamps of
    /// the device clock: checked against the records' capture_timestamp_ns by `srif-vrs check-png`).
    pub fn times_ns(&self, id: StreamId) -> &[i64] {
        self.times.get(&id).map(|v| v.as_slice()).unwrap_or(&[])
    }

    /// The index of the data record of stream `id` nearest to t_ns, if within `tol_ns`.
    pub fn index_at(&self, id: StreamId, t_ns: i64, tol_ns: i64) -> Option<usize> {
        let t = self.times_ns(id);
        let i = t.partition_point(|&x| x < t_ns);
        let mut best: Option<(i64, usize)> = None;
        for j in i.saturating_sub(1)..(i + 1).min(t.len()) {
            let d = (t[j] - t_ns).abs();
            if best.map_or(true, |b| d < b.0) {
                best = Some((d, j));
            }
        }
        best.filter(|b| b.0 <= tol_ns).map(|b| b.1)
    }

    /// Image `index` of stream `id`, decoded (`decode` false: metadata and the encoded size only, `d` empty).
    /// A JPEG image is read under the reader and decoded outside it (by this thread's decoder: the same
    /// PixelFrame::readJpegFrame), so that threads share one reader and decode in parallel; other image formats are
    /// decoded by PixelFrame::readFrame under the reader.
    pub fn image(&self, id: StreamId, index: usize, decode: bool) -> Result<Image, String> {
        let (mut m, enc, mut d) = self.with(|r| {
            let mut m = ffi::SvImageMeta::default();
            let st = unsafe { ffi::sv_read_image(r, id.type_id, id.instance, index as u32, &mut m, 0) };
            if st != 0 {
                return Err(format!("{}: stream {} image {}: VRS read error {}", self.path, id, index, st));
            }
            let mut n = 0usize;
            let p = unsafe { ffi::sv_encoded(r, &mut n) };
            let enc = unsafe { std::slice::from_raw_parts(p, n) }.to_vec();
            let mut d = Vec::new();
            if decode && enc.is_empty() {
                // not a JPEG block: decoded by the reader
                let st = unsafe { ffi::sv_read_image(r, id.type_id, id.instance, index as u32, &mut m, 1) };
                if st != 0 {
                    return Err(format!("{}: stream {} image {}: VRS read error {}", self.path, id, index, st));
                }
                let p = unsafe { ffi::sv_pixels(r, &mut n) };
                d = unsafe { std::slice::from_raw_parts(p, n) }.to_vec();
            }
            Ok((m, enc, d))
        })??;
        if decode && !enc.is_empty() {
            DECODER.with(|dc| -> Result<(), String> {
                let dc = dc.0;
                let st = unsafe { ffi::sv_decode_jpeg(dc, enc.as_ptr(), enc.len(), &mut m.width, &mut m.height, &mut m.channels, &mut m.format) };
                if st != 0 {
                    return Err(format!("{}: stream {} image {}: JPEG decoding failed", self.path, id, index));
                }
                let mut n = 0usize;
                let p = unsafe { ffi::sv_decoder_pixels(dc, &mut n) };
                d = unsafe { std::slice::from_raw_parts(p, n) }.to_vec();
                Ok(())
            })?;
        }
        if decode && m.channels == 0 {
            return Err(format!("{}: stream {} image {}: pixel format {} not supported", self.path, id, index, m.format));
        }
        {
            Ok(Image {
                w: m.width as usize,
                h: m.height as usize,
                channels: m.channels as usize,
                d,
                meta: ImageMeta {
                    record_time: m.record_time,
                    capture_timestamp_ns: m.capture_ns,
                    exposure: m.exposure_s,
                    gain: m.gain,
                    temperature: m.temperature,
                    frame_number: m.frame_number,
                    encoded_bytes: m.encoded_bytes,
                    image_format: m.image_format,
                },
            })
        }
    }

    /// The encoded image block of image `index` (JPEG bytes as stored) and its metadata.
    pub fn encoded(&self, id: StreamId, index: usize) -> Result<(Vec<u8>, ImageMeta), String> {
        self.with(|r| {
            let mut m = ffi::SvImageMeta::default();
            let st = unsafe { ffi::sv_read_image(r, id.type_id, id.instance, index as u32, &mut m, 0) };
            if st != 0 {
                return Err(format!("{}: stream {} image {}: VRS read error {}", self.path, id, index, st));
            }
            let mut n = 0usize;
            let p = unsafe { ffi::sv_encoded(r, &mut n) };
            let b = unsafe { std::slice::from_raw_parts(p, n) }.to_vec();
            Ok((b, ImageMeta { record_time: m.record_time, capture_timestamp_ns: m.capture_ns, exposure: m.exposure_s, gain: m.gain, temperature: m.temperature, frame_number: m.frame_number, encoded_bytes: m.encoded_bytes, image_format: m.image_format }))
        })?
    }

    /// The image of stream `id` at time stamp t_ns (nearest record within NAME_TOL_NS), as our file names give it.
    pub fn image_at(&self, id: StreamId, t_ns: i64) -> Result<Image, String> {
        let i = self.index_at(id, t_ns, NAME_TOL_NS).ok_or_else(|| format!("{}: stream {}: no image at {} ns", self.path, id, t_ns))?;
        self.image(id, i, true)
    }

    /// The metadata of image `index` of stream `id` (the image block is not read)
    pub fn meta(&self, id: StreamId, index: usize) -> Result<ImageMeta, String> {
        self.with(|r| {
            let mut m = ffi::SvImageMeta::default();
            let st = unsafe { ffi::sv_read_image(r, id.type_id, id.instance, index as u32, &mut m, 2) };
            if st != 0 {
                return Err(format!("{}: stream {} image {}: VRS read error {}", self.path, id, index, st));
            }
            Ok(ImageMeta { record_time: m.record_time, capture_timestamp_ns: m.capture_ns, exposure: m.exposure_s, gain: m.gain, temperature: m.temperature, frame_number: m.frame_number, encoded_bytes: m.encoded_bytes, image_format: m.image_format })
        })?
    }

    /// The capture_timestamp_ns of every image of stream `id`, read from the records' metadata (exact; `times_ns`,
    /// from the index's double-precision seconds, can differ from them by a few ns)
    pub fn capture_times(&self, id: StreamId) -> Result<Vec<i64>, String> {
        let n = self.stream(id).map_or(0, |s| s.n_data);
        (0..n).map(|i| self.meta(id, i).map(|m| m.capture_timestamp_ns)).collect()
    }

    /// SLAM camera c (0: camera-slam-left = our cam0, 1: camera-slam-right = cam1)
    pub fn slam(c: usize) -> StreamId {
        if c == 0 {
            StreamId::SLAM_LEFT
        } else {
            StreamId::SLAM_RIGHT
        }
    }

    /// The time stamps that name the images of our raw/cam{0,1} folders (tools/lamaria_vrs.py): the left camera's
    /// capture times; for the right camera the left one's time at the same index when within 1 ms, else its own.
    /// From the records' capture_timestamp_ns (`capture_times`: reads the metadata of every SLAM image).
    pub fn slam_names(&self) -> Result<[Vec<i64>; 2], String> {
        let t0 = self.capture_times(StreamId::SLAM_LEFT)?;
        let t1: Vec<i64> = self
            .capture_times(StreamId::SLAM_RIGHT)?
            .iter()
            .enumerate()
            .map(|(i, &t)| if i < t0.len() && (t - t0[i]).abs() < 1_000_000 { t0[i] } else { t })
            .collect();
        Ok([t0, t1])
    }

    /// IMU samples [start, start + n) of stream `id` (clipped at the end of the stream)
    pub fn imu(&self, id: StreamId, start: usize, n: usize) -> Result<Vec<ImuSample>, String> {
        let total = self.stream(id).map(|s| s.n_data).ok_or_else(|| format!("{}: no stream {}", self.path, id))?;
        let n = n.min(total.saturating_sub(start));
        self.with(|r| {
            let mut v = vec![ffi::SvImu::default(); n];
            let k = unsafe { ffi::sv_read_imu(r, id.type_id, id.instance, start as u32, n as u32, v.as_mut_ptr()) };
            if k < 0 {
                return Err(format!("{}: stream {}: VRS read error {}", self.path, id, k));
            }
            v.truncate(k as usize);
            Ok(v.iter()
                .map(|s| ImuSample {
                    record_time: s.record_time,
                    capture_timestamp_ns: s.capture_ns,
                    accel: s.accel,
                    gyro: s.gyro,
                    temperature: s.temperature,
                    accel_valid: s.accel_valid != 0,
                    gyro_valid: s.gyro_valid != 0,
                })
                .collect())
        })?
    }

    /// All IMU samples of stream `id`, read in chunks (`f` is called for each chunk, in order).
    pub fn imu_each(&self, id: StreamId, mut f: impl FnMut(&[ImuSample])) -> Result<usize, String> {
        let total = self.stream(id).map(|s| s.n_data).ok_or_else(|| format!("{}: no stream {}", self.path, id))?;
        let mut i = 0;
        while i < total {
            let v = self.imu(id, i, 8192)?;
            if v.is_empty() {
                break;
            }
            i += v.len();
            f(&v);
        }
        Ok(i)
    }

    /// Barometer samples [start, start + n) of stream `id` (clipped at the end of the stream); only the stream's own
    /// records are read (through the index)
    pub fn baro(&self, id: StreamId, start: usize, n: usize) -> Result<Vec<BaroSample>, String> {
        let total = self.stream(id).map(|s| s.n_data).ok_or_else(|| format!("{}: no stream {}", self.path, id))?;
        let n = n.min(total.saturating_sub(start));
        self.with(|r| {
            let mut v = vec![ffi::SvBaro::default(); n];
            let k = unsafe { ffi::sv_read_baro(r, id.type_id, id.instance, start as u32, n as u32, v.as_mut_ptr()) };
            if k < 0 {
                return Err(format!("{}: stream {}: VRS read error {}", self.path, id, k));
            }
            v.truncate(k as usize);
            Ok(v.iter().map(|s| BaroSample { record_time: s.record_time, capture_timestamp_ns: s.capture_ns, pressure: s.pressure, temperature: s.temperature }).collect())
        })?
    }

    /// All barometer samples of stream `id`, read in chunks (`f` is called for each chunk, in order).
    pub fn baro_each(&self, id: StreamId, mut f: impl FnMut(&[BaroSample])) -> Result<usize, String> {
        let total = self.stream(id).map(|s| s.n_data).ok_or_else(|| format!("{}: no stream {}", self.path, id))?;
        let mut i = 0;
        while i < total {
            let v = self.baro(id, i, 8192)?;
            if v.is_empty() {
                break;
            }
            i += v.len();
            f(&v);
        }
        Ok(i)
    }

    /// A file tag (e.g. "calib_json", "device_serial")
    pub fn file_tag(&self, name: &str) -> Option<String> {
        let c = CString::new(name).ok()?;
        self.with(|r| string_of(|p, n| unsafe { ffi::sv_file_tag(r, c.as_ptr(), p, n) })).ok().flatten()
    }

    /// The factory calibration stored in the file (file tag "calib_json"; projectaria_tools reads the same string)
    pub fn calib_json(&self) -> Option<String> {
        self.file_tag("calib_json")
    }

    /// A tag of a stream (user tags first, then VRS tags)
    pub fn stream_tag(&self, id: StreamId, name: &str) -> Option<String> {
        let c = CString::new(name).ok()?;
        self.with(|r| string_of(|p, n| unsafe { ffi::sv_stream_tag(r, id.type_id, id.instance, c.as_ptr(), p, n) })).ok().flatten()
    }

    /// The DataLayout of data record `index` (or of configuration record `index` if `config`) as text
    pub fn layout_text(&self, id: StreamId, index: usize, config: bool) -> Option<String> {
        self.with(|r| string_of(|p, n| unsafe { ffi::sv_layout_text(r, id.type_id, id.instance, index as u32, config as i32, p, n) }))
            .ok()
            .flatten()
    }

    /// A numeric field of the first configuration record of a stream (e.g. "image_width", "nominal_rate")
    pub fn config_value(&self, id: StreamId, name: &str) -> Option<f64> {
        let t = self.layout_text(id, 0, true)?;
        // printLayout lines: `<name> (<type>) @ ... = <value>` (value on the same line)
        for l in t.lines() {
            let l = l.trim();
            if let Some(rest) = l.strip_prefix(name) {
                if rest.starts_with(' ') || rest.starts_with('(') {
                    if let Some(v) = rest.rsplit(|c| c == ':' || c == '=').next() {
                        if let Ok(x) = v.trim().parse::<f64>() {
                            return Some(x);
                        }
                    }
                }
            }
        }
        None
    }
}
