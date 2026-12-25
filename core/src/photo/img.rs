//! Images of the photometric front end (photo.hpp: `Img`, `load`, `pyramid`): single-precision intensities, bilinear
//! sampling with the gradient of the interpolant, PNG loading, pyramid by 2x2 means. The arithmetic is the C++'s
//! operation by operation in `f32` (without fused multiply-add: the C++ built with -ffp-contract=off gives the same
//! bits, see README).

use crate::Real;
#[derive(Clone, Debug, Default)]
pub struct Img {
    pub w: usize,
    pub h: usize,
    pub d: Vec<f32>,
}

impl Img {
    #[inline]
    pub fn at(&self, x: usize, y: usize) -> f32 {
        self.d[y * self.w + x]
    }
    /// the four pixels around (x, y) exist, with the margin the C++ keeps
    #[inline]
    pub fn inside(&self, x: Real, y: Real) -> bool {
        x >= 1.0 && y >= 1.0 && x < self.w as Real - 2.0 && y < self.h as Real - 2.0
    }
    /// bilinear value and the gradient of the interpolant: (v, gx, gy). The caller has checked `inside`.
    #[inline]
    pub fn samp(&self, x: Real, y: Real) -> (f32, f32, f32) {
        let (ix, iy) = (x as i32, y as i32);
        let fx = (x - ix as Real) as f32;
        let fy = (y - iy as Real) as f32;
        let i = iy as usize * self.w + ix as usize;
        let p = &self.d[i..i + self.w + 2];
        let (a, b, c, e) = (p[0], p[1], p[self.w], p[self.w + 1]);
        let v = (1.0 - fy) * ((1.0 - fx) * a + fx * b) + fy * ((1.0 - fx) * c + fx * e);
        let gx = (1.0 - fy) * (b - a) + fy * (e - c);
        let gy = (1.0 - fx) * (c - a) + fx * (e - b);
        (v, gx, gy)
    }
}

/// luminance of stb_image (`stbi__compute_y`, `stbi__compute_y_16`)
#[inline]
fn stb_y(r: u32, g: u32, b: u32) -> u32 {
    (r * 77 + g * 150 + 29 * b) >> 8
}

/// A PNG file as 16-bit grey values, as `stbi_load_16(path, .., 1)` returns them (and `loadPng16`, which decodes the
/// same samples): a 16-bit sample as it is, an 8-bit one v as 257 v; colour images through the luminance of
/// stb_image, alpha dropped. (Only 8- and 16-bit grey files have been compared with the C++.)
pub fn decode_png16(bytes: &[u8]) -> Option<(usize, usize, Vec<u16>)> {
    let mut dec = png::Decoder::new(bytes);
    // palette -> RGB, grey of fewer than 8 bits -> 8 bits, tRNS -> alpha
    dec.set_transformations(png::Transformations::EXPAND);
    // (as the C++ decoders, which do not verify the CRC of the chunks)
    dec.ignore_checksums(true);
    let mut rd = dec.read_info().ok()?;
    let mut buf = vec![0u8; rd.output_buffer_size()];
    let info = rd.next_frame(&mut buf).ok()?;
    let (w, h) = (info.width as usize, info.height as usize);
    let ch = match info.color_type {
        png::ColorType::Grayscale => 1,
        png::ColorType::GrayscaleAlpha => 2,
        png::ColorType::Rgb => 3,
        png::ColorType::Rgba => 4,
        png::ColorType::Indexed => return None,
    };
    let mut px = vec![0u16; w * h];
    match info.bit_depth {
        png::BitDepth::Eight => {
            for y in 0..h {
                let row = &buf[y * info.line_size..y * info.line_size + ch * w];
                let o = &mut px[y * w..(y + 1) * w];
                if ch <= 2 {
                    for x in 0..w {
                        o[x] = row[ch * x] as u16 * 257;
                    }
                } else {
                    for x in 0..w {
                        let q = &row[ch * x..ch * x + 3];
                        o[x] = (stb_y(q[0] as u32, q[1] as u32, q[2] as u32) as u8) as u16 * 257;
                    }
                }
            }
        }
        png::BitDepth::Sixteen => {
            let be = |q: &[u8]| ((q[0] as u32) << 8) | q[1] as u32;
            for y in 0..h {
                let row = &buf[y * info.line_size..y * info.line_size + 2 * ch * w];
                let o = &mut px[y * w..(y + 1) * w];
                if ch <= 2 {
                    for x in 0..w {
                        o[x] = be(&row[2 * ch * x..]) as u16;
                    }
                } else {
                    for x in 0..w {
                        let q = &row[2 * ch * x..2 * ch * x + 6];
                        o[x] = stb_y(be(&q[0..]), be(&q[2..]), be(&q[4..])) as u16;
                    }
                }
            }
        }
        _ => return None,
    }
    Some((w, h, px))
}

/// The samples of `decode_png16` before the 8-bit ones are multiplied by 257 (for the GPU path, which uploads them
/// and converts on the device): (w, h, format, samples). Format 1: one byte v per pixel, standing for the 16-bit
/// value 257 v (8-bit files: grey, or colour through the luminance); 2: 16-bit values in native byte order (16-bit
/// files with alpha or colour); 3: 16-bit values big-endian as in the file (16-bit grey). `decode_png16` is this
/// with every 8-bit v replaced by 257 v. A grey file without row padding is returned as decoded (no copy).
pub fn decode_png_raw(bytes: &[u8]) -> Option<(usize, usize, usize, Vec<u8>)> {
    let mut dec = png::Decoder::new(bytes);
    dec.set_transformations(png::Transformations::EXPAND);
    dec.ignore_checksums(true);
    let mut rd = dec.read_info().ok()?;
    let mut buf = vec![0u8; rd.output_buffer_size()];
    let info = rd.next_frame(&mut buf).ok()?;
    let (w, h) = (info.width as usize, info.height as usize);
    let ch = match info.color_type {
        png::ColorType::Grayscale => 1,
        png::ColorType::GrayscaleAlpha => 2,
        png::ColorType::Rgb => 3,
        png::ColorType::Rgba => 4,
        png::ColorType::Indexed => return None,
    };
    if ch == 1 && (info.bit_depth == png::BitDepth::Eight || info.bit_depth == png::BitDepth::Sixteen) {
        // grey: the decoded rows as they are (8-bit values, or 16-bit big-endian)
        let bpp = if info.bit_depth == png::BitDepth::Eight { 1 } else { 2 };
        if info.line_size == bpp * w {
            buf.truncate(bpp * w * h);
        } else {
            let mut px = vec![0u8; bpp * w * h];
            for y in 0..h {
                px[y * bpp * w..(y + 1) * bpp * w].copy_from_slice(&buf[y * info.line_size..y * info.line_size + bpp * w]);
            }
            buf = px;
        }
        return Some((w, h, if bpp == 1 { 1 } else { 3 }, buf));
    }
    match info.bit_depth {
        png::BitDepth::Eight => {
            let mut px = vec![0u8; w * h];
            for y in 0..h {
                let row = &buf[y * info.line_size..y * info.line_size + ch * w];
                let o = &mut px[y * w..(y + 1) * w];
                if ch <= 2 {
                    for x in 0..w {
                        o[x] = row[ch * x];
                    }
                } else {
                    for x in 0..w {
                        let q = &row[ch * x..ch * x + 3];
                        o[x] = stb_y(q[0] as u32, q[1] as u32, q[2] as u32) as u8;
                    }
                }
            }
            Some((w, h, 1, px))
        }
        png::BitDepth::Sixteen => {
            let be = |q: &[u8]| ((q[0] as u32) << 8) | q[1] as u32;
            let mut px = vec![0u8; 2 * w * h];
            for y in 0..h {
                let row = &buf[y * info.line_size..y * info.line_size + 2 * ch * w];
                let o = &mut px[2 * y * w..2 * (y + 1) * w];
                for x in 0..w {
                    let v = if ch <= 2 {
                        be(&row[2 * ch * x..]) as u16
                    } else {
                        let q = &row[2 * ch * x..2 * ch * x + 6];
                        stb_y(be(&q[0..]), be(&q[2..]), be(&q[4..])) as u16
                    };
                    o[2 * x..2 * x + 2].copy_from_slice(&v.to_ne_bytes());
                }
            }
            Some((w, h, 2, px))
        }
        _ => None,
    }
}

/// `photo::load`: gamma: square root of the 16-bit value (0..256, roughly constant noise, dark regions keep
/// contrast), otherwise the value / 256
pub fn load(path: &str, gamma: bool) -> Option<Img> {
    let bytes = std::fs::read(path).ok()?;
    let (w, h, px) = decode_png16(&bytes)?;
    let d: Vec<f32> = if gamma { px.iter().map(|&p| (p as f32).sqrt()).collect() } else { px.iter().map(|&p| p as f32 / 256.0).collect() };
    Some(Img { w, h, d })
}

/// Image source of the front end: the PNG files `<PHDIR>/cam<c>/data/<t_ns>.png`, or, with PHVRS=<file.vrs> (feature
/// `vrs`), the Aria recording itself: cam0 = the left SLAM camera, cam1 = the right one, the image whose capture time
/// is nearest to t_ns (within 1 ms: the file names of tools/lamaria_vrs.py), decoded by Meta's VRS library (the same
/// 8-bit pixels as the PNG files, srif/vrs/README.md). PHDIR still gives cam0/data.csv (the frames' file names).
#[cfg(feature = "vrs")]
static VRS: std::sync::OnceLock<Option<srif_vrs::Recording>> = std::sync::OnceLock::new();

/// Opens the recording of PHVRS (once); Ok(Some(path)) when the images come from it, Ok(None) for the PNG files.
pub fn source_init() -> Result<Option<String>, String> {
    let p = match std::env::var("PHVRS") {
        Ok(p) if !p.is_empty() => p,
        _ => return Ok(None),
    };
    #[cfg(feature = "vrs")]
    {
        let mut err = None;
        let r = VRS.get_or_init(|| match srif_vrs::Recording::open(&p) {
            Ok(r) => Some(r),
            Err(e) => {
                err = Some(e);
                None
            }
        });
        match (r, err) {
            (Some(_), _) => Ok(Some(p)),
            (None, Some(e)) => Err(e),
            (None, None) => Err(format!("PHVRS {}: the recording could not be opened", p)),
        }
    }
    #[cfg(not(feature = "vrs"))]
    Err(format!("PHVRS={}: this srif was built without the vrs feature (build with --features vrs)", p))
}

/// the recording's grey image of camera c named `file` (<t_ns>.png)
#[cfg(feature = "vrs")]
fn vrs_image(c: usize, file: &str) -> Option<Option<(usize, usize, Vec<u8>)>> {
    let r = VRS.get()?.as_ref()?;
    let t: i64 = file.strip_suffix(".png").unwrap_or(file).parse().ok()?;
    Some(r.image_at(srif_vrs::Recording::slam(c), t).ok().filter(|im| im.channels == 1).map(|im| (im.w, im.h, im.d)))
}

/// `load` of the image of camera c named `file` from the source of `source_init` (PNG files under `dir`, or PHVRS)
pub fn load_cam(dir: &str, c: usize, file: &str, gamma: bool) -> Option<Img> {
    #[cfg(feature = "vrs")]
    if let Some(r) = vrs_image(c, file) {
        // an 8-bit value v is the 16-bit value 257 v of decode_png16
        let (w, h, px) = r?;
        let d: Vec<f32> = if gamma {
            px.iter().map(|&p| ((p as u16 * 257) as f32).sqrt()).collect()
        } else {
            px.iter().map(|&p| (p as u16 * 257) as f32 / 256.0).collect()
        };
        return Some(Img { w, h, d });
    }
    load(&format!("{}/cam{}/data/{}", dir, c, file), gamma)
}

/// `decode_png_raw` of the image of camera c named `file` from the source of `source_init` (GPU path)
pub fn read_raw_cam(dir: &str, c: usize, file: &str) -> Option<(usize, usize, usize, Vec<u8>)> {
    #[cfg(feature = "vrs")]
    if let Some(r) = vrs_image(c, file) {
        let (w, h, px) = r?;
        return Some((w, h, 1, px));
    }
    let b = std::fs::read(format!("{}/cam{}/data/{}", dir, c, file)).ok()?;
    decode_png_raw(&b)
}

/// `photo::pyramid`: level l+1 is the mean of the 2x2 blocks of level l (`levels` + 1 images)
pub fn pyramid(base: Img, levels: i32) -> Vec<Img> {
    let mut py = vec![base];
    for _ in 1..=levels {
        let s = py.last().unwrap();
        let (tw, th) = (s.w / 2, s.h / 2);
        let mut d = vec![0f32; tw * th];
        for y in 0..th {
            let r0 = &s.d[2 * y * s.w..2 * y * s.w + 2 * tw];
            let r1 = &s.d[(2 * y + 1) * s.w..(2 * y + 1) * s.w + 2 * tw];
            let o = &mut d[y * tw..(y + 1) * tw];
            for x in 0..tw {
                o[x] = 0.25 * (r0[2 * x] + r0[2 * x + 1] + r1[2 * x] + r1[2 * x + 1]);
            }
        }
        py.push(Img { w: tw, h: th, d });
    }
    py
}

/// (PHHP=<px>, experimental, off by default: cross-camera study of 2026-12-14) the front end's images high-passed
/// before their pyramids are made: the image minus its Gaussian of sd `PHHP` pixels (separable, the border
/// replicated). Smooth light differences between cameras (glare, vignetting) leave the patches; 0: the image as it
/// is, bit for bit.
pub fn hp_sigma() -> f32 {
    static S: std::sync::OnceLock<f32> = std::sync::OnceLock::new();
    *S.get_or_init(|| crate::config::env("PHHP", 0.0) as f32)
}
/// `pyramid` of the front end's image, high-passed first when PHHP > 0
pub fn pyramid_fe(base: Img, levels: i32) -> Vec<Img> {
    let s = hp_sigma();
    if s > 0.0 {
        pyramid(highpass(&base, s), levels)
    } else {
        pyramid(base, levels)
    }
}
pub fn highpass(im: &Img, sigma: f32) -> Img {
    let r = (3.0 * sigma).ceil() as i32;
    let mut k: Vec<f32> = (-r..=r).map(|i| (-0.5 * (i as f32 / sigma).powi(2)).exp()).collect();
    let sum: f32 = k.iter().sum();
    for v in k.iter_mut() {
        *v /= sum;
    }
    let (w, h) = (im.w as i32, im.h as i32);
    let mut t = vec![0f32; im.d.len()];
    for y in 0..h {
        let row = &im.d[(y * w) as usize..((y + 1) * w) as usize];
        for x in 0..w {
            let mut a = 0f32;
            for (j, kv) in k.iter().enumerate() {
                let xx = (x + j as i32 - r).clamp(0, w - 1);
                a += kv * row[xx as usize];
            }
            t[(y * w + x) as usize] = a;
        }
    }
    let mut d = vec![0f32; im.d.len()];
    for y in 0..h {
        for x in 0..w {
            let mut a = 0f32;
            for (j, kv) in k.iter().enumerate() {
                let yy = (y + j as i32 - r).clamp(0, h - 1);
                a += kv * t[(yy * w + x) as usize];
            }
            d[(y * w + x) as usize] = im.d[(y * w + x) as usize] - a;
        }
    }
    Img { w: im.w, h: im.h, d }
}

// ---- (RGB, timing.rs) the images of the RGB camera of the Aria recording (stream 214-1: 1408 x 1408 colour JPEG)

/// libjpeg-turbo (linked through srif-vrs): the luminance plane of a JPEG decoded at a reduced size (the DCT of each
/// block inverted at 1/2, 1/4 size: no chroma work, a fraction of the full decode)
#[cfg(feature = "vrs")]
mod tj {
    use std::os::raw::{c_int, c_uchar, c_ulong, c_void};
    extern "C" {
        pub fn tjInitDecompress() -> *mut c_void;
        pub fn tjDecompressHeader3(h: *mut c_void, buf: *const c_uchar, n: c_ulong, w: *mut c_int, hh: *mut c_int, subsamp: *mut c_int, cs: *mut c_int) -> c_int;
        pub fn tjDecompress2(h: *mut c_void, buf: *const c_uchar, n: c_ulong, dst: *mut c_uchar, w: c_int, pitch: c_int, hh: c_int, pf: c_int, flags: c_int) -> c_int;
        pub fn tjDestroy(h: *mut c_void) -> c_int;
    }
    pub const TJPF_GRAY: c_int = 6;
    pub const TJFLAG_ACCURATEDCT: c_int = 4096;
    /// grey image of a JPEG at 1 / 2^lev of its size (lev 0..3): (w, h, pixels)
    pub fn grey(jpeg: &[u8], lev: i32) -> Option<(usize, usize, Vec<u8>)> {
        unsafe {
            let h = tjInitDecompress();
            if h.is_null() {
                return None;
            }
            let (mut w0, mut h0, mut ss, mut cs) = (0, 0, 0, 0);
            let mut out = None;
            if tjDecompressHeader3(h, jpeg.as_ptr(), jpeg.len() as c_ulong, &mut w0, &mut h0, &mut ss, &mut cs) == 0 {
                let s = 2i32.pow(lev.clamp(0, 3) as u32);
                let (w, hh) = ((w0 + s - 1) / s, (h0 + s - 1) / s);
                let mut px = vec![0u8; (w * hh) as usize];
                if tjDecompress2(h, jpeg.as_ptr(), jpeg.len() as c_ulong, px.as_mut_ptr(), w, w, hh, TJPF_GRAY, TJFLAG_ACCURATEDCT) == 0 {
                    out = Some((w as usize, hh as usize, px));
                }
            }
            tjDestroy(h);
            out
        }
    }
}

/// the grey image of record `idx` of the RGB stream at 1 / 2^lev of its size (None: no recording, no such record).
/// `fast`: the luminance plane of the JPEG decoded at the reduced size (libjpeg-turbo); otherwise the reference: the
/// colour image as Meta's library decodes it, the luminance of `decode_png16`, 2 x 2 means.
#[cfg(feature = "vrs")]
pub fn rgb_grey(idx: usize, lev: i32, fast: bool) -> Option<(usize, usize, Vec<u8>)> {
    let r = VRS.get()?.as_ref()?;
    if fast {
        let (jpeg, _) = r.encoded(srif_vrs::StreamId::RGB, idx).ok()?;
        if !jpeg.is_empty() {
            return tj::grey(&jpeg, lev);
        }
    }
    let im = r.image(srif_vrs::StreamId::RGB, idx, true).ok()?;
    let (mut w, mut h) = (im.w, im.h);
    let mut g: Vec<u16> = if im.channels >= 3 {
        im.d.chunks_exact(im.channels).map(|q| stb_y(q[0] as u32, q[1] as u32, q[2] as u32) as u16).collect()
    } else {
        im.d.iter().map(|&v| v as u16).collect()
    };
    for _ in 0..lev {
        let (tw, th) = (w / 2, h / 2);
        let mut o = vec![0u16; tw * th];
        for y in 0..th {
            for x in 0..tw {
                o[y * tw + x] = (g[2 * y * w + 2 * x] + g[2 * y * w + 2 * x + 1] + g[(2 * y + 1) * w + 2 * x] + g[(2 * y + 1) * w + 2 * x + 1] + 2) / 4;
            }
        }
        g = o;
        w = tw;
        h = th;
    }
    Some((w, h, g.iter().map(|&v| v.min(255) as u8).collect()))
}

/// `load_cam` for the RGB camera: record `idx` of the stream at 1 / 2^lev of its size, as intensities of the front
/// end (an 8-bit value v as the 16-bit value 257 v)
pub fn load_rgb(idx: i32, lev: i32, gamma: bool, fast: bool) -> Option<Img> {
    #[cfg(feature = "vrs")]
    {
        if idx < 0 {
            return None;
        }
        let (w, h, px) = rgb_grey(idx as usize, lev, fast)?;
        let d: Vec<f32> = if gamma { px.iter().map(|&p| ((p as u16 * 257) as f32).sqrt()).collect() } else { px.iter().map(|&p| (p as u16 * 257) as f32 / 256.0).collect() };
        Some(Img { w, h, d })
    }
    #[cfg(not(feature = "vrs"))]
    {
        let _ = (idx, lev, gamma, fast);
        None
    }
}

/// (rig.rs) the image of an auxiliary camera at 1 / 2^lev of its size: `src` "vrs:rgb": record `idx` of the RGB
/// stream of PHVRS (`load_rgb`); "png:<dir>": the PNG file `file` (2 x 2 means for the reduced sizes)
pub fn load_aux(src: &str, idx: i32, file: &str, lev: i32, gamma: bool, fast: bool) -> Option<Img> {
    if src == "vrs:rgb" {
        return load_rgb(idx, lev, gamma, fast);
    }
    let im = load(file, gamma)?;
    if lev <= 0 {
        return Some(im);
    }
    pyramid(im, lev).pop()
}
