//! Grey images: PNG loading, histogram equalization, Gaussian pyramid (pyrDown), Scharr derivatives, bilinear
//! remap. Integer arithmetic as in OpenCV, so that the 8-bit results are the same numbers.
use std::path::Path;

#[derive(Clone)]
pub struct Gray {
    pub w: usize,
    pub h: usize,
    pub d: Vec<u8>,
}

impl Gray {
    pub fn new(w: usize, h: usize) -> Gray {
        Gray { w, h, d: vec![0; w * h] }
    }
    #[inline]
    pub fn at(&self, x: usize, y: usize) -> u8 {
        self.d[y * self.w + x]
    }
}

/// Image sources: the images of a raw folder (`<root>/<cam>/data/<t_ns>.png`) are read from the PNG files, or, for a
/// root registered with `set_vrs` (option `--vrs`, feature `vrs`), from the Aria recording itself: cam0 = the left
/// SLAM camera, cam1 = the right one, the image whose capture time is nearest to t_ns (within 1 ms; the names of
/// tools/lamaria_vrs.py), decoded by Meta's VRS library: the same pixels as the PNG files (srif/vrs/README.md).
#[cfg(feature = "vrs")]
static VRS: std::sync::OnceLock<std::sync::Mutex<Vec<(std::path::PathBuf, std::sync::Arc<srif_vrs::Recording>)>>> =
    std::sync::OnceLock::new();

#[cfg(feature = "vrs")]
fn vrs_of(root: &Path) -> Option<std::sync::Arc<srif_vrs::Recording>> {
    let v = VRS.get()?.lock().unwrap();
    v.iter().find(|e| e.0 == root).map(|e| e.1.clone())
}

/// Read the images under `root` from the .vrs recording `file` from now on.
pub fn set_vrs(root: &Path, file: &Path) -> Result<(), String> {
    #[cfg(feature = "vrs")]
    {
        let r = srif_vrs::Recording::open(&file.to_string_lossy())?;
        let mut v = VRS.get_or_init(Default::default).lock().unwrap();
        v.retain(|e| e.0 != root);
        v.push((root.to_path_buf(), std::sync::Arc::new(r)));
        Ok(())
    }
    #[cfg(not(feature = "vrs"))]
    {
        let _ = (root, file);
        Err("--vrs: this srif-track was built without the vrs feature (build with --features vrs)".into())
    }
}

/// The image `<root>/<cam>/data/<name>`: the PNG file, or the image of the registered recording.
pub fn load_image(root: &Path, cam: &str, name: &str) -> Result<Gray, String> {
    #[cfg(feature = "vrs")]
    if let Some(r) = vrs_of(root) {
        let c = match cam {
            "cam0" => 0,
            "cam1" => 1,
            _ => return Err(format!("{}: camera {} is not in the recording (cam0, cam1)", r.path(), cam)),
        };
        let t: i64 = name.strip_suffix(".png").unwrap_or(name).parse().map_err(|_| format!("{}: '{}' is not <t_ns>.png", r.path(), name))?;
        let im = r.image_at(srif_vrs::Recording::slam(c), t)?;
        if im.channels != 1 {
            return Err(format!("{}: {} image at {} is not grey", r.path(), cam, t));
        }
        return Ok(Gray { w: im.w, h: im.h, d: im.d });
    }
    load_png(&root.join(cam).join("data").join(name))
}

/// 8-bit grey PNG as it is; 16-bit grey PNG: the high byte (`im >> 8` of the Python tracker).
pub fn load_png(path: &Path) -> Result<Gray, String> {
    let bytes = std::fs::read(path).map_err(|e| format!("{}: {}", path.display(), e))?;
    decode_png(&bytes).map_err(|e| format!("{}: {}", path.display(), e))
}

pub fn decode_png(bytes: &[u8]) -> Result<Gray, String> {
    let mut dec = png::Decoder::new(bytes);
    dec.set_transformations(png::Transformations::IDENTITY);
    let mut rd = dec.read_info().map_err(|e| e.to_string())?;
    let mut buf = vec![0u8; rd.output_buffer_size()];
    let info = rd.next_frame(&mut buf).map_err(|e| e.to_string())?;
    let (w, h) = (info.width as usize, info.height as usize);
    if info.color_type != png::ColorType::Grayscale {
        return Err(format!("only grey PNG images are supported (this one is {:?})", info.color_type));
    }
    let mut g = Gray::new(w, h);
    match info.bit_depth {
        png::BitDepth::Eight => {
            for y in 0..h {
                g.d[y * w..(y + 1) * w].copy_from_slice(&buf[y * info.line_size..y * info.line_size + w]);
            }
        }
        png::BitDepth::Sixteen => {
            for y in 0..h {
                let row = &buf[y * info.line_size..y * info.line_size + 2 * w];
                for x in 0..w {
                    g.d[y * w + x] = row[2 * x]; // big-endian samples: the high byte
                }
            }
        }
        b => return Err(format!("unsupported bit depth {:?}", b)),
    }
    Ok(g)
}

/// cv::equalizeHist.
pub fn equalize_hist(src: &Gray) -> Gray {
    let mut hist = [0i32; 256];
    for &v in &src.d {
        hist[v as usize] += 1;
    }
    let total = src.d.len() as i32;
    let mut i = 0;
    while i < 256 && hist[i] == 0 {
        i += 1;
    }
    let mut out = Gray::new(src.w, src.h);
    if i == 256 {
        return out;
    }
    if hist[i] == total {
        out.d.iter_mut().for_each(|v| *v = i as u8);
        return out;
    }
    let scale = 255.0f32 / (total - hist[i]) as f32;
    let mut lut = [0u8; 256];
    let mut sum = 0i32;
    i += 1;
    while i < 256 {
        sum += hist[i];
        let v = (sum as f32 * scale).round_ties_even();
        lut[i] = v.clamp(0., 255.) as u8;
        i += 1;
    }
    for (o, &v) in out.d.iter_mut().zip(&src.d) {
        *o = lut[v as usize];
    }
    out
}

#[inline]
fn refl101(i: isize, n: usize) -> usize {
    let n = n as isize;
    if n == 1 {
        return 0;
    }
    let mut i = i;
    loop {
        if i < 0 {
            i = -i;
        } else if i >= n {
            i = 2 * n - 2 - i;
        } else {
            return i as usize;
        }
    }
}

/// cv::pyrDown for 8-bit images: 5x5 binomial filter, every second pixel, reflected border, (sum + 128) >> 8.
#[inline]
pub fn pyr_down(src: &Gray) -> Gray {
    let (w, h) = (src.w, src.h);
    let (w2, h2) = ((w + 1) / 2, (h + 1) / 2);
    // horizontal pass on every source row
    let mut rows = vec![0u16; h * w2];
    let xi: Vec<[usize; 5]> = (0..w2)
        .map(|x| {
            let c = 2 * x as isize;
            [refl101(c - 2, w), refl101(c - 1, w), refl101(c, w), refl101(c + 1, w), refl101(c + 2, w)]
        })
        .collect();
    let x_lo = 1.min(w2);
    let x_hi = if w >= 3 { ((w - 3) / 2 + 1).min(w2) } else { 0 }.max(x_lo);
    for y in 0..h {
        let s = &src.d[y * w..(y + 1) * w];
        let r = &mut rows[y * w2..(y + 1) * w2];
        for x in (0..x_lo).chain(x_hi..w2) {
            let i = &xi[x];
            r[x] = s[i[0]] as u16 + s[i[4]] as u16 + 4 * (s[i[1]] as u16 + s[i[3]] as u16) + 6 * s[i[2]] as u16;
        }
        // interior: no reflection
        if x_hi > x_lo {
            let base = 2 * x_lo - 2;
            let o = &mut r[x_lo..x_hi];
            // taps 0, 1 | 2, 3 | 4 of output k are s[base + 2k ..]
            for (o, ((a, b), c)) in o.iter_mut().zip(s[base..].chunks_exact(2).zip(s[base + 2..].chunks_exact(2)).zip(s[base + 4..].iter().step_by(2))) {
                *o = a[0] as u16 + *c as u16 + 4 * (a[1] as u16 + b[1] as u16) + 6 * b[0] as u16;
            }
        }
    }
    let mut out = Gray::new(w2, h2);
    for y in 0..h2 {
        let c = 2 * y as isize;
        let r0 = &rows[refl101(c - 2, h) * w2..][..w2];
        let r1 = &rows[refl101(c - 1, h) * w2..][..w2];
        let r2 = &rows[refl101(c, h) * w2..][..w2];
        let r3 = &rows[refl101(c + 1, h) * w2..][..w2];
        let r4 = &rows[refl101(c + 2, h) * w2..][..w2];
        let o = &mut out.d[y * w2..(y + 1) * w2];
        for x in 0..w2 {
            // at most 16 * 16 * 255 + 128: 16 bits are enough
            let v = r0[x] + r4[x] + 4 * (r1[x] + r3[x]) + 6 * r2[x];
            o[x] = ((v + 128) >> 8) as u8;
        }
    }
    out
}

/// One pyramid level with a border of `b` pixels on every side: the image reflected into the border (as
/// cv::buildOpticalFlowPyramid does), the Scharr derivatives (16 bit, x32 scale) zero there.
pub struct Level {
    pub w: usize,
    pub h: usize,
    pub b: usize,
    pub stride: usize,
    pub img: Vec<u8>,
    pub dx: Vec<i16>,
    pub dy: Vec<i16>,
}

pub struct Pyr {
    pub lv: Vec<Level>,
}

#[inline]
fn pad_level(g: &Gray, b: usize, deriv: bool) -> Level {
    let (w, h) = (g.w, g.h);
    let stride = w + 2 * b;
    let mut img = vec![0u8; stride * (h + 2 * b)];
    for y in 0..h + 2 * b {
        let sy = refl101(y as isize - b as isize, h);
        let s = &g.d[sy * w..(sy + 1) * w];
        let o = &mut img[y * stride..(y + 1) * stride];
        o[b..b + w].copy_from_slice(s);
        for x in 0..b {
            o[x] = s[refl101(x as isize - b as isize, w)];
            o[b + w + x] = s[refl101((w + x) as isize, w)];
        }
    }
    let (mut dx, mut dy) = (Vec::new(), Vec::new());
    if deriv {
        dx = vec![0i16; stride * (h + 2 * b)];
        dy = vec![0i16; stride * (h + 2 * b)];
        let mut t0 = vec![0i32; w + 2];
        let mut t1 = vec![0i32; w + 2];
        for y in 0..h {
            let r0 = &g.d[refl101(y as isize - 1, h) * w..][..w];
            let r1 = &g.d[y * w..][..w];
            let r2 = &g.d[refl101(y as isize + 1, h) * w..][..w];
            {
                let (a0, a1) = (&mut t0[1..w + 1], &mut t1[1..w + 1]);
                for x in 0..w {
                    a0[x] = (r0[x] as i32 + r2[x] as i32) * 3 + r1[x] as i32 * 10;
                    a1[x] = r2[x] as i32 - r0[x] as i32;
                }
            }
            let (x0, x1) = (refl101(-1, w), refl101(w as isize, w));
            t0[0] = t0[x0 + 1];
            t0[w + 1] = t0[x1 + 1];
            t1[0] = t1[x0 + 1];
            t1[w + 1] = t1[x1 + 1];
            let ox = &mut dx[(y + b) * stride + b..][..w];
            let oy = &mut dy[(y + b) * stride + b..][..w];
            let (p0, p2) = (&t0[..w], &t0[2..w + 2]);
            let (q0, q1, q2) = (&t1[..w], &t1[1..w + 1], &t1[2..w + 2]);
            for x in 0..w {
                ox[x] = (p2[x] - p0[x]) as i16;
                oy[x] = ((q2[x] + q0[x]) * 3 + q1[x] * 10) as i16;
            }
        }
    }
    Level { w, h, b, stride, img, dx, dy }
}

impl Pyr {
    /// Levels 0..=max_level (fewer if the image gets as small as the window, as OpenCV does), border = window size.
    pub fn build(g: &Gray, win: usize, max_level: usize, deriv: bool) -> Pyr {
        #[cfg(target_arch = "x86_64")]
        {
            if is_x86_feature_detected!("avx2") {
                return unsafe { Pyr::build_avx2(g, win, max_level, deriv) };
            }
        }
        Pyr::build_impl(g, win, max_level, deriv)
    }

    /// (integer arithmetic: the same numbers whatever the instruction set)
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    unsafe fn build_avx2(g: &Gray, win: usize, max_level: usize, deriv: bool) -> Pyr {
        Pyr::build_impl(g, win, max_level, deriv)
    }

    #[inline(always)]
    fn build_impl(g: &Gray, win: usize, max_level: usize, deriv: bool) -> Pyr {
        let mut lv = vec![pad_level(g, win, deriv)];
        let mut cur: Option<Gray> = None;
        for _ in 0..max_level {
            let (w, h) = match &cur {
                Some(c) => (c.w, c.h),
                None => (g.w, g.h),
            };
            if (w + 1) / 2 <= win || (h + 1) / 2 <= win {
                break;
            }
            let nx = pyr_down(cur.as_ref().unwrap_or(g));
            lv.push(pad_level(&nx, win, deriv));
            cur = Some(nx);
        }
        Pyr { lv }
    }
    pub fn bytes(&self) -> usize {
        self.lv.iter().map(|l| l.img.len() + 2 * l.dx.len() + 2 * l.dy.len()).sum()
    }
}

/// cv::remap with INTER_LINEAR, BORDER_CONSTANT (0) and float maps, as OpenCV 5 computes it: single-precision
/// bilinear interpolation at the float coordinates, rounded to nearest (OpenCV 4 rounds the coordinates to 1/32 px).
pub fn remap_linear(src: &Gray, mapx: &[f32], mapy: &[f32], w: usize, h: usize) -> Gray {
    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx2") {
            return unsafe { remap_linear_avx2(src, mapx, mapy, w, h) };
        }
    }
    remap_linear_impl(src, mapx, mapy, w, h)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn remap_linear_avx2(src: &Gray, mapx: &[f32], mapy: &[f32], w: usize, h: usize) -> Gray {
    remap_linear_impl(src, mapx, mapy, w, h)
}

#[inline(always)]
fn remap_linear_impl(src: &Gray, mapx: &[f32], mapy: &[f32], w: usize, h: usize) -> Gray {
    let mut out = Gray::new(w, h);
    let (sw, sh) = (src.w as i32, src.h as i32);
    for i in 0..w * h {
        let (mx, my) = (mapx[i], mapy[i]);
        if !(mx > -1.0 && my > -1.0 && mx < sw as f32 && my < sh as f32) {
            continue;
        }
        let (x0, y0) = (mx.floor(), my.floor());
        let (fx, fy) = (mx - x0, my - y0);
        let (ix, iy) = (x0 as i32, y0 as i32);
        let (p00, p01, p10, p11);
        if ix >= 0 && iy >= 0 && ix + 1 < sw && iy + 1 < sh {
            let o = (iy * sw + ix) as usize;
            let r = &src.d[o..o + src.w + 2];
            (p00, p01, p10, p11) = (r[0] as f32, r[1] as f32, r[src.w] as f32, r[src.w + 1] as f32);
        } else {
            let px = |x: i32, y: i32| -> f32 {
                if x < 0 || y < 0 || x >= sw || y >= sh {
                    0.0
                } else {
                    src.d[(y * sw + x) as usize] as f32
                }
            };
            (p00, p01, p10, p11) = (px(ix, iy), px(ix + 1, iy), px(ix, iy + 1), px(ix + 1, iy + 1));
        }
        let v = (p00 * (1.0 - fx) + p01 * fx) * (1.0 - fy) + (p10 * (1.0 - fx) + p11 * fx) * fy;
        out.d[i] = v.round_ties_even().clamp(0.0, 255.0) as u8;
    }
    out
}
