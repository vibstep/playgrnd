//! The RGB camera's side data read from the Aria .vrs recording itself: what the Python scripts rg_meta.py (records of
//! the stream) and rg_cal.py (factory calibration) of the estimator directory's out/jobs wrote, byte for byte (checked on
//! four recordings, report/rgb_camera.md section 9). Used by the estimator (srif/core, timing.rs) when the RGB
//! camera's calibration / records are not given as files, and by `srif-vrs rgb-side`. Uses only the public API of
//! `Recording`.
//!
//! `rgb_csv`: the lines `t_ns,exposure_s,gain,temperature,frame_number` of every image of camera-rgb (214-1), the
//! numbers formatted as the Python script did (%.9g, %.6g), so that the estimator parses the same values.
//! `rgb_cal`: the text of the calibration file: K (Fisheye624 at the stream's resolution), E (camera to the body =
//! imu-right), S (size, valid radius), T (time offset, readout: 0 0, the file has none), %.12g / %.6g / %.9g as
//! rg_cal.py, and the two SLAM cameras as comment lines. The factory JSON holds the RGB model at the sensor's full
//! resolution (2880 x 2880); projectaria_tools rescales it to the recorded image (1408 x 1408: scale 1/2, then 16 px
//! cropped on each side): f' = s f, c' = s (c + 1/2) - 1/2 - crop. The valid radius is not in the JSON:
//! projectaria_tools' values are taken (camera-rgb 1415 px at full resolution, times s; SLAM cameras 330 px).
use crate::{Recording, StreamId};

/// a JSON value (the subset the calibration uses)
#[derive(Clone, Debug)]
pub enum Js {
    Null,
    Bool(bool),
    Num(f64),
    Str(String),
    Arr(Vec<Js>),
    Obj(Vec<(String, Js)>),
}
impl Js {
    pub fn get(&self, k: &str) -> Option<&Js> {
        match self {
            Js::Obj(v) => v.iter().find(|(a, _)| a == k).map(|(_, b)| b),
            _ => None,
        }
    }
    pub fn arr(&self) -> &[Js] {
        match self {
            Js::Arr(v) => v,
            _ => &[],
        }
    }
    pub fn num(&self) -> Option<f64> {
        match self {
            Js::Num(x) => Some(*x),
            _ => None,
        }
    }
    pub fn str(&self) -> Option<&str> {
        match self {
            Js::Str(s) => Some(s),
            _ => None,
        }
    }
    pub fn nums(&self) -> Vec<f64> {
        self.arr().iter().filter_map(|x| x.num()).collect()
    }
}

/// parses a JSON text (numbers with Rust's correctly rounded f64 parser, as Python's json module)
pub fn parse_json(s: &str) -> Result<Js, String> {
    let b = s.as_bytes();
    let mut i = 0usize;
    let v = value(b, &mut i)?;
    Ok(v)
}
fn ws(b: &[u8], i: &mut usize) {
    while *i < b.len() && (b[*i] as char).is_ascii_whitespace() {
        *i += 1;
    }
}
fn value(b: &[u8], i: &mut usize) -> Result<Js, String> {
    ws(b, i);
    if *i >= b.len() {
        return Err("JSON: unexpected end".into());
    }
    match b[*i] {
        b'{' => {
            *i += 1;
            let mut v = Vec::new();
            loop {
                ws(b, i);
                if *i < b.len() && b[*i] == b'}' {
                    *i += 1;
                    return Ok(Js::Obj(v));
                }
                let k = match value(b, i)? {
                    Js::Str(s) => s,
                    _ => return Err("JSON: key is not a string".into()),
                };
                ws(b, i);
                if *i >= b.len() || b[*i] != b':' {
                    return Err("JSON: ':' expected".into());
                }
                *i += 1;
                let x = value(b, i)?;
                v.push((k, x));
                ws(b, i);
                if *i < b.len() && b[*i] == b',' {
                    *i += 1;
                }
            }
        }
        b'[' => {
            *i += 1;
            let mut v = Vec::new();
            loop {
                ws(b, i);
                if *i < b.len() && b[*i] == b']' {
                    *i += 1;
                    return Ok(Js::Arr(v));
                }
                v.push(value(b, i)?);
                ws(b, i);
                if *i < b.len() && b[*i] == b',' {
                    *i += 1;
                }
            }
        }
        b'"' => {
            *i += 1;
            let mut s = String::new();
            while *i < b.len() && b[*i] != b'"' {
                if b[*i] == b'\\' && *i + 1 < b.len() {
                    *i += 1;
                    match b[*i] {
                        b'n' => s.push('\n'),
                        b't' => s.push('\t'),
                        b'u' => {
                            let h = std::str::from_utf8(&b[*i + 1..(*i + 5).min(b.len())]).unwrap_or("0");
                            s.push(char::from_u32(u32::from_str_radix(h, 16).unwrap_or(63)).unwrap_or('?'));
                            *i += 4;
                        }
                        c => s.push(c as char),
                    }
                } else {
                    s.push(b[*i] as char);
                }
                *i += 1;
            }
            *i += 1;
            Ok(Js::Str(s))
        }
        b't' if b[*i..].starts_with(b"true") => {
            *i += 4;
            Ok(Js::Bool(true))
        }
        b'f' if b[*i..].starts_with(b"false") => {
            *i += 5;
            Ok(Js::Bool(false))
        }
        b'n' if b[*i..].starts_with(b"null") => {
            *i += 4;
            Ok(Js::Null)
        }
        _ => {
            let st = *i;
            while *i < b.len() && matches!(b[*i], b'0'..=b'9' | b'-' | b'+' | b'.' | b'e' | b'E') {
                *i += 1;
            }
            let t = std::str::from_utf8(&b[st..*i]).map_err(|e| e.to_string())?;
            t.parse::<f64>().map(Js::Num).map_err(|_| format!("JSON: bad number '{}'", t))
        }
    }
}

/// Python's '%.{p}g' of a finite number (correctly rounded, trailing zeros removed)
pub fn py_g(v: f64, p: usize) -> String {
    if v == 0.0 {
        return if v.is_sign_negative() { "-0".into() } else { "0".into() };
    }
    if !v.is_finite() {
        return format!("{}", v);
    }
    let s = format!("{:.*e}", p - 1, v);
    let (m, e) = s.split_once('e').unwrap();
    let e: i32 = e.parse().unwrap();
    if e < -4 || e >= p as i32 {
        let m = if m.contains('.') { m.trim_end_matches('0').trim_end_matches('.') } else { m };
        format!("{}e{}{:02}", m, if e < 0 { '-' } else { '+' }, e.abs())
    } else {
        let d = (p as i32 - 1 - e).max(0) as usize;
        let f = format!("{:.*}", d, v);
        if f.contains('.') {
            f.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            f
        }
    }
}

/// the records of camera-rgb as the text of RGBCSV
pub fn rgb_csv(r: &Recording) -> Result<String, String> {
    let id = StreamId::RGB;
    let n = r.stream(id).map_or(0, |s| s.n_data);
    if n == 0 {
        return Err(format!("{}: no camera-rgb stream", r.path()));
    }
    let mut s = String::with_capacity(64 * n);
    s.push_str("#t_ns,exposure_s,gain,temperature,frame_number\n");
    for i in 0..n {
        let m = r.meta(id, i)?;
        s.push_str(&format!("{},{},{},{},{}\n", m.capture_timestamp_ns, py_g(m.exposure, 9), py_g(m.gain, 6), py_g(m.temperature, 6), m.frame_number));
    }
    Ok(s)
}

/// rotation (row by row) and translation of a JSON transform {Translation, UnitQuaternion: [w, [x, y, z]]}
fn se3(t: &Js) -> Option<([[f64; 3]; 3], [f64; 3])> {
    let tr = t.get("Translation")?.nums();
    let q = t.get("UnitQuaternion")?.arr();
    let w = q.first()?.num()?;
    let v = q.get(1)?.nums();
    if tr.len() != 3 || v.len() != 3 {
        return None;
    }
    let (x, y, z) = (v[0], v[1], v[2]);
    // (Eigen's toRotationMatrix, which Sophus uses)
    let (tx, ty, tz) = (2.0 * x, 2.0 * y, 2.0 * z);
    let (twx, twy, twz) = (tx * w, ty * w, tz * w);
    let (txx, txy, txz) = (tx * x, ty * x, tz * x);
    let (tyy, tyz, tzz) = (ty * y, tz * y, tz * z);
    let r = [[1.0 - (tyy + tzz), txy - twz, txz + twy], [txy + twz, 1.0 - (txx + tzz), tyz - twx], [txz - twy, tyz + twx, 1.0 - (txx + tyy)]];
    Some((r, [tr[0], tr[1], tr[2]]))
}

/// the factory calibration of camera-rgb (and, as comments, the SLAM cameras) as the text of RGBCAL
pub fn rgb_cal(r: &Recording, seq: &str) -> Result<String, String> {
    let js = parse_json(&r.calib_json().ok_or_else(|| format!("{}: no calib_json", r.path()))?)?;
    let imu = js.get("ImuCalibrations").map(|a| a.arr()).unwrap_or(&[]).iter().find(|c| c.get("Label").and_then(|l| l.str()) == Some("imu-right")).ok_or("no imu-right calibration")?;
    let (ri, ti) = se3(imu.get("T_Device_Imu").ok_or("no T_Device_Imu")?).ok_or("bad T_Device_Imu")?;
    let cams = js.get("CameraCalibrations").map(|a| a.arr()).unwrap_or(&[]);
    let dev = js.get("DeviceClassInfo").and_then(|d| d.get("BuildVersion")).and_then(|v| v.str()).unwrap_or("?").to_string();
    let mut out = String::new();
    for (lab, id) in [("camera-rgb", StreamId::RGB), ("camera-slam-left", StreamId::SLAM_LEFT), ("camera-slam-right", StreamId::SLAM_RIGHT)] {
        let c = cams.iter().find(|c| c.get("Label").and_then(|l| l.str()) == Some(lab)).ok_or_else(|| format!("no {} calibration", lab))?;
        let prm = c.get("Projection").and_then(|p| p.get("Params")).map(|p| p.nums()).unwrap_or_default();
        if prm.len() != 15 {
            return Err(format!("{}: {} parameters, not 15 (Fisheye624)", lab, prm.len()));
        }
        let (rc, tc) = se3(c.get("T_Device_Camera").ok_or("no T_Device_Camera")?).ok_or("bad T_Device_Camera")?;
        // camera to imu-right: R_i' R_c, R_i' (t_c - t_i)
        let mut e = [0.0f64; 12];
        for a in 0..3 {
            for b in 0..3 {
                e[3 * a + b] = (0..3).map(|k| ri[k][a] * rc[k][b]).sum();
            }
            e[9 + a] = (0..3).map(|k| ri[k][a] * (tc[k] - ti[k])).sum();
        }
        let w = r.config_value(id, "image_width").unwrap_or(if lab == "camera-rgb" { 1408.0 } else { 640.0 });
        let h = r.config_value(id, "image_height").unwrap_or(if lab == "camera-rgb" { 1408.0 } else { 480.0 });
        let (s, crop, rad) = if lab == "camera-rgb" {
            let s = if w <= 1440.0 { 0.5 } else { 1.0 };
            (s, (2880.0 * s - w) / 2.0, 1415.0 * s)
        } else {
            (1.0, 0.0, 330.0)
        };
        let f = prm[0] * s;
        let cx = s * (prm[1] + 0.5) - 0.5 - crop;
        let cy = s * (prm[2] + 0.5) - 0.5 - crop;
        let serial = c.get("SerialNumber").and_then(|v| v.str()).unwrap_or("?");
        let pre = if lab == "camera-rgb" { String::new() } else { format!("# {} ", lab) };
        if pre.is_empty() {
            out += &format!("# {} {}: serial {}, model CameraModelType.FISHEYE624, device {}\n", seq, lab, serial, dev);
        } else {
            out += &format!("# {}: serial {}\n", lab, serial);
        }
        let k: Vec<f64> = [f, f, cx, cy].iter().copied().chain(prm[3..].iter().copied()).collect();
        out += &format!("{}K {}\n", pre, k.iter().map(|v| py_g(*v, 12)).collect::<Vec<_>>().join(" "));
        out += &format!("{}E {}\n", pre, e.iter().map(|v| py_g(*v, 12)).collect::<Vec<_>>().join(" "));
        out += &format!("{}S {} {} {}\n", pre, w as i64, h as i64, py_g(rad, 6));
        out += &format!("{}T 0 0\n", pre);
    }
    Ok(out)
}
