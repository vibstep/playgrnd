//! Preparation of a LaMAria recording (`srif-vrs prep`): the `raw/` folder of our tracker, estimator and evaluation
//! written from the Aria .vrs recording alone, without Python and projectaria_tools. It replaces
//! tools/lamaria_vrs.py --no-images (cam0, cam1: data.csv, sensor.yaml, expo.csv; imu0: data.csv, sensor.yaml;
//! aria_cal.txt; mocap0/data.csv from <sequence dir>/pgt.txt) and, with `--imu1`, tools/lamaria_imu1.py (imu1:
//! data.csv, extr.txt), with the same bytes (README.md, section `prep`: what was compared).
//!
//! What projectaria_tools did for us, and where it is taken from (projectaria_tools sources, core/calibration):
//! - the device calibration: the JSON of the file tag `calib_json` (`DeviceCalibration`), parsed as
//!   loader/SensorCalibrationJson.cpp does: camera `Projection.Params` (FisheyeRadTanThinPrism = Fisheye624: f cx cy
//!   k0..k5 p0 p1 s0..s3), `T_Device_Camera`, `TimeOffsetSec_Device_Camera` (0 when absent), the valid radius from
//!   `ConfigData.ValidRadius` or else the Gen1 default of ConfigData.cpp (camera-slam-left/right: 330 px); IMU
//!   `Accelerometer` / `Gyroscope`: `Model.RectificationMatrix` (rows), `Bias.Offset`,
//!   `TimeOffsetSec_Device_Accel` / `_Gyro`, `T_Device_Imu`. Transforms: Sophus SE3 from the unit quaternion
//!   [w, [x, y, z]] (normalized by Sophus' SO3 constructor) and the translation; rotation matrix = Eigen's
//!   `toRotationMatrix`.
//! - `raw_to_rectified_gyro / _accel` (ImuMagnetometerCalibration.cpp, LinearRectificationModel3d::rawToRectified):
//!   `rectified = M^-1 (raw - bias)`, M^-1 by Eigen's closed-form 3x3 inverse (cofactors times 1/det), in the
//!   operation order of Eigen (no fused multiply-add; the order of the product's sum pinned against projectaria_tools
//!   2.4.0's output, `Rect3::raw_to_rectified`): reproduces projectaria_tools to the bit.
//! - the time offsets: a sample stamped s was measured at s - offset; output times are the gyro's (s - offset_gyro
//!   in ns, rounded half to even), the accelerometer is interpolated there (numpy.interp, ported with its search).
//! - transforms between sensors (sensor.yaml T_BS, imu1/extr.txt): T_imu_x = T_dev_imu^-1 T_dev_x, computed in closed
//!   form (R_i^T R_x, R_i^T (t_x - t_i)); the Python scripts used numpy's LU inverse and matrix product, which differ
//!   in the last bit of some entries (relative 1e-16; README.md says where that shows in the printed digits).
use crate::rgb::{parse_json, py_g, Js};
use crate::{Recording, StreamId};
use std::io::Write;
use std::path::Path;

/// valid radius (px) of the SLAM cameras of a Gen1 device when the calibration JSON has no ConfigData
/// (projectaria_tools core/calibration/ConfigData.cpp, kCameraConfigJsonGen1: maybe_valid_radius 330)
pub const VALID_RADIUS_SLAM_GEN1: f64 = 330.0;

pub type M3 = [[f64; 3]; 3];

/// a rigid transform x_a = r x_b + t (row-major rotation)
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Se3 {
    pub r: M3,
    pub t: [f64; 3],
}

/// rotation matrix of the quaternion (w, x, y, z) as Sophus::SO3(Eigen::Quaternion) then matrix(): the quaternion
/// normalized (Sophus' normalize: coeffs / norm, the norm of the coefficient vector (x, y, z, w) summed as Eigen's
/// vectorized reduction does: (x^2 + z^2) + (y^2 + w^2)), then Eigen's toRotationMatrix
pub fn quat_matrix(w: f64, x: f64, y: f64, z: f64) -> M3 {
    let n = ((x * x + z * z) + (y * y + w * w)).sqrt();
    let (w, x, y, z) = (w / n, x / n, y / n, z / n);
    let (tx, ty, tz) = (2.0 * x, 2.0 * y, 2.0 * z);
    let (twx, twy, twz) = (tx * w, ty * w, tz * w);
    let (txx, txy, txz) = (tx * x, ty * x, tz * x);
    let (tyy, tyz, tzz) = (ty * y, tz * y, tz * z);
    [[1.0 - (tyy + tzz), txy - twz, txz + twy], [txy + twz, 1.0 - (txx + tzz), tyz - twx], [txz - twy, tyz + twx, 1.0 - (txx + tyy)]]
}

impl Se3 {
    /// a JSON transform {Translation: [3], UnitQuaternion: [w, [x, y, z]]} (json_io/JsonHelpers.h se3FromJson)
    pub fn from_json(j: &Js) -> Result<Se3, String> {
        let t = j.get("Translation").ok_or("transform without Translation")?.nums();
        let q = j.get("UnitQuaternion").ok_or("transform without UnitQuaternion")?.arr();
        if t.len() != 3 || q.len() != 2 {
            return Err("transform: Translation needs 3 numbers, UnitQuaternion [w, [x, y, z]]".into());
        }
        let w = q[0].num().ok_or("UnitQuaternion: w is not a number")?;
        let v = q[1].nums();
        if v.len() != 3 {
            return Err("UnitQuaternion: [x, y, z] expected".into());
        }
        Ok(Se3 { r: quat_matrix(w, v[0], v[1], v[2]), t: [t[0], t[1], t[2]] })
    }
    /// self^-1 * b in closed form: R^T R_b, R^T (t_b - t)
    pub fn inv_mul(&self, b: &Se3) -> Se3 {
        let mut o = Se3 { r: [[0.0; 3]; 3], t: [0.0; 3] };
        for i in 0..3 {
            for j in 0..3 {
                o.r[i][j] = self.r[0][i] * b.r[0][j] + self.r[1][i] * b.r[1][j] + self.r[2][i] * b.r[2][j];
            }
            let d = [b.t[0] - self.t[0], b.t[1] - self.t[1], b.t[2] - self.t[2]];
            o.t[i] = self.r[0][i] * d[0] + self.r[1][i] * d[1] + self.r[2][i] * d[2];
        }
        o
    }
    /// the 4x4 matrix, row by row
    pub fn matrix4(&self) -> [f64; 16] {
        let r = &self.r;
        [r[0][0], r[0][1], r[0][2], self.t[0], r[1][0], r[1][1], r[1][2], self.t[1], r[2][0], r[2][1], r[2][2], self.t[2], 0.0, 0.0, 0.0, 1.0]
    }
}

/// Eigen's 3x3 inverse (Eigen/src/LU/InverseImpl.h, compute_inverse<.., 3>): cofactors of column 0, det =
/// (c0 m00 + c1 m10) + c2 m20, every entry = cofactor (transposed) * (1 / det)
pub fn inverse3(m: &M3) -> M3 {
    // cofactor_3x3<i, j> = m(i1, j1) m(i2, j2) - m(i1, j2) m(i2, j1), i1 = (i + 1) % 3, i2 = (i + 2) % 3 (same for j)
    let cof = |i: usize, j: usize| {
        let (i1, i2, j1, j2) = ((i + 1) % 3, (i + 2) % 3, (j + 1) % 3, (j + 2) % 3);
        m[i1][j1] * m[i2][j2] - m[i1][j2] * m[i2][j1]
    };
    let c0 = [cof(0, 0), cof(1, 0), cof(2, 0)];
    let det = (c0[0] * m[0][0] + c0[1] * m[1][0]) + c0[2] * m[2][0];
    let invdet = 1.0 / det;
    let mut r = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            r[i][j] = if i == 0 { c0[j] * invdet } else { cof(j, i) * invdet };
        }
    }
    r
}

/// a linear rectification model (LinearRectificationModel3d): raw = M rectified + bias
#[derive(Clone, Copy, Debug)]
pub struct Rect3 {
    pub m: M3,
    pub bias: [f64; 3],
    /// M^-1 (Eigen's inverse)
    pub minv: M3,
}

impl Rect3 {
    pub fn new(m: M3, bias: [f64; 3]) -> Rect3 {
        Rect3 { m, bias, minv: inverse3(&m) }
    }
    /// M^-1 (raw - bias), each row summed as a0 b0 + (a1 b1 + a2 b2): Eigen's coefficient-wise small product (the
    /// row of a column-major matrix is not vectorized; redux_novec_unroller splits 3 = 1 + 2). This order, without
    /// fused multiply-add, is the only one of those tried that gives projectaria_tools' values bit for bit
    /// (out/jobs/vp_pyref.py, the first 3000 samples of both IMUs of sequence_2_11; then the whole files, README.md)
    pub fn raw_to_rectified(&self, raw: [f64; 3]) -> [f64; 3] {
        let d = [raw[0] - self.bias[0], raw[1] - self.bias[1], raw[2] - self.bias[2]];
        let a = &self.minv;
        [0, 1, 2].map(|i| a[i][0] * d[0] + (a[i][1] * d[1] + a[i][2] * d[2]))
    }
    fn from_json(j: &Js) -> Result<Rect3, String> {
        let rows = j.get("Model").and_then(|m| m.get("RectificationMatrix")).ok_or("no Model.RectificationMatrix")?.arr();
        let b = j.get("Bias").and_then(|m| m.get("Offset")).ok_or("no Bias.Offset")?.nums();
        if rows.len() != 3 || b.len() != 3 {
            return Err("RectificationMatrix 3x3 and Bias.Offset 3 expected".into());
        }
        let mut m = [[0.0; 3]; 3];
        for (i, row) in rows.iter().enumerate() {
            let v = row.nums();
            if v.len() != 3 {
                return Err("RectificationMatrix: rows of 3 expected".into());
            }
            m[i] = [v[0], v[1], v[2]];
        }
        Ok(Rect3::new(m, [b[0], b[1], b[2]]))
    }
}

/// one camera of the factory calibration
#[derive(Clone, Debug)]
pub struct CameraCal {
    pub label: String,
    pub serial: String,
    /// Projection.Name (FisheyeRadTanThinPrism, KannalaBrandtK3, ...)
    pub model: String,
    /// Projection.Params (FisheyeRadTanThinPrism: f cx cy k0..k5 p0 p1 s0..s3)
    pub params: Vec<f64>,
    pub t_device_camera: Se3,
    /// TimeOffsetSec_Device_Camera (0 when absent, as projectaria_tools)
    pub time_offset_s: f64,
    /// ConfigData.ValidRadius, else the Gen1 default for the SLAM cameras (None for the others)
    pub valid_radius: Option<f64>,
    /// ConfigData.ImageWidth / ImageHeight when present
    pub image_size: Option<(f64, f64)>,
}

/// one IMU of the factory calibration
#[derive(Clone, Debug)]
pub struct ImuCal {
    pub label: String,
    pub accel: Rect3,
    pub gyro: Rect3,
    pub t_device_imu: Se3,
    pub time_offset_accel_s: f64,
    pub time_offset_gyro_s: f64,
}

impl ImuCal {
    pub fn raw_to_rectified_gyro(&self, raw: [f64; 3]) -> [f64; 3] {
        self.gyro.raw_to_rectified(raw)
    }
    pub fn raw_to_rectified_accel(&self, raw: [f64; 3]) -> [f64; 3] {
        self.accel.raw_to_rectified(raw)
    }
}

/// the device calibration of the file tag calib_json (cameras and IMUs)
#[derive(Clone, Debug)]
pub struct DeviceCal {
    /// DeviceClassInfo.DeviceClass ("Ariane" = Aria Gen1) and BuildVersion
    pub device_class: String,
    pub build_version: String,
    pub cameras: Vec<CameraCal>,
    pub imus: Vec<ImuCal>,
}

fn num_of(j: &Js, k: &str) -> Option<f64> {
    j.get(k).and_then(|v| v.num())
}

impl DeviceCal {
    pub fn from_json(text: &str) -> Result<DeviceCal, String> {
        let js = parse_json(text)?;
        let s = |j: &Js, k: &str| j.get(k).and_then(|v| v.str()).unwrap_or("").to_string();
        let dci = js.get("DeviceClassInfo");
        let device_class = dci.map(|d| s(d, "DeviceClass")).unwrap_or_default();
        let build_version = dci.map(|d| s(d, "BuildVersion")).unwrap_or_default();
        let mut cameras = Vec::new();
        for c in js.get("CameraCalibrations").map(|a| a.arr()).unwrap_or(&[]) {
            let label = s(c, "Label");
            let pr = c.get("Projection").ok_or_else(|| format!("{}: no Projection", label))?;
            let t = Se3::from_json(c.get("T_Device_Camera").ok_or_else(|| format!("{}: no T_Device_Camera", label))?).map_err(|e| format!("{}: {}", label, e))?;
            let cfg = c.get("ConfigData");
            let image_size = cfg.and_then(|g| Some((num_of(g, "ImageWidth")?, num_of(g, "ImageHeight")?)));
            let gen1_default = (device_class == "Ariane" && (label == "camera-slam-left" || label == "camera-slam-right")).then_some(VALID_RADIUS_SLAM_GEN1);
            let valid_radius = match cfg {
                Some(g) => num_of(g, "ValidRadius"),
                None => gen1_default,
            };
            cameras.push(CameraCal {
                serial: s(c, "SerialNumber"),
                model: s(pr, "Name"),
                params: pr.get("Params").map(|p| p.nums()).unwrap_or_default(),
                t_device_camera: t,
                time_offset_s: num_of(c, "TimeOffsetSec_Device_Camera").unwrap_or(0.0),
                valid_radius,
                image_size,
                label,
            });
        }
        let mut imus = Vec::new();
        for c in js.get("ImuCalibrations").map(|a| a.arr()).unwrap_or(&[]) {
            let label = s(c, "Label");
            let e = |x: String| format!("{}: {}", label, x);
            let acc = c.get("Accelerometer").ok_or_else(|| e("no Accelerometer".into()))?;
            let gyr = c.get("Gyroscope").ok_or_else(|| e("no Gyroscope".into()))?;
            imus.push(ImuCal {
                accel: Rect3::from_json(acc).map_err(e)?,
                gyro: Rect3::from_json(gyr).map_err(e)?,
                t_device_imu: Se3::from_json(c.get("T_Device_Imu").ok_or_else(|| e("no T_Device_Imu".into()))?).map_err(e)?,
                time_offset_accel_s: num_of(acc, "TimeOffsetSec_Device_Accel").ok_or_else(|| e("no TimeOffsetSec_Device_Accel".into()))?,
                time_offset_gyro_s: num_of(gyr, "TimeOffsetSec_Device_Gyro").ok_or_else(|| e("no TimeOffsetSec_Device_Gyro".into()))?,
                label,
            });
        }
        Ok(DeviceCal { device_class, build_version, cameras, imus })
    }
    pub fn camera(&self, label: &str) -> Result<&CameraCal, String> {
        self.cameras.iter().find(|c| c.label == label).ok_or_else(|| format!("no calibration of {}", label))
    }
    pub fn imu(&self, label: &str) -> Result<&ImuCal, String> {
        self.imus.iter().find(|c| c.label == label).ok_or_else(|| format!("no calibration of {}", label))
    }
}

/// numpy.interp(x, xp, fp) with its defaults (left = fp[0], right = fp[-1]): numpy/_core/src/multiarray/
/// compiled_base.c arr_interp, with binary_search_with_guess, ported literally (the same result also for an xp that
/// is not increasing)
pub fn interp(x: &[f64], xp: &[f64], fp: &[f64]) -> Vec<f64> {
    assert_eq!(xp.len(), fp.len());
    let n = xp.len();
    if n == 0 {
        return vec![f64::NAN; x.len()];
    }
    let (lval, rval) = (fp[0], fp[n - 1]);
    if n == 1 {
        return x.iter().map(|&v| if v.is_nan() { v } else if v < xp[0] { lval } else if v > xp[0] { rval } else { fp[0] }).collect();
    }
    let mut j: isize = 0;
    x.iter()
        .map(|&v| {
            if v.is_nan() {
                return v;
            }
            j = search_with_guess(v, xp, j);
            if j == -1 {
                lval
            } else if j as usize == n {
                rval
            } else if j as usize == n - 1 {
                fp[j as usize]
            } else {
                let k = j as usize;
                if xp[k] == v {
                    fp[k]
                } else {
                    let slope = (fp[k + 1] - fp[k]) / (xp[k + 1] - xp[k]);
                    let mut r = slope * (v - xp[k]) + fp[k];
                    if r.is_nan() {
                        r = slope * (v - xp[k + 1]) + fp[k + 1];
                        if r.is_nan() && fp[k] == fp[k + 1] {
                            r = fp[k];
                        }
                    }
                    r
                }
            }
        })
        .collect()
}

/// numpy's binary_search_with_guess (LIKELY_IN_CACHE_SIZE 8)
fn search_with_guess(key: f64, arr: &[f64], guess: isize) -> isize {
    const C: isize = 8;
    let len = arr.len() as isize;
    let a = |i: isize| arr[i as usize];
    let (mut imin, mut imax) = (0isize, len);
    if key > a(len - 1) {
        return len;
    } else if key < a(0) {
        return -1;
    }
    if len <= 4 {
        let mut i = 1;
        while i < len && key >= a(i) {
            i += 1;
        }
        return i - 1;
    }
    let mut guess = guess;
    if guess > len - 3 {
        guess = len - 3;
    }
    if guess < 1 {
        guess = 1;
    }
    if key < a(guess) {
        if key < a(guess - 1) {
            imax = guess - 1;
            if guess > C && key >= a(guess - C) {
                imin = guess - C;
            }
        } else {
            return guess - 1;
        }
    } else if key < a(guess + 1) {
        return guess;
    } else if key < a(guess + 2) {
        return guess + 1;
    } else {
        imin = guess + 2;
        if guess < len - C - 1 && key < a(guess + C) {
            imax = guess + C;
        }
    }
    while imin < imax {
        let imid = imin + ((imax - imin) >> 1);
        if key >= a(imid) {
            imin = imid + 1;
        } else {
            imax = imid;
        }
    }
    imin - 1
}

/// Python's '%.{p}g' (rgb::py_g, plus 'nan' / 'inf' / '-inf' as Python writes them)
pub fn g(v: f64, p: usize) -> String {
    if v.is_nan() {
        "nan".into()
    } else if v.is_infinite() {
        if v > 0.0 { "inf".into() } else { "-inf".into() }
    } else {
        py_g(v, p)
    }
}

/// Python's int(round(t)) of a float64 (numpy rounds half to even)
pub fn round_ns(t: f64) -> i64 {
    t.round_ties_even() as i64
}

/// One IMU stream rectified and moved to the device clock: the lines of imu0/data.csv (lamaria_vrs.py) or
/// imu1/data.csv (lamaria_imu1.py): t_ns (gyro time), gyro (3), accel (3, interpolated at the gyro times), %.10g.
/// Returns the number of samples.
pub fn write_imu_csv(r: &Recording, id: StreamId, cal: &ImuCal, out: &Path) -> Result<usize, String> {
    let n = r.stream(id).map_or(0, |s| s.n_data);
    let (mut ts, mut gy, mut ac) = (Vec::with_capacity(n), Vec::with_capacity(n), Vec::with_capacity(n));
    r.imu_each(id, |chunk| {
        for s in chunk {
            ts.push(s.capture_timestamp_ns as f64);
            gy.push(cal.raw_to_rectified_gyro(s.gyro.map(|v| v as f64)));
            ac.push(cal.raw_to_rectified_accel(s.accel.map(|v| v as f64)));
        }
    })?;
    let (og, oa) = (cal.time_offset_gyro_s * 1e9, cal.time_offset_accel_s * 1e9);
    let tg: Vec<f64> = ts.iter().map(|&t| t - og).collect();
    let ta: Vec<f64> = ts.iter().map(|&t| t - oa).collect();
    let a: Vec<Vec<f64>> = (0..3).map(|k| interp(&tg, &ta, &ac.iter().map(|v| v[k]).collect::<Vec<_>>())).collect();
    let f = std::fs::File::create(out).map_err(|e| format!("{}: {}", out.display(), e))?;
    let mut w = std::io::BufWriter::with_capacity(1 << 20, f);
    let mut line = String::with_capacity(128);
    for i in 0..tg.len() {
        line.clear();
        line.push_str(&round_ns(tg[i]).to_string());
        for v in [gy[i][0], gy[i][1], gy[i][2], a[0][i], a[1][i], a[2][i]] {
            line.push(',');
            line.push_str(&g(v, 10));
        }
        line.push('\n');
        w.write_all(line.as_bytes()).map_err(|e| format!("{}: {}", out.display(), e))?;
    }
    w.flush().map_err(|e| format!("{}: {}", out.display(), e))?;
    Ok(tg.len())
}

/// text of a sensor.yaml of camera c (lamaria_vrs.py)
pub fn camera_yaml(cam: &CameraCal, t_imu_cam: &Se3) -> String {
    let p = &cam.params;
    let j = |v: &[f64]| v.iter().map(|x| g(*x, 12)).collect::<Vec<_>>().join(", ");
    let mut s = String::from("sensor_type: camera\nT_BS:\n  cols: 4\n  rows: 4\n  data: [");
    s += &j(&t_imu_cam.matrix4());
    s += "]\n";
    s += &format!("camera_model: aria FisheyeRadTanThinPrism ({}), valid radius {:.0} px\n", cam.label, cam.valid_radius.unwrap_or(f64::NAN));
    s += &format!("intrinsics: [{}]\n", j(&[p[0], p[0], p[1], p[2]]));
    s += "distortion_coefficients: [0.0, 0.0, 0.0, 0.0]\n";
    s += &format!("aria_params: [{}]\n", j(&p[3..]));
    s
}

/// imu0/sensor.yaml (lamaria_vrs.py: the noise values of the benchmark's calibration files)
pub const IMU0_YAML: &str = "sensor_type: imu\nrate_hz: 1000\ngyroscope_noise_density: 0.00017453293\ngyroscope_random_walk: 0.00024437103\naccelerometer_noise_density: 0.00078448\naccelerometer_random_walk: 0.0064483305\n";

/// mocap0/data.csv from the text of pgt.txt (lines t x y z qx qy qz qw, read as numpy.loadtxt: '#' comments, blank
/// lines skipped): '#timestamp [ns], p x y z [m], q w x y z', then int(t), %.9f of p, qw, qx, qy, qz
pub fn mocap_csv(pgt: &str) -> Result<String, String> {
    let mut s = String::from("#timestamp [ns], p x y z [m], q w x y z\n");
    for (k, l) in pgt.lines().enumerate() {
        let l = l.split('#').next().unwrap_or("");
        if l.trim().is_empty() {
            continue;
        }
        let v: Vec<f64> = l.split_whitespace().map(|x| x.parse::<f64>()).collect::<Result<_, _>>().map_err(|e| format!("pgt.txt line {}: {}", k + 1, e))?;
        if v.len() < 8 {
            return Err(format!("pgt.txt line {}: {} columns, 8 expected", k + 1, v.len()));
        }
        s += &format!("{},{:.9},{:.9},{:.9},{:.9},{:.9},{:.9},{:.9}\n", v[0] as i64, v[1], v[2], v[3], v[7], v[4], v[5], v[6]);
    }
    Ok(s)
}

/// what `prep` writes besides lamaria_vrs.py --no-images
#[derive(Clone, Copy, Debug, Default)]
pub struct PrepOpts {
    /// imu1/data.csv and imu1/extr.txt (tools/lamaria_imu1.py)
    pub imu1: bool,
}

fn write(p: &Path, s: &str) -> Result<(), String> {
    std::fs::write(p, s).map_err(|e| format!("{}: {}", p.display(), e))
}
fn mkdir(p: &Path) -> Result<(), String> {
    std::fs::create_dir_all(p).map_err(|e| format!("{}: {}", p.display(), e))
}

/// `srif-vrs prep`: <dir>/raw/ from the recording (module doc). Returns the log lines (what lamaria_vrs.py printed).
pub fn prep(r: &Recording, dir: &Path, o: PrepOpts) -> Result<Vec<String>, String> {
    let out = dir.join("raw");
    let cal = DeviceCal::from_json(&r.calib_json().ok_or_else(|| format!("{}: no calib_json", r.path()))?)?;
    let i0 = cal.imu("imu-right")?;
    let mut log = Vec::new();
    let mut acal = String::new();
    let names = r.slam_names()?;
    for (c, lab) in ["camera-slam-left", "camera-slam-right"].iter().enumerate() {
        let cc = cal.camera(lab)?;
        if cc.model != "FisheyeRadTanThinPrism" || cc.params.len() != 15 {
            return Err(format!("{}: model {} with {} parameters, FisheyeRadTanThinPrism with 15 expected", lab, cc.model, cc.params.len()));
        }
        if cc.valid_radius.is_none() {
            return Err(format!("{}: no valid radius (no ConfigData.ValidRadius, device class '{}')", lab, cal.device_class));
        }
        // the parameters hold for the calibration's image size (projectaria_tools would rescale them otherwise)
        let id = Recording::slam(c);
        let size = (r.config_value(id, "image_width"), r.config_value(id, "image_height"));
        let want = cc.image_size.unwrap_or((640.0, 480.0));
        if size != (Some(want.0), Some(want.1)) {
            return Err(format!("{}: images {:?} x {:?}, the calibration is for {} x {}", lab, size.0, size.1, want.0, want.1));
        }
        let cd = out.join(format!("cam{}", c));
        mkdir(&cd.join("data"))?;
        write(&cd.join("sensor.yaml"), &camera_yaml(cc, &i0.t_device_imu.inv_mul(&cc.t_device_camera)))?;
        let p = &cc.params;
        acal += &[p[0], p[0], p[1], p[2]].iter().chain(p[3..].iter()).map(|v| g(*v, 12)).collect::<Vec<_>>().join(" ");
        acal.push('\n');
        let ts = &names[c];
        let mut dcsv = String::with_capacity(32 * ts.len());
        let mut expo = String::with_capacity(32 * ts.len());
        expo.push_str("#t_ns,exposure_s,gain,temperature_degC\n");
        for (i, &t) in ts.iter().enumerate() {
            dcsv += &format!("{},{}.png\n", t, t);
            let m = r.meta(id, i)?;
            expo += &format!("{},{},{},{}\n", t, g(m.exposure, 9), g(m.gain, 6), g(m.temperature, 6));
        }
        write(&cd.join("data.csv"), &dcsv)?;
        write(&cd.join("expo.csv"), &expo)?;
        log.push(format!("cam{}: {} images, time offset in the calibration {} s", c, ts.len(), cc.time_offset_s));
    }
    write(&out.join("aria_cal.txt"), &acal)?;
    mkdir(&out.join("imu0"))?;
    let n = write_imu_csv(r, StreamId::IMU_RIGHT, i0, &out.join("imu0/data.csv"))?;
    write(&out.join("imu0/sensor.yaml"), IMU0_YAML)?;
    log.push(format!(
        "imu: {} samples, factory time offsets gyro {:.3} ms accel {:.3} ms, accel bias {:?}, gyro bias {:?}",
        n,
        i0.time_offset_gyro_s * 1e3,
        i0.time_offset_accel_s * 1e3,
        i0.accel.bias,
        i0.gyro.bias
    ));
    if o.imu1 {
        let i1 = cal.imu("imu-left")?;
        mkdir(&out.join("imu1"))?;
        let n1 = write_imu_csv(r, StreamId::IMU_LEFT, i1, &out.join("imu1/data.csv"))?;
        let t = i0.t_device_imu.inv_mul(&i1.t_device_imu);
        let v: Vec<f64> = t.r.iter().flatten().copied().chain(t.t).collect();
        write(&out.join("imu1/extr.txt"), &(v.iter().map(|x| g(*x, 12)).collect::<Vec<_>>().join(" ") + "\n"))?;
        log.push(format!(
            "imu-left: {} samples, time offsets gyro {:.3} ms accel {:.3} ms, position in the body frame {:?} m",
            n1,
            i1.time_offset_gyro_s * 1e3,
            i1.time_offset_accel_s * 1e3,
            t.t
        ));
    }
    let pg = dir.join("pgt.txt");
    if pg.exists() {
        let text = std::fs::read_to_string(&pg).map_err(|e| format!("{}: {}", pg.display(), e))?;
        mkdir(&out.join("mocap0"))?;
        let m = mocap_csv(&text)?;
        write(&out.join("mocap0/data.csv"), &m)?;
        log.push(format!("mocap0: {} poses from {}", m.lines().count() - 1, pg.display()));
    } else {
        log.push(format!("mocap0: skipped ({} not found)", pg.display()));
    }
    Ok(log)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// a calibration JSON in the layout of the Aria recordings (numbers of sequence_2_11, cut to two cameras and the
    /// two IMUs)
    const JS: &str = r#"{"CameraCalibrations":[{"Calibrated":true,"Label":"camera-slam-left","Projection":{"Name":"FisheyeRadTanThinPrism","Params":[241.6048925567284,322.895555771704,240.4445599560633,-0.02484243376501498,0.09628938752134535,-0.06332546694562401,0.006200726341569274,0.003488761399963396,-0.0007297520056856479,0.00089532032215904,0.000361066580790014,-0.00136879244387001,-0.0001054083415853531,-0.0004635611298488213,-0.0001049856461262643]},"SerialNumber":"x","T_Device_Camera":{"Translation":[1.214306433183765e-17,0,3.469446951953614e-18],"UnitQuaternion":[1,[0,0,0]]}},
    {"Label":"camera-et-left","Projection":{"Name":"KannalaBrandtK3","Params":[557.4,555.6,319.4,239.5,0.04,-0.09,0.4,-0.7]},"SerialNumber":"y","T_Device_Camera":{"Translation":[0,0,0],"UnitQuaternion":[1,[0,0,0]]},"TimeOffsetSec_Device_Camera":0.25,"ConfigData":{"ImageWidth":640,"ImageHeight":480,"MaxSolidAngle":0.75,"ValidRadius":200}}],
    "DeviceClassInfo":{"BuildVersion":"DVT-S","DeviceClass":"Ariane"},
    "ImuCalibrations":[{"Accelerometer":{"Bias":{"Name":"Constant","Offset":[0.2465799209136697,0.2121648986083798,0.3942864267257962]},"Model":{"Name":"Linear","RectificationMatrix":[[0.9999731183126965,0.0003685703297249958,-0.001430912516277431],[0,0.9985897549341447,-0.002450098798247075],[0,0,1.001418353042131]]},"TimeOffsetSec_Device_Accel":0.003121113385260698},"Calibrated":true,"Gyroscope":{"Bias":{"Name":"Constant","Offset":[0.003759610104837347,0.002057023972337579,-0.001416263215819273]},"Model":{"Name":"Linear","RectificationMatrix":[[1.002568640346408,0.002229055865573348,0.0001077184085640583],[-0.002417637985216425,0.9990851113323502,-0.003094177378414468],[-0.004059048488483603,0.003392040901256966,0.9996897506314506]]},"TimeOffsetSec_Device_Gyro":0.004145617647629558},"Label":"imu-right","SerialNumber":"rift://","T_Device_Imu":{"Translation":[0.005064608303842939,-0.1022037179026875,-0.08637408896963902],"UnitQuaternion":[0.6085863530369895,[-0.7871966367212387,-0.08407781810505843,0.05361927390966591]]}}]}"#;

    #[test]
    fn parse_calibration() {
        let c = DeviceCal::from_json(JS).unwrap();
        assert_eq!((c.device_class.as_str(), c.build_version.as_str()), ("Ariane", "DVT-S"));
        let l = c.camera("camera-slam-left").unwrap();
        assert_eq!(l.params.len(), 15);
        assert_eq!(l.params[0], 241.6048925567284);
        assert_eq!(l.params[14], -0.0001049856461262643);
        assert_eq!(l.valid_radius, Some(330.0)); // Gen1 default (no ConfigData)
        assert_eq!(l.time_offset_s, 0.0); // absent: 0
        assert_eq!(l.t_device_camera.r, [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
        assert_eq!(l.t_device_camera.t, [1.214306433183765e-17, 0.0, 3.469446951953614e-18]);
        let e = c.camera("camera-et-left").unwrap();
        assert_eq!((e.model.as_str(), e.valid_radius, e.time_offset_s, e.image_size), ("KannalaBrandtK3", Some(200.0), 0.25, Some((640.0, 480.0))));
        let i = c.imu("imu-right").unwrap();
        assert_eq!(i.accel.m[0], [0.9999731183126965, 0.0003685703297249958, -0.001430912516277431]);
        assert_eq!(i.accel.m[2], [0.0, 0.0, 1.001418353042131]);
        assert_eq!(i.gyro.m[2][0], -0.004059048488483603); // rows as written
        assert_eq!(i.gyro.bias, [0.003759610104837347, 0.002057023972337579, -0.001416263215819273]);
        assert_eq!((i.time_offset_accel_s, i.time_offset_gyro_s), (0.003121113385260698, 0.004145617647629558));
        // T_Device_Imu as projectaria_tools 2.4.0 gives it (SE3.to_matrix(), repr): bit for bit
        let want = [
            [0.9801117879361858, 0.06710763454797421, -0.18675504955397748],
            [0.19763546799267412, -0.2451071427996594, 0.9491378774129208],
            [0.017919401213482025, -0.9671706436477295, -0.25349524872507434],
        ];
        assert_eq!(i.t_device_imu.r, want);
        assert!(c.camera("camera-rgb").is_err() && c.imu("imu-left").is_err());
    }

    /// raw_to_rectified against projectaria_tools 2.4.0 (ImuCalibration.raw_to_rectified_gyro / _accel of the first
    /// samples of imu-right of sequence_2_11, repr): bit for bit
    #[test]
    fn rectification() {
        let c = DeviceCal::from_json(JS).unwrap();
        let i = c.imu("imu-right").unwrap();
        // (raw gyro, raw accel, rectified gyro, rectified accel) of out/jobs/vp_pyref.py
        let cases: &[([f64; 3], [f64; 3], [f64; 3], [f64; 3])] = &[RECT0, RECT1];
        for (rg, ra, wg, wa) in cases {
            assert_eq!(i.raw_to_rectified_gyro(*rg), *wg);
            assert_eq!(i.raw_to_rectified_accel(*ra), *wa);
        }
        // the formula: M (rectified) + bias = raw (to rounding)
        let (rg, _, wg, _) = RECT0;
        for k in 0..3 {
            let back = i.gyro.m[k][0] * wg[0] + i.gyro.m[k][1] * wg[1] + i.gyro.m[k][2] * wg[2] + i.gyro.bias[k];
            assert!((back - rg[k]).abs() < 1e-15);
        }
        // Eigen's inverse: M M^-1 = I to rounding
        let m = &i.accel.m;
        let v = &i.accel.minv;
        for a in 0..3 {
            for b in 0..3 {
                let s: f64 = (0..3).map(|k| m[a][k] * v[k][b]).sum();
                assert!((s - if a == b { 1.0 } else { 0.0 }).abs() < 1e-15);
            }
        }
    }
    const RECT0: ([f64; 3], [f64; 3], [f64; 3], [f64; 3]) = (
        [0.2924151122570038, -0.04207794740796089, 0.0836232602596283],
        [-9.279926300048828, -0.42616790533065796, 1.9273324012756348],
        [0.28800274136167464, -0.043210937246255514, 0.0863819137681724],
        [-9.524337485115593, -0.6354781897710114, 1.5308746538274611],
    );
    const RECT1: ([f64; 3], [f64; 3], [f64; 3], [f64; 3]) = (
        [-0.3600594103336334, -0.2540655732154846, -0.02077265828847885],
        [-10.381258964538574, -1.170764684677124, 3.157952070236206],
        [-0.362312692846015, -0.25729569628373145, -0.01996047506018618],
        [-10.623667573854068, -1.3781113946339822, 2.7597513417992436],
    );

    #[test]
    fn interp_like_numpy() {
        let xp = [0.0, 1.0, 2.0, 4.0, 8.0, 9.0, 10.0];
        let fp = [0.0, 10.0, 20.0, 0.0, 4.0, 4.0, -1.0];
        let x = [-1.0, 0.0, 0.5, 1.0, 3.0, 5.0, 8.5, 9.5, 10.0, 11.0, f64::NAN];
        let y = interp(&x, &xp, &fp);
        let want = [0.0, 0.0, 5.0, 10.0, 10.0, 1.0, 4.0, 1.5, -1.0, -1.0];
        assert_eq!(&y[..10], &want);
        assert!(y[10].is_nan());
        // long increasing grid, guesses carried from one key to the next (forward, back, far jumps)
        let xp: Vec<f64> = (0..1000).map(|i| (i * i) as f64).collect();
        let fp: Vec<f64> = (0..1000).map(|i| i as f64).collect();
        let x: Vec<f64> = [5.0, 6.0, 7000.0, 3.0, 998000.0, 0.0, 998001.0, 2.5].to_vec();
        let y = interp(&x, &xp, &fp);
        for (xi, yi) in x.iter().zip(&y) {
            let k = xp.iter().rposition(|&v| v <= *xi).unwrap();
            let w = if k == 999 { fp[k] } else { (fp[k + 1] - fp[k]) / (xp[k + 1] - xp[k]) * (xi - xp[k]) + fp[k] };
            assert_eq!(*yi, w);
        }
    }

    #[test]
    fn formats_like_python() {
        // '%.10g' / '%.12g' / '%.9g' / '%.6g' as Python prints them
        assert_eq!(g(0.2880027414128, 10), "0.2880027414");
        assert_eq!(g(-9.524337485, 10), "-9.524337485");
        assert_eq!(g(4.621087294408381e-05, 12), "4.62108729441e-05");
        assert_eq!(g(1.0, 12), "1");
        assert_eq!(g(0.0, 12), "0");
        assert_eq!(g(-0.0, 12), "-0");
        assert_eq!(g(0.004978, 9), "0.004978");
        assert_eq!(g(f64::NAN, 6), "nan");
        assert_eq!(g(1e16, 10), "1e+16");
        assert_eq!(g(123456789012.0, 10), "1.23456789e+11");
        assert_eq!(g(0.0001, 10), "0.0001");
        assert_eq!(g(0.00001, 10), "1e-05");
        // ties of the exact binary value round half to even (Python: '%.1g' % 0.25 = '0.2', '%.3g' % 1.125 = '1.12')
        assert_eq!(g(0.25, 1), "0.2");
        assert_eq!(g(0.75, 1), "0.8");
        assert_eq!(g(1.125, 3), "1.12");
        assert_eq!(g(1.375, 3), "1.38");
        // '%.9f': Python '%.9f' % (1/1024) = '0.000976562' (tie, half to even), '%.9f' % -1e-12 = '-0.000000000'
        assert_eq!(format!("{:.9}", 1.0 / 1024.0), "0.000976562");
        assert_eq!(format!("{:.9}", 3.0 / 1024.0), "0.002929688");
        assert_eq!(format!("{:.9}", -1e-12), "-0.000000000");
        // int(round(t)) of numpy: half to even
        assert_eq!((round_ns(2.5), round_ns(3.5), round_ns(-2.5), round_ns(68406020219.4999)), (2, 4, -2, 68406020219));
        assert_eq!(round_ns(68406020219.5), 68406020220);
        assert_eq!(round_ns(68406020218.5), 68406020218);
    }

    #[test]
    fn mocap_from_pgt() {
        let p = "# comment\n69937374837 -327.57829618418526 -197.8052452349541 6.206883393719011 0.7295714323803129 0.02369662275642393 -0.6823711565662877 0.039161202878170216\n\n";
        let s = mocap_csv(p).unwrap();
        assert_eq!(s, "#timestamp [ns], p x y z [m], q w x y z\n69937374837,-327.578296184,-197.805245235,6.206883394,0.039161203,0.729571432,0.023696623,-0.682371157\n");
    }

    #[test]
    fn transforms() {
        let c = DeviceCal::from_json(JS).unwrap();
        let i = c.imu("imu-right").unwrap();
        let l = c.camera("camera-slam-left").unwrap();
        let t = i.t_device_imu.inv_mul(&l.t_device_camera);
        // numpy's inv(T_dev_imu) @ T_dev_cam (out/jobs/vp_pyref.py), to the last bits
        let want = [0.9801117879361859, 0.19763546799267404, 0.01791940121348199, 0.01678296927310889, 0.06710763454797421, -0.2451071427996592, -0.9671706436477291, -0.10892921838506502, -0.18675504955397748, 0.9491378774129202, -0.2534952487250743, 0.07605583988186103, 0.0, 0.0, 0.0, 1.0];
        for (a, b) in t.matrix4().iter().zip(want) {
            assert!((a - b).abs() <= 1e-15, "{} {}", a, b);
        }
        let y = camera_yaml(l, &t);
        assert!(y.starts_with("sensor_type: camera\nT_BS:\n  cols: 4\n  rows: 4\n  data: [0.980111787936, 0.197635467993, 0.0179194012135, 0.0167829692731, 0.067107634548, -0.2451071428, -0.967170643648, -0.108929218385, -0.186755049554, 0.949137877413, -0.253495248725, 0.0760558398819, 0, 0, 0, 1]\ncamera_model: aria FisheyeRadTanThinPrism (camera-slam-left), valid radius 330 px\nintrinsics: [241.604892557, 241.604892557, 322.895555772, 240.444559956]\n"), "{}", y);
    }
}
