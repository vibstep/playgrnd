//! Tests on a LaMAria recording (SRIF_VRS_TEST=<file.vrs>, default ~/data/lamaria/dl/R_01_easy/R_01_easy.vrs; the
//! tests pass without doing anything when the file is absent).
use srif_vrs::{Recording, StreamId};

fn rec() -> Option<Recording> {
    let p = std::env::var("SRIF_VRS_TEST").unwrap_or_else(|_| format!("{}/data/lamaria/dl/R_01_easy/R_01_easy.vrs", std::env::var("HOME").unwrap()));
    if !std::path::Path::new(&p).exists() {
        eprintln!("{} not found: test skipped", p);
        return None;
    }
    Some(Recording::open(&p).expect("open"))
}

/// one frame of camera-rgb decoded (RGB, 3 bytes per pixel) and written as a PNG into the target directory
#[test]
fn rgb_frame_dump() {
    let Some(r) = rec() else { return };
    let n = r.stream(StreamId::RGB).expect("camera-rgb").n_data;
    assert!(n > 0);
    let im = r.image(StreamId::RGB, n / 2, true).expect("rgb image");
    assert_eq!((im.w, im.h, im.channels), (1408, 1408, 3));
    assert_eq!(im.d.len(), 1408 * 1408 * 3);
    assert_eq!(im.meta.image_format, 2); // JPEG
    assert!(im.meta.capture_timestamp_ns > 0 && im.meta.exposure > 0.0 && im.meta.gain > 0.0);
    // not grey: the channels differ somewhere
    assert!(im.d.chunks(3).any(|p| p[0] != p[1] || p[1] != p[2]));
    let out = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("rgb_frame.png");
    let f = std::fs::File::create(&out).unwrap();
    let mut e = png::Encoder::new(std::io::BufWriter::new(f), im.w as u32, im.h as u32);
    e.set_color(png::ColorType::Rgb);
    e.set_depth(png::BitDepth::Eight);
    e.write_header().unwrap().write_image_data(&im.d).unwrap();
    eprintln!("camera-rgb frame {} (t {} ns) -> {}", n / 2, im.meta.capture_timestamp_ns, out.display());
}

/// SLAM images by index and by time, metadata, IMU, calibration
#[test]
fn slam_imu_calib() {
    let Some(r) = rec() else { return };
    for c in 0..2 {
        let id = Recording::slam(c);
        let a = r.image(id, 10, true).unwrap();
        assert_eq!((a.w, a.h, a.channels, a.d.len()), (640, 480, 1, 640 * 480));
        let b = r.image_at(id, a.meta.capture_timestamp_ns).unwrap();
        assert_eq!(a.d, b.d);
        assert_eq!(r.meta(id, 10).unwrap().capture_timestamp_ns, a.meta.capture_timestamp_ns);
    }
    let v = r.imu(StreamId::IMU_RIGHT, 0, 100).unwrap();
    assert_eq!(v.len(), 100);
    assert!(v.windows(2).all(|w| w[1].capture_timestamp_ns > w[0].capture_timestamp_ns));
    assert!(v.iter().all(|s| s.gyro_valid && s.accel_valid));
    let g = v[0].accel.iter().map(|x| (*x as f64).powi(2)).sum::<f64>().sqrt();
    assert!(g > 8.0 && g < 12.0, "|accel| {}", g);
    let cal = r.calib_json().unwrap();
    assert!(cal.contains("camera-slam-left") && cal.contains("imu-right"));
}

/// the barometer: capture times increasing on the clock of the IMU, pressures of the lower atmosphere (Pa)
#[test]
fn baro_samples() {
    let Some(r) = rec() else { return };
    let n = r.stream(StreamId::BARO).expect("baro0").n_data;
    let v = r.baro(StreamId::BARO, 0, 200).unwrap();
    assert_eq!(v.len(), 200.min(n));
    assert!(v.windows(2).all(|w| w[1].capture_timestamp_ns > w[0].capture_timestamp_ns));
    assert!(v.iter().all(|s| s.pressure > 50_000.0 && s.pressure < 110_000.0 && s.temperature.is_finite()));
    let imu = r.imu(StreamId::IMU_RIGHT, 0, 1).unwrap();
    assert!((v[0].capture_timestamp_ns - imu[0].capture_timestamp_ns).abs() < 5_000_000_000);
    let t = r.times_ns(StreamId::BARO);
    assert!((t[0] - v[0].capture_timestamp_ns).abs() < 1000);
}

/// many threads on one Recording: the same pixels as one thread
#[test]
fn threads() {
    let Some(r) = rec() else { return };
    let id = StreamId::SLAM_LEFT;
    let want: Vec<Vec<u8>> = (0..16).map(|i| r.image(id, i * 7, true).unwrap().d).collect();
    std::thread::scope(|s| {
        for t in 0..4 {
            let (r, want) = (&r, &want);
            s.spawn(move || {
                for k in 0..16 {
                    let i = (k + 4 * t) % 16;
                    assert_eq!(r.image(id, i * 7, true).unwrap().d, want[i]);
                }
            });
        }
    });
    assert!(r.readers_opened() >= 1);
}
