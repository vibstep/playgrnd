//! Prior sigmas, random walks and noise densities: the values the bundle adjuster VI-BA uses on Aria, and next to
//! them the values of the C++ estimator (`fast.cpp`) where they differ.
//!
//! Sources are given as `file:line` relative to `~/VIBA/visual_inertial_bundle_adjustment` (VI-BA) and to
//! `experiments/msckf_curvature_cpp/causal/sliding_marg` (the estimator).
//!
//! Units. A prior sigma is the standard deviation of the parameter around its factory value. VI-BA states its
//! random walks as variances accumulated per second; the constants here are their square roots, per sqrt(s), the
//! form the estimator uses (the variance over `dt` is `walk^2 dt`). VI-BA states the IMU noise as the variance of
//! one sample; the densities here are `sqrt(variance / sample rate)`.
//!
//! How VI-BA applies the factory priors, which is not how a filter can: every calibration variable is constant
//! over a window of [`CALIB_WINDOW`] seconds and tied to the next window's by the random walk; the factory prior
//! of each window's variable has sigma `PRIOR_INFLATE x` the value below and its information is multiplied by the
//! number of frames in the window (`viba/single_session/FactoryCalibPriors.cpp:72-74`, `100-102`, `123-125`,
//! `145-147`). The estimator uses the sigma itself, once, as the initial uncertainty.

use crate::camera::Camera;
use crate::imu::{ImuNoise, ACCEL_NONORTH, ACCEL_SCALE, GYRO_NONORTH, GYRO_SCALE, NUM_CALIB, TD_GYRO_ACCEL, TD_REF_IMU};

// ---------------------------------------------------------------------------------------------------------------
// how the priors are applied

/// VI-BA: default factor on every factory-prior sigma (`imuFactorCalibInflate`, `camIntrFactorCalibInflate`,
/// `imuExtrFactorCalibInflate`, `camExtrFactorCalibInflate`), `viba/common/Settings.h:48-51`.
/// fast.cpp: 1 (the sigma is the initial uncertainty of the state).
pub const PRIOR_INFLATE: f64 = 100.0;
/// VI-BA: default factor on every random-walk variance (`imuRWinflate` ..), `viba/common/Settings.h:43-46`.
pub const WALK_INFLATE: f64 = 1.0;
/// VI-BA: length of the windows over which a calibration variable is constant (s),
/// `viba/single_session/InitCalibration.cpp:164` (IMU), `:166` (camera model), `:168` (extrinsics).
/// fast.cpp: one calibration state, walked at every frame.
pub const CALIB_WINDOW: f64 = 5.0;

// ---------------------------------------------------------------------------------------------------------------
// IMU noise

/// Sample rate of Aria's imu-right, the body IMU (Hz).
pub const IMU_RIGHT_RATE: f64 = 1000.0;
/// Sample rate of Aria's imu-left (Hz).
pub const IMU_LEFT_RATE: f64 = 800.0;

/// VI-BA: variance of one accelerometer sample of imu-right, (m/s^2)^2:
/// `lib/motion/imu_types/ImuNoiseModelParameters.h:79`, set per label in
/// `interfaces/ark/session_data/SessionData.cpp:225-226`.
pub const ACCEL_SAMPLE_VAR_RIGHT: f64 = 6.6297049e-3;
/// VI-BA: variance of one accelerometer sample of imu-left, (m/s^2)^2:
/// `interfaces/ark/session_data/SessionData.cpp:221-222` (commented alternative at
/// `ImuNoiseModelParameters.h:78`).
pub const ACCEL_SAMPLE_VAR_LEFT: f64 = 7.7951241e-3;
/// VI-BA: variance of one gyro sample, (rad/s)^2, both IMUs: `ImuNoiseModelParameters.h:80`.
pub const GYRO_SAMPLE_VAR: f64 = 2.7415568e-05;

/// Accelerometer noise density of imu-right, `sqrt(ACCEL_SAMPLE_VAR_RIGHT / 1000 Hz)` (m/s^2/sqrt(Hz)).
/// fast.cpp: [`fast::ACCEL_NOISE_DENSITY`] times the environment variable `NA`.
pub const ACCEL_NOISE_DENSITY_RIGHT: f64 = 2.574821333607441e-3;
/// Accelerometer noise density of imu-left, `sqrt(ACCEL_SAMPLE_VAR_LEFT / 800 Hz)` (m/s^2/sqrt(Hz)).
pub const ACCEL_NOISE_DENSITY_LEFT: f64 = 3.121522885548014e-3;
/// Gyro noise density of imu-right, `sqrt(GYRO_SAMPLE_VAR / 1000 Hz)` (rad/s/sqrt(Hz)).
/// fast.cpp: [`fast::GYRO_NOISE_DENSITY`] times `NG`.
pub const GYRO_NOISE_DENSITY_RIGHT: f64 = 1.655764717585201e-4;
/// Gyro noise density of imu-left, `sqrt(GYRO_SAMPLE_VAR / 800 Hz)` (rad/s/sqrt(Hz)).
pub const GYRO_NOISE_DENSITY_LEFT: f64 = 1.8512012316331255e-4;

// ---------------------------------------------------------------------------------------------------------------
// IMU biases

/// VI-BA: accelerometer bias prior sigma (m/s^2), `accelBiasTurnonStdMSec2`, `ImuNoiseModelParameters.h:83`.
/// fast.cpp: [`fast::ACCEL_BIAS_PRIOR_SIGMA`]; second IMU [`fast::ACCEL_BIAS_PRIOR_SIGMA_IMU1`].
pub const ACCEL_BIAS_PRIOR_SIGMA: f64 = 0.03;
/// VI-BA: gyro bias prior sigma (rad/s), `gyroBiasTurnonStdRadSec = 0.5 * 3.14159 / 180`,
/// `ImuNoiseModelParameters.h:84`. fast.cpp: [`fast::GYRO_BIAS_PRIOR_SIGMA`]; second IMU 8.7e-3 (rounded).
pub const GYRO_BIAS_PRIOR_SIGMA: f64 = 8.726638888888888e-3;
/// VI-BA: accelerometer bias random walk (m/s^2/sqrt(s)); variance 1e-8 per s,
/// `accelBiasRandomWalkVarM2Sec4PerSec`, `ImuNoiseModelParameters.h:85`.
/// fast.cpp: [`fast::ACCEL_BIAS_WALK`] by default, [`fast::ACCEL_BIAS_WALK_LAMARIA`] in its LaMAria runs; the
/// second IMU's (`CALBA1RW`) is 1e-4 as here.
pub const ACCEL_BIAS_WALK: f64 = 1e-4;
/// VI-BA: gyro bias random walk (rad/s/sqrt(s)); variance 1e-10 per s, `gyroBiasRandomWalkVarRad2Sec2PerSec`,
/// `ImuNoiseModelParameters.h:86`. fast.cpp: [`fast::GYRO_BIAS_WALK`], [`fast::GYRO_BIAS_WALK_LAMARIA`]; the
/// second IMU's (`CALBG1RW`) is 1e-5 as here.
pub const GYRO_BIAS_WALK: f64 = 1e-5;

// ---------------------------------------------------------------------------------------------------------------
// IMU scale, non-orthogonality, time offsets

/// VI-BA: prior sigma of the accelerometer inverse scales, `accelScaleTurnonStd`, `ImuNoiseModelParameters.h:89`.
/// fast.cpp: the same (`CALSC`).
pub const ACCEL_SCALE_PRIOR_SIGMA: f64 = 1e-3;
/// VI-BA: prior sigma of the gyro inverse scales, `gyroScaleTurnonStd`, `ImuNoiseModelParameters.h:90`.
/// fast.cpp: the same by default (`CALSC`); [`fast::GYRO_SCALE_PRIOR_SIGMA_ARIA`] where `CALGSC` is set.
pub const GYRO_SCALE_PRIOR_SIGMA: f64 = 1e-3;
/// VI-BA: random walk of the accelerometer inverse scales (per sqrt(s)); variance 1e-10 per s,
/// `accelScaleRandomWalkVarPerSec`, `ImuNoiseModelParameters.h:91`. fast.cpp: the same (`CALSCRW`).
pub const ACCEL_SCALE_WALK: f64 = 1e-5;
/// VI-BA: random walk of the gyro inverse scales (per sqrt(s)); variance 1e-10 per s,
/// `gyroScaleRandomWalkVarPerSec`, `ImuNoiseModelParameters.h:92`. fast.cpp: the same.
pub const GYRO_SCALE_WALK: f64 = 1e-5;
/// VI-BA: prior sigma of the off-diagonal entries of the accelerometer non-orthogonality matrix,
/// `accelNonorthTurnonStd = 0.2 * 3.14159 / 180`, `ImuNoiseModelParameters.h:95`. fast.cpp: 3.49e-3 (`CALNO`,
/// rounded).
pub const ACCEL_NONORTH_PRIOR_SIGMA: f64 = 3.4906555555555556e-3;
/// VI-BA: the same for the gyro, `gyroNonorthTurnonStd`, `ImuNoiseModelParameters.h:96`.
pub const GYRO_NONORTH_PRIOR_SIGMA: f64 = 3.4906555555555556e-3;
/// VI-BA: random walk of the accelerometer non-orthogonality entries (per sqrt(s)); variance 1e-12 per s,
/// `accelNonorthRandomWalkVarPerSec`, `ImuNoiseModelParameters.h:97`. fast.cpp: the same (`CALNORW`).
pub const ACCEL_NONORTH_WALK: f64 = 1e-6;
/// VI-BA: the same for the gyro, `gyroNonorthRandomWalkWVarPerSec`, `ImuNoiseModelParameters.h:98`.
pub const GYRO_NONORTH_WALK: f64 = 1e-6;
/// VI-BA: prior sigma of the gyro-to-accelerometer time offset `ta` (s), `gyroAccelTimeOffsetTurnonStdSec`,
/// `ImuNoiseModelParameters.h:101`. fast.cpp: the same (`CALTA`).
pub const TD_GYRO_ACCEL_PRIOR_SIGMA: f64 = 1e-3;
/// VI-BA: prior sigma of the reference-to-IMU time offset `td` (s), `refImuTimeOffsetTurnonStdSec`,
/// `ImuNoiseModelParameters.h:102`. fast.cpp: the same (`CALTD`).
pub const TD_REF_IMU_PRIOR_SIGMA: f64 = 1e-3;
/// VI-BA: random walk of `ta` (s/sqrt(s)); variance 1e-10 per s, `gyroAccelTimeOffsetRandomWalkVarSec2PerSec`,
/// `ImuNoiseModelParameters.h:103`. fast.cpp: the same (`CALTARW`).
pub const TD_GYRO_ACCEL_WALK: f64 = 1e-5;
/// VI-BA: random walk of `td` (s/sqrt(s)); variance 1e-10 per s, `refImuTimeOffsetRandomWalkVarSec2PerSec`,
/// `ImuNoiseModelParameters.h:104`. fast.cpp: the same (`CALTDRW`).
pub const TD_REF_IMU_WALK: f64 = 1e-5;

// ---------------------------------------------------------------------------------------------------------------
// pose of a second IMU in the body, and the body rate

/// VI-BA: prior sigma of the position of a second IMU relative to the body IMU (m), `imuBodyImuTurnonPosStdM`,
/// `ImuNoiseModelParameters.h:107`. fast.cpp: the same (`CALE1T`).
pub const IMU_EXTR_POS_PRIOR_SIGMA: f64 = 1e-3;
/// VI-BA: prior sigma of its rotation (rad), `imuBodyImuTurnonRotStdRad = 0.2 * 3.14159 / 180`,
/// `ImuNoiseModelParameters.h:108`. fast.cpp: 3.49e-3 (`CALE1R`, rounded).
pub const IMU_EXTR_ROT_PRIOR_SIGMA: f64 = 3.4906555555555556e-3;
/// VI-BA: random walk of its position (m/sqrt(s)); variance 1e-10 per s, `imuBodyImuPosRandomWalkVarM2PerSec`,
/// `ImuNoiseModelParameters.h:109`. fast.cpp: the same (`CALE1TRW`).
pub const IMU_EXTR_POS_WALK: f64 = 1e-5;
/// VI-BA: random walk of its rotation (rad/sqrt(s)); variance `1e-10 * 3.14159 / 180` = 1.745e-12 per s,
/// `imuBodyImuRotRandomWalkVarRad2PerSec`, `ImuNoiseModelParameters.h:110`. fast.cpp: 1.3e-6 (`CALE1RRW`, rounded).
pub const IMU_EXTR_ROT_WALK: f64 = 1.321108541255327e-6;
/// VI-BA: sigma of the prior that ties the body's angular rate at a frame to each IMU's gyro (rad/s), 10 deg/s,
/// `kMultiImuOmegaPriorStdRadSec`, `viba/common/Constants.h:19`. fast.cpp has no such variable: it takes the rate
/// from the second IMU's gyro.
pub const OMEGA_PRIOR_SIGMA: f64 = 0.17453292519943295;

// ---------------------------------------------------------------------------------------------------------------
// cameras

/// VI-BA: prior sigma of the projection parameters (focal lengths, principal point; pixels),
/// `kCamIntrinsicsProjectionParamsTurnonStd`, `interfaces/ark/camera_model/RandomWalkCov.cpp:32`.
/// fast.cpp: the same (`CALINP`).
pub const CAM_PROJECTION_PRIOR_SIGMA: f64 = 1.0;
/// VI-BA: prior sigma of every distortion parameter, `kCamIntrinsicsDistortionParamsTurnonStd`,
/// `interfaces/ark/camera_model/RandomWalkCov.cpp:33`. fast.cpp: the same (`CALIND`).
pub const CAM_DISTORTION_PRIOR_SIGMA: f64 = 1e-3;
/// VI-BA: prior sigma of the rolling-shutter readout time (s), `kCamIntrinsicsReadoutTimeTurnonStdSec`,
/// `interfaces/ark/camera_model/RandomWalkCov.cpp:34`. Not estimated by default; fast.cpp has no such parameter.
pub const CAM_READOUT_TIME_PRIOR_SIGMA: f64 = 0.01;
/// VI-BA: prior sigma of the per-camera time offset (s), `kCamIntrinsicsTimeOffsetTurnonStdSec`,
/// `interfaces/ark/camera_model/RandomWalkCov.cpp:35`. Not estimated by default; fast.cpp has no such parameter.
pub const CAM_TIME_OFFSET_PRIOR_SIGMA: f64 = 0.01;
/// VI-BA: random walk of the projection parameters (pixels/sqrt(s)); variance 1e-6 per s,
/// `kCamIntrinsicsProgRWVarPerSec`, `interfaces/ark/camera_model/RandomWalkCov.cpp:12`. fast.cpp: the same
/// (`CALINPRW`).
pub const CAM_PROJECTION_WALK: f64 = 1e-3;
/// VI-BA: random walk of the distortion parameters (per sqrt(s)); variance 1e-10 per s,
/// `kCamIntrinsicsDistRWVarPerSec`, `interfaces/ark/camera_model/RandomWalkCov.cpp:13`. fast.cpp: the same
/// (`CALINDRW`).
pub const CAM_DISTORTION_WALK: f64 = 1e-5;
/// VI-BA: random walk of the readout time and of the per-camera time offset (s/sqrt(s)); variance 1e-10 per s,
/// `kReadoutTimeRWVarSec2PerSec`, `interfaces/ark/camera_model/RandomWalkCov.cpp:14`.
pub const CAM_TIMING_WALK: f64 = 1e-5;

/// VI-BA: prior sigma of the position of a camera relative to the body IMU (m), 0.4 mm,
/// `kCamExtrinsicPosTurnonStdM`, `viba/single_session/FactoryCalibPriors.cpp:84`. fast.cpp: the same (`CALTR`).
pub const CAM_EXTR_POS_PRIOR_SIGMA: f64 = 4e-4;
/// VI-BA: prior sigma of the rotation of a camera relative to the body IMU (rad), 0.2 deg,
/// `kCamExtrinsicRotTurnonStdRad`, `viba/single_session/FactoryCalibPriors.cpp:85`. fast.cpp: 3.49e-3 (`CALROT`,
/// rounded); [`fast::CAM1_ROT_PRIOR_SIGMA`] for the camera on the body IMU's board where `CALROT1` is set.
pub const CAM_EXTR_ROT_PRIOR_SIGMA: f64 = 3.490658503988659e-3;
/// VI-BA: random walk of the position of a camera (m/sqrt(s)); variance `(1e-3 * pi / 180)^2` = 3.05e-10 per s,
/// the constant named `kCamExtrRWVarM2PerSec`, `interfaces/ark/extrinsics_model/RandomWalkCov.cpp:22`, applied to
/// the translation at `:26`. (The value has the form of an angle and the next one the form of a length: the two
/// look exchanged in VI-BA, but this is what it runs with.) fast.cpp: the same, 1.75e-5 (`CALTRRW`).
pub const CAM_EXTR_POS_WALK: f64 = 1.7453292519943296e-5;
/// VI-BA: random walk of the rotation of a camera (rad/sqrt(s)); variance 1e-11 per s, `kCamExtrRWVarRad2PerSec`,
/// `interfaces/ark/extrinsics_model/RandomWalkCov.cpp:21`, applied to the rotation at `:27`. fast.cpp: the same,
/// 3.16e-6 (`CALROTRW`).
pub const CAM_EXTR_ROT_WALK: f64 = 3.162277660168379e-6;

// ---------------------------------------------------------------------------------------------------------------
// others

/// VI-BA: magnitude of gravity (m/s^2), `kDefaultGravityMagnitude`, `viba/common/Constants.h:17`; the direction
/// is a variable, initially (0, 0, -1) (`viba/single_session/SingleSessionAdapter.cpp:145-146`).
/// fast.cpp: 9.81 by default with a fixed direction (`sliding.cpp:32`), [`fast::GRAVITY_LAMARIA`] in its LaMAria
/// runs.
pub const GRAVITY: f64 = 9.81;
/// VI-BA: Huber width of the reprojection residual (pixels, residuals whitened by the observation's own
/// information), `kReprojectionErrorHuberLossWidth`, `viba/common/Constants.h:21`; the inertial factors have no
/// robust loss (`:24`).
pub const REPROJECTION_HUBER_WIDTH: f64 = 1.0;
/// VI-BA: cutoff of the reprojection loss, `kReprojectionErrorHuberLossCutoff`, `viba/common/Constants.h:22`.
pub const REPROJECTION_HUBER_CUTOFF: f64 = 3.0;

/// The values of the C++ estimator (`fast.cpp` and its run scripts) that differ from VI-BA's.
pub mod fast {
    /// Accelerometer noise density written in the LaMAria tracks files (line `N`, from the `sensor.yaml` that
    /// `real/tools/lamaria_vrs.py:68-69` writes), m/s^2/sqrt(Hz); multiplied by `NA` at run time
    /// (`real/fast.cpp:4993`). `NA=3.282` gives VI-BA's value.
    pub const ACCEL_NOISE_DENSITY: f64 = 7.8448e-4;
    /// Gyro noise density written in the LaMAria tracks files, rad/s/sqrt(Hz); multiplied by `NG`
    /// (`real/fast.cpp:4993`). `NG=0.949` gives VI-BA's value.
    pub const GYRO_NOISE_DENSITY: f64 = 1.74533e-4;
    /// Initial sigma of the accelerometer bias (m/s^2), default of `BA0`, `real/fast.cpp:5134`.
    pub const ACCEL_BIAS_PRIOR_SIGMA: f64 = 0.1;
    /// Initial sigma of the gyro bias (rad/s), default of `BG0`, `real/fast.cpp:5136`; the LaMAria runs set 0.01
    /// (`real/run_lamaria.sh:11`).
    pub const GYRO_BIAS_PRIOR_SIGMA: f64 = 0.003;
    /// Accelerometer bias random walk (m/s^2/sqrt(s)), default of `BAW`, `sliding.cpp:51`, `real/fast.cpp:5138`.
    pub const ACCEL_BIAS_WALK: f64 = 0.002;
    /// Gyro bias random walk (rad/s/sqrt(s)), default of `BGW`, `sliding.cpp:51`, `real/fast.cpp:5139`.
    pub const GYRO_BIAS_WALK: f64 = 0.0002;
    /// Accelerometer bias random walk of the LaMAria runs, `real/run_lamaria.sh:11`.
    pub const ACCEL_BIAS_WALK_LAMARIA: f64 = 8.6e-4;
    /// Gyro bias random walk of the LaMAria runs, `real/run_lamaria.sh:11`.
    pub const GYRO_BIAS_WALK_LAMARIA: f64 = 2.2e-5;
    /// Prior sigma of the accelerometer bias of the second IMU (m/s^2), default of `CALBA1`, `real/fast.cpp:5243`.
    pub const ACCEL_BIAS_PRIOR_SIGMA_IMU1: f64 = 0.05;
    /// Prior sigma of the gyro scale where it gets its own (`CALGSC`; also given to VI-BA in the runs of
    /// `VIBA_RUN.md` as `--gyro-scale-std 3e-3`): the factory gyro scale of these glasses is 0.2-0.4 % off.
    /// Default of `CALGSC` is 0 = use the common scale sigma, `real/fast.cpp:5246`.
    pub const GYRO_SCALE_PRIOR_SIGMA_ARIA: f64 = 3e-3;
    /// Prior sigma of the rotation of camera 1 alone (rad) in the configurations `CALROT1=.3` (mrad) of
    /// `VIBA_RUN.md`; default 0 = the common rotation sigma, `real/fast.cpp:5245`.
    pub const CAM1_ROT_PRIOR_SIGMA: f64 = 0.3e-3;
    /// Magnitude of gravity of the LaMAria runs (m/s^2), `real/run_lamaria.sh:11`.
    pub const GRAVITY_LAMARIA: f64 = 9.806;
    /// Prior sigmas of the warm-up amplitudes of the accelerometer (m/s^2) and gyro (rad/s) biases, blocks `wa`,
    /// `wg` (`real/fast.cpp:190`): a model term VI-BA does not have, and neither has this crate.
    pub const WARMUP_PRIOR_SIGMA: (f64, f64) = (0.03, 3e-3);
}

// ---------------------------------------------------------------------------------------------------------------
// per-parameter vectors

/// VI-BA's noise of an IMU in the form the propagation takes; `left`: imu-left, otherwise imu-right.
pub fn imu_noise(left: bool) -> ImuNoise {
    ImuNoise {
        sigma_a: if left { ACCEL_NOISE_DENSITY_LEFT } else { ACCEL_NOISE_DENSITY_RIGHT },
        sigma_g: if left { GYRO_NOISE_DENSITY_LEFT } else { GYRO_NOISE_DENSITY_RIGHT },
        ba_walk: ACCEL_BIAS_WALK,
        bg_walk: GYRO_BIAS_WALK,
    }
}

fn imu_calib_vector(scale_g: f64, scale_a: f64, no_g: f64, no_a: f64, td: f64, ta: f64) -> [f64; NUM_CALIB] {
    let mut v = [0.0; NUM_CALIB];
    v[GYRO_SCALE..GYRO_SCALE + 3].fill(scale_g);
    v[ACCEL_SCALE..ACCEL_SCALE + 3].fill(scale_a);
    v[GYRO_NONORTH..GYRO_NONORTH + 6].fill(no_g);
    v[ACCEL_NONORTH..ACCEL_NONORTH + 3].fill(no_a);
    v[TD_REF_IMU] = td;
    v[TD_GYRO_ACCEL] = ta;
    v
}

/// VI-BA's prior sigma of every entry of the IMU calibration error state (`imuCalibTurnonStdDev`,
/// `interfaces/ark/imu_model/RandomWalkCov.cpp:54-85`), before [`PRIOR_INFLATE`].
pub fn imu_calib_prior_sigma() -> [f64; NUM_CALIB] {
    imu_calib_vector(
        GYRO_SCALE_PRIOR_SIGMA,
        ACCEL_SCALE_PRIOR_SIGMA,
        GYRO_NONORTH_PRIOR_SIGMA,
        ACCEL_NONORTH_PRIOR_SIGMA,
        TD_REF_IMU_PRIOR_SIGMA,
        TD_GYRO_ACCEL_PRIOR_SIGMA,
    )
}

/// VI-BA's random walk of every entry of the IMU calibration error state, per sqrt(s) (`imuCalibRandomWalkCov`,
/// `interfaces/ark/imu_model/RandomWalkCov.cpp:12-52`).
pub fn imu_calib_walk() -> [f64; NUM_CALIB] {
    imu_calib_vector(
        GYRO_SCALE_WALK,
        ACCEL_SCALE_WALK,
        GYRO_NONORTH_WALK,
        ACCEL_NONORTH_WALK,
        TD_REF_IMU_WALK,
        TD_GYRO_ACCEL_WALK,
    )
}

/// VI-BA's prior sigma of every intrinsic parameter of a camera: projection parameters first, then distortion
/// (`cameraModelTurnOnStdDev`, `interfaces/ark/camera_model/RandomWalkCov.cpp:37-56`), before [`PRIOR_INFLATE`].
pub fn camera_prior_sigma(camera: &Camera) -> Vec<f64> {
    let np = camera.model().num_projection_params();
    (0..camera.num_params()).map(|i| if i < np { CAM_PROJECTION_PRIOR_SIGMA } else { CAM_DISTORTION_PRIOR_SIGMA }).collect()
}

/// VI-BA's random walk of every intrinsic parameter of a camera, per sqrt(s) (`cameraModelRandomWalkCov`,
/// `interfaces/ark/camera_model/RandomWalkCov.cpp:16-29`).
pub fn camera_walk(camera: &Camera) -> Vec<f64> {
    let np = camera.model().num_projection_params();
    (0..camera.num_params()).map(|i| if i < np { CAM_PROJECTION_WALK } else { CAM_DISTORTION_WALK }).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64) {
        assert!((a - b).abs() <= 1e-12 * b.abs(), "{a} vs {b}");
    }

    /// The square roots and unit conversions written as literals above, against VI-BA's own expressions.
    #[test]
    #[allow(clippy::approx_constant)] // 3.14159 is what VI-BA writes
    fn derived_values() {
        close(ACCEL_NOISE_DENSITY_RIGHT, (ACCEL_SAMPLE_VAR_RIGHT / IMU_RIGHT_RATE).sqrt());
        close(ACCEL_NOISE_DENSITY_LEFT, (ACCEL_SAMPLE_VAR_LEFT / IMU_LEFT_RATE).sqrt());
        close(GYRO_NOISE_DENSITY_RIGHT, (GYRO_SAMPLE_VAR / IMU_RIGHT_RATE).sqrt());
        close(GYRO_NOISE_DENSITY_LEFT, (GYRO_SAMPLE_VAR / IMU_LEFT_RATE).sqrt());
        close(GYRO_BIAS_PRIOR_SIGMA, 0.5 * 3.14159 / 180.0);
        close(ACCEL_NONORTH_PRIOR_SIGMA, 0.2 * 3.14159 / 180.0);
        close(GYRO_NONORTH_PRIOR_SIGMA, 0.2 * 3.14159 / 180.0);
        close(IMU_EXTR_ROT_PRIOR_SIGMA, 0.2 * 3.14159 / 180.0);
        close(IMU_EXTR_ROT_WALK * IMU_EXTR_ROT_WALK, 1e-10 * 3.14159 / 180.0);
        close(OMEGA_PRIOR_SIGMA, 10.0 * std::f64::consts::PI / 180.0);
        close(CAM_EXTR_ROT_PRIOR_SIGMA, 0.2 * std::f64::consts::PI / 180.0);
        close(CAM_EXTR_POS_WALK, 1e-3 * std::f64::consts::PI / 180.0);
        close(CAM_EXTR_ROT_WALK * CAM_EXTR_ROT_WALK, 1e-11);
        for (walk, var) in [
            (ACCEL_BIAS_WALK, 1e-8),
            (GYRO_BIAS_WALK, 1e-10),
            (ACCEL_SCALE_WALK, 1e-10),
            (GYRO_SCALE_WALK, 1e-10),
            (ACCEL_NONORTH_WALK, 1e-12),
            (GYRO_NONORTH_WALK, 1e-12),
            (TD_GYRO_ACCEL_WALK, 1e-10),
            (TD_REF_IMU_WALK, 1e-10),
            (IMU_EXTR_POS_WALK, 1e-10),
            (CAM_PROJECTION_WALK, 1e-6),
            (CAM_DISTORTION_WALK, 1e-10),
            (CAM_TIMING_WALK, 1e-10),
        ] {
            close(walk * walk, var);
        }
    }
}
