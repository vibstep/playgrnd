//! Inertial model: the IMU calibration model of the bundle adjuster VI-BA and a propagation between two image
//! times that carries Jacobians by the previous state, the biases and every calibration parameter.
//!
//! # Measurement model (VI-BA `lib/motion/imu_types/ImuMeasurementModelParameters.h`, `getCompensatedImuMeasurement`)
//!
//! ```text
//! w = Ng^-1 diag(1 / sg) w_raw - bg        a = Na^-1 diag(1 / sa) a_raw - ba
//! ```
//!
//! `S = diag(s) N` is the matrix that distorts a true signal into the measured one (Aria's rectification matrix,
//! raw = S true + ..). `s` are the scales of the three axes, `N` has unit rows: its off-diagonal entries are the
//! sines of the misalignment angles and its diagonal follows from them. The accelerometer's `N` is upper
//! triangular (three free entries: the accelerometer axes define the body frame), the gyro's is general (six free
//! entries: it carries the rotation of the gyro against the accelerometer). The biases are subtracted after the
//! matrix, in the rectified frame (rad/s, m/s^2). VI-BA has no g-sensitivity term and no IMU-to-body transform for
//! the first IMU: the body frame is that IMU.
//!
//! # Time offsets (same header, `dtReferenceGyroSec`, `dtReferenceAccelSec`)
//!
//! A sample stamped `t` on the IMU clock describes the motion at `t - dt` on the reference clock, the one of the
//! image timestamps: `dt_ref_gyro` for the gyro and `dt_ref_accel` for the accelerometer. The state at image time
//! `t` is therefore propagated with the gyro signal over `[t0 + dt_ref_gyro, t1 + dt_ref_gyro]` and the accelerometer
//! signal over `[t0 + dt_ref_accel, t1 + dt_ref_accel]` of the sample stamps. The two estimated offsets are
//! `td = dt_ref_gyro` (VI-BA "referenceImuTimeOffset": moves both signals) and `ta = dt_ref_accel - dt_ref_gyro`
//! (VI-BA "gyroAccelTimeOffset": moves the accelerometer only).
//!
//! # Calibration error state ([`CalibVector`], 17 entries)
//!
//! VI-BA's error state (`ImuCalibrationJacobianIndices`, 23 entries) starts with the gyro bias and the accelerometer
//! bias; here the biases are part of the navigation state, and the remaining 17 keep VI-BA's order and meaning:
//!
//! | index | block | increment of |
//! |---|---|---|
//! | 0..3 | [`GYRO_SCALE`] | `1 / sg` (the inverse scale, as VI-BA's `boxPlus`) |
//! | 3..6 | [`ACCEL_SCALE`] | `1 / sa` |
//! | 6..12 | [`GYRO_NONORTH`] | `Ng` entries (0,1), (0,2), (1,0), (1,2), (2,0), (2,1) |
//! | 12..15 | [`ACCEL_NONORTH`] | `Na` entries (0,1), (0,2), (1,2) |
//! | 15 | [`TD_REF_IMU`] | `td`: added to `dt_ref_gyro` and `dt_ref_accel` |
//! | 16 | [`TD_GYRO_ACCEL`] | `ta`: added to `dt_ref_accel` |
//!
//! # Propagation
//!
//! VI-BA pre-integrates with a zero-order hold of the samples and a closed-form step; the estimator integrates with
//! the midpoint rule on the linearly interpolated signal (`predict` of `sliding.cpp` on the segments its converter
//! cuts). The propagation here is the estimator's, so that it reduces to `predict` exactly when the calibration is
//! the identity; the calibration model, its parametrization and the meaning of the time offsets are VI-BA's.
//!
//! Navigation state and its error (as `sliding.cpp`): `p` (world), `R` (world from body), `v` (world), `ba`, `bg`;
//! error `(dp, dtheta, dv, dba, dbg)`, 15 entries, with `R <- R exp(dtheta)` and the rest additive.

use crate::so3;
use nalgebra::{DMatrix, Matrix3, SMatrix, SVector, Vector3};

/// Number of calibration parameters of an IMU besides its biases.
pub const NUM_CALIB: usize = 17;
/// First index of the gyro scale block (3): increments of `1 / sg`.
pub const GYRO_SCALE: usize = 0;
/// First index of the accelerometer scale block (3): increments of `1 / sa`.
pub const ACCEL_SCALE: usize = 3;
/// First index of the gyro non-orthogonality block (6): entries (0,1), (0,2), (1,0), (1,2), (2,0), (2,1) of `Ng`.
pub const GYRO_NONORTH: usize = 6;
/// First index of the accelerometer non-orthogonality block (3): entries (0,1), (0,2), (1,2) of `Na`.
pub const ACCEL_NONORTH: usize = 12;
/// Index of the reference-to-IMU time offset `td` (s).
pub const TD_REF_IMU: usize = 15;
/// Index of the gyro-to-accelerometer time offset `ta` (s).
pub const TD_GYRO_ACCEL: usize = 16;

/// (row, column) of the free entries of the gyro non-orthogonality matrix, in parameter order.
pub const GYRO_NONORTH_RC: [(usize, usize); 6] = [(0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)];
/// (row, column) of the free entries of the accelerometer non-orthogonality matrix, in parameter order.
pub const ACCEL_NONORTH_RC: [(usize, usize); 3] = [(0, 1), (0, 2), (1, 2)];

/// Calibration error state / increment (see the module table).
pub type CalibVector = SVector<f64, NUM_CALIB>;
/// Error of a navigation state: `(dp, dtheta, dv, dba, dbg)`.
pub type NavError = SVector<f64, 15>;
/// 15 x 15 matrix on the navigation error.
pub type NavMatrix = SMatrix<f64, 15, 15>;
/// Jacobian of the predicted navigation error by the calibration error state.
pub type CalibJacobian = SMatrix<f64, 15, NUM_CALIB>;

/// What can go wrong in this module.
#[derive(Clone, Debug, PartialEq)]
pub enum ImuError {
    /// The samples do not cover the interval (in sample-stamp time) that the propagation needs.
    NotCovered { needed_from: f64, needed_to: f64 },
    /// The samples are not strictly increasing in time.
    Unsorted,
    /// A rectification matrix cannot be written as `diag(s) N` with the structure of the model (accelerometer not
    /// upper triangular, or a zero row).
    BadMatrix,
}

impl std::fmt::Display for ImuError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            ImuError::NotCovered { needed_from, needed_to } => {
                write!(f, "IMU samples do not cover [{needed_from}, {needed_to}] s")
            }
            ImuError::Unsorted => write!(f, "IMU samples are not strictly increasing in time"),
            ImuError::BadMatrix => write!(f, "rectification matrix outside the model (diag(s) N, accelerometer upper triangular)"),
        }
    }
}

impl std::error::Error for ImuError {}

// ---------------------------------------------------------------------------------------------------------------
// navigation state

/// Navigation state of the estimator (`Nav` of `sliding.cpp`).
#[derive(Clone, Debug, PartialEq)]
pub struct NavState {
    /// Position of the body (IMU) in the world (m).
    pub p: Vector3<f64>,
    /// Rotation world from body.
    pub r: Matrix3<f64>,
    /// Velocity in the world (m/s).
    pub v: Vector3<f64>,
    /// Accelerometer bias (m/s^2).
    pub ba: Vector3<f64>,
    /// Gyro bias (rad/s).
    pub bg: Vector3<f64>,
}

impl NavState {
    /// State at the origin, at rest, with zero biases.
    pub fn identity() -> NavState {
        NavState {
            p: Vector3::zeros(),
            r: Matrix3::identity(),
            v: Vector3::zeros(),
            ba: Vector3::zeros(),
            bg: Vector3::zeros(),
        }
    }

    /// `x [+] d` (`boxplus` of `sliding.cpp`).
    pub fn boxplus(&self, d: &NavError) -> NavState {
        NavState {
            p: self.p + d.fixed_rows::<3>(0),
            r: self.r * so3::exp(&d.fixed_rows::<3>(3).into_owned()),
            v: self.v + d.fixed_rows::<3>(6),
            ba: self.ba + d.fixed_rows::<3>(9),
            bg: self.bg + d.fixed_rows::<3>(12),
        }
    }

    /// `self [-] other`: the error `d` with `other [+] d = self` (`boxminus(a, b)` of `sliding.cpp`).
    pub fn boxminus(&self, other: &NavState) -> NavError {
        let mut d = NavError::zeros();
        d.fixed_rows_mut::<3>(0).copy_from(&(self.p - other.p));
        d.fixed_rows_mut::<3>(3).copy_from(&so3::log(&(other.r.transpose() * self.r)));
        d.fixed_rows_mut::<3>(6).copy_from(&(self.v - other.v));
        d.fixed_rows_mut::<3>(9).copy_from(&(self.ba - other.ba));
        d.fixed_rows_mut::<3>(12).copy_from(&(self.bg - other.bg));
        d
    }
}

// ---------------------------------------------------------------------------------------------------------------
// calibration

/// Calibration of one IMU besides its biases (VI-BA `ImuMeasurementModelParameters`).
#[derive(Clone, Debug, PartialEq)]
pub struct ImuCalibration {
    /// Scale of each gyro axis, true to measured.
    pub gyro_scale: Vector3<f64>,
    /// Scale of each accelerometer axis, true to measured.
    pub accel_scale: Vector3<f64>,
    /// Gyro non-orthogonality, unit rows.
    pub gyro_nonorth: Matrix3<f64>,
    /// Accelerometer non-orthogonality, unit rows, upper triangular.
    pub accel_nonorth: Matrix3<f64>,
    /// A gyro sample stamped `t` describes the reference time `t - dt_ref_gyro` (s).
    pub dt_ref_gyro: f64,
    /// An accelerometer sample stamped `t` describes the reference time `t - dt_ref_accel` (s).
    pub dt_ref_accel: f64,
}

impl Default for ImuCalibration {
    fn default() -> Self {
        ImuCalibration::identity()
    }
}

impl ImuCalibration {
    /// Unit scales, orthogonal axes, zero time offsets: samples that are already rectified and aligned.
    pub fn identity() -> ImuCalibration {
        ImuCalibration {
            gyro_scale: Vector3::repeat(1.0),
            accel_scale: Vector3::repeat(1.0),
            gyro_nonorth: Matrix3::identity(),
            accel_nonorth: Matrix3::identity(),
            dt_ref_gyro: 0.0,
            dt_ref_accel: 0.0,
        }
    }

    /// From the rectification matrices and time offsets of a factory calibration (raw = M rectified + bias; Aria
    /// `LinearRectificationModel3d`), as VI-BA's `setScaleMatrices`: the scale of an axis is the norm of its row.
    /// The accelerometer matrix must be upper triangular.
    ///
    /// The factory biases are in the raw frame (`raw = M rectified + b`), VI-BA's in the rectified one
    /// (`rectified = M^-1 raw - b`): the equivalent bias of this model is `M^-1 b_factory`. (VI-BA starts its bias
    /// state at `b_factory` itself and lets the optimization move it.)
    pub fn from_rectification(
        gyro_matrix: &Matrix3<f64>,
        accel_matrix: &Matrix3<f64>,
        dt_ref_gyro: f64,
        dt_ref_accel: f64,
    ) -> Result<ImuCalibration, ImuError> {
        let mut c = ImuCalibration::identity();
        for i in 0..3 {
            let (ng, na) = (gyro_matrix.row(i).norm(), accel_matrix.row(i).norm());
            if !(ng > 0.0 && na > 0.0) {
                return Err(ImuError::BadMatrix);
            }
            c.gyro_scale[i] = ng;
            c.accel_scale[i] = na;
            c.gyro_nonorth.set_row(i, &(gyro_matrix.row(i) / ng));
            c.accel_nonorth.set_row(i, &(accel_matrix.row(i) / na));
        }
        let an = &c.accel_nonorth;
        if an[(1, 0)].abs() > 1e-14 || an[(2, 0)].abs() > 1e-14 || an[(2, 1)].abs() > 1e-14 {
            return Err(ImuError::BadMatrix);
        }
        c.dt_ref_gyro = dt_ref_gyro;
        c.dt_ref_accel = dt_ref_accel;
        Ok(c)
    }

    /// `diag(gyro_scale) gyro_nonorth`: true rate to measured rate.
    pub fn gyro_matrix(&self) -> Matrix3<f64> {
        Matrix3::from_diagonal(&self.gyro_scale) * self.gyro_nonorth
    }

    /// `diag(accel_scale) accel_nonorth`: true specific force to measured.
    pub fn accel_matrix(&self) -> Matrix3<f64> {
        Matrix3::from_diagonal(&self.accel_scale) * self.accel_nonorth
    }

    /// `td`, the reference-to-IMU time offset (= `dt_ref_gyro`).
    pub fn td(&self) -> f64 {
        self.dt_ref_gyro
    }

    /// `ta`, the gyro-to-accelerometer time offset (= `dt_ref_accel - dt_ref_gyro`).
    pub fn ta(&self) -> f64 {
        self.dt_ref_accel - self.dt_ref_gyro
    }

    /// Compensated signals without the biases: `(Ng^-1 diag(1/sg) gyro_raw, Na^-1 diag(1/sa) accel_raw)`.
    pub fn compensate(&self, gyro_raw: &Vector3<f64>, accel_raw: &Vector3<f64>) -> (Vector3<f64>, Vector3<f64>) {
        let k = Comp::new(self);
        (k.ng_inv * k.sg_inv.component_mul(gyro_raw), k.na_inv * k.sa_inv.component_mul(accel_raw))
    }

    /// [`ImuCalibration::compensate`] with the Jacobian of both signals by the scale and non-orthogonality
    /// parameters (analytic, VI-BA `getCompensatedImuMeasurementAndJac`).
    pub fn compensate_with_jacobian(
        &self,
        gyro_raw: &Vector3<f64>,
        accel_raw: &Vector3<f64>,
    ) -> (Vector3<f64>, Vector3<f64>, CompensationJacobian) {
        let k = Comp::new(self);
        let wc = k.ng_inv * k.sg_inv.component_mul(gyro_raw);
        let ac = k.na_inv * k.sa_inv.component_mul(accel_raw);
        let j = k.jacobian(self, gyro_raw, accel_raw, &wc, &ac);
        (wc, ac, j)
    }

    /// Applies an increment of the error state (VI-BA `boxPlus`): the inverse scales and the off-diagonal entries of
    /// the non-orthogonality matrices are incremented, the diagonals recomputed for unit rows, `td` moves both time
    /// offsets and `ta` the accelerometer's.
    pub fn box_plus(&mut self, d: &CalibVector) {
        for i in 0..3 {
            self.gyro_scale[i] = 1.0 / (1.0 / self.gyro_scale[i] + d[GYRO_SCALE + i]);
            self.accel_scale[i] = 1.0 / (1.0 / self.accel_scale[i] + d[ACCEL_SCALE + i]);
        }
        for (i, &(r, c)) in GYRO_NONORTH_RC.iter().enumerate() {
            self.gyro_nonorth[(r, c)] += d[GYRO_NONORTH + i];
        }
        for (i, &(r, c)) in ACCEL_NONORTH_RC.iter().enumerate() {
            self.accel_nonorth[(r, c)] += d[ACCEL_NONORTH + i];
        }
        self.normalize();
        self.dt_ref_gyro += d[TD_REF_IMU];
        self.dt_ref_accel += d[TD_REF_IMU] + d[TD_GYRO_ACCEL];
    }

    /// The increment that takes `reference` to `self` (VI-BA `boxMinus`).
    pub fn box_minus(&self, reference: &ImuCalibration) -> CalibVector {
        let mut d = CalibVector::zeros();
        for i in 0..3 {
            d[GYRO_SCALE + i] = 1.0 / self.gyro_scale[i] - 1.0 / reference.gyro_scale[i];
            d[ACCEL_SCALE + i] = 1.0 / self.accel_scale[i] - 1.0 / reference.accel_scale[i];
        }
        for (i, &(r, c)) in GYRO_NONORTH_RC.iter().enumerate() {
            d[GYRO_NONORTH + i] = self.gyro_nonorth[(r, c)] - reference.gyro_nonorth[(r, c)];
        }
        for (i, &(r, c)) in ACCEL_NONORTH_RC.iter().enumerate() {
            d[ACCEL_NONORTH + i] = self.accel_nonorth[(r, c)] - reference.accel_nonorth[(r, c)];
        }
        d[TD_REF_IMU] = self.dt_ref_gyro - reference.dt_ref_gyro;
        d[TD_GYRO_ACCEL] = self.ta() - reference.ta();
        d
    }

    /// Recomputes the diagonals of the non-orthogonality matrices from their off-diagonal entries (unit rows) and
    /// clears the lower triangle of the accelerometer's (VI-BA `normalizeImuParams`).
    pub fn normalize(&mut self) {
        let g = &mut self.gyro_nonorth;
        for r in 0..3 {
            let s2: f64 = (0..3).filter(|&c| c != r).map(|c| g[(r, c)] * g[(r, c)]).sum();
            g[(r, r)] = (1.0 - s2).sqrt();
        }
        let a = &mut self.accel_nonorth;
        a[(1, 0)] = 0.0;
        a[(2, 0)] = 0.0;
        a[(2, 1)] = 0.0;
        a[(0, 0)] = (1.0 - a[(0, 1)] * a[(0, 1)] - a[(0, 2)] * a[(0, 2)]).sqrt();
        a[(1, 1)] = (1.0 - a[(1, 2)] * a[(1, 2)]).sqrt();
        a[(2, 2)] = 1.0;
    }
}

/// Jacobian of the compensated signals, rows (gyro, accelerometer), by the first 15 entries of the calibration
/// error state (scales and non-orthogonality; the time offsets do not act on a single sample).
pub type CompensationJacobian = SMatrix<f64, 6, 15>;

/// Inverses used by the compensation.
struct Comp {
    ng_inv: Matrix3<f64>,
    na_inv: Matrix3<f64>,
    sg_inv: Vector3<f64>,
    sa_inv: Vector3<f64>,
}

impl Comp {
    fn new(c: &ImuCalibration) -> Comp {
        // an identity matrix is kept exact (no inversion round-off), so that the identity calibration leaves the
        // samples bit for bit as they are
        let inv = |m: &Matrix3<f64>| {
            if *m == Matrix3::identity() {
                Matrix3::identity()
            } else {
                m.try_inverse().expect("singular non-orthogonality matrix")
            }
        };
        Comp {
            ng_inv: inv(&c.gyro_nonorth),
            na_inv: inv(&c.accel_nonorth),
            sg_inv: c.gyro_scale.map(|s| 1.0 / s),
            sa_inv: c.accel_scale.map(|s| 1.0 / s),
        }
    }

    /// Derivatives of the compensated signals `wc`, `ac` of the raw `gyro`, `accel` (VI-BA
    /// `getCompensatedImuMeasurementAndJac`).
    fn jacobian(
        &self,
        c: &ImuCalibration,
        gyro: &Vector3<f64>,
        accel: &Vector3<f64>,
        wc: &Vector3<f64>,
        ac: &Vector3<f64>,
    ) -> CompensationJacobian {
        let mut j = CompensationJacobian::zeros();
        // scales: d (N^-1 diag(1/s) raw) / d (1/s_j) = N^-1 e_j raw_j
        for i in 0..3 {
            j.fixed_view_mut::<3, 1>(0, GYRO_SCALE + i).copy_from(&(self.ng_inv.column(i) * gyro[i]));
            j.fixed_view_mut::<3, 1>(3, ACCEL_SCALE + i).copy_from(&(self.na_inv.column(i) * accel[i]));
        }
        // non-orthogonality: d N^-1 = -N^-1 dN N^-1, and dN(r,r) = -N(r,c) / N(r,r) dN(r,c) (unit rows)
        for (i, &(r, col)) in GYRO_NONORTH_RC.iter().enumerate() {
            let n = &c.gyro_nonorth;
            let d = -self.ng_inv.column(r) * (wc[col] - wc[r] * n[(r, col)] / n[(r, r)]);
            j.fixed_view_mut::<3, 1>(0, GYRO_NONORTH + i).copy_from(&d);
        }
        for (i, &(r, col)) in ACCEL_NONORTH_RC.iter().enumerate() {
            let n = &c.accel_nonorth;
            let d = -self.na_inv.column(r) * (ac[col] - ac[r] * n[(r, col)] / n[(r, r)]);
            j.fixed_view_mut::<3, 1>(3, ACCEL_NONORTH + i).copy_from(&d);
        }
        j
    }
}

/// Which calibration parameters are estimated: one flag per entry of [`CalibVector`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CalibMask(pub [bool; NUM_CALIB]);

impl CalibMask {
    /// Nothing estimated.
    pub fn none() -> CalibMask {
        CalibMask([false; NUM_CALIB])
    }

    /// Everything estimated (VI-BA's default, `kDefaultImuCalibEstimationOptions`).
    pub fn all() -> CalibMask {
        CalibMask([true; NUM_CALIB])
    }

    /// By block, as VI-BA's `ImuCalibrationOptions` (the two bias options have no counterpart here).
    pub fn from_blocks(gyro_scale: bool, accel_scale: bool, gyro_nonorth: bool, accel_nonorth: bool, td: bool, ta: bool) -> CalibMask {
        let mut m = [false; NUM_CALIB];
        m[GYRO_SCALE..GYRO_SCALE + 3].fill(gyro_scale);
        m[ACCEL_SCALE..ACCEL_SCALE + 3].fill(accel_scale);
        m[GYRO_NONORTH..GYRO_NONORTH + 6].fill(gyro_nonorth);
        m[ACCEL_NONORTH..ACCEL_NONORTH + 3].fill(accel_nonorth);
        m[TD_REF_IMU] = td;
        m[TD_GYRO_ACCEL] = ta;
        CalibMask(m)
    }

    /// Number of estimated parameters.
    pub fn count(&self) -> usize {
        self.0.iter().filter(|&&b| b).count()
    }

    /// Indices of the estimated parameters, increasing.
    pub fn indices(&self) -> Vec<usize> {
        (0..NUM_CALIB).filter(|&i| self.0[i]).collect()
    }

    /// The columns of a calibration Jacobian (any number of rows, [`NUM_CALIB`] columns) that belong to estimated
    /// parameters.
    pub fn reduce<const R: usize>(&self, jac: &SMatrix<f64, R, NUM_CALIB>) -> DMatrix<f64> {
        let idx = self.indices();
        let mut out = DMatrix::zeros(R, idx.len());
        for (c, &i) in idx.iter().enumerate() {
            out.set_column(c, &jac.column(i));
        }
        out
    }

    /// Spreads an increment over the estimated parameters into a full [`CalibVector`] (zeros elsewhere).
    pub fn expand(&self, delta: &[f64]) -> CalibVector {
        let idx = self.indices();
        assert_eq!(delta.len(), idx.len(), "one increment per estimated parameter");
        let mut d = CalibVector::zeros();
        for (c, &i) in idx.iter().enumerate() {
            d[i] = delta[c];
        }
        d
    }
}

// ---------------------------------------------------------------------------------------------------------------
// samples and segments

/// A raw IMU sample: gyro and accelerometer share the stamp (Aria; VI-BA `ImuMeasurement`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ImuSample {
    /// Stamp on the IMU clock (s). Keep the values small (subtract a common origin from epoch times): double
    /// precision resolves 2e-7 s at 1e9 s.
    pub t: f64,
    /// Measured rate (rad/s), before the calibration is applied.
    pub gyro: Vector3<f64>,
    /// Measured specific force (m/s^2), before the calibration is applied.
    pub accel: Vector3<f64>,
}

/// One integration step: the raw signals at the middle of a time interval, with their sensitivities to the two
/// time offsets. Produced by [`slice_samples`]; [`ImuSegment::new`] wraps a segment cut elsewhere (the estimator's
/// tracks file).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ImuSegment {
    /// Length of the step (s).
    pub dt: f64,
    /// Raw gyro signal at the middle of the step.
    pub gyro: Vector3<f64>,
    /// Raw accelerometer signal at the middle of the step.
    pub accel: Vector3<f64>,
    /// d `dt` / d `td`.
    pub dt_d_td: f64,
    /// d `gyro` / d `td`.
    pub gyro_d_td: Vector3<f64>,
    /// d `accel` / d `td`.
    pub accel_d_td: Vector3<f64>,
    /// d `accel` / d `ta`.
    pub accel_d_ta: Vector3<f64>,
}

impl ImuSegment {
    /// A segment whose dependence on the time offsets is not known (zero sensitivities): the time-offset columns
    /// of the propagation Jacobian then are zero.
    pub fn new(dt: f64, gyro: Vector3<f64>, accel: Vector3<f64>) -> ImuSegment {
        ImuSegment {
            dt,
            gyro,
            accel,
            dt_d_td: 0.0,
            gyro_d_td: Vector3::zeros(),
            accel_d_td: Vector3::zeros(),
            accel_d_ta: Vector3::zeros(),
        }
    }
}

/// Number of samples with `t <= x` (`right`) or `t < x` (`!right`).
fn count_below(s: &[ImuSample], x: f64, right: bool) -> usize {
    s.partition_point(|m| if right { m.t <= x } else { m.t < x })
}

/// Cuts the raw samples into the integration steps between the image times `t0` and `t1` (reference clock) for
/// the time offsets `td`, `ta`.
///
/// With zero offsets this is what the estimator's converter (`klt_frontend.py`) writes into the tracks file: one
/// step per interval between consecutive samples, clipped to `[t0, t1]`, with the linearly interpolated signal at
/// its middle. With offsets, the steps are the intervals between consecutive sample stamps clipped to
/// `[t0 + td, t1 + td]`, the gyro is interpolated at the middle `m` of each and the accelerometer at `m + ta`.
/// The sensitivities are the exact derivatives of these quantities (the interpolation is piecewise linear: they
/// jump when an interpolation point crosses a sample). As in the converter, a step shorter than 1 ns is dropped.
///
/// The samples must be strictly increasing in time (the whole slice is searched by bisection; only the part that
/// is used is checked) and cover `[t0 + td, t1 + td]` and the accelerometer's interpolation points.
pub fn slice_samples(samples: &[ImuSample], t0: f64, t1: f64, td: f64, ta: f64) -> Result<Vec<ImuSegment>, ImuError> {
    let (a, b) = (t0 + td, t1 + td);
    let not_covered = ImuError::NotCovered { needed_from: a.min(a + ta), needed_to: b.max(b + ta) };
    if a.is_nan() || b.is_nan() {
        return Err(not_covered);
    }
    if b <= a {
        return Ok(Vec::new()); // an empty interval: no step
    }
    let n = samples.len();
    let j0 = count_below(samples, a, true); // one past the last sample at or before the start
    let j1 = count_below(samples, b, false); // the first sample at or after the end (j1 >= j0 since b > a)
    if j0 == 0 || j1 >= n {
        return Err(not_covered);
    }
    if samples[j0 - 1..=j1].windows(2).any(|w| w[1].t.is_nan() || w[0].t.is_nan() || w[1].t <= w[0].t) {
        return Err(ImuError::Unsorted);
    }
    let mut out = Vec::with_capacity(j1 + 1 - j0);
    let mut ka = j0 - 1; // accelerometer interval, moved along with the steps
    for j in j0 - 1..j1 {
        let (sj, sn) = (&samples[j], &samples[j + 1]);
        let (lo, hi) = (sj.t.max(a), sn.t.min(b));
        if hi - lo <= 1e-9 {
            continue;
        }
        let mid = 0.5 * (lo + hi);
        let span = sn.t - sj.t;
        let wa = (mid - sj.t) / span;
        let gyro = (1.0 - wa) * sj.gyro + wa * sn.gyro;
        // the accelerometer at mid + ta, in the interval [t_k, t_k+1) that contains it
        let s = mid + ta;
        while ka > 0 && samples[ka].t > s {
            ka -= 1;
        }
        while ka + 2 < n && samples[ka + 1].t <= s {
            ka += 1;
        }
        let (ak, an) = (&samples[ka], &samples[ka + 1]);
        if s < ak.t || s > an.t {
            return Err(not_covered);
        }
        let aspan = an.t - ak.t;
        let wb = (s - ak.t) / aspan;
        let accel = (1.0 - wb) * ak.accel + wb * an.accel;
        // an end of the step moves with td when it is an end of the window (the first step's start, the last
        // step's end), not when it is a sample stamp inside the window
        let da = if a >= sj.t { 1.0 } else { 0.0 };
        let db = if b <= sn.t { 1.0 } else { 0.0 };
        let dmid = 0.5 * (da + db);
        let accel_rate = (an.accel - ak.accel) / aspan;
        out.push(ImuSegment {
            dt: hi - lo,
            gyro,
            accel,
            dt_d_td: db - da,
            gyro_d_td: (sn.gyro - sj.gyro) / span * dmid,
            accel_d_td: accel_rate * dmid,
            accel_d_ta: accel_rate,
        });
    }
    Ok(out)
}

/// Compensated gyro rate (bias removed) at the reference time `t`: the body rate at a frame, as the second-IMU
/// factor needs it (VI-BA takes `omegaAtEnd` of the pre-integration for the same purpose).
pub fn rate_at(samples: &[ImuSample], t: f64, calib: &ImuCalibration, bg: &Vector3<f64>) -> Result<Vector3<f64>, ImuError> {
    let s = t + calib.dt_ref_gyro;
    let k = count_below(samples, s, true);
    if k == 0 || k >= samples.len() {
        return Err(ImuError::NotCovered { needed_from: s, needed_to: s });
    }
    let (p, q) = (&samples[k - 1], &samples[k]);
    let w = (s - p.t) / (q.t - p.t);
    let raw = (1.0 - w) * p.gyro + w * q.gyro;
    Ok(calib.compensate(&raw, &Vector3::zeros()).0 - bg)
}

// ---------------------------------------------------------------------------------------------------------------
// propagation

/// Noise of an IMU as continuous densities (what `predict` of `sliding.cpp` takes).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ImuNoise {
    /// Accelerometer noise density (m/s^2/sqrt(Hz)), on the raw samples.
    pub sigma_a: f64,
    /// Gyro noise density (rad/s/sqrt(Hz)), on the raw samples.
    pub sigma_g: f64,
    /// Accelerometer bias random walk (m/s^2/sqrt(s)).
    pub ba_walk: f64,
    /// Gyro bias random walk (rad/s/sqrt(s)).
    pub bg_walk: f64,
}

/// Options of [`propagate`].
#[derive(Clone, Debug, PartialEq)]
pub struct PropagationOptions {
    /// Gravity in the world frame (m/s^2); the estimator's `GRAV`, default (0, 0, -9.81).
    pub gravity: Vector3<f64>,
    /// Deterministic drift of the accelerometer bias (m/s^2 per s), the estimator's `gBaRate`; default zero.
    pub ba_rate: Vector3<f64>,
    /// Deterministic drift of the gyro bias (rad/s per s), the estimator's `gBgRate`; default zero.
    pub bg_rate: Vector3<f64>,
    /// Noise for the covariance of the prediction; `None`: the covariance is not computed (zero).
    pub noise: Option<ImuNoise>,
    /// Whether the Jacobians (`phi`, `d_calib`) are computed; otherwise they are returned as zero.
    pub jacobians: bool,
}

impl Default for PropagationOptions {
    fn default() -> Self {
        PropagationOptions {
            gravity: Vector3::new(0.0, 0.0, -9.81),
            ba_rate: Vector3::zeros(),
            bg_rate: Vector3::zeros(),
            noise: None,
            jacobians: true,
        }
    }
}

/// Result of a propagation.
#[derive(Clone, Debug, PartialEq)]
pub struct Propagation {
    /// The predicted state at the end of the interval.
    pub state: NavState,
    /// Jacobian of the predicted state by the previous state, both in their error coordinates
    /// `(dp, dtheta, dv, dba, dbg)`: `predict(x [+] d) = predict(x) [+] phi d`. Columns 9..12 and 12..15 are the
    /// Jacobians by the accelerometer and gyro biases.
    pub phi: NavMatrix,
    /// Jacobian of the predicted state (error coordinates) by the calibration error state [`CalibVector`]:
    /// `predict(calib [+] c) = predict(calib) [+] d_calib c`.
    pub d_calib: CalibJacobian,
    /// Covariance of the predicted state error from the sensor noise and the bias walks, accumulated from zero
    /// (`predict(.., &cov)` of `sliding.cpp`).
    pub cov: NavMatrix,
    /// Length of the interval (s): the sum of the steps.
    pub duration: f64,
}

/// Propagates `x0` over the given steps (`predict` of `sliding.cpp`: midpoint rule in the rotation, constant
/// acceleration over a step) with the calibration applied to each step's raw signals.
///
/// How the Jacobians are obtained: every step has closed-form derivatives by the state before it, by the
/// compensated signals and by its length (the same expressions as the estimator's `transition`); `phi` is their
/// product, and `d_calib` is accumulated along the steps as a sensitivity,
/// `G <- F G + (d step / d signals)(d signals / d calib) + (d step / d dt)(d dt / d calib)`,
/// where the derivatives of the compensated signals by the scale and non-orthogonality parameters are those of
/// VI-BA's `getCompensatedImuMeasurementAndJac` and the dependence on the time offsets comes with the segments
/// ([`slice_samples`]). Both are exact derivatives of this discrete propagation, not approximations of a
/// continuous one.
pub fn propagate(x0: &NavState, segments: &[ImuSegment], calib: &ImuCalibration, opt: &PropagationOptions) -> Propagation {
    let k = Comp::new(calib);
    let mut x = x0.clone();
    let mut phi = NavMatrix::identity();
    let mut g = CalibJacobian::zeros();
    let mut cov = NavMatrix::zeros();
    let mut duration = 0.0;
    let i3 = Matrix3::identity();
    let need_f = opt.jacobians || opt.noise.is_some();
    for seg in segments {
        let dt = seg.dt;
        duration += dt;
        let wc = k.ng_inv * k.sg_inv.component_mul(&seg.gyro);
        let ac = k.na_inv * k.sa_inv.component_mul(&seg.accel);
        let w = wc - x.bg;
        let a = ac - x.ba;
        let mid = x.r * so3::exp(&(0.5 * w * dt));
        let aw = mid * a + opt.gravity;
        if need_f {
            let ms = mid * so3::skew(&a);
            let eh = so3::exp(&(-0.5 * w * dt));
            let jh = so3::jr(&(0.5 * w * dt));
            let jw = so3::jr(&(w * dt));
            let mut f = NavMatrix::identity();
            f.fixed_view_mut::<3, 3>(0, 6).copy_from(&(dt * i3));
            f.fixed_view_mut::<3, 3>(0, 3).copy_from(&(-0.5 * dt * dt * ms * eh));
            f.fixed_view_mut::<3, 3>(0, 9).copy_from(&(-0.5 * dt * dt * mid));
            f.fixed_view_mut::<3, 3>(6, 3).copy_from(&(-dt * ms * eh));
            f.fixed_view_mut::<3, 3>(6, 9).copy_from(&(-dt * mid));
            f.fixed_view_mut::<3, 3>(3, 3).copy_from(&so3::exp(&(-w * dt)));
            f.fixed_view_mut::<3, 3>(3, 12).copy_from(&(-dt * jw));
            f.fixed_view_mut::<3, 3>(6, 12).copy_from(&(0.5 * dt * dt * ms * jh));
            f.fixed_view_mut::<3, 3>(0, 12).copy_from(&(0.25 * dt * dt * dt * ms * jh));
            if opt.jacobians {
                phi = f * phi;
                g = f * g;
                // derivatives of the step by the compensated rate and acceleration: minus those by the biases, in
                // the rows of position, rotation and velocity (the bias rows do not depend on the signals)
                let mut bw = SMatrix::<f64, 15, 3>::zeros();
                let mut ba = SMatrix::<f64, 15, 3>::zeros();
                bw.fixed_view_mut::<9, 3>(0, 0).copy_from(&(-f.fixed_view::<9, 3>(0, 12)));
                ba.fixed_view_mut::<9, 3>(0, 0).copy_from(&(-f.fixed_view::<9, 3>(0, 9)));
                // scales and non-orthogonality: through the compensated signals
                let mut bwa = SMatrix::<f64, 15, 6>::zeros();
                bwa.fixed_view_mut::<15, 3>(0, 0).copy_from(&bw);
                bwa.fixed_view_mut::<15, 3>(0, 3).copy_from(&ba);
                let mut blk = g.fixed_view_mut::<15, 15>(0, 0);
                blk += bwa * k.jacobian(calib, &seg.gyro, &seg.accel, &wc, &ac);
                // time offsets: through the signals at the middle of the step and through its length
                let wxa = 0.5 * (mid * w.cross(&a)); // d aw / d dt
                let mut ddt = NavError::zeros();
                ddt.fixed_rows_mut::<3>(0).copy_from(&(x.v + aw * dt + 0.5 * dt * dt * wxa));
                ddt.fixed_rows_mut::<3>(3).copy_from(&w);
                ddt.fixed_rows_mut::<3>(6).copy_from(&(aw + dt * wxa));
                ddt.fixed_rows_mut::<3>(9).copy_from(&opt.ba_rate);
                ddt.fixed_rows_mut::<3>(12).copy_from(&opt.bg_rate);
                let dw_td = k.ng_inv * k.sg_inv.component_mul(&seg.gyro_d_td);
                let da_td = k.na_inv * k.sa_inv.component_mul(&seg.accel_d_td);
                let da_ta = k.na_inv * k.sa_inv.component_mul(&seg.accel_d_ta);
                let mut col = g.column_mut(TD_REF_IMU);
                col += bw * dw_td + ba * da_td + ddt * seg.dt_d_td;
                let mut col = g.column_mut(TD_GYRO_ACCEL);
                col += ba * da_ta;
            }
            if let Some(nz) = &opt.noise {
                // noise on the raw samples: through the calibration matrices into the compensated signals
                let sg_m = k.ng_inv * Matrix3::from_diagonal(&k.sg_inv);
                let sa_m = k.na_inv * Matrix3::from_diagonal(&k.sa_inv);
                let mut ga = SMatrix::<f64, 15, 3>::zeros();
                let mut gg = SMatrix::<f64, 15, 3>::zeros();
                ga.fixed_view_mut::<3, 3>(0, 0).copy_from(&(0.5 * dt * dt * mid * sa_m));
                ga.fixed_view_mut::<3, 3>(6, 0).copy_from(&(dt * mid * sa_m));
                gg.fixed_view_mut::<3, 3>(3, 0).copy_from(&(dt * jw * sg_m));
                gg.fixed_view_mut::<3, 3>(6, 0).copy_from(&(-0.5 * dt * dt * ms * jh * sg_m));
                gg.fixed_view_mut::<3, 3>(0, 0).copy_from(&(-0.25 * dt * dt * dt * ms * jh * sg_m));
                let mut q = (nz.sigma_a * nz.sigma_a / dt) * ga * ga.transpose()
                    + (nz.sigma_g * nz.sigma_g / dt) * gg * gg.transpose();
                for i in 0..3 {
                    q[(9 + i, 9 + i)] += nz.ba_walk * nz.ba_walk * dt;
                    q[(12 + i, 12 + i)] += nz.bg_walk * nz.bg_walk * dt;
                }
                cov = f * cov * f.transpose() + q;
            }
        }
        x.p += x.v * dt + 0.5 * aw * dt * dt;
        x.v += aw * dt;
        x.r *= so3::exp(&(w * dt));
        x.ba += opt.ba_rate * dt;
        x.bg += opt.bg_rate * dt;
    }
    Propagation { state: x, phi, d_calib: g, cov, duration }
}

/// Propagates `x0` from image time `t0` to image time `t1` (reference clock) with the raw samples and the
/// calibration: [`slice_samples`] with the calibration's time offsets, then [`propagate`].
pub fn propagate_samples(
    x0: &NavState,
    samples: &[ImuSample],
    t0: f64,
    t1: f64,
    calib: &ImuCalibration,
    opt: &PropagationOptions,
) -> Result<Propagation, ImuError> {
    let segments = slice_samples(samples, t0, t1, calib.td(), calib.ta())?;
    Ok(propagate(x0, &segments, calib, opt))
}
