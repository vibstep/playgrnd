//! A second IMU rigidly mounted on the same device, modelled as the bundle adjuster VI-BA models it
//! (`viba/problem/InertialFactor.cpp`, `SecondaryImuInertialFactor`; `viba/problem/OmegaPriorFactor.cpp`).
//!
//! What VI-BA does with every IMU after the first (the first is the body):
//! - it has its own calibration (biases, scales, non-orthogonality, both time offsets), with its own factory prior
//!   and random walk, and its own noise;
//! - it has a pose relative to the body IMU, a variable with a factory prior and a random walk (`T_Imu_BodyImu`);
//! - its samples are integrated on their own between the same two frames, and the inertial factor is the ordinary
//!   one applied to the state of the IMU's own frame, which is computed from the body state, the pose of the IMU
//!   in the body and the angular rate of the body at the frame:
//!   `p_i = p + R t`, `R_i = R R_e`, `v_i = v + R (omega x t)`;
//! - the angular rate of the body at each frame is a variable (`omega`, body axes), tied to the gyro of every IMU
//!   at that frame by a weak prior (10 deg/s).
//!
//! Here the factor is formed the same way, with the estimator's propagation in place of VI-BA's pre-integration:
//! the residual is the state of the second IMU's frame at the later frame minus its prediction from the earlier
//! one, over position, rotation and velocity (9 rows). The biases of the second IMU are not per-frame states:
//! like the rest of its calibration they are parameters with a random walk, as in VI-BA.
//!
//! Conventions: the pose of the second IMU in the body is `x_body = R_e x_imu + t` ([`ImuExtrinsics`]; VI-BA's
//! variable is the inverse transform, see [`ImuExtrinsics::from_t_imu_body`]); its error state is
//! `(dphi, dt)`, `R_e <- R_e exp(dphi)`, `t <- t + dt`, as the estimator treats camera extrinsics. To first order
//! VI-BA's left-multiplicative error of `T_Imu_BodyImu`, (upsilon, omega), is `dphi = -omega`,
//! `dt = -R_e upsilon`, so its isotropic prior and walk sigmas apply to `(dt, dphi)` unchanged.

use crate::imu::{propagate, CalibJacobian, ImuCalibration, ImuSegment, NavState, PropagationOptions, NUM_CALIB};
use crate::so3;
use nalgebra::{Matrix3, SMatrix, SVector, Vector3};

/// Pose of a second IMU in the body (first IMU) frame: `x_body = r x_imu + t`.
#[derive(Clone, Debug, PartialEq)]
pub struct ImuExtrinsics {
    /// Rotation body from IMU.
    pub r: Matrix3<f64>,
    /// Position of the IMU in the body frame (m).
    pub t: Vector3<f64>,
}

impl ImuExtrinsics {
    /// The second IMU coincides with the body.
    pub fn identity() -> ImuExtrinsics {
        ImuExtrinsics { r: Matrix3::identity(), t: Vector3::zeros() }
    }

    /// From VI-BA's `T_Imu_BodyImu` (`x_imu = R x_body + t`).
    pub fn from_t_imu_body(r_imu_body: &Matrix3<f64>, t_imu_body: &Vector3<f64>) -> ImuExtrinsics {
        let r = r_imu_body.transpose();
        ImuExtrinsics { r, t: -(r * t_imu_body) }
    }

    /// VI-BA's `T_Imu_BodyImu` as (rotation, translation).
    pub fn to_t_imu_body(&self) -> (Matrix3<f64>, Vector3<f64>) {
        let rt = self.r.transpose();
        (rt, -(rt * self.t))
    }

    /// Applies the error `(dphi, dt)`: `r <- r exp(dphi)`, `t <- t + dt`.
    pub fn box_plus(&mut self, d: &SVector<f64, 6>) {
        self.r *= so3::exp(&d.fixed_rows::<3>(0).into_owned());
        self.t += d.fixed_rows::<3>(3);
    }

    /// The error `(dphi, dt)` that takes `reference` to `self`.
    pub fn box_minus(&self, reference: &ImuExtrinsics) -> SVector<f64, 6> {
        let mut d = SVector::<f64, 6>::zeros();
        d.fixed_rows_mut::<3>(0).copy_from(&so3::log(&(reference.r.transpose() * self.r)));
        d.fixed_rows_mut::<3>(3).copy_from(&(self.t - reference.t));
        d
    }
}

/// Everything that belongs to a second IMU: its calibration, its biases and its pose in the body.
#[derive(Clone, Debug, PartialEq)]
pub struct SecondImu {
    /// Scales, non-orthogonality and time offsets (to the same reference clock as the body IMU's).
    pub calib: ImuCalibration,
    /// Accelerometer bias (m/s^2).
    pub ba: Vector3<f64>,
    /// Gyro bias (rad/s).
    pub bg: Vector3<f64>,
    /// Pose in the body frame.
    pub extrinsics: ImuExtrinsics,
}

impl SecondImu {
    /// State of this IMU's own frame for a body state and the angular rate of the body (body axes) at that time:
    /// `p_i = p + R t`, `R_i = R R_e`, `v_i = v + R (omega x t)`, with this IMU's biases.
    pub fn frame_state(&self, body: &NavState, omega: &Vector3<f64>) -> NavState {
        let e = &self.extrinsics;
        NavState {
            p: body.p + body.r * e.t,
            r: body.r * e.r,
            v: body.v + body.r * omega.cross(&e.t),
            ba: self.ba,
            bg: self.bg,
        }
    }
}

/// Derivatives of `frame_state` (rows: dp_i, dtheta_i, dv_i) by the body error (dp, dtheta, dv), by omega and by the
/// extrinsics error (dphi, dt).
fn frame_jacobians(imu: &SecondImu, body: &NavState, omega: &Vector3<f64>) -> (SMatrix<f64, 9, 9>, SMatrix<f64, 9, 3>, SMatrix<f64, 9, 6>) {
    let e = &imu.extrinsics;
    let r = &body.r;
    let i3 = Matrix3::identity();
    let mut jb = SMatrix::<f64, 9, 9>::zeros();
    let mut jw = SMatrix::<f64, 9, 3>::zeros();
    let mut je = SMatrix::<f64, 9, 6>::zeros();
    jb.fixed_view_mut::<3, 3>(0, 0).copy_from(&i3);
    jb.fixed_view_mut::<3, 3>(0, 3).copy_from(&(-(r * so3::skew(&e.t))));
    jb.fixed_view_mut::<3, 3>(3, 3).copy_from(&e.r.transpose());
    jb.fixed_view_mut::<3, 3>(6, 3).copy_from(&(-(r * so3::skew(&omega.cross(&e.t)))));
    jb.fixed_view_mut::<3, 3>(6, 6).copy_from(&i3);
    jw.fixed_view_mut::<3, 3>(6, 0).copy_from(&(-(r * so3::skew(&e.t))));
    je.fixed_view_mut::<3, 3>(0, 3).copy_from(r);
    je.fixed_view_mut::<3, 3>(3, 0).copy_from(&i3);
    je.fixed_view_mut::<3, 3>(6, 3).copy_from(&(r * so3::skew(omega)));
    (jb, jw, je)
}

/// The inertial factor of a second IMU between two frames, linearized.
#[derive(Clone, Debug, PartialEq)]
pub struct SecondImuFactor {
    /// Residual, not whitened: (position, rotation, velocity) of the IMU's frame at the later frame minus the
    /// prediction from the earlier one; the rotation part is `log(R_pred' R_i)`.
    pub residual: SVector<f64, 9>,
    /// Covariance of the residual from the sensor noise of this IMU (zero when the options carry no noise).
    pub cov: SMatrix<f64, 9, 9>,
    /// Jacobian by the error (dp, dtheta, dv) of the body state at the earlier frame.
    pub d_body_a: SMatrix<f64, 9, 9>,
    /// Jacobian by the angular rate of the body at the earlier frame.
    pub d_omega_a: SMatrix<f64, 9, 3>,
    /// Jacobian by the error (dp, dtheta, dv) of the body state at the later frame.
    pub d_body_b: SMatrix<f64, 9, 9>,
    /// Jacobian by the angular rate of the body at the later frame.
    pub d_omega_b: SMatrix<f64, 9, 3>,
    /// Jacobian by the extrinsics error (dphi, dt), one pose for both frames (VI-BA's "common" case).
    pub d_extrinsics: SMatrix<f64, 9, 6>,
    /// Jacobian by this IMU's biases (dba, dbg).
    pub d_bias: SMatrix<f64, 9, 6>,
    /// Jacobian by this IMU's calibration error state.
    pub d_calib: SMatrix<f64, 9, NUM_CALIB>,
}

impl SecondImuFactor {
    /// `L^-1` with `cov = L L'`: multiply the residual and every Jacobian by it to whiten the factor. `None` when
    /// the covariance is not positive definite (no noise given).
    pub fn sqrt_information(&self) -> Option<SMatrix<f64, 9, 9>> {
        let l = self.cov.cholesky()?.l();
        l.solve_lower_triangular(&SMatrix::<f64, 9, 9>::identity())
    }
}

/// Forms the inertial factor of a second IMU between two frames.
///
/// `body_a`, `body_b`: body states at the two frames (their biases are the body IMU's and are not used);
/// `omega_a`, `omega_b`: angular rate of the body at the two frames, body axes (a variable with a prior in VI-BA,
/// see [`omega_prior`]; the estimator's C++ version takes it from the second IMU's gyro, [`crate::imu::rate_at`]);
/// `segments`: the second IMU's samples between the two frame times, cut with its own time offsets
/// ([`crate::imu::slice_samples`]). The options must ask for Jacobians.
///
/// All Jacobians are analytic compositions of the propagation's (see [`crate::imu::propagate`]) with the
/// derivatives of the frame state.
pub fn second_imu_factor(
    body_a: &NavState,
    omega_a: &Vector3<f64>,
    body_b: &NavState,
    omega_b: &Vector3<f64>,
    imu: &SecondImu,
    segments: &[ImuSegment],
    opt: &PropagationOptions,
) -> SecondImuFactor {
    assert!(opt.jacobians, "second_imu_factor needs the propagation Jacobians");
    let sa = imu.frame_state(body_a, omega_a);
    let sb = imu.frame_state(body_b, omega_b);
    let pr = propagate(&sa, segments, &imu.calib, opt);
    let full = sb.boxminus(&pr.state);
    let residual: SVector<f64, 9> = full.fixed_rows::<9>(0).into_owned();
    let rth: Vector3<f64> = residual.fixed_rows::<3>(3).into_owned();
    // d residual / d (error of the frame state at b), and minus d residual / d (error of the prediction)
    let mut ab = SMatrix::<f64, 9, 9>::identity();
    let mut ap = SMatrix::<f64, 9, 9>::identity();
    ab.fixed_view_mut::<3, 3>(3, 3).copy_from(&so3::jr_inv(&rth));
    ap.fixed_view_mut::<3, 3>(3, 3).copy_from(&so3::jr_inv(&(-rth)));
    let (jba, jwa, jea) = frame_jacobians(imu, body_a, omega_a);
    let (jbb, jwb, jeb) = frame_jacobians(imu, body_b, omega_b);
    let phi9: SMatrix<f64, 9, 9> = pr.phi.fixed_view::<9, 9>(0, 0).into_owned();
    let phib: SMatrix<f64, 9, 6> = pr.phi.fixed_view::<9, 6>(0, 9).into_owned();
    let dc: &CalibJacobian = &pr.d_calib;
    let dcal: SMatrix<f64, 9, NUM_CALIB> = dc.fixed_view::<9, NUM_CALIB>(0, 0).into_owned();
    let cov9: SMatrix<f64, 9, 9> = pr.cov.fixed_view::<9, 9>(0, 0).into_owned();
    let m = ap * phi9;
    SecondImuFactor {
        residual,
        cov: ap * cov9 * ap.transpose(),
        d_body_a: -(m * jba),
        d_omega_a: -(m * jwa),
        d_body_b: ab * jbb,
        d_omega_b: ab * jwb,
        d_extrinsics: ab * jeb - m * jea,
        d_bias: -(ap * phib),
        d_calib: -(ap * dcal),
    }
}

/// VI-BA's prior that ties the angular rate of the body at a frame to the gyro of one IMU
/// (`addOmegaPriorFactor`): residual `(omega - R_e omega_imu) / sigma`, with `omega_imu` the compensated rate of
/// that IMU at the frame in its own axes and `R_e` its rotation in the body (identity for the body IMU).
/// Returns the residual, its Jacobian by `omega` and its Jacobian by the rotation error `dphi` of the extrinsics.
/// VI-BA's sigma: [`crate::priors::OMEGA_PRIOR_SIGMA`].
pub fn omega_prior(
    omega: &Vector3<f64>,
    omega_imu: &Vector3<f64>,
    r_body_imu: &Matrix3<f64>,
    sigma: f64,
) -> (Vector3<f64>, Matrix3<f64>, Matrix3<f64>) {
    let res = (omega - r_body_imu * omega_imu) / sigma;
    (res, Matrix3::identity() / sigma, r_body_imu * so3::skew(omega_imu) / sigma)
}
