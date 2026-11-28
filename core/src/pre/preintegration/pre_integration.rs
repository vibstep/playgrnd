// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Vibslop

use crate::pre::defs::*;
use crate::pre::imu_types::{
    ImuCalibrationJacobianIndices, ImuMeasurement, ImuMeasurementModelParameters, ImuMeasurements,
    ImuNoiseModelParameters, SignalStatistics,
};
use crate::pre::preintegration::compensate_jac::get_compensated_imu_measurement_and_jac;
use crate::pre::preintegration::motion_integral::{combine, combine_jacs, integrate, RotVelPos};

pub type Mat99 = nalgebra::SMatrix<f64, 9, 9>;

#[derive(Debug, Clone)]
pub struct PreIntegration {
    pub rvp: RotVelPos,
    pub j: Mat9X,
    pub rvp_cov: Mat99,
}

/// Find index of first measurement strictly greater than timeNs
fn meas_index_gt(meas: &[ImuMeasurement], time_ns: i64) -> Result<usize, &'static str> {
    let idx = meas
        .iter()
        .position(|m| m.timestamp_ns > time_ns)
        .ok_or("measIndex_GT: unexpected, no measurement found")?;
    Ok(idx)
}

/// Enumerate integration steps over a time interval, calling enumFunc for each step
#[allow(clippy::too_many_arguments)]
pub fn enum_integration_steps<F>(
    meas: &[ImuMeasurement],
    meas_model: &ImuMeasurementModelParameters,
    time_start_ns: i64,
    time_end_ns: i64,
    mut enum_func: F,
) -> Result<(), &'static str>
where
    F: FnMut(&SignalStatistics, &SignalStatistics, f64, bool, bool),
{
    let dt_reference_gyro_ns = (meas_model.dt_reference_gyro_sec * 1e9) as i64;
    let dt_reference_accel_ns = (meas_model.dt_reference_accel_sec * 1e9) as i64;
    let ref_time_start_ns = time_start_ns; // (CHANGES.md 3: interval ends in ns)
    let ref_time_end_ns = time_end_ns;
    let gyro_time_start_ns = ref_time_start_ns + dt_reference_gyro_ns;
    let gyro_time_end_ns = ref_time_end_ns + dt_reference_gyro_ns;
    let accel_time_start_ns = ref_time_start_ns + dt_reference_accel_ns;
    let accel_time_end_ns = ref_time_end_ns + dt_reference_accel_ns;

    // Margin to avoid ambiguity at exact boundaries
    const K_MARGIN_NS: i64 = 1_000;
    let gyro_start_index = meas_index_gt(meas, gyro_time_start_ns + K_MARGIN_NS)?;
    let gyro_end_index = meas_index_gt(meas, gyro_time_end_ns - K_MARGIN_NS)?;
    if gyro_start_index == 0 {
        return Err("enumIntegrationSteps: gyro index, not enough margin at beginning");
    }

    let accel_start_index = meas_index_gt(meas, accel_time_start_ns + K_MARGIN_NS)?;
    let accel_end_index = meas_index_gt(meas, accel_time_end_ns - K_MARGIN_NS)?;
    if accel_start_index == 0 {
        return Err("enumIntegrationSteps: accel index, not enough margin at beginning");
    }

    let mut prev_time_stamp = ref_time_start_ns;
    let mut gi = gyro_start_index;
    let mut ai = accel_start_index;

    while gi <= gyro_end_index && ai <= accel_end_index {
        let (gi0, ai0) = (gi, ai); // (CHANGES.md 4: the indices before the bump below)
        let at_gyro_meas = &meas[gi];
        let at_accel_meas = &meas[ai];
        let at_prev_gyro_meas = &meas[gi - 1];
        let at_prev_accel_meas = &meas[ai - 1];
        let adj_gyro_meas_stamp_ns = at_gyro_meas.timestamp_ns - dt_reference_gyro_ns;
        let adj_accel_meas_stamp_ns = at_accel_meas.timestamp_ns - dt_reference_accel_ns;
        let end_meas_stamp_ns = adj_gyro_meas_stamp_ns.min(adj_accel_meas_stamp_ns);

        // Check if transitioning to new measurements
        let transition_to_new_accel_meas = (gi > gyro_start_index || ai > accel_start_index)
            && (at_prev_accel_meas.timestamp_ns - dt_reference_accel_ns == prev_time_stamp);
        let transition_to_new_gyro_meas = (gi > gyro_start_index || ai > accel_start_index)
            && (at_prev_gyro_meas.timestamp_ns - dt_reference_gyro_ns == prev_time_stamp);

        // Final timestamp is always extended to ref_time_end_ns
        let end_time_stamp = if gi >= gyro_end_index && ai >= accel_end_index {
            ref_time_end_ns
        } else {
            end_meas_stamp_ns
        };
        let dt_sec = (end_time_stamp - prev_time_stamp) as f64 * 1e-9;
        prev_time_stamp = end_time_stamp;

        // Bump indices that are ending at the interval end
        if adj_gyro_meas_stamp_ns == end_meas_stamp_ns {
            gi += 1;
        }
        if adj_accel_meas_stamp_ns == end_meas_stamp_ns {
            ai += 1;
        }

        // Compute gyro/accel signals
        // (CHANGES.md 4) the rate between the centres of the two hold cells, (t_k - t_k-2) / 2: equal
        // to t_k - t_k-1 for evenly spaced samples, and right where a cell has been cut (the filter's segments)
        let dt_gyro_to_prev_sec = if gi0 >= 2 {
            (at_gyro_meas.timestamp_ns - meas[gi0 - 2].timestamp_ns) as f64 * 0.5e-9
        } else {
            (at_gyro_meas.timestamp_ns - at_prev_gyro_meas.timestamp_ns) as f64 * 1e-9
        };
        let raw_gyro_rad_sec = SignalStatistics {
            average_signal: at_gyro_meas.gyro_rad_sec,
            rate: (at_gyro_meas.gyro_rad_sec - at_prev_gyro_meas.gyro_rad_sec)
                / dt_gyro_to_prev_sec,
        };

        let dt_accel_to_prev_sec = if ai0 >= 2 {
            (at_accel_meas.timestamp_ns - meas[ai0 - 2].timestamp_ns) as f64 * 0.5e-9
        } else {
            (at_accel_meas.timestamp_ns - at_prev_accel_meas.timestamp_ns) as f64 * 1e-9
        };
        let raw_accel_m_sec2 = SignalStatistics {
            average_signal: at_accel_meas.accel_m_sec2,
            rate: (at_accel_meas.accel_m_sec2 - at_prev_accel_meas.accel_m_sec2)
                / dt_accel_to_prev_sec,
        };

        enum_func(
            &raw_gyro_rad_sec,
            &raw_accel_m_sec2,
            dt_sec,
            transition_to_new_accel_meas,
            transition_to_new_gyro_meas,
        );
    }

    Ok(())
}

/// Derivative of `rvp` w.r.t. integration interval extreme changes
fn d_rvp_d_left_compensated_meas(
    rvp: &RotVelPos,
    gyro_rad_sec: &Vec3,
    accel_m_sec2: &Vec3,
) -> Vec9 {
    let mut d_rvp = Vec9::zeros();
    d_rvp.fixed_rows_mut::<3>(0).copy_from(gyro_rad_sec);
    d_rvp
        .fixed_rows_mut::<3>(3)
        .copy_from(&(hat(&(-rvp.d_v)) * gyro_rad_sec + accel_m_sec2));
    d_rvp
        .fixed_rows_mut::<3>(6)
        .copy_from(&(accel_m_sec2 * rvp.dt_sec + hat(&(-rvp.d_p)) * gyro_rad_sec));
    d_rvp
}

fn d_rvp_d_start_time(
    rvp: &RotVelPos,
    start_gyro_rad_sec: &Vec3,
    start_accel_m_sec2: &Vec3,
) -> Vec9 {
    d_rvp_d_left_compensated_meas(rvp, &(-start_gyro_rad_sec), &(-start_accel_m_sec2))
}

fn d_rvp_d_end_time(rvp: &RotVelPos, end_gyro_rad_sec: &Vec3, end_accel_m_sec2: &Vec3) -> Vec9 {
    let r_mat = rvp.r.matrix();
    let mut d_rvp = Vec9::zeros();
    d_rvp
        .fixed_rows_mut::<3>(0)
        .copy_from(&(r_mat * end_gyro_rad_sec));
    d_rvp
        .fixed_rows_mut::<3>(3)
        .copy_from(&(r_mat * end_accel_m_sec2));
    d_rvp.fixed_rows_mut::<3>(6).copy_from(&rvp.d_v);
    d_rvp
}

/// Compute full preintegration with Jacobians and covariance
pub fn compute_pre_integration(
    jac_ind: &ImuCalibrationJacobianIndices,
    meas: &ImuMeasurements,
    meas_model: &ImuMeasurementModelParameters,
    noise_model: &ImuNoiseModelParameters,
    time_start_ns: i64,
    time_end_ns: i64,
) -> Result<PreIntegration, &'static str> {
    let e_state_size = jac_ind.error_state_size();

    let mut maybe_rvp: Option<RotVelPos> = None;

    /* We compute
     *   rvp = rvp1 (+) rvp2, and
     *   rvpJac as function of rvp1Jac, rvp2Jac,
     * where rvp2 was compute from compMeas2, in turn from (rawMeas2, calib)
     * we select
     *   rvp1Jac = (1 | 0              | rvp1CalibJac)
     *   rvp2Jac = (0 | rvp2RawMeasJac | rvp2CalibJac)
     * so that we can use rvp2 to get covariance from rvp1noise and rvp2noise,
     * assumed to be independent.
     */
    let mut rvp_jac = Mat9X::zeros(15 + e_state_size);
    let mut rvp1_jac = Mat9X::zeros(15 + e_state_size);
    let mut rvp2_jac = Mat9X::zeros(15 + e_state_size);

    // Covariance tracking
    type Mat93 = nalgebra::SMatrix<f64, 9, 3>;
    let mut rvp_cov = Mat99::zeros();
    let mut rvp_from_accel_noise = Mat93::zeros();
    let mut rvp_from_gyro_noise = Mat93::zeros();

    let mut comp_meas_raw_jac = Mat66::zeros(); // compMeas(rawMeas, calib)/dRawMeas
    let mut comp_meas_calib_jac = Mat6X::zeros(e_state_size); // compMeas(rawMeas, calib)/dCalib
    let mut start_gyro_rad_sec = Vec3::zeros(); // will save first compensated meas
    let mut start_accel_m_sec2 = Vec3::zeros(); // needed to compute gyro-accel time-offset jac
    let mut prev_accel_m_sec2 = Vec3::zeros(); // for rare case of aligned accel/gyro
    let mut prev_gyro_rad_sec = Vec3::zeros();
    let mut prev_raw_accel_m_sec2 = SignalStatistics {
        average_signal: Vec3::zeros(),
        rate: Vec3::zeros(),
    };
    let mut prev_raw_gyro_rad_sec = SignalStatistics {
        average_signal: Vec3::zeros(),
        rate: Vec3::zeros(),
    };
    let mut gyro_rad_sec = Vec3::zeros();
    let mut accel_m_sec2 = Vec3::zeros();

    enum_integration_steps(
        meas,
        meas_model,
        time_start_ns,
        time_end_ns,
        |raw_gyro_rad_sec: &SignalStatistics,
         raw_accel_m_sec2: &SignalStatistics,
         dt_sec: f64,
         transition_to_new_accel_meas: bool,
         transition_to_new_gyro_meas: bool| {
            get_compensated_imu_measurement_and_jac(
                meas_model,
                raw_gyro_rad_sec,
                raw_accel_m_sec2,
                &mut gyro_rad_sec,
                &mut accel_m_sec2,
                jac_ind,
                &mut comp_meas_calib_jac,
                &mut comp_meas_raw_jac,
            )
            .unwrap();

            let mut rvp_comp_meas_jac = Mat96::zeros();
            let rvp = integrate(
                &gyro_rad_sec,
                &accel_m_sec2,
                dt_sec,
                Some(&mut rvp_comp_meas_jac),
            );

            // set rvp2_jac
            rvp2_jac.fixed_columns_mut::<9>(0).fill(0.0); // rvp2 does not depend on rvp1
            rvp_comp_meas_jac.mul_to(&comp_meas_raw_jac, &mut rvp2_jac.columns_mut(9, 6));
            rvp_comp_meas_jac.mul_to(
                &comp_meas_calib_jac,
                &mut rvp2_jac.columns_mut(15, e_state_size),
            );

            if transition_to_new_accel_meas && jac_ind.gyro_accel_time_offset_idx() >= 0 {
                // If transitioning to new accel measurement, compute boundary variation
                let mut delta_gyro = gyro_rad_sec - prev_gyro_rad_sec;
                let mut delta_accel = accel_m_sec2 - prev_accel_m_sec2;

                if transition_to_new_gyro_meas {
                    let mut forw_gyro_rad_sec = Vec3::zeros();
                    let mut forw_accel_m_sec2 = Vec3::zeros();
                    let mut back_gyro_rad_sec = Vec3::zeros();
                    let mut back_accel_m_sec2 = Vec3::zeros();

                    meas_model.get_compensated_imu_measurement(
                        raw_gyro_rad_sec,
                        &prev_raw_accel_m_sec2,
                        &mut forw_gyro_rad_sec,
                        &mut forw_accel_m_sec2,
                    );
                    meas_model.get_compensated_imu_measurement(
                        &prev_raw_gyro_rad_sec,
                        raw_accel_m_sec2,
                        &mut back_gyro_rad_sec,
                        &mut back_accel_m_sec2,
                    );

                    delta_gyro = (back_gyro_rad_sec - prev_gyro_rad_sec + gyro_rad_sec
                        - forw_gyro_rad_sec)
                        * 0.5;
                    delta_accel = (back_accel_m_sec2 - prev_accel_m_sec2 + accel_m_sec2
                        - forw_accel_m_sec2)
                        * 0.5;
                }

                let jac_col = d_rvp_d_left_compensated_meas(&rvp, &delta_gyro, &delta_accel);
                rvp2_jac
                    .column_mut(15 + jac_ind.gyro_accel_time_offset_idx() as usize)
                    .copy_from(&jac_col);
            }

            prev_accel_m_sec2 = accel_m_sec2;
            prev_gyro_rad_sec = gyro_rad_sec;
            prev_raw_accel_m_sec2 = *raw_accel_m_sec2;
            prev_raw_gyro_rad_sec = *raw_gyro_rad_sec;

            if maybe_rvp.is_none() {
                maybe_rvp = Some(rvp);
                std::mem::swap(&mut rvp_jac, &mut rvp2_jac);

                // Save starting gyro/accel for ref time offset jacobian
                start_gyro_rad_sec = gyro_rad_sec;
                start_accel_m_sec2 = accel_m_sec2;
            } else {
                std::mem::swap(&mut rvp_jac, &mut rvp1_jac);
                rvp1_jac.fixed_columns_mut::<9>(0).fill_with_identity(); // Jac of rvp1(rvp1)
                rvp1_jac.fixed_columns_mut::<6>(9).fill(0.0); // rvp1 doesn't depend on rawMeas2
                maybe_rvp = Some(combine_jacs(
                    maybe_rvp.as_ref().unwrap(),
                    &rvp,
                    &rvp1_jac,
                    &rvp2_jac,
                    &mut rvp_jac,
                ));
            }

            // Update covariance
            let rvp_rvp1_jac = rvp_jac.fixed_columns::<9>(0);
            rvp_cov = rvp_rvp1_jac * rvp_cov * rvp_rvp1_jac.transpose();
            rvp_from_gyro_noise = rvp_rvp1_jac * rvp_from_gyro_noise;
            rvp_from_accel_noise = rvp_rvp1_jac * rvp_from_accel_noise;

            if transition_to_new_gyro_meas {
                // Prev gyro noise is independent of current noise
                rvp_cov += rvp_from_gyro_noise
                    * Mat33::from_diagonal(&noise_model.gyro_sample_variance_rad2_sec2)
                    * rvp_from_gyro_noise.transpose();
                rvp_from_gyro_noise.fill(0.0);
            }
            if transition_to_new_accel_meas {
                // Prev accel noise is independent of current noise
                rvp_cov += rvp_from_accel_noise
                    * Mat33::from_diagonal(&noise_model.accel_sample_variance_m2_sec4)
                    * rvp_from_accel_noise.transpose();
                rvp_from_accel_noise.fill(0.0);
            }

            // Noise components from jac of rvp(rawMeas2)
            rvp_from_gyro_noise += rvp_jac.fixed_columns::<3>(9);
            rvp_from_accel_noise += rvp_jac.fixed_columns::<3>(12);
        },
    )?;

    // Add final noise contributions
    rvp_cov += rvp_from_gyro_noise
        * Mat33::from_diagonal(&noise_model.gyro_sample_variance_rad2_sec2)
        * rvp_from_gyro_noise.transpose();
    rvp_cov += rvp_from_accel_noise
        * Mat33::from_diagonal(&noise_model.accel_sample_variance_m2_sec4)
        * rvp_from_accel_noise.transpose();

    // Extract calibration jacobian
    let mut j = rvp_jac.columns(15, e_state_size).into_owned();

    // Ref IMU time offset jacobian
    if jac_ind.reference_imu_time_offset_idx() >= 0 {
        let rvp_ref = maybe_rvp.as_ref().unwrap();
        /*println!(
            "dRvp_dStartTime: {}",
            d_rvp_d_start_time(rvp_ref, &start_gyro_rad_sec, &start_accel_m_sec2).transpose()
        );
        println!(
            "dRvp_dEndTime: {}",
            d_rvp_d_end_time(rvp_ref, &start_gyro_rad_sec, &start_accel_m_sec2).transpose()
        );*/
        let jac_col = d_rvp_d_start_time(rvp_ref, &start_gyro_rad_sec, &start_accel_m_sec2)
            + d_rvp_d_end_time(rvp_ref, &gyro_rad_sec, &accel_m_sec2);
        j.column_mut(jac_ind.reference_imu_time_offset_idx() as usize)
            .copy_from(&jac_col);
        /*println!(
            "J-col[{}]: {}",jac_ind.reference_imu_time_offset_idx(), jac_col.transpose()
        );
        println!(
            "Z-col[{}]: {}",jac_ind.reference_imu_time_offset_idx(), j.column(jac_ind.reference_imu_time_offset_idx() as usize)
        );*/
    }

    Ok(PreIntegration {
        rvp: maybe_rvp.unwrap(),
        j,
        rvp_cov,
    })
}

/// Only compute RVP without Jacobians
pub fn integrate_measurements(
    meas: &ImuMeasurements,
    meas_model: &ImuMeasurementModelParameters,
    time_start_ns: i64,
    time_end_ns: i64,
) -> Result<RotVelPos, &'static str> {
    let mut maybe_rvp: Option<RotVelPos> = None;

    enum_integration_steps(
        meas,
        meas_model,
        time_start_ns,
        time_end_ns,
        |raw_gyro_rad_sec: &SignalStatistics,
         raw_accel_m_sec2: &SignalStatistics,
         dt_sec: f64,
         _transition_to_new_accel_meas: bool,
         _transition_to_new_gyro_meas: bool| {
            let mut gyro_rad_sec = Vec3::zeros();
            let mut accel_m_sec2 = Vec3::zeros();
            meas_model.get_compensated_imu_measurement(
                raw_gyro_rad_sec,
                raw_accel_m_sec2,
                &mut gyro_rad_sec,
                &mut accel_m_sec2,
            );

            let rvp = integrate(&gyro_rad_sec, &accel_m_sec2, dt_sec, None);
            if maybe_rvp.is_none() {
                maybe_rvp = Some(rvp);
            } else {
                maybe_rvp = Some(combine(&maybe_rvp.clone().unwrap(), &rvp));
            }
        },
    )?;

    maybe_rvp.ok_or("integrate_measurements: no measurements processed")
}

#[cfg(all(test, feature = "rc_tests"))]
#[cfg(feature = "very_long_tests")]
mod tests {
    use super::*;
    // use crate::pre::imu_types::imu_data_io::ImuDataReader;
    use crate::pre::imu_types::ImuCalibrationOptions;
    use crate::pre::preintegration::compensate_jac::box_plus;
    use crate::pre::preintegration::imu_utils::*;
    use crate::pre::preintegration::motion_integral::box_minus;
    use nalgebra::{Dim, RawStorageMut, Storage};
    use rand::rngs::StdRng;
    use rand::{Rng, SeedableRng};
    use rand_distr::StandardNormal;
    use std::f64::consts::PI;

    fn random_vec3<R: Rng>(rng: &mut R) -> Vec3 {
        Vec3::from_fn(|_, _| rng.sample::<f64, _>(StandardNormal))
    }

    fn random_vec_x<R: Rng>(rng: &mut R, size: usize) -> VecX {
        VecX::from_fn(size, |_, _| rng.sample::<f64, _>(StandardNormal))
    }

    fn gen_imu_measurements<R: Rng>(
        rng: &mut R,
        time_start_ns: i64,
        time_end_ns: i64,
    ) -> ImuMeasurements {
        let mut meas = Vec::new();
        const K_TIME_DELTA_US: i64 = 1000; // 1ms

        let mut t = time_start_ns;
        while t < time_end_ns {
            meas.push(ImuMeasurement {
                timestamp_ns: t * 1000,
                temperature_c: 25.0,
                accel_m_sec2: random_vec3(rng) / 3.0_f64.sqrt() * 9.81 * 2.0,
                gyro_rad_sec: random_vec3(rng) / 3.0_f64.sqrt() * PI,
            });
            t += K_TIME_DELTA_US;
        }

        meas
    }

    fn randomize_imu_measurements<R: Rng>(
        rng: &mut R,
        meas: &ImuMeasurements,
        noise_model: &ImuNoiseModelParameters,
    ) -> ImuMeasurements {
        let accel_sample_std_dev = noise_model.accel_sample_variance_m2_sec4.map(|x| x.sqrt());
        let gyro_sample_std_dev = noise_model.gyro_sample_variance_rad2_sec2.map(|x| x.sqrt());

        meas.iter()
            .map(|m| {
                let mut m_out = *m;
                m_out.accel_m_sec2 += accel_sample_std_dev.component_mul(&random_vec3(rng));
                m_out.gyro_rad_sec += gyro_sample_std_dev.component_mul(&random_vec3(rng));
                m_out
            })
            .collect()
    }

    fn compute_num_jac(
        jac_ind: &ImuCalibrationJacobianIndices,
        meas: &ImuMeasurements,
        meas_model: &ImuMeasurementModelParameters,
        time_start_ns: i64,
        time_end_ns: i64,
    ) -> PreIntegration {
        let e_state_size = jac_ind.error_state_size();
        let mut j = Mat9X::zeros(e_state_size);

        let rvp0 = integrate_measurements(meas, meas_model, time_start_ns, time_end_ns).unwrap();

        for i in 0..e_state_size {
            let eps = if i == jac_ind.reference_imu_time_offset_idx() as usize {
                1e-7
            } else if i == jac_ind.gyro_accel_time_offset_idx() as usize {
                3e-9
            } else {
                1e-6
            };

            let mut pert_model_minus = meas_model.clone();
            let mut pert_model_plus = meas_model.clone();

            let mut delta = VecX::zeros(e_state_size);
            delta[i] = eps;
            box_plus(&mut pert_model_plus, jac_ind, &delta).unwrap();
            delta[i] = -eps;
            box_plus(&mut pert_model_minus, jac_ind, &delta).unwrap();

            let pert_rvp_minus =
                integrate_measurements(meas, &pert_model_minus, time_start_ns, time_end_ns)
                    .unwrap();
            let pert_rvp_plus =
                integrate_measurements(meas, &pert_model_plus, time_start_ns, time_end_ns).unwrap();

            let jac_col = (box_minus(&pert_rvp_plus, &rvp0) - box_minus(&pert_rvp_minus, &rvp0))
                / (2.0 * eps);
            j.column_mut(i).copy_from(&jac_col);
        }

        PreIntegration {
            rvp: rvp0,
            j,
            rvp_cov: Mat99::zeros(),
        }
    }

    fn cap_norm_mat<R: Dim, C: Dim, S>(m: &mut nalgebra::Matrix<f64, R, C, S>, max_norm: f64)
    where
        S: RawStorageMut<f64, R, C> + Storage<f64, R, C>,
    {
        let norm = m.norm();
        if norm > max_norm {
            m.scale_mut(max_norm / norm);
        }
    }

    // cargo test --release --features very_long_tests -- \
    //     --exact preintegration::pre_integration::tests::test_pre_integration --nocapture
    #[test]
    fn test_pre_integration() {
        let mut rng = StdRng::seed_from_u64(43);
        let est_opts = ImuCalibrationOptions::new_all(true);
        let jac_ind = ImuCalibrationJacobianIndices::from_options(&est_opts);
        let noise_model = ImuNoiseModelParameters::default();

        let mut jac_max_delta = Mat9X::zeros(est_opts.error_state_size());

        for q in 0..250 {
            let mut imu_params = factory_imu_params();

            // Perturb randomly
            if q > 2 {
                let delta = random_vec_x(&mut rng, est_opts.error_state_size()) * 0.05;
                box_plus(&mut imu_params, &jac_ind, &delta).unwrap();
                cap_norm_mat(&mut imu_params.accel_axes_offset_m, 0.03);
                cap_norm_mat(&mut imu_params.gyro_g_sensitivity_rad_sec_per_m_sec2, 0.03);
                cap_norm_mat(
                    &mut imu_params.gyro_g2_sensitivity_rad_sec_per_m2_sec4,
                    0.03,
                );
            }
            if q % 2 == 1 {
                imu_params.dt_reference_accel_sec = imu_params.dt_reference_gyro_sec;
            }

            let time_start_ns = 850_000;
            let time_end_ns = 1_150_000;

            for _ in 0..5 {
                let meas = gen_imu_measurements(&mut rng, 0, 2_000_000);
                // let meas = ImuDataReader::read("/tmp/imu_dump.csv").unwrap();
                let my_preint_res = compute_pre_integration(
                    &jac_ind,
                    &meas,
                    &imu_params,
                    &noise_model,
                    time_start_ns,
                    time_end_ns,
                )
                .unwrap();
                let my_preint_num_jac_res =
                    compute_num_jac(&jac_ind, &meas, &imu_params, time_start_ns, time_end_ns);

                /*println!(
                    "Num-J:\n{}",
                    my_preint_num_jac_res.j.fixed_rows::<3>(0).transpose()
                );*/

                let rel_delta = (&my_preint_res.j - &my_preint_num_jac_res.j)
                    .zip_map(&my_preint_num_jac_res.j, |a, b| a / b.abs().max(1.0));
                jac_max_delta = jac_max_delta.zip_map(&rel_delta, |a, b| a.max(b.abs()));
            }
        }

        println!(
            "Imu Calib Jacobian Delta:\n{}",
            printable_imu_calib_jac_delta(
                jac_max_delta.as_view(),
                &jac_ind,
                &[
                    ("rot".to_string(), 0, 3),
                    ("vel".to_string(), 3, 3),
                    ("pos".to_string(), 6, 3)
                ],
                1e-4
            )
        );

        let e_state_size_except_time_offsets = est_opts.error_state_size()
            - if jac_ind.reference_imu_time_offset_idx() >= 0 {
                1
            } else {
                0
            }
            - if jac_ind.gyro_accel_time_offset_idx() >= 0 {
                1
            } else {
                0
            };

        let max_coeff_except_time = jac_max_delta
            .columns(0, e_state_size_except_time_offsets)
            .abs()
            .max();
        assert!(
            max_coeff_except_time < 1e-6,
            "Max coeff except time offsets: {}",
            max_coeff_except_time
        );

        if jac_ind.reference_imu_time_offset_idx() >= 0 {
            let ref_time_max = jac_max_delta
                .column(jac_ind.reference_imu_time_offset_idx() as usize)
                .abs()
                .max();
            assert!(ref_time_max < 1e-6, "Ref time offset max: {}", ref_time_max);
        }

        if jac_ind.gyro_accel_time_offset_idx() >= 0 {
            let gyro_accel_time_max = jac_max_delta
                .column(jac_ind.gyro_accel_time_offset_idx() as usize)
                .abs()
                .max();
            assert!(
                gyro_accel_time_max < 1e-4,
                "Gyro-accel time offset max: {}",
                gyro_accel_time_max
            );
        }
    }

    // cargo test --release --features very_long_tests -- \
    //     --exact preintegration::pre_integration::tests::test_covariance --nocapture
    #[test]
    fn test_covariance() {
        let est_opts = ImuCalibrationOptions::new_all(true);
        let jac_ind = ImuCalibrationJacobianIndices::from_options(&est_opts);
        let noise_model = ImuNoiseModelParameters::default();

        for q in 0..20 {
            let seed = 39 + q;
            let mut rng = StdRng::seed_from_u64(seed);
            let mut imu_params = factory_imu_params();

            // Perturb randomly
            if q > 1 {
                let delta = random_vec_x(&mut rng, est_opts.error_state_size()) * 0.005;
                box_plus(&mut imu_params, &jac_ind, &delta).unwrap();
            }

            // Large values make the test fail
            cap_norm_mat(&mut imu_params.accel_axes_offset_m, 0.01);
            cap_norm_mat(&mut imu_params.gyro_g_sensitivity_rad_sec_per_m_sec2, 0.01);
            cap_norm_mat(
                &mut imu_params.gyro_g2_sensitivity_rad_sec_per_m2_sec4,
                0.01,
            );
            imu_params.dt_reference_gyro_sec = imu_params.dt_reference_gyro_sec.clamp(-0.3, 0.3);
            imu_params.dt_reference_accel_sec = imu_params.dt_reference_accel_sec.clamp(-0.3, 0.3);

            let time_start_ns = 50_000;
            let time_end_ns = 150_000;

            let meas = gen_imu_measurements(&mut rng, 0, 200_000);

            let my_preint_res = compute_pre_integration(
                &jac_ind,
                &meas,
                &imu_params,
                &noise_model,
                time_start_ns,
                time_end_ns,
            )
            .unwrap();

            // Compute Cholesky decomposition for whitening
            let chol = my_preint_res.rvp_cov.cholesky().unwrap();
            let noise_col = chol.l();
            let white_noise = noise_col
                .try_inverse()
                .expect("Failed to invert noise matrix");

            let num_samples = 250_000;
            let mut added_samples = 0;
            let mut sample_white_cov = Mat99::zeros();

            for _ in 0..num_samples {
                let rand_meas = randomize_imu_measurements(&mut rng, &meas, &noise_model);
                let rvp_rand =
                    integrate_measurements(&rand_meas, &imu_params, time_start_ns, time_end_ns)
                        .unwrap();

                let wn_sample = white_noise * box_minus(&rvp_rand, &my_preint_res.rvp);
                if wn_sample.norm_squared() > 9.0 * 4.0 {
                    continue;
                }
                sample_white_cov += wn_sample * wn_sample.transpose();
                added_samples += 1;
            }
            sample_white_cov /= added_samples as f64;

            // Compute SVD
            let svd = sample_white_cov.svd(true, true);
            println!(
                "g={}, nsamples: {} / {}, SVs:",
                seed, added_samples, num_samples
            );
            println!("{}", svd.singular_values.transpose());

            // Check singular values are close to 1
            assert!(
                (svd.singular_values[0] - 1.0).abs() < 0.03,
                "Largest SV = {}, expected ~1.0",
                svd.singular_values[0]
            );
            assert!(
                (svd.singular_values[8] - 1.0).abs() < 0.03,
                "Smallest SV = {}, expected ~1.0",
                svd.singular_values[8]
            );
        }
    }
}
