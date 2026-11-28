# Vendored RC pre-integration: origin and changes

Origin: "RC" stands here for the pre-integration library these files were copied from, a Rust library by the same
author (MIT licence; the copy was made on 2026-11-25 from a read-only clone, `~/vio_ref/RC`). Every vendored file
keeps its SPDX header.

| here (src/pre/) | original (src/) |
|---|---|
| `defs.rs` | `defs.rs` |
| `lie/so3.rs` | `lie/so3.rs` |
| `imu_types/imu_calibration_jacobian_indices.rs`, `imu_calibration_options.rs`, `imu_measurement.rs`, `imu_measurement_model_parameters.rs`, `imu_noise_model_parameters.rs`, `signal_statistics.rs` | same names in `imu_types/` |
| `preintegration/motion_integral.rs`, `compensate_jac.rs`, `pre_integration.rs`, `imu_utils.rs` | same names in `preintegration/` |
| `mod.rs`, `lie/mod.rs`, `imu_types/mod.rs`, `preintegration/mod.rs` | written here (the originals declare more modules) |
| `factor.rs` | ours: the adapter to the filter (not in RC) |

Changes against the original, in order:

0. (mechanical, `pr_vendor.py`) module paths `crate::{defs,lie,imu_types,preintegration}` -> `crate::pre::...`; the
   test modules (`#[cfg(test)]`) gated behind the feature `rc_tests`, which is declared in `Cargo.toml` but not
   usable here: they need the crates `rand` 0.8 and `rand_distr`, which are not dependencies of this crate (and not
   in the offline registry). Our own tests are in `factor.rs`.
1. Not vendored: `lie/se3.rs` (the alias `SE3` removed from `defs.rs`, the import changed to `SO3` only),
   `imu_types/imu_data_io.rs` (csv files; needs the crate `csv`), the rest of RC. nalgebra: the original
   uses 0.34, here the workspace's 0.35; no source change was needed.
2. **Bug fix** `ImuMeasurementModelParameters::reset` (`imu_types/imu_measurement_model_parameters.rs`): the port set
   `gyro_scale_vec` and `accel_scale_vec` to zero; VI-BA's `ImuMeasurementModelParameters.h` `reset()` sets them to
   1 (`setConstant(1.0)`). With zero scales `get_compensated_imu_measurement` divides by zero (`new()` calls `reset`,
   so every default-constructed model was affected).
3. `preintegration/pre_integration.rs`: the interval ends of `enum_integration_steps`, `compute_pre_integration`,
   `integrate_measurements` in nanoseconds (`time_start_ns`, `time_end_ns`) instead of microseconds
   (`time_start_us * 1000`): the filter's frame times are not whole microseconds, and a truncation would move the
   end of every interval by up to 1 us. The tests that call them were renamed accordingly (not compiled, see 0).
4. `preintegration/pre_integration.rs`, `enum_integration_steps`: the `rate` of a signal (its derivative, used only
   by the accelerometer axes offsets) is the difference of two consecutive samples over the distance of the centres of
   their hold cells, (t_k - t_k-2) / 2, instead of over t_k - t_k-1. For evenly spaced samples the two are the same;
   where a cell is cut in two (at a frame time, as in the filter's segments, `factor.rs`) the original gives a rate up
   to hundreds of times too large (found with `CHK=1`: the columns of the factor on the gyro matrix were 30 % off with
   the `ao` field on).

Not vendored code of ours in this folder: `factor.rs` (the adapter, the further fields as states, `distort` for the
simulation) and this file.

2026-11-25: the folder moved from `srif/core_pre/src/pre/` into `srif/core/src/pre/` with the merge of `core_pre`
into `core` (`report/merge_three.md` of the estimator directory; `core_pre` is in the git history); no file of it was
changed by the merge. 2026-11-27: the crate of the consolidation (`report/one_crate.md`) became `srif/core`; this
folder unchanged.
