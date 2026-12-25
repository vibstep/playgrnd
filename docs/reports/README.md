# Reports

The technical reports that [DESIGN.md](../DESIGN.md), [tried.md](../tried.md) and [parked.md](../parked.md) cite,
with their figures. File names in the reports that point outside this folder (scripts in `tools/` and `out/jobs/`,
run outputs in `out/`, binaries in `build/`, other files of `report/`) are files of the experiment directory.

Overviews:

| file | what it is |
|---|---|
| [BRACKET.md](BRACKET.md) | the original description of the estimator's model (the C++ `brk.cpp`) |
| [SRIF_REPORT.md](SRIF_REPORT.md) | the complete system, the extrinsics model and tests A to E |
| [CONSOLIDATION.md](CONSOLIDATION.md) | the plan of the consolidation into one crate, and its decisions |
| [DATA.md](DATA.md) | the data and reference results of the experiments |
| [latent_selection_metric.md](latent_selection_metric.md) | selecting the latents to keep (`SEL=2`) |

Reports:

| file | subject |
|---|---|
| [startup.md](startup.md) | the start: a test of 191 starts, the cause of the runaways, the start alignment and its rules |
| [calibration_thermal.md](calibration_thermal.md) | calibration states (focal lengths, gyroscope scale): safe start, thermal laws |
| [merge_start_calibration.md](merge_start_calibration.md) | start alignment and calibration start together |
| [consolidation.md](consolidation.md) | start alignment, calibration start, parasitic light and the Earth's rotation in one crate |
| [merge_three.md](merge_three.md) | merge of the pre-integrator, start and keyrig copies into `srif/core` |
| [one_crate.md](one_crate.md) | the consolidated crate and its bit-for-bit checks against the binaries it replaced |
| [exposure.md](exposure.md) | exposure time and gain; the row-time values; sensor time offsets |
| [parasitic_light.md](parasitic_light.md) | the parasitic-light row time of the SLAM cameras in the estimator |
| [steady_rate.md](steady_rate.md) | the steady heading rate, the rate test, the row skew |
| [yaw_drift.md](yaw_drift.md) | heading drift in turns, the turn test |
| [earth_rotation.md](earth_rotation.md) | the Earth's rotation in the inertial model |
| [imu_integration.md](imu_integration.md) | the inertial integration of the filter |
| [preintegration.md](preintegration.md) | the RC pre-integrator as the inertial factor |
| [reacquisition.md](reacquisition.md) | re-acquisition of points from historical keyrigs |
| [frontend.md](frontend.md) | the photometric front end; the observation log format |
| [uzhfpv.md](uzhfpv.md) | the UZH-FPV drone racing dataset, outdoor and indoor: what the estimator needed, the leader board's measure, results |
| [uzhfpv_changes.md](uzhfpv_changes.md) | UZH-FPV: every setting and every piece of code the data set added, file by file, what the other data sets see of it, and how to get the result again |
| [uzhfpv_flight_summary.md](uzhfpv_flight_summary.md) | UZH-FPV and flight recordings (the FGI Masala drone data set, the scene 40 to 100 m away): what the work added to the estimator, what the results needed, every result, how to get them again, what was left out and why |
| [drone_analysis.md](drone_analysis.md) | UZH-FPV and flight recordings: the analyses behind every setting and change (what was measured, how, what it showed, what it ruled out, which run decided), the order of work on a new data set, what was chosen with a ground truth in hand, and the tools worth building from it |
| [general_rig.md](general_rig.md) | the general rig: N cameras by configuration, the observation-time path |
| [rgb_camera.md](rgb_camera.md) | the Aria RGB camera as a third camera |
| [low_light.md](low_light.md), [low_light_research.md](low_light_research.md), [low_light_plan.md](low_light_plan.md), [low_light_execution.md](low_light_execution.md) | low light and motion blur: what limits the filter at night, research, plan, execution (cross-blurred alignment, matcher rigs) |
| [drift_analysis.md](drift_analysis.md) | what limits the filter on the long recordings |
| [D_analysis.md](D_analysis.md), [E_oracle_data.md](E_oracle_data.md) | two recordings examined in detail; reference data from the batch adjustment |
| [init_survey.md](init_survey.md) | how other systems initialize (survey) |
| [set1_scores.md](set1_scores.md), [set1_scores_v2.md](set1_scores_v2.md), [set3_scores.md](set3_scores.md), [set3_scores_v2.md](set3_scores_v2.md), [set4_scores.md](set4_scores.md) | runs on sets 1, 3, 4 of the benchmark (our estimator, SLAM Dunk): scores of the training recordings, run facts of all |

Other files: `expo/transitions.txt` (indoor / outdoor transitions), `lowlight/nightfix_study/` (status and two
scripts of the start-at-rest fix), `lowlight/execution_study/` (two scripts of the matcher-rig work),
`drone_analysis/` (the 45 analysis scripts of the drone work with their status).
