# Documents

## 1. Ideas parked for later: [parked.md](parked.md)

What to take up again, with where each item stands and what should be true first:

- **N, new since 2026-12-09**: place rigs that keep their frame's points, what the causal ties left open, and more.
- **B3, three ideas for after the release**: Schmidt (consider) states to switch calibration components on and off
  online; RTS smoothing, a trajectory re-estimated backwards at the linearization points; matcher rigs active only
  where tracking is hard (by the average track length).
- **B2, matcher rigs** (external correspondences in the filter, switch `MR`): what was measured, why it is a no go so
  far, and the ordered list of what was not tried.
- **B, worth a second look**: principal point and distortion as states, accelerometer matrix, time offsets, filter
  over-confidence, the second IMU, the steady heading rate, the night front end, the start alignment details,
  simpler parasitic-light and re-acquisition models, magnetometer, moving platforms, and more.
- **A, parked by decision**: thermal tables, lifted points, single precision, the start-up health check, doors,
  exposure metadata.
- **C, loose ends**; **D, retired** (the C++ estimators).

## 2. The research log: [tried.md](tried.md)

Every line of work on the estimator that produced a result: the idea, how it was tested, the numbers, the verdict,
what was not tried, and where the code and the report are. Read its section "How to read the numbers" first.

## 3. The design overview: [DESIGN.md](DESIGN.md)

How the estimator works and where each part is in the code: the per-frame solve, the square-root model and the
elimination, the points, the inertial side, the calibration states, the start, the photometric front end,
historical keyrigs, sensor timing, the Earth's rotation, the general rig and the RGB camera, matcher rigs,
numerics, verification, a module map.

## 4. The reports: [reports/](reports/README.md)

The technical reports that the three documents above cite, with their figures; the index lists each one.

Elsewhere in this folder: [../README.md](../README.md) (build, run, evaluate, settings), [../core/README.md](../core/README.md)
(the estimator: switch table), [../track/README.md](../track/README.md) (the tracker and the tracks file),
[../vrs/README.md](../vrs/README.md) (reading Aria `.vrs` recordings, `srif-vrs prep`), [../gpu/README.md](../gpu/README.md)
(the GPU paths, parked).
