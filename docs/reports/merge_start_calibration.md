# Start alignment and calibration start together (2026-11-24)

The start alignment of `startup.md` (S: `VIA=10 VIAT=5 VIAFIT=5`) and the calibration start of
`calibration_thermal.md` (C: the recommended configuration `tmjwcb`) were merged into one crate (`srif/core_next`,
now also `srif/core`) and measured together (SC). All tables: `merge/study/mg2_tables.log`; what was run, in order:
`merge/study/mg2_status.txt`.

## Conclusions

1. **The merge is exact.** With the switches off the binary equals `build/srif_u1`; with S alone it equals the
   start-up study's binary (`st_bin/v13`), with C alone the calibration study's (`tc_bin/v7`): 300 frames of
   R_01_easy in three configurations each, 16 start-test starts (13 with a later first frame), 4 turn-test clips,
   full-length R_11_5cp; trajectory, observation log, log lines and state log. The regression suite passes (38
   checks).
2. **Order of the two procedures.** With the alignment on, the clock of the calibration start (hold, opening)
   starts at the first solved frame; a new first frame under `VIAT` rebuilds everything. The alternative (clock from
   the first frame, `CALT0=1`) was measured and makes no difference (turn test and start test the same within the
   spread), because the bias-settled condition decides the release. The health check with restart was left out.
3. **SC = C plus S's robust start, with two exceptions.** The turn test is slightly worse than C on the same clips
   (the calibration is released later). One turn-test clip is lost,
   by S alone too (sequence_2_11 clip 4: the alignment is refused three times, then starts at rest while the wearer
   walks at 1.2 m/s; a restart also discards the clip's warm-start velocity). C's known losses persist
   (sequence_1_20, sequence_4_10, R_04).
4. **Recommended default for Aria recordings with a thermal table: SC**; without a table (TUM-VI) the calibration
   states stay off, i.e. S alone.

## Tables (samples in brackets)

Start test, 191 starts: S (1) none ran away and none was slow; the starts that run away without the alignment run
away with C too, and SC (1) has none, as S.

Turn test, 28 clips, mean abs error (deg), on the 27 clips every configuration ran: REF (3) 0.502, S (1) 0.505.
C (cold start inside the clip, and as a running filter; three samples each), SC (2) and S + C running (1) lower it to
less than half; SC is slightly above C with the same start inside the clip (item 3).

Full length, the 11 training recordings with control points:

| | REF | S |
|---|---|---|
| mean score | 60.8 | 60.8 |
| mean ATE (m) | 2.71 | 2.69 |
| R_12_10cp | 59.1 | 58.3 |
| sequence_1_19 | 82.0 | 81.8 |
| sequence_1_20 | 86.7 | 84.5 |
| sequence_4_10 | 79.2 | 77.2 |
| sequence_2_11 | 44.3 | 44.2 |
| sequence_1_10 (set 1 test) | ran away | runs |

C and SC: mean score and mean ATE better than REF and S, R_12_10cp, sequence_1_19 and sequence_2_11 higher,
sequence_1_20 and sequence_4_10 lower; sequence_1_10 runs with SC and runs away with C.

R_01..R_07: 5 s window error 0.543 / 0.514 % (REF / S; C and SC inside the same rounding spread), ATE 0.289 / 0.279 m
(REF / S; lower with C and SC). TUM-VI (states off): SC is bit-identical to S; room1 0.030, corridor1 0.205,
outdoors4 0.911 m against REF 0.030 / 0.189 / 0.823 (one sample each).

## Not determined

- That the later release is the whole cause of SC's small loss on the turn test (a reading, not tested separately).
- Why sequence_2_11 clip 4 has too few tracks at its third first frame.
- The thermal table of sequence_1_10 is emulated from a stored run of the same recording (no thermometer data).
- One sample only for the C start test, the SC start test, `CALT0` and TUM-VI.
