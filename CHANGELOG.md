# Changelog

The baselines of the estimator, newest first. A baseline is a state of the estimator and of its Aria profile
(`profiles/aria.env`) with which full-length runs on LaMAria were made. Switches called "off" are in the binary but
not in a profile. Every switch: [core/README.md](core/README.md); design: [docs/DESIGN.md](docs/DESIGN.md).

## n.2 (2026-12-05)

The consolidation of the Aria profile. The profile of n.1 is kept as `aria_v2`.

Profile (`aria`)
- `PHXBLUR=3 PHXBK=1`: the linear cross-blurred alignment, where the recording has exposures (`RP_NEEDS_EXPO` now
  takes a list: `PLS,PHXB`).
- `SKYEL=-100`: the elevation sky rule off.
- The label-map rule `SEMKILL=1,2,3,6 SEMSKYRHO=0.005 SEMSKYAGE=10 SEMSKYIN=10`: people, animals and water dropped;
  the inside of the sky dropped, its edge only for far points. It acts only when a label map is given.

Label maps (new; nothing changes without a map)
- `SEMMASK=<file>`: maps of coarse classes per frame and camera (format in core/README.md), with `SEMKILL`,
  `SEMSKYRHO`, `SEMSKYAGE`, `SEMSKYIN`, short tracks on a class (`SEMSHORT`, `SEMSHORTAGE`, `SEMSHORTLOG`) and
  `SEMLOG`.
- `SEMDELAY=n`: maps applied n frames per image late, as from a labelling network running beside the estimator.
- `SEMLIVE=<command>`: maps computed during the run by a label-map server (`tools/sem_server.py`: the public DINOv2
  ViT-L/14 backbone in ONNX with the DINOv2 linear ADE20K head), with `SEMEVERY` (20) and `SEMSAVE`; with `SEMDELAY`
  deterministic and equal to the run on the saved maps.
- run_profile.sh: `SRIF_SEM`, `SRIF_SEMDELAY`, `SRIF_SEMLIVE`.

Other new switches, all off (the output is unchanged when they are off)
- Consider states: `CONS`, `CONSBETA`, `CONSLOG` (calibration blocks used with their uncertainty, not updated).
- Backward smoothing: `RTS=<file>` (records) and the subcommand `srif smooth` (`RTSCAL` 0 to 3).
- Front end: `PHXBLUR=2` / `3` with `PHXBK`; template renewal `PHRENEW*`; `PHCANDCORN`; the 2x2 direction weight
  `PHW2`, `PHW2SIG`, `PHW2MIN`, `PHW2GATE`; the short retry of lost points `PHRETRY`, `PHRETRYD`, `PHRETRYW`.
- Gate and strikes: `GATE2`, `GATE2AGE`, `SIG2`, `SIG2AGE`, `STRIKEYOUNG`, `STRIKEHEAL`, `SIGSTRIKE`, and the gate
  log `GATELOG`.
- Keyframes at sharp frames: `KFSHARP`, `KFSHARPPX`, `KFSHARPONLY`, `KFSHARPMAX`, `KFSHARPEXP`, `KFSHARPLOG`.
- Historical keyrigs: `HISTREHOST` (`HISTREAGE`, `HISTREMAX`) and `HISTID` (`HISTIDR`, `HISTIDK`, `HISTIDD`,
  `HISTIDN`, `HISTIDS`, `HISTIDLOG`).
- Matcher rigs switched by track length: `MRAUTO`, `MRAUTOTAU`, `MRAUTOHYS`, `MRAUTORIG`, and `TRKLOG`.

Tests and docs
- regress.sh: the `default` check pinned to `PROFILE=aria_v2`, the profile of its stored reference.
- docs/parked.md: re-acquisition beyond the keyrigs; the magnitude and the direction of gravity; section B4 (short
  retry, corner candidates, sharp keyframes as matcher rigs: built, not in the profile). core/README.md and
  docs/DESIGN.md: every new switch.

## n.1 (2026-11-28)

The first version.
- The estimator `srif`: a fixed-lag smoother in square-root information form, a photometric front end next to a
  corner tracker; TUM-VI and LaMAria; the `.vrs` reader and `srif-vrs prep`, the tracker `srif-track`, the evaluation
  `srif-eval`; single-precision and (parked) GPU builds.
- The Aria profile (since n.2 `aria_v2`): calibration states `CAL=r0t0r1t1i0i1gm` with their safe start, the
  parasitic-light row time (`PLS`), the Earth's vertical rate (`EARTHLAT`), historical keyrigs (`HIST=1
  HISTGATE=20`), with run.sh's start alignment (`VIA=10 VIAT=5 VIAFIT=5`, `VIARULE=2`); `aria_rgb` adds the RGB
  camera, `aria_v1` is the profile before.
- Scripts: build, download and preparation of TUM-VI and LaMAria recordings, ready-to-run evaluations, the official
  score's wrapper, batch runs, the regression suite.
- Docs: design overview, research log, parked ideas, reports.
