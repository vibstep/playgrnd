# srif-viz: a viewer of the estimator at work

Shows what the estimator does, frame by frame, while it runs or afterwards:

- the images of the cameras with the points it follows, coloured by kind (photometric patch, corner track, feature
  tie, matcher point) and marked by what happened to each observation (used, gated, not used);
- the cloud of points in space with the uncertainty of each point's distance;
- the trajectory, the frames of the window and the keyrigs;
- the place rig a tie point was made in, beside the present images.

It is a page in a browser. Nothing is installed besides the two programs of this folder.

## How it is built

    estimator (srif) --VIZREC=<file>--> record file --> srif-viz serve --> http://127.0.0.1:8808/ --> browser

The estimator writes a **record**: one message per frame, appended to a file. The viewer program `srif-viz` reads
the record, also while it grows, and serves the page. The record is the only link between the two. A run can be
watched while it is made, or its record opened later; both are the same to the viewer.

The estimator's side is one file, `core/src/viz.rs`. It only reads the estimator's state. With `VIZREC` unset
every call returns at once and a run's output is the same, bit for bit, as that of a binary without it. With
`VIZREC` set the estimate is also the same bit for bit; only the time per frame grows a little (below). The frame
loop never waits for the record: a frame whose message cannot be handed over is dropped and counted.

## Build

    TARGET=vrs srif/build.sh build --release -p srif -p srif-viz --features srif/vrs,srif-viz/vrs

makes `srif/target/vrs/release/srif-viz` (and the estimator with the hook). The feature `srif-viz/vrs` reads the
images from an Aria recording (`.vrs`) and needs the VRS library (`srif/vrs/build_vrs.sh`); without it the viewer
reads images from PNG folders only.

## Use

With the scripts of this folder, for any recording they know (LaMAria, TUM-VI, EuRoC layout, UZH-FPV, flight
recordings):

    srif/run.sh mytest room1 VIZ=1 &            # the run, with the record <out>/room1_mytest.viz
    srif/view.sh mytest room1                   # the viewer with that record, the recording's images and ground truth

then open `http://127.0.0.1:8808/`. The viewer may be started before the run's first frame (it waits for the
file), during the run or after it. While the record grows the page follows the newest frame ("live"); move the
slider to look back, press "live" to follow again.

By hand:

    VIZREC=/tmp/run.viz srif/run.sh mytest R_01_easy &
    srif-viz serve /tmp/run.viz --vrs <data>/lamaria/dl/R_01_easy/R_01_easy.vrs

    srif-viz serve <record> [--vrs <recording.vrs> | --png <dir>] [--gt <file or folder>] [--port 8808]
                            [--bind 127.0.0.1] [--web <dir>] [--map-rel 0.3] [--map-cell 0.02]
    srif-viz info <record>
    srif-viz import --run <dir> <seq> [--tag G5] -o <record>
    srif-viz import --obs <f> --frames <f> [--traj <f>] [--ref <name>=<f>]... [--tie <f>] [--tietracks <f>] -o <record>

| option | what |
|---|---|
| `--vrs <file>` | the images from the recording (JPEG bytes as stored) |
| `--png <dir>` | the images of a `mav0` folder: the file `<dir>/cam<k>/data.csv` names for the frame's time (lines `t_ns,file`, within 2 ms), else `<dir>/cam<k>/data/<t_ns>.png` |
| `--gt <file or folder>` | a ground truth, drawn beside the estimate (below) |
| `--port`, `--bind` | where the page is served; by default only this machine can reach it |
| `--web <dir>` | serve the page's files from this folder instead of the ones built into the program (for work on the page) |
| `--map-rel x` | a point that leaves the estimator stays in the map only when the standard deviation of its inverse distance is at most x times the inverse distance (default 0.3; 0: every point) |
| `--map-cell d` | and only the first point in each cell of d metres (default 0.02; 0: every point) |

The page is served without a password. To look from another machine, forward the port
(`ssh -L 8808:127.0.0.1:8808 <host>`) rather than binding to a public address.

`info` lists a record's messages and says whether it is whole. `import` makes a record from the stored logs of a
past run (observation log, frame table, trajectory, tie log); such a record has images, observations and
trajectories but no cloud, since no stored log holds the points.

## The estimator's switches

| switch | default | what |
|---|---|---|
| `VIZREC=<file>` | - (off) | write the record |
| `VIZPTS=<n>` | 1 | the points only in every nth frame (a smaller record; the page shows the last ones) |
| `VIZRES=0` | 1 | no residuals of the observations (saves their computation) |
| `VIZMARG=<n>` | 5 | the uncertainty of the distances with the frames free, in every nth frame; 0: never |
| `VIZNAME=<text>` | `live` | the name shown in the page |
| `VIZCAMS=<name,...>` | by the rig | the cameras' names in the page |
| `VIZROT=<deg,...>` | 90 for Aria cameras, else 0 | how the page turns each camera's image (clockwise) |

At the end of a run the estimator prints how many frames it published and how many it dropped.

## The page

Left: the images, one pane per camera of the rig, laid out so that they are drawn as large as the space allows;
the boxes under "Images" show and hide each camera. Right: the 3-D view. Bottom: play, step, speed, the slider, "live". The strip above the slider
shows the segments of the trajectory in their colours, restarts in red, and the frames in which tie points were
made in magenta.

Marks in the images:

| mark | meaning |
|---|---|
| dot | observation used |
| hollow dot | used, the point still on probation or without a distance |
| square | used, the point belongs to a keyrig |
| ring around the dot | the point is new in this frame; two rings: found again |
| red cross in a ring | this observation alone removed by the gate |
| cross in the point's colour | removed by the gate together with its point |
| faint ring | observation not used |
| thin line | the path of the point over the last frames |
| white line | the residual, 12 times enlarged, from the measured pixel towards the predicted one |

Colours: green photometric patch, orange corner track, magenta feature tie, blue matcher point.

In the 3-D view each point with a known distance has a line along its ray: the interval of its distance at 1, 2 or
3 sigma of its inverse distance. A line that fades out has no far end (the interval reaches infinity). Two
uncertainties can be shown:

- **given the poses**: the frames taken as known. Available for every point in every frame.
- **marginal**: the frames free, as the filter knows them. Larger or equal. Computed every `VIZMARG` frames for the
  active points, and shown for 30 frames at most.

"Colour by uncertainty" colours the points by the relative uncertainty of their distance instead of by kind.

A click on a point, in an image or in the 3-D view, selects it: it is ringed in every image and in the cloud, and
the box at the left gives its numbers. For a tie point the place rig it comes from is shown below the present
images, with the pixel it was made from, and a line joins it to that rig in the 3-D view.

| key or mouse | does |
|---|---|
| space | play, pause |
| left, right (with shift: 10 frames) | step |
| F | next follow mode: position, behind the wearer, top-down, the whole run, free |
| Esc | drop the selection |
| drag | turn the view |
| right drag, or shift and drag | move the view |
| wheel | zoom |

The address takes `?frame=<n>`, `follow=track|behind|top|all|free`, `dist=<metres>`, `unc=cond|marg|both|off`,
`cams=0,2` (the cameras shown; `rgb=1`: all of them), `unused=1`.

The trajectory drawn is the one of the run's trajectory file: each frame's pose as it was when the frame was the
newest, and after a restart the segments joined the way the trajectory file joins them. Frames removed at a restart
have no pose; the page says so.

## Ground truth

`--gt <file or folder>` draws a reference trajectory beside the estimate and writes, for the frame shown, how far
the estimate is from it. Read: a CSV in EuRoC layout (`timestamp [ns], x, y, z, ...`), a folder holding
`state_groundtruth_estimate0/data.csv` or `mocap0/data.csv`, or a text file with lines `t[s] x y z ...`. `view.sh`
gives the recording's own.

The ground truth has its own world. It is moved onto the estimate by a turn about the vertical and a shift, fitted
by least squares to the frames that have a ground truth; the page's list of references says over what and with
what remaining distance. Where the ground truth covers less than half of the run (a long walk with motion capture
at its two ends only), only its first stretch is fitted, so the distance at the other end is the drift of the run.
While a run is followed live the fit is made again every two seconds.

A frame has a ground truth when it lies between two of its samples that are close in time: 0.25 s apart at most,
or three times the usual step of a slow reference (a satellite position for every few images), up to 1 s.

## Rigs and datasets

Nothing in the viewer or in the record is specific to one device. A record says how many cameras there are, their
names and how their images are to be turned; observations carry their camera and their pixel in the stored image.
The estimator's side computes those pixels with the estimator's own camera models: the fisheye model of Aria
glasses, Kannala-Brandt (TUM-VI), and the pinhole model with radial-tangential distortion (EuRoC, KITTI).

| data | rig | images for the viewer |
|---|---|---|
| LaMAria (Aria glasses) | two grey fisheye cameras and a colour camera, images turned by 90 degrees | `--vrs <recording>` |
| TUM-VI | stereo pair, fisheye, 512 x 512 | `--png <...>/mav0` |
| EuRoC, and any recording in its layout | stereo pair, pinhole, any size | `--png <...>/mav0` |
| UZH-FPV (racing quadrotor) | stereo pair, fisheye, 640 x 480; images named by the camera's own clock | `--png <...>/mav0` |
| flight recordings (FGI Masala) | stereo pair looking down, 40 to 100 m above the ground; images named by a counter | `--png <...>/mav0` |

A camera beyond the first two whose model the estimator does not hold is shown without overlays.

## What it costs

On an Aria recording (two grey cameras and the colour camera, about 1500 points, 39 ms per frame on 5 threads):

| | time per frame | |
|---|---|---|
| `VIZREC` unset | +0 | output identical bit for bit to a binary without the hook |
| `VIZREC`, `VIZMARG=0` | +0.3 ms | |
| `VIZREC` (marginal every 5th frame) | +0.7 ms | each marginal: 0.6 ms of copies in the frame loop, 26 ms on a thread of its own |
| `VIZREC`, `VIZMARG=1` | +2 ms | |

The record takes about 55 kB per frame (compressed), 0.7 GB for 20 minutes. The viewer holds the whole trajectory
and map in memory (0.2 GB for 20 minutes, 0.7 million map points) and reads the frames from the file when asked.

## The record

`src/format.rs` is the reference; `src/lib.rs` exports it, and the estimator writes with the same code the viewer
reads with. In short: the 8 bytes `SRIFVIZ1`, a text header (`key=value` lines), then messages. A message has a
12-byte head (length, type, flags, frame) and a body of sections, each a table of fixed-size entries (tag, entry
size, count). A body of 256 bytes or more is compressed (deflate). All numbers are little-endian. A reader skips
message types and sections it does not know, and a longer entry than it expects is read by its first bytes, so the
format can grow. The record holds no path and no name of a machine.

| message | holds |
|---|---|
| frame | time, pose, speed, biases, the frames of the window, camera extrinsics, keyrigs, observations (pixel, kind, state, flags, residual), points (anchor, ray, inverse distance and its standard deviation, flags), timing |
| tie | the tie points made in this frame: place rig, cameras, pixels |
| rig | a place rig and its key pixels |
| marginal | point, standard deviation of the inverse distance with the frames free |
| restart, segments | a restart and its rule; the table of the trajectory's segments with their transforms |
| reference | a reference trajectory (import) |
| end | the run ended |

## Files

| file | what |
|---|---|
| `../core/src/viz.rs` | the estimator's side: copies in the frame loop, a thread that builds and writes the messages, a thread for the marginal |
| `src/format.rs` | the record |
| `src/state.rs` | what the viewer keeps of a record: index of the frames, trajectory, map, ties, segments |
| `src/serve.rs`, `src/http.rs` | the page's requests (`/status`, `/frame/<n>`, `/traj`, `/map`, `/ties`, `/rig/<n>`, `/img/<cam>/<n>`) |
| `src/images.rs` | images from a `.vrs` or from PNG folders |
| `src/import.rs` | records from stored logs |
| `web/` | the page: `index.html`, `app.js`, `gl.js` (WebGL 2, no library) |

## Limits

- The page needs WebGL 2.
- Tested on recordings of Aria glasses on the CPU. With `GPU=1` the hook has not been run; the marginal checks that
  the solve's buffers fit together and is skipped when they do not.
- The front end's reasons for losing a track are not in the record; an observation that the gate removed is.
- The marginal is that of the last linearization of the frame's solve, as `MATMARG` computes it.
