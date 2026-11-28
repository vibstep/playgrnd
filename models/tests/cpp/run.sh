#!/bin/bash
# run.sh : builds the C++ reference harnesses of this directory and regenerates tests/data/*.txt, the reference
# values the Rust tests compare with. The data files are kept in the repository: the tests do not need a C++
# compiler. Run it again when a reference source changes (photo.hpp, sliding.cpp, VI-BA).
#   photo_ref.cpp    the estimator's camera (photo::KB): Aria and TUM-VI calibration files      -> photo_ref.txt
#   viba_ref.cpp     VI-BA's own projection models and IMU compensation                          -> viba_ref.txt
#   predict_ref.cpp  predict() / boxminus() of sliding.cpp                                       -> predict_ref.txt
#   slice_ref.py     the converter's cut of the IMU stream into the segments of a frame         -> slice_ref.txt
# The binaries go to the estimator's job directory (real/out/jobs/md_*), nothing is written outside this crate
# and that directory. All reference sources are only read.
set -e
here=$(cd "$(dirname "$0")" && pwd)
W=$(cd "$here/../../../.." && pwd)                                   # the worktree
S=$W/experiments/msckf_curvature_cpp/causal/sliding_marg            # sliding.cpp
R=$S/real                                                           # photo.hpp, calibration files
V=$HOME/VIBA/visual_inertial_bundle_adjustment
E=$HOME/vio_ref/mamba/envs/vio
CXX="$E/bin/x86_64-conda-linux-gnu-g++ -std=c++17 -O2 -I$E/include/eigen3"
out=$S/real/out/jobs
data=$here/../data
aria=$HOME/data/lamaria/R_01_easy/raw/aria_cal.txt
kb=$R/data/tumvi/corridor1_kb.txt
mkdir -p "$data" "$out/md_tmp"
export TMPDIR=$out/md_tmp                                           # compiler temporaries

$CXX -I"$R" "$here/photo_ref.cpp" -o "$out/md_photo_ref"
"$out/md_photo_ref" "$aria" "$kb" > "$data/photo_ref.txt"

$CXX -DSOPHUS_USE_BASIC_LOGGING -I"$V/lib" -I"$V/lib/motion" -I"$V/build/_deps/sophus-src" \
  "$here/viba_ref.cpp" "$V/lib/calibration/CameraProjection.cpp" "$V/lib/motion/preintegration/CompensateJac.cpp" \
  -o "$out/md_viba_ref"
"$out/md_viba_ref" "$aria" "$kb" > "$data/viba_ref.txt"

$CXX -I"$S" "$here/predict_ref.cpp" -o "$out/md_predict_ref"
"$out/md_predict_ref" > "$data/predict_ref.txt"

PATH=$HOME/vio_ref/pybin:$PATH python3 "$here/slice_ref.py" > "$data/slice_ref.txt"

wc -lc "$data"/*.txt
