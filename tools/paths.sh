# paths.sh : the locations every srif script uses (sourced, not run; the caller sets S = the srif folder first).
#
# Settings (environment variables; README.md "Settings"):
#   SRIF_DATA    data root (default ~/data). LaMAria: $SRIF_DATA/lamaria/<seq>/ (raw/ written by `srif-vrs prep`,
#                pgt.txt, aria_calibration.json, control_points.json) and $SRIF_DATA/lamaria/dl/<seq>/<seq>.vrs;
#                TUM-VI: $SRIF_DATA/tumvi/dataset-<seq>_512_16/mav0; recordings in EuRoC layout with pinhole
#                cameras (EuRoC itself: get_euroc.sh): $SRIF_DATA/euroc/<seq>/mav0; UZH-FPV:
#                $SRIF_DATA/uzhfpv/<seq>/mav0 (get_uzhfpv.sh); flight recordings: $SRIF_DATA/flight/<seq>/mav0
#   SRIF_WORK    work root (default srif/work): tracks/lamaria/<seq>rsY2.txt, tracks/tumvi/<seq>anc_st.txt,
#                tracks/euroc/<seq>_st.txt (+ <seq>_cal.txt, the camera models), tracks/uzhfpv/<seq>_st.txt,
#                tracks/flight/<seq>_st.txt, out/
#   SRIF_OUT     run outputs (default $SRIF_WORK/out): <seq>_<tag>.{txt,log,sum,rpe,obs,score}
#   SRIF_BINDIR  the binaries srif, srif-track, srif-vrs, srif-eval (default srif/target/vrs/release)
# Compatibility with the repository this folder comes from: when SRIF_WORK is not set and the experiment directory
# ../experiments/msckf_curvature_cpp/causal/sliding_marg/real exists next to srif/, that directory is the work root
# with its own layout (tracks data/lamaria/<seq>rsY2.txt and data/tumvi_rs/<seq>anc_st.txt, outputs out/srif,
# official scores out/srif_score, TUM-VI calibration data/tumvi/<seq>_kb.txt where present). A copy of srif/ alone
# never sees it.
#
# Defines: SRIF_DATA (exported), LAMD, TUMD, EURD, TRK_EUR, UZHD, TRK_UZH, FLYD, TRK_FLY, LEGACY (1: the experiment
# directory's layout), WROOT (work root and the runs' working directory), OUT, SCOREDIR, TRK_LAM, TRK_TUM,
# SRIF_BINDIR, G (the memory guard); functions tumcal <seq> (TUM-VI calibration file), lamaria <seq> (true when
# $LAMD/<seq>/raw exists), euroc <seq> (true when $EURD/<seq>/mav0 exists), eurocal <mav0> (the models of cam0 and
# cam1 from their sensor.yaml: one line per camera, fx fy cx cy k1 k2 p1 p2 k3, the file PHCAL of the estimator
# with PHRADTAN=1), uzhfpv <seq> (true when $UZHD/<seq>/mav0 exists), uzhfpv_set <outdoor|indoor|all|test> (the
# UZH-FPV sequences of that set), flight <seq> (true when $FLYD/<seq>/mav0 exists), flight_env <seq>.
for v in SRIF_DATA SRIF_WORK SRIF_OUT SRIF_BINDIR; do   # (relative settings: from the caller's directory)
  case ${!v:-} in ''|/*) ;; *) export $v=$PWD/${!v};; esac
done
export SRIF_DATA=${SRIF_DATA:-$HOME/data}
LAMD=$SRIF_DATA/lamaria; TUMD=$SRIF_DATA/tumvi; EURD=$SRIF_DATA/euroc; UZHD=$SRIF_DATA/uzhfpv
XR=$S/../experiments/msckf_curvature_cpp/causal/sliding_marg/real
if [ -z "${SRIF_WORK:-}" ] && [ -d "$XR" ]; then
  LEGACY=1; WROOT=$XR
  OUT=${SRIF_OUT:-$WROOT/out/srif}; SCOREDIR=$WROOT/out/srif_score
  TRK_LAM=$WROOT/data/lamaria; TRK_TUM=$WROOT/data/tumvi_rs
else
  LEGACY=0; export SRIF_WORK=${SRIF_WORK:-$S/work}; WROOT=$SRIF_WORK
  OUT=${SRIF_OUT:-$WROOT/out}; SCOREDIR=$OUT/score
  TRK_LAM=$WROOT/tracks/lamaria; TRK_TUM=$WROOT/tracks/tumvi
fi
SRIF_BINDIR=${SRIF_BINDIR:-$S/target/vrs/release}
G=$S/tools/memguard.sh
tumcal() { if [ $LEGACY = 1 ] && [ -s $WROOT/data/tumvi/${1}_kb.txt ]; then echo $WROOT/data/tumvi/${1}_kb.txt; else echo $S/calib/tumvi_kb.txt; fi; }
TRK_EUR=$WROOT/tracks/euroc
lamaria() { [ -d $LAMD/$1/raw ]; }
euroc() { [ -d $EURD/$1/mav0 ]; }
eurocal() {
  local c
  for c in cam0 cam1; do
    awk '{ sub(/#.*/, "") }
         /^intrinsics:/ { gsub(/[][,]/, " "); k = $2 " " $3 " " $4 " " $5 }
         /^distortion_coefficients:/ { gsub(/[][,]/, " "); d = $2 " " $3 " " $4 " " $5 " " ($6 == "" ? 0 : $6) }
         END { if (k == "" || d == "") exit 1; print k, d }' $1/$c/sensor.yaml || return 1
  done
}
TRK_UZH=$WROOT/tracks/uzhfpv
# flight recordings (cameras far from the scene; tools/masala_convert.py ...): $SRIF_DATA/flight/<seq>/mav0, with
# <seq>/flight.env, KEY=value lines that tracks.sh and run.sh read: T0 (first frame, s after the first image),
# MAXR (px from the principal point that are used), and any setting of run.sh
FLYD=$SRIF_DATA/flight; TRK_FLY=$WROOT/tracks/flight
flight() { [ -d $FLYD/$1/mav0 ]; }
flight_env() { [ -s $FLYD/$1/flight.env ] && grep -v '^ *#' $FLYD/$1/flight.env | grep '=' ; }
uzhfpv() { [ -d $UZHD/$1/mav0 ]; }
# uzhfpv_set <outdoor|indoor|all|test|seq> : the UZH-FPV sequences of a set. outdoor, indoor, all: those with public
# ground truth; test: the six of the leader board (no public ground truth); anything else: itself
uzhfpv_set() {
  case $1 in
    outdoor) echo outdoor_forward_1 outdoor_forward_3 outdoor_forward_5 outdoor_45_1;;
    indoor) echo indoor_forward_3 indoor_forward_5 indoor_forward_6 indoor_forward_7 indoor_forward_9 indoor_forward_10 indoor_45_2 indoor_45_4 indoor_45_9 indoor_45_12 indoor_45_13 indoor_45_14;;
    all) echo $(uzhfpv_set indoor) $(uzhfpv_set outdoor);;
    test) echo indoor_forward_11 indoor_forward_12 indoor_45_3 indoor_45_16 outdoor_forward_9 outdoor_forward_10;;
    *) echo $1;;
  esac
}
