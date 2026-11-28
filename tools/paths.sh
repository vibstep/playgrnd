# paths.sh : the locations every srif script uses (sourced, not run; the caller sets S = the srif folder first).
#
# Settings (environment variables; README.md "Settings"):
#   SRIF_DATA    data root (default ~/data). LaMAria: $SRIF_DATA/lamaria/<seq>/ (raw/ written by `srif-vrs prep`,
#                pgt.txt, aria_calibration.json, control_points.json) and $SRIF_DATA/lamaria/dl/<seq>/<seq>.vrs;
#                TUM-VI: $SRIF_DATA/tumvi/dataset-<seq>_512_16/mav0
#   SRIF_WORK    work root (default srif/work): tracks/lamaria/<seq>rsY2.txt, tracks/tumvi/<seq>anc_st.txt, out/
#   SRIF_OUT     run outputs (default $SRIF_WORK/out): <seq>_<tag>.{txt,log,sum,rpe,obs,score}
#   SRIF_BINDIR  the binaries srif, srif-track, srif-vrs, srif-eval (default srif/target/vrs/release)
# Compatibility with the repository this folder comes from: when SRIF_WORK is not set and the experiment directory
# ../experiments/msckf_curvature_cpp/causal/sliding_marg/real exists next to srif/, that directory is the work root
# with its own layout (tracks data/lamaria/<seq>rsY2.txt and data/tumvi_rs/<seq>anc_st.txt, outputs out/srif,
# official scores out/srif_score, TUM-VI calibration data/tumvi/<seq>_kb.txt where present). A copy of srif/ alone
# never sees it.
#
# Defines: SRIF_DATA (exported), LAMD, TUMD, LEGACY (1: the experiment directory's layout), WROOT (work root and the
# runs' working directory), OUT, SCOREDIR, TRK_LAM, TRK_TUM, SRIF_BINDIR, G (the memory guard); functions tumcal <seq>
# (TUM-VI calibration file), lamaria <seq> (true when $LAMD/<seq>/raw exists).
for v in SRIF_DATA SRIF_WORK SRIF_OUT SRIF_BINDIR; do   # (relative settings: from the caller's directory)
  case ${!v:-} in ''|/*) ;; *) export $v=$PWD/${!v};; esac
done
export SRIF_DATA=${SRIF_DATA:-$HOME/data}
LAMD=$SRIF_DATA/lamaria; TUMD=$SRIF_DATA/tumvi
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
lamaria() { [ -d $LAMD/$1/raw ]; }
