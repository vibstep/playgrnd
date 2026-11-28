#!/bin/bash
# memguard.sh <command ...> : run a command so that it cannot exhaust the machine's memory.
# (2026-11-21: twice a batch of estimator runs with a memory bug filled the 32 GB, the kernel's out-of-memory
#  killer fired on the whole machine and the session went with it.)
#  - The command and everything it starts go into the systemd user slice viojobs.slice, which is shared by all
#    guarded commands (runs, builds, from any terminal) and has a hard memory limit for all of them together:
#    MEMMAX megabytes, default half of the RAM, no swap. Beyond it the kernel kills inside the slice only.
#  - They also get oom_score_adj 1000: if the machine runs out of memory for another reason they go first.
#  - Without a systemd user manager only the oom_score_adj part applies (a warning is printed).
# Nested calls are passed through. Per-process limits (ulimit -v) are set by the run scripts themselves.
# Settings: MEMMAX=<MB> (the slice's limit; the slice is shared, the last value set applies to all guarded commands).
# Used by srif/build.sh, run.sh, tracks.sh, regress.sh and vrs/build_vrs.sh (a copy of the estimator directory's
# tools/memguard.sh, same behaviour).
if [ -n "$MEMGUARD" ]; then exec "$@"; fi
export MEMGUARD=1
tot=$(awk '/MemTotal/{print int($2/1024)}' /proc/meminfo)
max=${MEMMAX:-$((tot / 2))}
if systemctl --user set-property --runtime viojobs.slice MemoryMax=${max}M MemorySwapMax=0 2>/dev/null; then
  exec systemd-run --user --scope -q --slice=viojobs.slice -- choom -n 1000 -- "$@"
fi
echo "memguard: no systemd user slice available, only oom_score_adj is set" >&2
exec choom -n 1000 -- "$@"
