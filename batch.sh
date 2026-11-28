#!/bin/bash
# batch.sh <jobs file> [parallel, default 3] [threads per run, default 4] : run the lines "<tag> <seq> [ENV=val ...]"
# of a file with run.sh. Lines whose result (<out>/<seq>_<tag>.sum, tools/paths.sh) exists are skipped.
S=$(cd "$(dirname "$0")" && pwd); . $S/tools/paths.sh
f=$(realpath "$1"); n=${2:-3}; th=${3:-4}
while read -r tag seq rest; do
  [ -z "$tag" ] && continue
  [ -s $OUT/${seq}_$tag.sum ] || echo "$tag $seq $rest"
done < "$f" | OMP_NUM_THREADS=$th xargs -P $n -L 1 $S/run.sh
echo BATCH_END
