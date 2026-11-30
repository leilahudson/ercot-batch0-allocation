#!/bin/bash
# Re-score saved BZ allocations (alloc_BZ_draw<d>.csv) with the current code, which has the numeric fallback
# and finishes the N-1 check. Jobs started before the fallback was added could stop on SUBOPTIMAL and report
# a solution whose N-1 check was not complete; this replaces those results (summarize.py keeps the newest file).
#
#   bash rescore.sh FOLDER FIRST LAST PER_JOB [BATTERY_AF or -] [DEPENDENCY]
#   bash rescore.sh full_s2        1 20 5 -             afterany:30985470:30985472
#   bash rescore.sh full_s2_bat0.5 1 10 5 0.5
#   bash rescore.sh full_s2_bat0   1 10 5 0             afterany:30985487:30985490
#
# A draw with no saved allocation (its SCOPF failed) is skipped and needs a full MODELS=bz run.
set -euo pipefail
dir=$1; first=$2; last=$3; per=$4; af=${5:-}; dep=${6:-}
[ "$af" = "-" ] && af=""
export HOUR_STRIDE=2 GRB_METHOD=2 GRB_NUMFOCUS=2 GRB_BARHOM=1 GRB_CROSSOVER=0 MIP_GAP=1e-5
for ((f = first; f <= last; f += per)); do
  n=$(( last - f + 1 < per ? last - f + 1 : per ))
  env RUN_TAG=$dir MODELS=bzeval BZ_FROM=results/$dir BZ_FIRST=$f BZ_DRAWS=$n ${af:+BATTERY_AF=$af} \
    sbatch -p mit_normal,mit_preemptable --requeue -c 8 --mem=16G --exclude=node2805 \
    ${dep:+--dependency=$dep} run.sbatch
done
