#!/bin/bash
# Resubmit BZ evaluations (and missing BZ allocations) from redo_bz.sh whose jobs ended without a result,
# e.g. TIMEOUT at the 12-hour limit, or that completed with no solution (welfare NaN). Jobs you cancelled yourself are left alone. Resubmitted jobs run on mit_preemptable with a 36-hour limit.
# Safe to run more than once: a draw is resubmitted only if its last job ended badly and it has no
# newer submission in logs/rescue_ids.txt that is still pending, running or completed.
#
#   DRY=1 bash rescue_evals.sh     list what would be resubmitted
#   bash rescue_evals.sh           resubmit
set -uo pipefail
cd ~/15S09/batch0
export HOUR_STRIDE=2 GRB_METHOD=2 GRB_NUMFOCUS=2 GRB_BARHOM=1 GRB_CROSSOVER=0 MIP_GAP=1e-5
SB="sbatch --parsable -p mit_preemptable -t 1-12:00:00 --requeue -c 8 --mem=16G --exclude=node2805"
touch logs/rescue_ids.txt

state() { sacct -j "$1" -X -n -o State 2>/dev/null | head -1 | awk '{print $1}'; }
bad()   { case "$1" in TIMEOUT|FAILED|NODE_FAIL|OUT_OF_MEMORY|BOOT_FAIL|DEADLINE) return 0;; *) return 1;; esac; }
# a job that ended normally but whose evaluation found no solution (welfare NaN in its bz_draws file)
nan_result() {  # folder draw
  local f="results/$1/bz_draws_d$2-$2.csv"
  [ -f "$f" ] && awk -F, 'NR==1{for(i=1;i<=NF;i++) if($i=="welfare_M") c=i; next} $c=="NaN"||$c==""{bad=1} END{exit !bad}' "$f"
}
envs()  {   # folder -> env assignments for run.sbatch
  case "$1" in
    full_s2)          echo "RUN_TAG=full_s2 BZ_FROM=results/full_s2";;
    full_s2_ty)       echo "RUN_TAG=full_s2_ty THETA_YEARLY=true BZ_FROM=results/full_s2";;
    full_s2_bat0)     echo "RUN_TAG=full_s2_bat0 BATTERY_AF=0 BZ_FROM=results/full_s2_bat0";;
    full_s2_bat0.5)   echo "RUN_TAG=full_s2_bat0.5 BATTERY_AF=0.5 BZ_FROM=results/full_s2_bat0.5";;
    full_s2_beta*)    echo "RUN_TAG=$1 BETA=${1#full_s2_beta} BZ_FROM=results/full_s2";;
  esac
}
sub() { if [ -n "${DRY:-}" ]; then echo 0; else env "$@" $SB run.sbatch; fi; }
out() { if [ -n "${DRY:-}" ]; then echo "DRY $*"; else echo "$*" | tee -a logs/rescue_ids.txt; fi; }

# latest job per (folder, draw, kind): rescue submissions override the original ones
cat logs/redo_bz_ids.txt logs/rescue_ids.txt |
  sed -nE 's/^(full_s2[^ ]*) draw ([0-9]+): (BZ|eval) job ([0-9]+).*/\1 \2 \3 \4/p' |
  awk '{last[$1" "$2" "$3]=$4} END{for (k in last) print k, last[k]}' | sort -k1,1 -k2,2n -k3,3 > /tmp/rescue_last.$$

declare -A NEWBZ
while read -r dir d kind j; do
  [ "$kind" = BZ ] || continue
  st=$(state "$j")
  if bad "$st" && [ ! -f "results/$dir/alloc_BZ_draw$d.csv" ]; then
    nj=$(sub $(envs "$dir") MODELS=bz BZ_EVAL=false BZ_FIRST=$d BZ_DRAWS=1)
    NEWBZ["$dir $d"]=$nj
    out "$dir draw $d: BZ job $nj (rescue; $j ended $st)"
  fi
done < /tmp/rescue_last.$$

while read -r dir d kind j; do
  [ "$kind" = eval ] || continue
  st=$(state "$j")
  key="$dir $d"
  # an eval of a beta folder depends on the main folder's BZ job for the same draw
  src="$dir"; case "$dir" in full_s2_beta*) src=full_s2;; esac
  dep=""; [ -n "${NEWBZ[$src $d]:-}" ] && dep="--dependency=afterok:${NEWBZ[$src $d]}"
  if [ "$st" = COMPLETED ] && nan_result "$dir" "$d"; then st="COMPLETED_NaN"; fi
  if bad "$st" || [ "$st" = COMPLETED_NaN ] || [ "$st" = PENDING -a -n "$dep" ]; then
    [ "$st" = PENDING ] && [ -z "${DRY:-}" ] && scancel "$j"
    nj=$(SB="$SB $dep" sub $(envs "$dir") MODELS=bzeval BZ_FIRST=$d BZ_DRAWS=1)
    out "$dir draw $d: eval job $nj (rescue; $j ended $st) $dep"
  fi
done < /tmp/rescue_last.$$
rm -f /tmp/rescue_last.$$
