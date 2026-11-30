#!/bin/bash
# Resubmit BZ in two steps, one draw per job, with the current code:
#   step 1 (MODELS=bz BZ_EVAL=false): SCOPF allocation only, saved to results/<folder>/alloc_BZ_draw<d>.csv
#   step 2 (MODELS=bzeval): N-1 secure evaluation of that allocation; starts when step 1 for that draw is done
# Draws that already have a saved allocation skip step 1. The beta folders re-score the main study's allocations.
#
#   bash redo_bz.sh            submit everything below
#   DRY=1 bash redo_bz.sh      print what would be submitted
set -uo pipefail
cd ~/15S09/batch0
export HOUR_STRIDE=2 GRB_METHOD=2 GRB_NUMFOCUS=2 GRB_BARHOM=1 GRB_CROSSOVER=0 MIP_GAP=1e-5
SB="sbatch --parsable -p mit_normal,mit_preemptable --requeue -c 8 --mem=16G --exclude=node2805"
sub() { if [ -n "${DRY:-}" ]; then echo "DRY $*" >&2; echo 0; else env "$@" $SB run.sbatch; fi; }

declare -A MAIN_DEP          # draw -> step-1 job id in results/full_s2 (for the beta re-scoring)
one_folder() {               # folder ndraws battery_af(or -)
  local dir=$1 n=$2 af=$3 d j dep
  local afv=(); [ "$af" != "-" ] && afv=(BATTERY_AF=$af)
  for ((d = 1; d <= n; d++)); do
    dep=""
    if [ ! -f "results/$dir/alloc_BZ_draw$d.csv" ]; then
      j=$(sub RUN_TAG=$dir "${afv[@]}" MODELS=bz BZ_EVAL=false BZ_FIRST=$d BZ_DRAWS=1)
      dep="--dependency=afterok:$j"
      [ "$dir" = full_s2 ] && MAIN_DEP[$d]=$j
      echo "$dir draw $d: BZ job $j"
    fi
    j=$(SB="$SB $dep" sub RUN_TAG=$dir "${afv[@]}" MODELS=bzeval BZ_FROM=results/$dir BZ_FIRST=$d BZ_DRAWS=1)
    echo "$dir draw $d: eval job $j ${dep}"
  done
}

one_folder full_s2        20 -
one_folder full_s2_bat0   10 0
one_folder full_s2_bat0.5 10 0.5

for b in 0.3 0.5; do
  for ((d = 1; d <= 20; d++)); do
    dep=""; [ -n "${MAIN_DEP[$d]:-}" ] && dep="--dependency=afterok:${MAIN_DEP[$d]}"
    j=$(SB="$SB $dep" sub RUN_TAG=full_s2_beta$b BETA=$b MODELS=bzeval BZ_FROM=results/full_s2 BZ_FIRST=$d BZ_DRAWS=1)
    echo "full_s2_beta$b draw $d: eval job $j ${dep}"
  done
done

# baselines that stopped early under the old code
BIG="${SB/-c 8/-c 16}"
j=$(SB="${BIG/--mem=16G/--mem=110G}" sub RUN_TAG=full_s2 MODELS=base,base3); echo "full_s2 BASE, BASE_iii: $j"
j=$(SB="${BIG/--mem=16G/--mem=40G}" sub RUN_TAG=full_s2_bat0 BATTERY_AF=0 MODELS=base); echo "full_s2_bat0 BASE: $j"
