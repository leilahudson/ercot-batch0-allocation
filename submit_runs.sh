#!/bin/bash
# submit_runs.sh — submits the remaining runs of the Texas study, all at 39 hours (HOUR_STRIDE=2) with the
# Gurobi settings that work on this network. Run from the repo folder:
#   bash submit_runs.sh baseline      W0 for the main study: MODELS=base,base3 in results/full_s2
#   bash submit_runs.sh battery       phi = 0.5 and 0: BASE, 10 BZ draws, OPT (ii), in results/full_s2_bat0.5 and _bat0
#   bash submit_runs.sh upgcost       C_l = 2e5, 5e5, 1e6 $/MW-yr: BASE, BASE_iii and OPT (iii), in results/full_s2_C<value>
#   bash submit_runs.sh beta          beta = 0.3, 0.5: the 20 saved BZ allocations re-scored (bzeval) and OPT (ii), in
#                                     results/full_s2_beta<value>; W0 does not depend on beta (use --base-from in summarize.py)
#                                     DEP=afterany:<ids> makes the re-scoring wait for the main BZ jobs
# PART=sched_mit_sloan_batch bash submit_runs.sh battery    sends the jobs to another partition (default mit_normal)
set -e
cd "$(dirname "$0")"
mkdir -p logs
PART=${PART:-mit_normal}
export HOUR_STRIDE=2 GRB_METHOD=2 GRB_NUMFOCUS=2 GRB_BARHOM=1 GRB_CROSSOVER=0 MIP_GAP=1e-5
TL=$([ "$PART" = mit_normal ] && echo 12:00:00 || echo 1-12:00:00)
sub() { sbatch -p "$PART" -t "$TL" --requeue "$@" run.sbatch; }

case "$1" in
  baseline)
    RUN_TAG=full_s2 MODELS=base,base3 sub --mem=110G
    ;;
  battery)
    for af in 0.5 0; do
      tag=full_s2_bat$af
      RUN_TAG=$tag BATTERY_AF=$af MODELS=base sub --mem=40G
      for f in 1 3 5 7 9; do RUN_TAG=$tag BATTERY_AF=$af MODELS=bz BZ_FIRST=$f BZ_DRAWS=2 sub --mem=40G; done
      RUN_TAG=$tag BATTERY_AF=$af MODELS=opt2 sub --mem=110G
    done
    ;;
  upgcost)
    for c in 2e5 5e5 1e6; do
      RUN_TAG=full_s2_C$c UPG_COST=$c MODELS=base,base3,opt3 WARM_FROM=results/full_s2/alloc_OPT_i.csv sub --mem=110G
    done
    ;;
  beta)
    for b in 0.3 0.5; do
      tag=full_s2_beta$b
      for f in 1 6 11 16; do RUN_TAG=$tag BETA=$b MODELS=bzeval BZ_FROM=results/full_s2 BZ_FIRST=$f BZ_DRAWS=5 sub -c 8 --mem=16G ${DEP:+--dependency=$DEP}; done
      RUN_TAG=$tag BETA=$b MODELS=opt2 WARM_FROM=results/full_s2/alloc_OPT_i.csv sub --mem=110G
    done
    ;;
  *)
    echo "usage: bash submit_runs.sh baseline|battery|upgcost|beta"; exit 1;;
esac
squeue -u "$USER" | grep batch0
