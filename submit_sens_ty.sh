#!/bin/bash
# Sensitivity runs again with the threshold set year by year (PGRR145 9.3.2(7)), as the main case in
# results/full_s2_ty. Nothing that the threshold does not touch is recomputed.
#   BZ     re-uses each old folder's saved SCOPF allocations (the SCOPF has no threshold) and only re-applies
#          the rule and re-evaluates, one job per draw
#   OPT    re-solved, warm-started from the old folder's allocation, which stays feasible because the
#          year-by-year threshold is never above the old one
#   W0     does not depend on the threshold, so summarize.py takes it from the old folder with --base-from
#
#   bash submit_sens_ty.sh battery    phi = 0.5 and 0: 10 BZ draws and OPT (ii)  -> results/full_s2_ty_bat<phi>
#   bash submit_sens_ty.sh beta       beta = 0.5 and 0.3: 20 BZ draws and OPT (ii) -> results/full_s2_ty_beta<beta>
#   bash submit_sens_ty.sh upgcost    C_l = 2e5, 5e5, 1e6: OPT (iii)                -> results/full_s2_ty_C<C>
#   bash submit_sens_ty.sh all
set -euo pipefail
cd ~/15S09/batch0
mkdir -p logs
export HOUR_STRIDE=2 GRB_METHOD=2 GRB_NUMFOCUS=2 GRB_BARHOM=1 GRB_CROSSOVER=0 MIP_GAP=1e-5 MILP_TIME=21600
export THETA_YEARLY=true
O="sbatch --parsable -p mit_normal -t 12:00:00 -c 16 --mem=110G --exclude=node2805"
E="sbatch --parsable -p mit_preemptable -t 1-12:00:00 --requeue -c 8 --mem=16G --exclude=node2805"

battery() {
  for af in 0.5 0; do
    old=results/full_s2_bat$af tag=full_s2_ty_bat$af
    j=$(RUN_TAG=$tag BATTERY_AF=$af MODELS=opt2 WARM_FROM=$old/alloc_OPT_ii.csv $O run.sbatch); echo "$tag OPT (ii): $j"
    for d in $(seq 1 10); do
      [ -f "$old/alloc_BZ_draw$d.csv" ] || { echo "$tag draw $d: no saved allocation, skipped"; continue; }
      j=$(RUN_TAG=$tag BATTERY_AF=$af MODELS=bzeval BZ_FROM=$old BZ_FIRST=$d BZ_DRAWS=1 $E run.sbatch)
      echo "$tag draw $d: $j"
    done
  done
}

beta() {
  for b in 0.5 0.3; do
    tag=full_s2_ty_beta$b
    j=$(RUN_TAG=$tag BETA=$b MODELS=opt2 WARM_FROM=results/full_s2_beta$b/alloc_OPT_ii.csv $O run.sbatch); echo "$tag OPT (ii): $j"
    for d in $(seq 1 20); do
      j=$(RUN_TAG=$tag BETA=$b MODELS=bzeval BZ_FROM=results/full_s2 BZ_FIRST=$d BZ_DRAWS=1 $E run.sbatch)
      echo "$tag draw $d: $j"
    done
  done
}

upgcost() {
  for c in 2e5 5e5 1e6; do
    tag=full_s2_ty_C$c
    j=$(RUN_TAG=$tag UPG_COST=$c MODELS=opt3 WARM_FROM=results/full_s2_C$c/alloc_OPT_iii.csv $O run.sbatch); echo "$tag OPT (iii): $j"
  done
}

case "${1:-}" in
  battery) battery ;;
  beta) beta ;;
  upgcost) upgcost ;;
  all) battery; beta; upgcost ;;
  *) echo "usage: bash submit_sens_ty.sh battery|beta|upgcost|all"; exit 1 ;;
esac
squeue -u "$USER" | tail -n +2 | wc -l | xargs echo "jobs in queue:"
