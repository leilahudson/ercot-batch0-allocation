#!/bin/bash
# Main case again with the threshold set year by year (PGRR145 9.3.2(7)), into results/full_s2_ty.
# BZ re-uses the saved SCOPF allocations of results/full_s2 (the SCOPF does not depend on the threshold)
# and only re-applies the threshold and re-evaluates. W0 does not depend on the threshold, so use
# --base-from results/full_s2 in summarize.py. OPT runs on mit_normal so that preemption cannot restart it.
set -euo pipefail
cd ~/15S09/batch0
export HOUR_STRIDE=2 GRB_METHOD=2 GRB_NUMFOCUS=2 GRB_BARHOM=1 GRB_CROSSOVER=0 MIP_GAP=1e-5 MILP_TIME=21600
export THETA_YEARLY=true RUN_TAG=full_s2_ty
O="sbatch --parsable -p mit_normal -t 12:00:00 -c 16 --mem=110G --exclude=node2805"
for v in i ii iii; do
  case $v in i) M=opt1;; ii) M=opt2;; iii) M=opt3;; esac
  j=$(MODELS=$M WARM_FROM=results/full_s2/alloc_OPT_$v.csv $O run.sbatch); echo "OPT ($v): $j"
done
E="sbatch --parsable -p mit_preemptable -t 1-12:00:00 --requeue -c 8 --mem=16G --exclude=node2805"
for d in $(seq 1 20); do
  j=$(MODELS=bzeval BZ_FROM=results/full_s2 BZ_FIRST=$d BZ_DRAWS=1 $E run.sbatch); echo "full_s2_ty draw $d: eval job $j"
done
