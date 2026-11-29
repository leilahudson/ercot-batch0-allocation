#!/bin/bash
#SBATCH -J test_texas
#SBATCH -p mit_normal
#SBATCH -c 8
#SBATCH --mem=64G
#SBATCH -t 12:00:00
#SBATCH -o logs/test_texas_%j.log
# Runs the staged checks of test_texas.jl. STAGES picks which (default: 1, then 2, then 4 on a small instance).
#   sbatch test_texas.sbatch                 all three
#   sbatch --export=ALL,STAGES=1 test_texas.sbatch
# Use the same module lines as run.sbatch.
module load julia gurobi
cd ~/15S09/batch0
export SOLVER=${SOLVER:-gurobi} THREADS=${SLURM_CPUS_PER_TASK:-8}
for s in ${STAGES:-1 2 4}; do
  echo "===== STAGE $s ====="
  if [ "$s" = 4 ] || [ "$s" = 3 ]; then
    STAGE=$s N_LOADS=10 HOUR_STRIDE=12 julia --project=. test_texas.jl || exit 1
  else
    STAGE=$s julia --project=. test_texas.jl || exit 1
  fi
done
echo "===== ALL REQUESTED STAGES PASSED ====="
