#!/bin/bash
#SBATCH --job-name=batch0
#SBATCH --partition=mit_normal
#SBATCH --cpus-per-task=16
#SBATCH --mem=400G                 # OPT on all 126 sites (ACTIVSg2000) crashed at 64G and at 160G when the MILP started
#SBATCH --time=12:00:00
#SBATCH --output=logs/batch0_%j.out

# submit from the batch0 folder (the job runs where you submit it), after mkdir -p logs
# usage: sbatch run.sbatch                      (full study)
#        MODELS=opt3 N_LOADS=50 sbatch run.sbatch  (env vars pass through; MODELS = bz,opt1,opt2,opt3)

module load julia gurobi
# compile once for every CPU type on mit_normal and mit_preemptable (jobs share ~/.julia/compiled)
export JULIA_CPU_TARGET="generic;sandybridge,-xsaveopt,clone_all;haswell,-rdrnd,base(1);skylake-avx512,-rdrnd,base(1)"
mkdir -p logs results

export SOLVER=gurobi
export THREADS=$SLURM_CPUS_PER_TASK
export RUN_TAG=${RUN_TAG:-texas_${SLURM_JOB_ID}}

julia --project=. run_texas.jl
