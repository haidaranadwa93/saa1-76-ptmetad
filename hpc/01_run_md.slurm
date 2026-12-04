#!/bin/bash
#SBATCH --job-name=saa_md
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:1
#SBATCH --time=24:00:00
#SBATCH --output=md_%j.out
# -----------------------------------------------------------------------------
# One unbiased MD run (the 20 ns runs at 310 K and 500 K used for HLDA).
# Restartable: resubmitting continues from the checkpoint.
#
# Submit (from the repository folder):
#   source $HPC_ENV
#   for T in 310 500; do
#     sbatch -A $SLURM_ACCOUNT -p $SLURM_PARTITION \
#       --export=ALL,HPC_ENV=$HPC_ENV,HPC_SCRIPTS=$PWD/hpc,RUN=nvt_$T hpc/01_run_md.slurm
#   done
# -----------------------------------------------------------------------------
source "${HPC_SCRIPTS:?set HPC_SCRIPTS to the repository hpc/ folder}/common.sh"
load_env
load_modules "$GMX_MODULES"
: "${RUN:?set RUN, e.g. RUN=nvt_310}"
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}

cd "$SETUP_DIR"
need_file "$RUN.tpr"
"$GMX" mdrun -deffnm "$RUN" -cpi "$RUN.cpt" -maxh "$MAXH"
