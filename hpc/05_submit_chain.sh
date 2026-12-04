#!/bin/bash
# -----------------------------------------------------------------------------
# Submit N chained 24 h PT-MetaD jobs; each starts when the previous one ends
# successfully and continues from the checkpoint.
#
# Usage:  HPC_ENV=$WORK/saa1-76/hpc.env bash hpc/05_submit_chain.sh N_JOBS [TPR]
#   e.g.  bash hpc/05_submit_chain.sh 3               # new run, topol.tpr
#         bash hpc/05_submit_chain.sh 2 topol_4.tpr   # after hpc/06_extend.sh
# Check with: squeue -u $USER
# -----------------------------------------------------------------------------
HERE=$(dirname "$(realpath "$0")")
source "$HERE/common.sh"
load_env
N=${1:?number of jobs}
TPR=${2:-topol.tpr}
mkdir -p "$PTMETAD_DIR/logs"

prev=""
for ((i = 1; i <= N; i++)); do
    dep=()
    [[ -n $prev ]] && dep=("--dependency=afterok:$prev")
    # shellcheck disable=SC2046
    prev=$(sbatch --parsable $(sbatch_opts) "${dep[@]}" \
        --chdir="$PTMETAD_DIR/logs" \
        --export=ALL,HPC_ENV="$HPC_ENV",HPC_SCRIPTS="$HERE",TPR="$TPR" \
        "$HERE/04_run_ptmetad.slurm")
    echo "job $i/$N: $prev${dep:+ (after ${dep[0]#*:})}"
done
