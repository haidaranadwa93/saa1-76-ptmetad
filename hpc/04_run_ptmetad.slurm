#!/bin/bash
#SBATCH --job-name=ptmetad
#SBATCH --nodes=4
#SBATCH --ntasks=79
#SBATCH --cpus-per-task=1
#SBATCH --gres=gpu:4
#SBATCH --time=24:00:00
#SBATCH --output=ptmetad_%j.out
#SBATCH --error=ptmetad_%j.err
# -----------------------------------------------------------------------------
# PT-MetaD production, 79 replicas (replaces md.sh). Restartable: every job
# continues from state.cpt (-cpi); PLUMED appends to HILLS/COLVAR on restart.
# --ntasks must equal N_REPLICAS.
#
# Do not submit this file directly; use hpc/05_submit_chain.sh, which adds the
# account/partition and chains several 24 h jobs.
#   TPR    tpr name inside each replica folder (topol.tpr, topol_2.tpr, ...)
# -----------------------------------------------------------------------------
source "${HPC_SCRIPTS:?submit with hpc/05_submit_chain.sh}/common.sh"
load_env
load_modules "$GMX_MODULES"
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
TPR=${TPR:-topol.tpr}

cd "$PTMETAD_DIR"
mapfile -t dirs < <(find . -maxdepth 1 -type d -name "replica_[0-9]*" -printf "%f\n" | sort)
[[ ${#dirs[@]} -eq $N_REPLICAS ]] || die "found ${#dirs[@]} replica folders, expected $N_REPLICAS"
[[ ${SLURM_NTASKS:-0} -eq $N_REPLICAS ]] || die "job has ${SLURM_NTASKS:-0} tasks, needs $N_REPLICAS"
for d in "${dirs[@]}"; do need_file "$d/$TPR" "$d/plumed.dat"; done

echo "Start $(date) | TPR=$TPR | checkpoint: $([[ -f ${dirs[0]}/state.cpt ]] && echo continue || echo new run)"
mpirun -np "$SLURM_NTASKS" "$GMX" mdrun -multidir "${dirs[@]}" -s "$TPR" -plumed plumed.dat \
    -replex "$REPLEX" -cpi state.cpt -maxh "$MAXH"
echo "End $(date)"
