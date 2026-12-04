#!/bin/bash
#SBATCH --job-name=saa_setup
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:1
#SBATCH --time=02:00:00
#SBATCH --output=setup_%j.out
# -----------------------------------------------------------------------------
# System preparation: SAA1-76 from PDB 4IP9 (residues 77-104 deleted),
# CHARMM36m, TIP3P, uncapped (charged) termini, cubic box, Na+/Cl- to
# neutralise + 0.15 M, then the equilibration in the order of the mdp files:
#   ions.mdp -> genion
#   em.mdp       steepest descent
#   nvt_310.mdp  100 ps NVT at 310 K, position restraints, new velocities
#   npt.mdp      100 ps NPT at 310 K, position restraints, continuation
# npt.gro is the start structure of all 79 PT-MetaD replicas (START_GRO).
#
# If md_310.mdp / md_500.mdp exist in $INPUT_DIR/mdp, their .tpr files are
# also made (the 20 ns runs used for HLDA; run them with hpc/01_run_md.slurm).
#
# Inputs ($INPUT_DIR): structures/saa1-76.pdb, topology/<FORCEFIELD>.ff,
#                      mdp/{ions,em,nvt_310,npt}.mdp
# Submit:  source $HPC_ENV
#          sbatch -A $SLURM_ACCOUNT -p $SLURM_PARTITION \
#            --export=ALL,HPC_ENV=$HPC_ENV,HPC_SCRIPTS=$PWD/hpc hpc/00_setup_system.slurm
# -----------------------------------------------------------------------------
source "${HPC_SCRIPTS:?set HPC_SCRIPTS to the repository hpc/ folder}/common.sh"
load_env
load_modules "$GMX_MODULES"
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export GMXLIB="$INPUT_DIR/topology"

MDP="$INPUT_DIR/mdp"
need_file "$INPUT_DIR/structures/saa1-76.pdb" "$GMXLIB/$FORCEFIELD.ff" \
          "$MDP/ions.mdp" "$MDP/em.mdp" "$MDP/nvt_310.mdp" "$MDP/npt.mdp"
mkdir -p "$SETUP_DIR" && cd "$SETUP_DIR"
LOG="$SETUP_DIR/setup.log"
: >"$LOG"

gmx_logged "$LOG" "" "$GMX" pdb2gmx -f "$INPUT_DIR/structures/saa1-76.pdb" -o processed.gro \
    -p topol.top -i posre.itp -ff "$FORCEFIELD" -water "$WATER" -ignh
gmx_logged "$LOG" "" "$GMX" editconf -f processed.gro -o box.gro -c -d "$BOX_DISTANCE" -bt "$BOX_TYPE"
gmx_logged "$LOG" "" "$GMX" solvate -cp box.gro -cs spc216.gro -o solv.gro -p topol.top
gmx_logged "$LOG" "" "$GMX" grompp -f "$MDP/ions.mdp" -c solv.gro -p topol.top -o ions.tpr
gmx_logged "$LOG" "SOL\n" "$GMX" genion -s ions.tpr -o ions.gro -p topol.top \
    -pname NA -nname CL -neutral -conc "$SALT_CONC"

gmx_logged "$LOG" "" "$GMX" grompp -f "$MDP/em.mdp" -c ions.gro -p topol.top -o em.tpr
gmx_logged "$LOG" "" "$GMX" mdrun -deffnm em
gmx_logged "$LOG" "" "$GMX" grompp -f "$MDP/nvt_310.mdp" -c em.gro -r em.gro -p topol.top -o nvt.tpr
gmx_logged "$LOG" "" "$GMX" mdrun -deffnm nvt
gmx_logged "$LOG" "" "$GMX" grompp -f "$MDP/npt.mdp" -c nvt.gro -r nvt.gro -t nvt.cpt -p topol.top -o npt.tpr
gmx_logged "$LOG" "" "$GMX" mdrun -deffnm npt

for T in 310 500; do
    if [[ -f "$MDP/md_$T.mdp" ]]; then
        gmx_logged "$LOG" "" "$GMX" grompp -f "$MDP/md_$T.mdp" -c npt.gro -t npt.cpt -p topol.top -o "md_$T.tpr"
        echo "md_$T.tpr ready: run it with hpc/01_run_md.slurm (RUN=md_$T)"
    else
        echo "No $MDP/md_$T.mdp: the 20 ns run at $T K is not prepared."
    fi
done
echo "Setup done: $SETUP_DIR/npt.gro is the start structure of the replicas."
