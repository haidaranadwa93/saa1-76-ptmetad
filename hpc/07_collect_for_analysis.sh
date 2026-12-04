#!/bin/bash
#SBATCH --job-name=ptmetad_collect
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=02:00:00
#SBATCH --output=collect_%j.out
# -----------------------------------------------------------------------------
# Gather everything the analysis needs into $ANALYSIS_DIR/data (small enough
# to copy to your computer), replacing the commands that were run by hand:
#   energy/pe_XX.xvg          gmx energy (Potential) of every replica
#   demux/replica_temp.xvg    demux.pl on replica_00/md.log
#   demux/replica_index.xvg
#   replica_06/COLVAR.6, traj_comp_06.xtc, topol_4.tpr   (links)
#   replica_06/traj_protein_06.xtc                      protein only
#   COLVARs.dat               plumed driver on the 310 K trajectory
#   ss/traj-<T>.xtc           protein trajectories at the Figure 5 temperatures
# and links ref.pdb, a-helix-*.pdb, temperatures.dat into $ANALYSIS_DIR/inputs.
# Existing outputs are kept (delete a file to recompute it).
#
# Usage:  HPC_ENV=$WORK/saa1-76/hpc.env bash hpc/07_collect_for_analysis.sh
# -----------------------------------------------------------------------------
source "${HPC_SCRIPTS:-$(dirname "$(realpath "$0")")}/common.sh"
load_env
load_modules "$GMX_MODULES $PLUMED_MODULES"
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}

D="$ANALYSIS_DIR/data"
R="$PTMETAD_DIR/replica_$TARGET_REPLICA"
S="$INPUT_DIR/structures"
LOG="$D/collect.log"
mkdir -p "$D"/{energy,demux,ss} "$D/replica_$TARGET_REPLICA" "$ANALYSIS_DIR/inputs"
need_file "$R/traj_comp.xtc" "$R/$TPR_NAME" "$R/COLVAR.$((10#$TARGET_REPLICA))"

# inputs used by the analysis
ln -sf "$S"/ref.pdb "$S"/a-helix-1.pdb "$S"/a-helix-2.pdb "$S"/a-helix-3.pdb "$TEMPERATURES" \
    "$ANALYSIS_DIR/inputs/"
mkdir -p "$ANALYSIS_DIR/inputs/plumed"
cp -n "$INPUT_DIR"/plumed/*.dat* "$ANALYSIS_DIR/inputs/plumed/" 2>/dev/null || true

echo "[1/5] potential energy per replica"
for dir in "$PTMETAD_DIR"/replica_[0-9]*; do
    idx=${dir##*_}
    out="$D/energy/pe_$idx.xvg"
    [[ -f $out ]] || gmx_logged "$LOG" "Potential\n\n" "$GMX" energy -f "$dir/ener.edr" -o "$out"
done

echo "[2/5] replica exchange statistics (demux)"
if [[ ! -f "$D/demux/replica_temp.xvg" ]]; then
    command -v "$DEMUX" >/dev/null || die "demux.pl not found: set DEMUX in $HPC_ENV"
    (cd "$D/demux" && "$DEMUX" "$PTMETAD_DIR/replica_00/md.log" >>"$LOG" 2>&1) || die "demux failed"
fi

echo "[3/5] files of the 310 K replica"
T="$D/replica_$TARGET_REPLICA"
ln -sf "$R/COLVAR.$((10#$TARGET_REPLICA))" "$T/COLVAR.$((10#$TARGET_REPLICA))"
ln -sf "$R/traj_comp.xtc" "$T/traj_comp_$TARGET_REPLICA.xtc"
ln -sf "$R/$TPR_NAME" "$T/$TPR_NAME"
[[ -f "$T/traj_protein_$TARGET_REPLICA.xtc" ]] || gmx_logged "$LOG" "$PROTEIN_GROUP\n" \
    "$GMX" trjconv -f "$R/traj_comp.xtc" -s "$R/$TPR_NAME" -o "$T/traj_protein_$TARGET_REPLICA.xtc"

echo "[4/5] COLVARs.dat (plumed driver)"
if [[ ! -f "$D/COLVARs.dat" ]]; then
    command -v "$PLUMED" >/dev/null || die "'$PLUMED' not found; set PLUMED_MODULES in $HPC_ENV"
    (cd "$D" && ln -sf "$S"/ref.pdb "$S"/a-helix-1.pdb "$S"/a-helix-2.pdb "$S"/a-helix-3.pdb . \
        && "$PLUMED" driver --plumed "$INPUT_DIR/plumed/trajectory_cvs.dat" \
           --mf_xtc "$T/traj_protein_$TARGET_REPLICA.xtc" >>"$LOG" 2>&1) || die "plumed driver failed (see $LOG)"
fi

echo "[5/5] trajectories for the secondary-structure analysis"
for temp in $SS_TEMPERATURES; do
    out="$D/ss/traj-$temp.xtc"
    [[ -f $out ]] && continue
    idx=$(awk -v t="$temp" '!/^#/ && NF>=2 {d=$2-t; if (d<0) d=-d; if (best=="" || d<best) {best=d; i=$1}} END {print i}' "$TEMPERATURES")
    echo "  $temp K -> replica_$idx ($(awk -v i="$idx" '$1==i {print $2}' "$TEMPERATURES") K)"
    gmx_logged "$LOG" "$PROTEIN_GROUP\n" "$GMX" trjconv -f "$PTMETAD_DIR/replica_$idx/traj_comp.xtc" \
        -s "$PTMETAD_DIR/replica_$idx/$TPR_NAME" -o "$out"
done

echo "Done. Data for the analysis:"
du -shL "$D"/* 2>/dev/null
