#!/bin/bash
#SBATCH --job-name=ptmetad_prep
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=01:00:00
#SBATCH --output=prep_%j.out
# -----------------------------------------------------------------------------
# Create $PTMETAD_DIR/replica_00 ... replica_78 (replaces replicas_preparation.sh).
# For each line "index temperature" of $TEMPERATURES:
#   replica.mdp  <- $INPUT_DIR/mdp/remd.mdp with @TEMP@ replaced
#   plumed.dat   <- $INPUT_DIR/plumed/ptmetad.dat.in with @TEMP@ replaced
#   ref.pdb, a-helix-1..3.pdb (for MOLINFO), topol.tpr (grompp)
# Start structure: START_MODE=frames -> start_<i>.gro, frame i of the 20 ns
# folded run (as in the paper); START_MODE=single -> $START_GRO for all.
# Replicas that already have topol.tpr are left untouched (safe to re-run).
#
# Usage:  HPC_ENV=$WORK/saa1-76/hpc.env bash hpc/03_prepare_replicas.sh
#   (or submit it with sbatch -A ... -p ... --export=ALL,HPC_ENV=...,HPC_SCRIPTS=$PWD/hpc)
# -----------------------------------------------------------------------------
source "${HPC_SCRIPTS:-$(dirname "$(realpath "$0")")}/common.sh"
load_env
load_modules "$GMX_MODULES"
export GMXLIB="$INPUT_DIR/topology"
export OMP_NUM_THREADS=1

MDP_TEMPLATE="$INPUT_DIR/mdp/remd.mdp"
PLUMED_TEMPLATE="$INPUT_DIR/plumed/ptmetad.dat.in"
TOP="$SETUP_DIR/topol.top"
S="$INPUT_DIR/structures"
need_file "$TEMPERATURES" "$MDP_TEMPLATE" "$PLUMED_TEMPLATE" "$TOP" \
          "$S/ref.pdb" "$S/a-helix-1.pdb" "$S/a-helix-2.pdb" "$S/a-helix-3.pdb"
# placeholders are only looked for / replaced outside comment lines (; in mdp, # in PLUMED)
grep -v '^[[:space:]]*;' "$MDP_TEMPLATE"    | grep -q '@TEMP@' || die "$MDP_TEMPLATE has no @TEMP@ placeholder (ref_t, gen_temp)"
grep -v '^[[:space:]]*#' "$PLUMED_TEMPLATE" | grep -q '@TEMP@' || die "$PLUMED_TEMPLATE has no @TEMP@ placeholder (METAD TEMP=)"

mkdir -p "$PTMETAD_DIR"
START_DIR="$PTMETAD_DIR/start_frames"
if [[ $START_MODE == frames && ! -f "$START_DIR/start_$((N_REPLICAS - 1)).gro" ]]; then
    need_file "$START_TRAJ" "$START_TPR"
    mkdir -p "$START_DIR"
    gmx_logged "$START_DIR/trjconv.log" "0\n" "$GMX" trjconv -f "$START_TRAJ" -s "$START_TPR" \
        -o "$START_DIR/start_.gro" -sep -b "$START_BEGIN" -e "$START_END" -dt "$START_DT"
    n=$(find "$START_DIR" -name "start_*.gro" | wc -l)
    [[ $n -eq $N_REPLICAS ]] || die "extracted $n start frames, expected $N_REPLICAS (check START_BEGIN/END/DT)"
fi

count=0
while read -r idx temp _; do
    [[ -z "${idx:-}" || $idx == \#* ]] && continue
    dir="$PTMETAD_DIR/replica_$idx"
    count=$((count + 1))
    if [[ -f "$dir/topol.tpr" ]]; then
        echo "replica_$idx: already prepared"; continue
    fi
    case $START_MODE in
        single) gro=$START_GRO ;;
        frames) gro="$START_DIR/start_$((10#$idx)).gro" ;;
        *) die "START_MODE must be 'single' or 'frames'" ;;
    esac
    need_file "$gro"
    mkdir -p "$dir"
    sed "/^[[:space:]]*;/!s/@TEMP@/$temp/g" "$MDP_TEMPLATE"    >"$dir/replica.mdp"
    sed "/^[[:space:]]*#/!s/@TEMP@/$temp/g" "$PLUMED_TEMPLATE" >"$dir/plumed.dat"
    cp "$S"/ref.pdb "$S"/a-helix-1.pdb "$S"/a-helix-2.pdb "$S"/a-helix-3.pdb "$dir/"
    gmx_logged "$dir/grompp.log" "" "$GMX" grompp -f "$dir/replica.mdp" -c "$gro" -r "$gro" \
        -p "$TOP" -o "$dir/topol.tpr" -po "$dir/mdout.mdp"
    echo "replica_$idx: T = $temp K, start = $(basename "$gro")"
done <"$TEMPERATURES"

[[ $count -eq $N_REPLICAS ]] || die "$TEMPERATURES lists $count replicas, N_REPLICAS=$N_REPLICAS"
echo "All $count replicas ready in $PTMETAD_DIR"
