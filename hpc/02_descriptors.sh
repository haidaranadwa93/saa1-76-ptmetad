#!/bin/bash
# -----------------------------------------------------------------------------
# HLDA descriptors on the two unbiased runs (plumed driver; a few minutes).
#   native   = $NATIVE_TRAJ   (310 K)   -> $ANALYSIS_DIR/data/hlda/native/COLVAR
#   unfolded = $UNFOLDED_TRAJ (500 K)   -> $ANALYSIS_DIR/data/hlda/unfolded/COLVAR
# Then run scripts/01_hlda.py.
#
# Usage:  HPC_ENV=$WORK/saa1-76/hpc.env bash hpc/02_descriptors.sh
# -----------------------------------------------------------------------------
source "$(dirname "$(realpath "$0")")/common.sh"
load_env
load_modules "$GMX_MODULES $PLUMED_MODULES"
command -v "$PLUMED" >/dev/null || die "'$PLUMED' not found; set PLUMED_MODULES in $HPC_ENV"

S="$INPUT_DIR/structures"
need_file "$INPUT_DIR/plumed/descriptors.dat" "$S/ref.pdb" "$S/a-helix-1.pdb" \
          "$S/a-helix-2.pdb" "$S/a-helix-3.pdb" "$NATIVE_TRAJ" "$UNFOLDED_TRAJ"

for state in native unfolded; do
    traj=$NATIVE_TRAJ; [[ $state == unfolded ]] && traj=$UNFOLDED_TRAJ
    d="$ANALYSIS_DIR/data/hlda/$state"
    mkdir -p "$d" && cd "$d"
    rm -f COLVAR bck.*COLVAR*
    ln -sf "$S"/ref.pdb "$S"/a-helix-1.pdb "$S"/a-helix-2.pdb "$S"/a-helix-3.pdb .
    "$PLUMED" driver --plumed "$INPUT_DIR/plumed/descriptors.dat" --mf_xtc "$traj" >plumed.log 2>&1 \
        || { tail -n 20 plumed.log; die "plumed driver failed for $state"; }
    echo "$state: $(grep -vc '^#' COLVAR) frames -> $d/COLVAR"
done
