#!/bin/bash
# -----------------------------------------------------------------------------
# Extend the PT-MetaD run of every replica (how topol_2 ... topol_4.tpr were made).
#
# Usage:  HPC_ENV=$WORK/saa1-76/hpc.env bash hpc/06_extend.sh OLD_TPR NEW_TPR EXTRA_PS
#   e.g.  bash hpc/06_extend.sh topol_3.tpr topol_4.tpr 10000
# Then:   bash hpc/05_submit_chain.sh 1 topol_4.tpr
# -----------------------------------------------------------------------------
source "$(dirname "$(realpath "$0")")/common.sh"
load_env
load_modules "$GMX_MODULES"
OLD=${1:?old tpr name}; NEW=${2:?new tpr name}; EXTRA=${3:?extension in ps}

cd "$PTMETAD_DIR"
for d in replica_[0-9]*; do
    need_file "$d/$OLD"
    if [[ -f "$d/$NEW" ]]; then echo "$d/$NEW exists, skipped"; continue; fi
    gmx_logged "$d/convert-tpr.log" "" "$GMX" convert-tpr -s "$d/$OLD" -extend "$EXTRA" -o "$d/$NEW"
done
echo "Extended all replicas by $EXTRA ps -> $NEW"
