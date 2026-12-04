#!/usr/bin/env bash
# Run the analysis steps in order, stopping at the first error.
#
#   ./run_analysis.sh CONFIG [FIRST] [LAST]
#
#   CONFIG  your analysis.yaml
#   FIRST   first step to run (default 1), LAST last step (default 10)
#
# Steps:  1 HLDA                 2 exchange diagnostics   3 match COLVAR
#         4 FES                  5 select minima          6 CVs of the minima
#         7 SASA                 8 contact maps           9 secondary structure
#        10 weighted resampling
# Steps 5-8 skip minima that are already done (use the scripts' --force to redo).
set -euo pipefail

if [[ $# -lt 1 ]]; then
    sed -n '2,13p' "$0"; exit 1
fi
CONFIG=$(realpath "$1")
FIRST=${2:-1}
LAST=${3:-10}
HERE=$(dirname "$(realpath "$0")")

STEPS=(
    01_hlda.py 02_exchange_diagnostics.py 03_match_colvar.py 04_fes.py
    05_select_minima.py 06_minima_cvs.py 07_sasa.py 08_contact_maps.py
    09_secondary_structure.py 10_resample.py
)

for ((i = FIRST; i <= LAST; i++)); do
    script=${STEPS[$((i - 1))]}
    echo "=== step $i: $script ==="
    python "$HERE/scripts/$script" --config "$CONFIG"
done
echo "=== done: steps $FIRST-$LAST ==="
