# Shared helpers for the hpc/ scripts. Sourced, not run.
set -euo pipefail

die() { echo "ERROR: $*" >&2; exit 1; }

need_file() {
    local f
    for f in "$@"; do [[ -e "$f" ]] || die "missing file: $f"; done
}

# Read the user's settings (copy of config/hpc.env).
load_env() {
    [[ -n "${HPC_ENV:-}" ]] || die "set HPC_ENV to your hpc.env, e.g. export HPC_ENV=\$WORK/saa1-76/hpc.env"
    need_file "$HPC_ENV"
    # shellcheck disable=SC1090
    source "$HPC_ENV"
}

# module load with nounset switched off (module init scripts use unset variables)
load_modules() {
    [[ -z "${1// /}" ]] && return 0
    set +u
    if ! command -v module >/dev/null 2>&1; then
        source /etc/profile >/dev/null 2>&1 || true
    fi
    module purge
    # shellcheck disable=SC2086
    module load $1
    set -u
}

# Run a GROMACS command, keep its output in a log, stop on failure.
#   gmx_logged LOGFILE "STDIN" gmx args...
gmx_logged() {
    local log=$1 input=$2; shift 2
    if ! printf '%b' "$input" | "$@" >>"$log" 2>&1; then
        tail -n 25 "$log" >&2
        die "command failed: $* (full output in $log)"
    fi
}

# sbatch options shared by every submission
sbatch_opts() {
    local opts=(-A "$SLURM_ACCOUNT" -p "$SLURM_PARTITION")
    [[ -n "${SLURM_QOS:-}" ]] && opts+=(--qos "$SLURM_QOS")
    echo "${opts[@]}"
}
