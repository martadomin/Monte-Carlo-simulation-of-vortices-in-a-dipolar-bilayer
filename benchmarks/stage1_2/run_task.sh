#!/bin/bash
# benchmarks/stage1_2/run_task.sh DRIVER PARAMFILE
# Called by the *.sbatch scripts: picks line $SLURM_ARRAY_TASK_ID (1-based,
# comments and blank lines skipped) of PARAMFILE and runs DRIVER on it.
set -eo pipefail
DRIVER="$1"; PARAMS="$2"
BENCH="${SLURM_SUBMIT_DIR:-$(pwd)}"
[ -f "$BENCH/$DRIVER" ] || { echo "ERROR: submit from benchmarks/stage1_2 ($DRIVER not found in $BENCH)"; exit 2; }
[ -f "$BENCH/$PARAMS" ] || { echo "ERROR: parameter file $PARAMS not found"; exit 2; }
REPO="$(cd "$BENCH/../.." && pwd)"
TASK="${SLURM_ARRAY_TASK_ID:-1}"
LINE="$(grep -vE '^[[:space:]]*(#|$)' "$BENCH/$PARAMS" | sed -n "${TASK}p")"
[ -n "$LINE" ] || { echo "ERROR: no line $TASK in $PARAMS"; exit 2; }
if grep -qE '[A-Z]{3,}' <<< "$LINE"; then echo "ERROR: unfilled placeholder in: $LINE"; exit 2; fi

module load modulepath/EESSI/2025.06
module load Julia/1.12.2
export GKSwstype=100

echo "Job ${SLURM_JOB_ID:-local}, task $TASK on $(hostname), ${SLURM_CPUS_PER_TASK:-4} cpus"
echo "Driver: $DRIVER   Params ($PARAMS): $LINE"
julia --project="$REPO" -t "${SLURM_CPUS_PER_TASK:-4}" "$BENCH/$DRIVER" "$LINE"
