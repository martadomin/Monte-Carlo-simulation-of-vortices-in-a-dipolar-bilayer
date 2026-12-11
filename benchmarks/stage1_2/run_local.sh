#!/bin/bash
# benchmarks/stage1_2/run_local.sh DRIVER PARAMFILE [THREADS]
#
# Local (no SLURM) counterpart of the *.sbatch arrays: runs DRIVER once per
# non-comment line of PARAMFILE, one after another, each with THREADS Julia
# threads (default: all logical CPUs). One log per run in logs/local/.
# Julia output is shown live and copied to the log. A line whose run folder already has results.jld2 is skipped, so the same
# command can be re-run after an interruption. A failed line does not stop
# the others; the exit code is the number of failed lines.
#
#   cd benchmarks/stage1_2 && ./run_local.sh stage1_vmc.jl params/stage1_vmc_R.txt 20
set -u
BENCH="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$BENCH/../.." && pwd)"
DRIVER="$1"; PARAMS="$2"; THREADS="${3:-$(nproc)}"
[ -f "$BENCH/$DRIVER" ] || { echo "ERROR: $DRIVER not found in $BENCH"; exit 2; }
[ -f "$BENCH/$PARAMS" ] || { echo "ERROR: parameter file $PARAMS not found"; exit 2; }
export GKSwstype=100
mkdir -p "$BENCH/logs/local"

fail=0; i=0
while IFS= read -r LINE; do
    i=$((i + 1))
    if grep -qE '[A-Z]{3,}' <<< "$LINE"; then
        echo "[$(date +%H:%M:%S)] line $i SKIPPED (unfilled placeholder): $LINE"; continue
    fi
    tag="$(echo "$LINE" | tr -s ' =' '_' | tr -cd 'A-Za-z0-9_.-')"
    log="$BENCH/logs/local/${DRIVER%.jl}_${tag}.log"
    echo "[$(date +%H:%M:%S)] line $i START: $LINE  (log: logs/local/$(basename "$log"))"
    # Output goes to the terminal (progress bars) and to the log.
    julia --project="$REPO" -t "$THREADS" "$BENCH/$DRIVER" "$LINE" 2>&1 | tee "$log"
    if [ "${PIPESTATUS[0]}" -eq 0 ]; then
        echo "[$(date +%H:%M:%S)] line $i done: $(grep -E '^(E_per_N|wall_s) ' "$log" | tr -s ' ' | tr '\n' ' ')"
        grep -H "FLAG" "$log" | sed 's/^/    /'
    elif grep -q "already has results.jld2" "$log"; then
        echo "[$(date +%H:%M:%S)] line $i SKIPPED (results already exist)"
    else
        fail=$((fail + 1))
        echo "[$(date +%H:%M:%S)] line $i FAILED — last lines of the log:"
        tail -n 5 "$log" | sed 's/^/    /'
    fi
done < <(grep -vE '^[[:space:]]*(#|$)' "$BENCH/$PARAMS")
echo "[$(date +%H:%M:%S)] $PARAMS finished, $fail failed line(s)."
exit $fail
