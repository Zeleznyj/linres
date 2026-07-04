#!/bin/bash
#--------------------------------------------------------------------------
# Refactor safety net (local gfortran build): run GaAs cond & she and capture
#   (1) the deterministic numeric dump  -> regression reference (text diff)
#   (2) single-rank "calculation took"  -> performance timing
# Run BEFORE and AFTER the refactor, then compare:
#   diff tests/perf_runs/before/cond.num tests/perf_runs/after/cond.num
#   diff tests/perf_runs/before/she.num  tests/perf_runs/after/she.num
#
# Notes:
#  * Single MPI rank -> fully deterministic output (no reduction-order noise),
#    so the dumps are byte-comparable across the refactor.
#  * she(formula 12) emits large/NaN values at high-symmetry k-points under the
#    reference-LAPACK eigenvectors of this local build (a pre-existing numerical
#    artifact; the Intel/MKL golden run is finite). It is DETERMINISTIC, so the
#    text diff is still a valid behaviour-preserving check for the refactor.
#  * parse_input reads -i into character(len=32); we run from tests/files/GaAs
#    with short relative input names so the path is not truncated.
#
# Usage:  tests/perf_baseline.sh <label> [repeats]      # default repeats=2
#--------------------------------------------------------------------------
label="${1:?usage: perf_baseline.sh <label> [repeats]}"
repeats="${2:-2}"

root="$(cd "$(dirname "$0")/.." && pwd)"
lr="$root/linres.x"
gaas="$root/tests/files/GaAs"
outdir="$root/tests/perf_runs/$label"
mkdir -p "$outdir"

[ -x "$lr" ] || { echo "ERROR: $lr not built"; exit 1; }

# fixed workload; cond is light (nk=40), she is ~40x heavier (nk=20)
cond_nk=40
she_nk=20

cd "$gaas" || exit 1
for calc in cond she; do
    if [ "$calc" = cond ]; then nk=$cond_nk; else nk=$she_nk; fi
    sed "s/\"nk\": 100,/\"nk\": $nk,/" "input_${calc}.json" > "bl_${calc}.json"
    echo "=== $calc (nk=$nk) ==="

    # full run -> numeric reference
    mpirun -n 1 "$lr" -i "bl_${calc}.json" > "$outdir/${calc}.full" 2>/dev/null
    rc=$?
    if ! grep -q "Linres finished" "$outdir/${calc}.full"; then
        echo "  WARNING: $calc run did not finish cleanly (rc=$rc)"
    fi
    awk '/Unformatted output:/{p=1} p' "$outdir/${calc}.full" > "$outdir/${calc}.num"
    echo "  numeric dump: $(wc -l < "$outdir/${calc}.num") lines"

    # timing repeats
    : > "$outdir/${calc}.times"
    for r in $(seq 1 "$repeats"); do
        t=$(mpirun -n 1 "$lr" -i "bl_${calc}.json" 2>/dev/null | awk '/calculation took/{print $3}')
        echo "$t" >> "$outdir/${calc}.times"
        echo "  timing run $r: ${t}s"
    done
    rm -f "bl_${calc}.json"
done
echo "saved -> tests/perf_runs/$label  (*.num reference, *.times timings)"
