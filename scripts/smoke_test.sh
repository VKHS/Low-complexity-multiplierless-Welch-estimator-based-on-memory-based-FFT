#!/usr/bin/env bash
# Smoke test: everything that the tools installed on this machine can run.
#   Python tests and generated files -> docs/results.md -> HLS C simulation (g++) -> RTL simulation
#   (Icarus Verilog, LP = 1 and LP = 0) -> Verilator lint -> MATLAB/Octave -> results page (Node)
#   -> the lane comparison: ordinary multiplication, CORDIC and CCSSI (models, RTL, Yosys)
# Missing tools are reported and skipped; any failing check makes the script fail.
set -u
cd "$(dirname "$0")/.."
PY=${PYTHON:-python3}
export PYTHONPATH="$PWD/python${PYTHONPATH:+:$PYTHONPATH}"
pass=(); fail=(); skip=()

run() {   # name, command...
    local name=$1; shift
    echo "=== $name"
    if "$@"; then pass+=("$name"); else fail+=("$name"); fi
}

run "python: unit tests" "$PY" -m pytest -q -p no:cacheprovider python/tests
run "python: generated ROMs, headers and vectors equal a rebuild" bash -c "cd python && $PY -m mbwelch check"
run "python: docs/results.md equals a rebuild from results/" "$PY" scripts/report.py --check
if command -v "${CXX:-g++}" >/dev/null; then
    run "hls: C simulation of every vector set (stand-in ap_int.h)" "$PY" scripts/run_hls_csim.py
else
    skip+=("hls (no C++ compiler)")
fi
if command -v iverilog >/dev/null; then
    run "rtl: Icarus Verilog, every vector set and every lane file (LP = 1)" "$PY" scripts/run_rtl.py
    run "rtl: the same with the low-power measures off (LP = 0)" "$PY" scripts/run_rtl.py --lp 0 --build build/rtl_lp0
else
    skip+=("rtl (Icarus Verilog not installed)")
fi
if command -v verilator >/dev/null; then
    lint() {
        local ok=0
        for w in 8 16 24; do for m in 0 1 2 3; do
            verilator --lint-only -Wall -Irtl -GW=$w -GMODE=$m --top-module mbw_top rtl/mbw_top.v rtl/mbw_lane.v rtl/mbw_lane_mult.v rtl/mbw_lane_cordic.v rtl/mbw_ram.v || ok=1
        done; done
        return $ok
    }
    run "rtl: Verilator lint -Wall (W = 8, 16, 24; CCSSI paper / fine, multiplier, CORDIC lanes)" lint
else
    skip+=("lint (Verilator not installed)")
fi
if command -v octave >/dev/null; then
    run "matlab: run_tests (Octave)" octave --no-gui --quiet --eval "addpath('matlab'); run_tests"
elif command -v matlab >/dev/null; then
    run "matlab: run_tests" matlab -batch "addpath('matlab'); run_tests"
else
    skip+=("matlab (neither Octave nor MATLAB installed)")
fi
if command -v node >/dev/null; then
    run "results page: page model, digests, build record" node artifact/tests/selfcheck.js
else
    skip+=("results page (Node.js not installed)")
fi
if command -v yosys >/dev/null; then
    run "lanes: ordinary multiplication, CORDIC and CCSSI (models, lane RTL, Yosys at W = 16)" \
        "$PY" scripts/compare_lanes.py --synth --quick
else
    run "lanes: ordinary multiplication, CORDIC and CCSSI (models, lane RTL)" "$PY" scripts/compare_lanes.py
    skip+=("lanes: Yosys synthesis (Yosys not installed)")
fi

echo
for s in "${pass[@]}"; do echo "PASS  $s"; done
for s in "${skip[@]+"${skip[@]}"}"; do echo "SKIP  $s"; done
for s in "${fail[@]+"${fail[@]}"}"; do echo "FAIL  $s"; done
[ ${#fail[@]} -eq 0 ]
