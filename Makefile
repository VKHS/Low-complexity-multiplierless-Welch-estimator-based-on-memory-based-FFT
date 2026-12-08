# Common tasks.  Python 3.10+ with the packages of python/pyproject.toml.
PY ?= python3
export PYTHONPATH := $(CURDIR)/python

.PHONY: all test smoke emit vectors experiments rtl rtl-lp0 lint hls matlab verify synth activity mutants \
        compare compare-full figures report artifact check selfcheck clean

all: test

test:                     ## unit tests; generated files and vectors equal a rebuild
	$(PY) -m pytest -q python/tests
	cd python && $(PY) -m mbwelch check

smoke:                    ## everything the installed tools can run
	bash scripts/smoke_test.sh

emit:                     ## regenerate rtl/mbw_consts.vh, hls/src/mbw_consts.h, matlab/mbw_consts.m
	cd python && $(PY) -m mbwelch emit

vectors:                  ## regenerate the golden vectors
	cd python && $(PY) -m mbwelch vectors

experiments:              ## results/*.json of the Python experiments (about two minutes)
	cd python && $(PY) -m mbwelch experiments

rtl:                      ## Icarus Verilog against every vector set and every lane file
	$(PY) scripts/run_rtl.py

rtl-lp0:                  ## the same with the low-power measures off
	$(PY) scripts/run_rtl.py --lp 0 --build build/rtl_lp0

lint:                     ## Verilator lint -Wall (W = 8, 16, 24; every lane)
	for w in 8 16 24; do for m in 0 1 2 3; do \
	  verilator --lint-only -Wall -Irtl -GW=$$w -GMODE=$$m --top-module mbw_top rtl/mbw_top.v rtl/mbw_lane.v rtl/mbw_lane_mult.v rtl/mbw_lane_cordic.v rtl/mbw_ram.v || exit 1; \
	done; done

hls:                      ## HLS C simulation of every vector set (g++, stand-in ap_int.h)
	$(PY) scripts/run_hls_csim.py

matlab:                   ## MATLAB / Octave against every vector set
	octave --no-gui --quiet --eval "addpath('matlab'); run_tests"

verify:                   ## every flow -> results/verification.json
	$(PY) scripts/verify_all.py

synth:                    ## Yosys synth_xilinx for W = 8..24, both constant sets -> results/yosys_xc7.json
	$(PY) scripts/yosys_synth.py

activity:                 ## switching activity with LP = 1 and LP = 0 -> results/rtl_activity.json, rtl_trace.csv
	$(PY) scripts/rtl_activity.py

mutants:                  ## fault injection into the RTL -> results/mutations.json
	$(PY) scripts/mutation_test.py

compare:                  ## ordinary multiplication, CORDIC and CCSSI: models, lane RTL, Yosys at W = 16
	$(PY) scripts/compare_lanes.py --synth --quick

compare-full:             ## the same at W = 8..24, design spaces, whole estimator, net toggles -> results/lanes.json
	$(PY) scripts/compare_lanes.py --synth --activity --full

figures:                  ## figures/*.png
	$(PY) scripts/make_figures.py

report:                   ## docs/results.md
	$(PY) scripts/report.py

artifact:                 ## artifact/data/evidence.json and artifact/index.html
	$(PY) scripts/make_artifact.py

check:                    ## rerun the experiments and compare with what is committed
	$(PY) scripts/make_artifact.py --check
	$(PY) scripts/report.py --check

selfcheck:                ## the results page without a browser
	node artifact/tests/selfcheck.js

clean:
	rm -rf build .pytest_cache python/.pytest_cache python/*.egg-info
