# Results page

[`index.html`](index.html) is one self-contained page: the results of the repository together with
the evidence behind each number. It needs no network access and no other file; download it and open
it in a browser. The theme follows the system setting and can be switched with the button in the
header; the charts can be shown as tables.

## What the page shows

| Section | Content | Computed by |
|---|---|---|
| Claims | 19 claims, each with its evidence and its basis | `mbwelch.evidence.claims` |
| Re-run in this browser | the 22 vector files and both lane files are hashed (SHA-256); the constants are recomputed; the 1408 lane products and the 11 vector sets are replayed through a JavaScript model of the estimator written for the page (every PSD word, its bin and its clock, input pauses and record starts included); eleven deliberate faults show that the vectors can fail | `artifact/src/model.js`, `sha256.js` |
| Accuracy | PSD SQNR against the word length for five signals, both constant sets, against the float model and against exact Welch; the FFT alone; the FD filter beside the paper's Table 2; the windows; the averaging | `results/accuracy.json`, `fft.json`, `fd.json`, `windows.json`, `averaging.json` |
| Photographs and sizes | twelve photographs at their own sizes (heat table, both constant sets, four word lengths); three photographs from QCIF to 1080p | `results/photos.json`, `ladder.json` |
| Architecture | clocks of a chunk, memories, both constant sets, Fig. 5 of the paper recomputed, FD and window taps | `mbwelch.schedule`, `results/budget.json`, `ccssi.json` |
| Verification outside the page | the flows of `scripts/verify_all.py`, the RTL fault injection | `results/verification.json`, `mutations.json` |
| FPGA figures | Table 5 of the paper as quoted; Yosys counts of this repository's RTL; the Vivado row stays red until it is measured; switching activity | `results/yosys_xc7.json`, `rtl_activity.json` |

## Basis of a number

| Label | Meaning |
|---|---|
| built | computed by `python/mbwelch` from the bit-accurate and cycle-accurate models when the page is built |
| CI | established by a flow outside Python (Icarus Verilog, Verilator, g++ HLS C simulation, GNU Octave, Yosys) and recorded in `results/` by its script |
| paper | quoted from the paper, not re-measured here |
| pending | not measured yet (shown in red) |

No value on the page is estimated or projected.

## Commands

```bash
python3 scripts/make_artifact.py              # build data/evidence.json and index.html from results/
python3 scripts/make_artifact.py --assemble   # keep data/evidence.json, rebuild index.html only
python3 scripts/make_artifact.py --check      # rerun the experiments and compare with what is committed (CI)
node artifact/tests/selfcheck.js              # the page model, SHA-256 and the build record, without a browser
```

`--check` compares integers, text and flags exactly and floating-point values within 2·10⁻³
absolute or 10⁻⁵ relative; the `environment` block is not compared. The CI job installs the package
versions recorded in that block.

## FPGA figures of this repository

`data/fpga_measured.template.json` explains how to fill `data/fpga_measured.json` from the reports
of `scripts/vivado_synth.tcl`. Once the file exists, the page shows the measured row in place of the
red cells and the pending claim becomes a measured one.

## Files

| File | Role |
|---|---|
| `src/template.html`, `src/style.css`, `src/app.js` | the page |
| `src/model.js` | the page model: constants (recomputed), lane, FFT, merge, window, Save/Add, clock schedule, faults |
| `src/sha256.js` | SHA-256 (FIPS 180-4) |
| `data/evidence.json` | the build record: every number of the page, the claims, digests of the sources and vectors |
| `tests/selfcheck.js` | the page's checks under Node |
