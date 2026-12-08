#!/usr/bin/env python3
"""Render every figure of the README into figures/.

    python3 scripts/make_figures.py              # all figures
    python3 scripts/make_figures.py accuracy ... # selected figures

The block diagrams read the models (python/mbwelch) and the RTL trace; the charts read
results/*.json (``python -m mbwelch experiments``, scripts/yosys_synth.py,
scripts/rtl_activity.py, scripts/mutation_test.py, scripts/verify_all.py, scripts/compare_lanes.py).
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))
sys.path.insert(0, str(ROOT / "scripts"))

from figs import charts, diagrams, style  # noqa: E402

FIGURES = {
    "architecture": diagrams.system_overview,
    "memory_fft": diagrams.fft_banks,
    "ccssi_lane": diagrams.lane,
    "schedule": diagrams.schedule_fig,
    "verification": diagrams.verification,
    "accuracy": charts.accuracy,
    "psd_examples": charts.psd_examples,
    "fd_merge": charts.fd_merge,
    "windows": charts.windows_fig,
    "averaging": charts.averaging_fig,
    "ccssi_constants": charts.ccssi_constants,
    "photographs": charts.photographs,
    "photo_spectra": charts.photo_spectra,
    "photo_sqnr": charts.photo_sqnr,
    "resolution_ladder": charts.ladder_fig,
    "implementation": charts.implementation,
    "lane_methods": diagrams.lane_methods,
    "lane_accuracy": charts.lane_accuracy,
    "lane_cost": charts.lane_cost,
}


def main(argv=None) -> int:
    names = list(sys.argv[1:] if argv is None else argv) or list(FIGURES)
    unknown = [n for n in names if n not in FIGURES]
    if unknown:
        print("unknown figures: " + ", ".join(unknown) + "\nchoose from: " + ", ".join(FIGURES))
        return 2
    style.setup()
    out = ROOT / "figures"
    out.mkdir(exist_ok=True)
    for n in names:
        t0 = time.time()
        FIGURES[n](out / f"{n}.png")
        print(f"figures/{n}.png  ({time.time() - t0:.1f} s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
