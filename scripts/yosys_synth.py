#!/usr/bin/env python3
"""Yosys synthesis of the RTL for Xilinx 7-series (the Artix-7 family of the paper).

    python3 scripts/yosys_synth.py                 # W = 8, 10, 12, 16, 24 x paper, fine -> results/yosys_xc7.json
    python3 scripts/yosys_synth.py --w 16 --mode paper
    python3 scripts/yosys_synth.py --w 16 --mode mult --nodsp --json /tmp/mult.json   # a comparison lane

``synth_xilinx -family xc7`` maps the design to LUT1..LUT6, FDRE/FDSE, CARRY4, MUXF7/8,
distributed RAM (RAM32M/RAM64M/RAM128X1D) and block RAM; DSP48E1 cells would appear if the
tool found a multiplier (it does not, except in the comparison lane with ordinary multiplication,
``--mode mult``; ``--nodsp`` maps its multipliers to LUTs).  The hierarchy is kept so that the lane and the
memories are counted on their own.  These are Yosys technology-mapping counts, not Vivado
results: no placement, no timing, no power (``scripts/vivado_synth.tcl`` gives those).
"""
from __future__ import annotations

import argparse
import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RTL = ["rtl/mbw_ram.v", "rtl/mbw_lane.v", "rtl/mbw_lane_mult.v", "rtl/mbw_lane_cordic.v", "rtl/mbw_top.v"]
MODE_ID = {"paper": 0, "fine": 1, "mult": 2, "cordic": 3}
CELLS = ["LUT1", "LUT2", "LUT3", "LUT4", "LUT5", "LUT6", "MUXF7", "MUXF8", "CARRY4", "FDRE", "FDSE",
         "FDCE", "FDPE", "RAM32M", "RAM64M", "RAM32X1D", "RAM64X1D", "RAM128X1D", "RAM256X1S", "RAMB18E1",
         "RAMB36E1", "DSP48E1", "SRL16E", "SRLC32E"]


def parse_stat(text: str) -> dict:
    """Cell counts per module from ``stat`` output (hierarchical)."""
    mods, cur = {}, None
    for line in text.splitlines():
        m = re.match(r"=== (.+) ===", line.strip())
        if m:
            cur = None if m.group(1) == "design hierarchy" else m.group(1)      # totals follow: not a module
            if cur:
                mods[cur] = {}
            continue
        m = re.match(r"\s+(\S+)\s+(\d+)$", line)
        if cur and m and (m.group(1) in CELLS or m.group(1).startswith(("mbw_lane", "mbw_ram", "$paramod"))):
            mods[cur][m.group(1)] = int(m.group(2))
    return mods


def summarise(cells: dict) -> dict:
    lut = sum(cells.get(f"LUT{i}", 0) for i in range(1, 7))
    lutram = {k: v for k, v in cells.items() if k.startswith("RAM") and not k.startswith("RAMB")}
    return {"LUT": lut, "FF": sum(cells.get(k, 0) for k in ("FDRE", "FDSE", "FDCE", "FDPE")),
            "CARRY4": cells.get("CARRY4", 0), "MUXF7": cells.get("MUXF7", 0), "MUXF8": cells.get("MUXF8", 0),
            "LUTRAM_cells": sum(lutram.values()), "LUTRAM": lutram,
            "RAMB18E1": cells.get("RAMB18E1", 0), "RAMB36E1": cells.get("RAMB36E1", 0),
            "DSP48E1": cells.get("DSP48E1", 0)}


def run(w: int, mode: str, out: Path, nodsp: bool = False) -> dict:
    mid = MODE_ID[mode]
    tag = f"w{w}_{mode}" + ("_nodsp" if nodsp else "")
    script = out / f"synth_{tag}.ys"
    stat = out / f"stat_{tag}.txt"
    cmd = "synth_xilinx -family xc7 -top mbw_top" + (" -nodsp" if nodsp else "")
    script.write_text("\n".join([
        f"read_verilog -Irtl {' '.join(RTL)}",
        f"chparam -set W {w} -set MODE {mid} mbw_top",
        cmd,
        f"tee -o {stat.as_posix()} stat",
        "flatten",
        f"tee -a {stat.as_posix()} stat",
    ]) + "\n")
    t0 = time.time()
    r = subprocess.run(["yosys", "-q", "-s", str(script)], cwd=ROOT, capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(r.stderr[-2000:])
    txt = stat.read_text()
    blocks = txt.split("Printing statistics")
    hier = parse_stat(blocks[1] if len(blocks) > 2 else txt)
    flat = parse_stat(blocks[-1])
    top_cells = list(flat.values())[-1] if flat else {}
    per_module = {}
    for name, cells in hier.items():
        short = "mbw_lane" if "mbw_lane" in name else "mbw_ram" if "mbw_ram" in name else "mbw_top"
        per_module.setdefault(short, []).append(summarise(cells))
    ver = subprocess.run(["yosys", "-V"], capture_output=True, text=True).stdout.strip()
    return {"w": w, "mode": mode, "nodsp": nodsp, "tool": ver, "command": cmd,
            "total": summarise(top_cells), "modules": per_module, "seconds": round(time.time() - t0, 1),
            "stat_file": str(stat.relative_to(ROOT)) if stat.is_relative_to(ROOT) else str(stat)}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--w", type=int, nargs="*", default=[8, 10, 12, 16, 24])
    ap.add_argument("--mode", nargs="*", default=["paper", "fine"])
    ap.add_argument("--nodsp", action="store_true", help="map multipliers to LUTs (synth_xilinx -nodsp)")
    ap.add_argument("--out", default=str(ROOT / "build" / "yosys"))
    ap.add_argument("--json", default=str(ROOT / "results" / "yosys_xc7.json"))
    a = ap.parse_args()
    if shutil.which("yosys") is None:
        print("yosys not found")
        return 2
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    res = []
    for w in a.w:
        for mode in a.mode:
            r = run(w, mode, out, a.nodsp)
            t = r["total"]
            print(f"W={w:2d} {mode:5s}: {t['LUT']:5d} LUT  {t['FF']:5d} FF  {t['CARRY4']:4d} CARRY4  "
                  f"{t['LUTRAM_cells']:3d} LUTRAM cells  {t['RAMB18E1']} RAMB18  {t['DSP48E1']} DSP  ({r['seconds']} s)")
            res.append(r)
    Path(a.json).parent.mkdir(parents=True, exist_ok=True)
    Path(a.json).write_text(json.dumps(res, indent=1) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
