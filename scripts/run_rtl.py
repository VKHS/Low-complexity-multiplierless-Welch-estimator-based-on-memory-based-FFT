#!/usr/bin/env python3
"""Icarus Verilog simulation of the RTL against every golden vector set.

    python3 scripts/run_rtl.py                 # lane test benches + every set of vectors/manifest.json
    python3 scripts/run_rtl.py --only NAME,... # selected sets
    python3 scripts/run_rtl.py --vcd NAME      # also dump a VCD of that set to build/rtl/NAME.vcd
    python3 scripts/run_rtl.py --lp 0          # the same with the low-power measures off (LP = 0)

Each set is compiled with its word length and lane (MODE: CCSSI paper / fine, multiplier, CORDIC; -P), run with its window, K and
sizes (+plusargs); the test bench checks every PSD word, its bin and the clock at which it
appears.  Exit status is non-zero if any test bench fails.
"""
from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LANES = ["rtl/mbw_lane.v", "rtl/mbw_lane_mult.v", "rtl/mbw_lane_cordic.v"]
RTL = ["rtl/mbw_top.v", *LANES, "rtl/mbw_ram.v"]


def run(cmd, **kw):
    return subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, **kw)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default=None)
    ap.add_argument("--vcd", default=None)
    ap.add_argument("--lp", type=int, default=1, help="LP parameter of mbw_top (1 = low-power measures on)")
    ap.add_argument("--build", default=str(ROOT / "build" / "rtl"))
    a = ap.parse_args()
    if shutil.which("iverilog") is None:
        print("iverilog not found")
        return 2
    build = Path(a.build)
    build.mkdir(parents=True, exist_ok=True)
    man = json.loads((ROOT / "vectors" / "manifest.json").read_text())
    failed = []
    results = {}
    if not a.only:
        for mode, mid in ((m, man["lanes"][m]["mode_id"]) for m in man["lanes"]):
            exe = build / f"tb_lane_{mode}"
            r = run(["iverilog", "-g2005", "-I", "rtl", f"-Ptb_mbw_lane.MODE={mid}", "-o", str(exe),
                     "sim/tb_mbw_lane.v", *LANES])
            if r.returncode:
                print(r.stderr)
                failed.append(f"lane_{mode}")
                continue
            r = run(["vvp", "-n", str(exe), f"+VEC=vectors/lane_{mode}.txt"])
            line = [ln for ln in r.stdout.splitlines() if ln.startswith(("PASS", "FAIL"))]
            print(f"{'lane_' + mode:28s} {line[-1] if line else r.stdout[-400:]}")
            results[f"lane_{mode}"] = line[-1] if line else "FAIL"
            if not line or not line[-1].startswith("PASS"):
                failed.append(f"lane_{mode}")
    names = a.only.split(",") if a.only else list(man["sets"])
    for name in names:
        e = man["sets"][name]
        exe = build / f"tb_{name}"
        defs = [f"-Ptb_mbw_top.W={e['w']}", f"-Ptb_mbw_top.MODE={e['mode_id']}"]
        src = ["sim/tb_mbw_top.v"] + RTL
        if a.lp != 1:
            (build / "lp.v").write_text(f"module lp_override; defparam tb_mbw_top.dut.LP = {a.lp}; endmodule\n")
            src.append(str(build / "lp.v"))
        if a.vcd == name:
            (build / "vcd_dump.v").write_text(
                "module vcd_dump; initial begin $dumpfile(\"%s\"); $dumpvars(0, tb_mbw_top); end endmodule\n"
                % (build / f"{name}.vcd").as_posix())
            src.append(str(build / "vcd_dump.v"))
        r = run(["iverilog", "-g2005", "-I", "rtl", *defs, "-o", str(exe), *src])
        if r.returncode:
            print(f"COMPILE FAIL {name}\n{r.stderr[-3000:]}")
            failed.append(name)
            continue
        r = run(["vvp", "-n", str(exe), f"+VEC=vectors/{name}", f"+NIN={e['n_in']}", f"+NOUT={e['n_out']}",
                 f"+WIN={e['window_id']}", f"+LOG2K={e['log2k']}"])
        line = [ln for ln in r.stdout.splitlines() if ln.startswith(("PASS", "FAIL"))]
        print(f"{name:28s} {line[-1] if line else r.stdout[-800:]}")
        results[name] = line[-1] if line else "FAIL"
        if not line or not line[-1].startswith("PASS"):
            failed.append(name)
    (build / ("results.json" if a.lp == 1 else f"results_lp{a.lp}.json")).write_text(json.dumps(results, indent=1) + "\n")
    print(f"\n{len(results) - len(failed)} of {len(results)} test benches pass")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
