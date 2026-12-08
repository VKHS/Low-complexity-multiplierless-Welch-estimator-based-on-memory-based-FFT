#!/usr/bin/env python3
"""C simulation of the HLS kernel against every vector set in vectors/manifest.json.

    python3 scripts/run_hls_csim.py                    # g++ with the stand-in headers (hls/csim_compat)
    python3 scripts/run_hls_csim.py --ap-include DIR   # official ap_int.h (HLS_arbitrary_Precision_Types/include)

Each set is compiled with its word length and constant set (-DMBW_W, -DMBW_MODE) and run with
its window and K; the script exits non-zero if any test bench fails.  The kernel consumes whole
chunks, so a record start (in_first) must fall on a chunk boundary, as it does in every set.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cxx", default=os.environ.get("CXX", "g++"))
    ap.add_argument("--ap-include", default=None, help="directory with the official ap_int.h")
    ap.add_argument("--build", default=str(ROOT / "build" / "hls"))
    ap.add_argument("--only", default=None, help="comma-separated vector set names")
    a = ap.parse_args()
    if shutil.which(a.cxx) is None:
        print(f"{a.cxx} not found")
        return 2
    man = json.loads((ROOT / "vectors" / "manifest.json").read_text())["sets"]
    names = a.only.split(",") if a.only else list(man)
    build = Path(a.build) / ("official" if a.ap_include else "standin")
    build.mkdir(parents=True, exist_ok=True)
    inc = ["-I", a.ap_include] if a.ap_include else []
    inc += ["-I", str(ROOT / "hls" / "src"), "-I", str(ROOT / "hls" / "csim_compat")]
    failed = []
    for name in names:
        e = man[name]
        exe = build / name
        cmd = [a.cxx, "-std=c++14", "-O2", "-Wall", "-Wno-unknown-pragmas", "-Wno-unused-function",
               f"-DMBW_W={e['w']}", f"-DMBW_MODE={e['mode_id']}", *inc,
               str(ROOT / "hls" / "src" / "mbw_top.cpp"), str(ROOT / "hls" / "tb" / "tb_mbw.cpp"), "-o", str(exe)]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode:
            print(f"COMPILE FAIL {name}\n{r.stderr[-3000:]}")
            failed.append(name)
            continue
        r = subprocess.run([str(exe), str(ROOT / "vectors"), name, str(e["window_id"]), str(e["log2k"])],
                           capture_output=True, text=True)
        lines = [ln for ln in r.stdout.splitlines() if ln.startswith(("PASS", "FAIL"))]
        print(f"{name:28s} {lines[-1] if lines else r.stdout[-800:]}")
        if r.returncode or not lines or not lines[-1].startswith("PASS"):
            failed.append(name)
    print(f"\n{len(names) - len(failed)} of {len(names)} sets pass ({'official' if a.ap_include else 'stand-in'} ap_int)")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
