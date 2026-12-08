#!/usr/bin/env python3
"""Run every implementation against the golden vectors and record the outcome.

    python3 scripts/verify_all.py            # every flow whose tool is installed
    python3 scripts/verify_all.py --skip octave,lp0

Flows: the Python model (generated sources and vectors equal a rebuild, unit tests), the RTL
in Icarus Verilog with the low-power measures on (LP = 1) and off (LP = 0), Verilator lint, the
HLS kernel in a g++ C simulation (stand-in ap_int.h; also the official header when
MBW_AP_INCLUDE names its directory), the MATLAB model in GNU Octave and the JavaScript model of
the results page in Node.  The record goes to results/verification.json; the exit status is
non-zero if any flow fails.  A flow whose tool is missing is recorded as "not run", never as a
pass.
"""
from __future__ import annotations

import argparse
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PY = sys.executable


def sh(cmd, cwd=ROOT, timeout=3600, env=None):
    t0 = time.time()
    r = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=timeout, env=env)
    return r, time.time() - t0


def version(cmd) -> str:
    exe = shutil.which(cmd[0])
    if exe is None:
        return "not installed"
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
        out = (r.stdout or r.stderr).strip().splitlines()
        return out[0] if out else "unknown"
    except Exception:                                   # noqa: BLE001 - a version string is optional
        return "unknown"


def per_set(stdout: str) -> dict:
    """Lines 'name   PASS ...' / 'name   FAIL ...' printed by run_rtl.py and run_hls_csim.py."""
    res = {}
    for ln in stdout.splitlines():
        m = re.match(r"^(\S+)\s+((?:PASS|FAIL|COMPILE FAIL).*)$", ln)
        if m:
            res[m.group(1)] = m.group(2)
    return res


def flow_python() -> dict:
    r, t = sh([PY, "-m", "mbwelch", "check"], cwd=ROOT / "python")
    check = r.stdout.strip().splitlines()[-1] if r.stdout.strip() else r.stderr[-300:]
    r2, t2 = sh([PY, "-m", "pytest", "-q", "-p", "no:cacheprovider", "tests"], cwd=ROOT / "python")
    tail = [ln for ln in r2.stdout.splitlines() if re.search(r"\d+ (passed|failed)", ln)]
    ok = r.returncode == 0 and r2.returncode == 0
    return {"ok": ok, "sets": {"generated sources and vectors": check,
                               "unit tests": tail[-1] if tail else r2.stdout[-300:]},
            "seconds": round(t + t2, 1)}


def flow_rtl(lp: int) -> dict:
    if shutil.which("iverilog") is None:
        return {"ok": None, "note": "iverilog not installed"}
    build = ROOT / "build" / ("rtl" if lp == 1 else f"rtl_lp{lp}")
    r, t = sh([PY, "scripts/run_rtl.py", "--lp", str(lp), "--build", str(build)])
    sets = per_set(r.stdout)
    return {"ok": r.returncode == 0 and bool(sets), "sets": sets, "seconds": round(t, 1)}


def flow_lint() -> dict:
    if shutil.which("verilator") is None:
        return {"ok": None, "note": "verilator not installed"}
    sets, ok, t_all = {}, True, 0.0
    for w in (8, 16, 24):
        for mode, mid in (("paper", 0), ("fine", 1), ("mult", 2), ("cordic", 3)):
            r, t = sh(["verilator", "--lint-only", "-Wall", "-Irtl", f"-GW={w}", f"-GMODE={mid}",
                       "--top-module", "mbw_top", "rtl/mbw_top.v", "rtl/mbw_lane.v", "rtl/mbw_lane_mult.v",
                       "rtl/mbw_lane_cordic.v", "rtl/mbw_ram.v"])
            t_all += t
            msgs = [ln for ln in (r.stdout + r.stderr).splitlines() if ln.startswith("%")]
            sets[f"W={w} {mode}"] = "PASS no warnings" if r.returncode == 0 and not msgs else "FAIL " + " | ".join(msgs[:3])
            ok = ok and r.returncode == 0 and not msgs
    return {"ok": ok, "sets": sets, "seconds": round(t_all, 1)}


def flow_hls(ap_include: str | None) -> dict:
    cxx = os.environ.get("CXX", "g++")
    if shutil.which(cxx) is None:
        return {"ok": None, "note": f"{cxx} not installed"}
    cmd = [PY, "scripts/run_hls_csim.py"] + (["--ap-include", ap_include] if ap_include else [])
    r, t = sh(cmd)
    sets = per_set(r.stdout)
    return {"ok": r.returncode == 0 and bool(sets), "sets": sets, "seconds": round(t, 1),
            "headers": "official ap_int.h" if ap_include else "stand-in ap_int.h (hls/csim_compat)"}


def flow_octave() -> dict:
    if shutil.which("octave") is None:
        return {"ok": None, "note": "octave not installed"}
    r, t = sh(["octave", "--no-gui", "--quiet", "--eval", "addpath('matlab'); run_tests"])
    sets = {}
    for ln in r.stdout.splitlines():
        m = re.match(r"^(PASS|FAIL)\s+(\S+)\s+(.*)$", ln)
        if m:
            sets[m.group(2)] = f"{m.group(1)} {m.group(3)}"
    ok = r.returncode == 0 and "ALL PASS" in r.stdout and bool(sets)
    return {"ok": ok, "sets": sets, "seconds": round(t, 1)}


def flow_js() -> dict:
    test = ROOT / "artifact" / "tests" / "selfcheck.js"
    if shutil.which("node") is None:
        return {"ok": None, "note": "node not installed"}
    if not test.exists():
        return {"ok": None, "note": "artifact/tests/selfcheck.js missing"}
    r, t = sh(["node", str(test)])
    sets = {}
    for ln in r.stdout.splitlines():
        m = re.match(r"^(PASS|FAIL)\s+(\S+)\s*(.*)$", ln)
        if m:
            sets[m.group(2)] = f"{m.group(1)} {m.group(3)}".strip()
    return {"ok": r.returncode == 0 and bool(sets), "sets": sets, "seconds": round(t, 1)}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip", default="", help="comma-separated: python,rtl,lp0,lint,hls,octave,js")
    ap.add_argument("--out", default=str(ROOT / "results" / "verification.json"))
    a = ap.parse_args()
    skip = set(filter(None, a.skip.split(",")))
    flows = {}
    plan = [("python", flow_python), ("rtl", lambda: flow_rtl(1)), ("lp0", lambda: flow_rtl(0)),
            ("lint", flow_lint), ("hls", lambda: flow_hls(None)), ("octave", flow_octave), ("js", flow_js)]
    if os.environ.get("MBW_AP_INCLUDE"):
        plan.insert(5, ("hls_official", lambda: flow_hls(os.environ["MBW_AP_INCLUDE"])))
    for name, fn in plan:
        if name in skip:
            flows[name] = {"ok": None, "note": "skipped"}
            continue
        print(f"--- {name}", flush=True)
        flows[name] = fn()
        f = flows[name]
        state = "not run (" + f.get("note", "") + ")" if f["ok"] is None else ("PASS" if f["ok"] else "FAIL")
        n = len(f.get("sets", {}))
        print(f"{name:13s} {state}" + (f"  ({n} checks, {f.get('seconds', 0):.0f} s)" if n else ""), flush=True)
    rec = {
        "tools": {
            "python": platform.python_version(),
            "iverilog": version(["iverilog", "-V"]),
            "verilator": version(["verilator", "--version"]),
            "g++": version([os.environ.get("CXX", "g++"), "--version"]),
            "octave": version(["octave", "--version"]),
            "node": version(["node", "--version"]),
        },
        "flows": flows,
    }
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(rec, indent=1) + "\n")
    bad = [k for k, f in flows.items() if f["ok"] is False]
    print("\n" + ("every flow that ran passes" if not bad else "FAILED: " + ", ".join(bad)))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
