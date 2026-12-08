#!/usr/bin/env python3
"""Build the results page ``artifact/index.html`` and its data ``artifact/data/evidence.json``.

    python3 scripts/make_artifact.py              # build from results/*.json (seconds)
    python3 scripts/make_artifact.py --assemble   # keep evidence.json, rebuild index.html only
    python3 scripts/make_artifact.py --check      # rerun the experiments (about two minutes) and compare

Every number on the page comes from ``mbwelch.evidence``: the experiments in results/*.json,
the records of the flows outside Python (results/verification.json, yosys_xc7.json,
rtl_activity.json, mutations.json, lanes.json), or the paper (labelled as quoted).  The page embeds the
vector files, so a browser can re-run the checks without any other file.

``--check`` reruns ``python -m mbwelch experiments`` into a temporary directory, builds the
evidence from it and compares with the committed evidence.json (integers, text and booleans
exactly; floating-point values within a small tolerance; the ``environment`` block is
ignored), and checks that index.html is the page that the committed inputs produce.
"""
from __future__ import annotations

import argparse
import json
import math
import shutil
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))

from mbwelch import analysis, evidence  # noqa: E402

ART = ROOT / "artifact"
SRC = ART / "src"
DATA = ART / "data"
JS_FILES = ("sha256.js", "model.js", "app.js")
ABS_TOL, REL_TOL = 2e-3, 1e-5
CI_RESULTS = ("verification", "yosys_xc7", "rtl_activity", "mutations", "lanes")


def vector_files() -> dict:
    """Raw text of every file the page verifies (all ASCII)."""
    vdir = ROOT / "vectors"
    man = json.loads((vdir / "manifest.json").read_text())
    out = {"manifest.json": (vdir / "manifest.json").read_text(), "sets": {}, "lanes": {}}
    for name in man["sets"]:
        out["sets"][name] = {k: (vdir / f"{name}_{k}.txt").read_text() for k in ("in", "out")}
    for mode, e in man["lanes"].items():
        out["lanes"][mode] = (vdir / e["file"]).read_text()
    json.dumps(out).encode("ascii")                         # the page hashes ASCII bytes
    return out


def js_json(obj) -> str:
    """JSON that is safe inside a <script type="application/json"> element."""
    return json.dumps(obj, ensure_ascii=True, separators=(",", ":")).replace("</", "<\\/")


FPGA_TEXT = ("device", "tool", "config")
FPGA_INT = ("wl", "lut", "ff", "dsp")
FPGA_REAL = ("fmax_mhz", "power_mw")


def fpga_measured(path: Path | None = None) -> dict | None:
    """The Vivado figures of this repository's RTL, or ``None`` while they have not been measured.

    ``artifact/data/fpga_measured.json`` is written by hand from the reports of
    ``scripts/vivado_synth.tcl`` (template: ``fpga_measured.template.json``).  Every field must be
    present and of the right kind; a template left unfilled stops the build instead of reaching
    the page.
    """
    p = DATA / "fpga_measured.json" if path is None else path
    if not p.exists():
        return None
    d = json.loads(p.read_text(encoding="utf-8"))
    bad = [k for k in FPGA_TEXT if not (isinstance(d.get(k), str) and d[k].strip())]
    bad += [k for k in FPGA_INT if not (isinstance(d.get(k), int) and not isinstance(d.get(k), bool) and d[k] >= 0)]
    bad += [k for k in FPGA_REAL if not (isinstance(d.get(k), (int, float)) and not isinstance(d.get(k), bool)
                                         and d[k] > 0)]
    if bad:
        raise SystemExit(f"{p}: missing or invalid fields {sorted(bad)} (text for device/tool/config, whole "
                         "numbers for wl/lut/ff/dsp, positive numbers for fmax_mhz/power_mw)")
    return {k: d[k] for k in FPGA_TEXT + FPGA_INT + FPGA_REAL}


def assemble(ev: dict) -> str:
    html = (SRC / "template.html").read_text(encoding="utf-8")
    css = (SRC / "style.css").read_text(encoding="utf-8")
    js = "\n".join((SRC / f).read_text(encoding="utf-8") for f in JS_FILES)
    parts = {
        "/*{{CSS}}*/": css,
        "/*{{JS}}*/": js,
        "{{EVIDENCE_JSON}}": js_json(ev),
        "{{VECTORS_JSON}}": js_json(vector_files()),
        "{{FPGA_JSON}}": js_json(fpga_measured()),
        "{{BUILD_ID}}": ev["meta"]["source"]["sha256"][:12],
    }
    for key, val in parts.items():
        if html.count(key) != 1:
            raise SystemExit(f"template placeholder {key!r} occurs {html.count(key)} times")
        html = html.replace(key, val)
    return html


def diff(a, b, path="") -> list:
    """Differences between two JSON trees (floats within tolerance, ``environment`` ignored)."""
    out = []
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if path == "/meta" and k == "environment":
                continue
            if k not in a or k not in b:
                out.append(f"{path}/{k}: only in {'committed' if k in a else 'fresh run'}")
            else:
                out += diff(a[k], b[k], f"{path}/{k}")
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            out.append(f"{path}: length {len(a)} vs {len(b)}")
        else:
            for i, (x, y) in enumerate(zip(a, b)):
                out += diff(x, y, f"{path}[{i}]")
    elif isinstance(a, float) or isinstance(b, float):
        if not (isinstance(a, (int, float)) and isinstance(b, (int, float))
                and math.isclose(a, b, rel_tol=REL_TOL, abs_tol=ABS_TOL)):
            out.append(f"{path}: {a!r} vs {b!r}")
    elif a != b:
        out.append(f"{path}: {a!r} vs {b!r}")
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="rerun the experiments and compare, change nothing")
    ap.add_argument("--assemble", action="store_true", help="keep evidence.json, rebuild index.html")
    args = ap.parse_args()
    log = lambda s: print(f"  {s}", file=sys.stderr, flush=True)                      # noqa: E731
    jpath, hpath = DATA / "evidence.json", ART / "index.html"

    if args.assemble:
        ev = json.loads(jpath.read_text(encoding="utf-8"))
        hpath.write_text(assemble(ev), encoding="utf-8")
        print(f"wrote {hpath.relative_to(ROOT)} ({hpath.stat().st_size:,} bytes)")
        return 0

    if args.check:
        if not jpath.exists():
            print(f"{jpath.relative_to(ROOT)} is missing", file=sys.stderr)
            return 1
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            print("rerunning the experiments ...", file=sys.stderr)
            analysis.run_all(out=tmp)
            for name in CI_RESULTS:                        # records of flows outside Python are not rerun here
                src = ROOT / "results" / f"{name}.json"
                if src.exists():
                    shutil.copy(src, tmp / src.name)
            fresh = evidence.collect(ROOT, results=tmp, log=log)
        bad = 0
        failed = [c["id"] for c in fresh["cross_checks"] if not c["ok"]]
        if failed:
            print(f"cross-checks failed: {failed}", file=sys.stderr)
            bad += 1
        committed = json.loads(jpath.read_text(encoding="utf-8"))
        d = diff(committed, fresh)
        if d:
            bad += 1
            print(f"{jpath.relative_to(ROOT)} differs from a fresh run ({len(d)} differences):", file=sys.stderr)
            for line in d[:25]:
                print("   ", line, file=sys.stderr)
        if not hpath.exists() or hpath.read_text(encoding="utf-8") != assemble(committed):
            bad += 1
            print(f"{hpath.relative_to(ROOT)} is not the page the committed inputs produce; "
                  "run python3 scripts/make_artifact.py --assemble", file=sys.stderr)
        if bad:
            return 1
        print("artifact up to date: evidence.json matches a fresh run; index.html matches its inputs")
        return 0

    ev = evidence.collect(ROOT, log=log)
    failed = [c["id"] for c in ev["cross_checks"] if not c["ok"]]
    if failed:
        print(f"cross-checks failed: {failed}", file=sys.stderr)
        return 1
    DATA.mkdir(parents=True, exist_ok=True)
    jpath.write_text(evidence.to_json(ev), encoding="utf-8")
    hpath.write_text(assemble(ev), encoding="utf-8")
    print(f"wrote {jpath.relative_to(ROOT)} ({jpath.stat().st_size:,} bytes) and "
          f"{hpath.relative_to(ROOT)} ({hpath.stat().st_size:,} bytes)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
