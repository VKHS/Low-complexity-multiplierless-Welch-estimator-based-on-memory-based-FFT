#!/usr/bin/env python3
"""Ordinary multiplication, CORDIC and CCSSI in the lane of the estimator, compared.

    python3 scripts/compare_lanes.py                     # models, lane files, the four lanes in Icarus Verilog
    python3 scripts/compare_lanes.py --synth --quick     # + Yosys: every lane alone at W = 16 (smoke test, CI)
    python3 scripts/compare_lanes.py --synth --activity  # + the lanes at W = 8..24, the CORDIC and multiplier
                                                         #   design spaces, the whole estimator with every lane
                                                         #   at W = 16, net toggles per lane operation
                                                         #   -> results/lanes.json
    python3 scripts/compare_lanes.py --synth --full      # + the whole estimator at W = 8..24

The four lanes (rtl/mbw_lane.v with the paper's or the fine constants, rtl/mbw_lane_mult.v,
rtl/mbw_lane_cordic.v) share their ports, their two-clock latency and their output scale, so
each drops into mbw_top unchanged (MODE 0..3).  Checks, exit status 1 if one fails:

* every lane reproduces its lane file (vectors/lane_<mode>.txt, the same 704 inputs) bit for bit;
* the filter taps (idx 9..24, no rotation) give the same output in every lane;
* the worst rotation error orders multiplier < CORDIC <= CCSSI fine < CCSSI paper, and the
  CORDIC needs 5 / 10 micro-rotations to match the paper's / the fine constants;
* Yosys (if run): no DSP48E1 in the CCSSI and CORDIC lanes, four in the multiplier lane, none
  when the multiplier is mapped to LUTs (synth_xilinx -nodsp).

Yosys counts and longest-path lengths (cells between registers, Yosys ``ltp``) are technology
mapping, not Vivado results: no placement, no timing.  Net toggles come from a zero-delay
simulation of the mapped netlist with Yosys's cell models: no glitches, and nothing inside a
DSP slice is counted.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))
from mbwelch import ccssi, config, emit, fft64, reference, rotators  # noqa: E402
from mbwelch.fixedpoint import rnd  # noqa: E402

_spec = importlib.util.spec_from_file_location("yosys_synth", ROOT / "scripts" / "yosys_synth.py")
ys = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ys)

LANE_RTL = ["rtl/mbw_lane.v", "rtl/mbw_lane_mult.v", "rtl/mbw_lane_cordic.v"]
#: variant -> (top module, parameters, synth_xilinx -nodsp)
VARIANTS = {
    "paper": ("mbw_lane", {"MODE": 0}, False),
    "fine": ("mbw_lane", {"MODE": 1}, False),
    "mult": ("mbw_lane_mult", {}, False),
    "mult_lut": ("mbw_lane_mult", {}, True),
    "cordic": ("mbw_lane_cordic", {}, False),
}
LABEL = dict(rotators.LABEL, mult="ordinary multiplication (DSP slices)",
             mult_lut="ordinary multiplication (LUT multipliers)", cordic=f"CORDIC, {rotators.NI} micro-rotations")
CELL_DIR = Path("/usr/share/yosys/xilinx")


def tool(name: str) -> bool:
    return shutil.which(name) is not None


# ---------------------------------------------------------------- the models
def models() -> dict:
    rng = np.random.default_rng(2)
    x = rng.integers(-(1 << 15), 1 << 15, size=(100, config.N))
    ref = fft64.fft64_float(x)
    out = {}
    for m in config.METHODS:
        Xr, Xi = fft64.fft64_fixed(x, np.zeros_like(x), m, 16)
        out[m] = {"max_rotation_error": float(rotators.rotation_errors(m).max()),
                  "fft_snr_w16": round(float(reference.snr_complex_db(ref, Xr + 1j * Xi)), 2),
                  **{k: v for k, v in rotators.cost(m, 16).items() if k != "max_error"}}
    out["equal_accuracy"] = {m: rotators.equal_accuracy_iterations(m) for m in config.MODES}
    return out


# ---------------------------------------------------------------- the lane files (same inputs)
def lane_files() -> dict:
    data = {m: np.loadtxt(ROOT / "vectors" / f"lane_{m}.txt", dtype=np.int64) for m in config.METHODS}
    inputs = {m: d[:, :6] for m, d in data.items()}
    same_inputs = all(np.array_equal(inputs["paper"], v) for v in inputs.values())
    d0 = data["paper"]
    vr, vi, q, r, s, idx = (d0[:, i] for i in range(6))
    tw = (idx < 9) & (r > 0)
    taps = idx >= 9
    ang = (2 * s - 1) * r * math.pi / 32
    exact = (vr + 1j * vi) * (-1j) ** q * np.exp(1j * ang)
    out = {"lines": int(len(d0)), "same_inputs": bool(same_inputs), "twiddle_lines": int(tw.sum()),
           "tap_lines": int(taps.sum()), "methods": {}}
    for m, d in data.items():
        z = rnd(d[:, 6], config.E) + 1j * rnd(d[:, 7], config.E)
        e = (np.abs(z - exact) / np.abs(exact))[tw]
        out["methods"][m] = {"rel_max": float(e.max()), "rel_rms": float(np.sqrt(np.mean(e ** 2)))}
    out["taps_identical"] = bool(all(np.array_equal(data["paper"][taps, 6:], d[taps, 6:]) for d in data.values()))
    return out


def stream_errors(stream: list) -> dict:
    """Twiddle error in output LSBs on the estimator's own operands (ECoG-like, W = 16): the
    rounded lane output against the exact rotation of the same operand."""
    a = np.array(stream, dtype=np.int64)
    tw = (a[:, 5] < 9) & (a[:, 3] > 0)
    vr, vi, q, r, s, idx = (a[tw, i] for i in range(6))
    exact = (vr + 1j * vi) * (-1j) ** q * np.exp(1j * (2 * s - 1) * r * math.pi / 32)
    out = {"twiddles": int(tw.sum())}
    for m in config.METHODS:
        pr, pi = rotators.lane(vr, vi, q, r, 2 * s - 1, idx, m)
        e = np.abs(rnd(pr, config.E) + 1j * rnd(pi, config.E) - exact)
        out[m] = {"max_lsb": round(float(e.max()), 3), "rms_lsb": round(float(np.sqrt(np.mean(e ** 2))), 3)}
    return out


# ---------------------------------------------------------------- the RTL lanes
def rtl_lanes(build: Path) -> dict:
    man = json.loads((ROOT / "vectors" / "manifest.json").read_text())["lanes"]
    out = {}
    for m, e in man.items():
        exe = build / f"tb_lane_{m}"
        r = subprocess.run(["iverilog", "-g2005", "-I", "rtl", f"-Ptb_mbw_lane.MODE={e['mode_id']}", "-o", str(exe),
                            "sim/tb_mbw_lane.v", *LANE_RTL], cwd=ROOT, capture_output=True, text=True)
        if r.returncode:
            out[m] = "FAIL compile: " + r.stderr[-300:]
            continue
        r = subprocess.run(["vvp", "-n", str(exe), f"+VEC=vectors/{e['file']}"], cwd=ROOT, capture_output=True, text=True)
        line = [ln for ln in r.stdout.splitlines() if ln.startswith(("PASS", "FAIL"))]
        out[m] = line[-1] if line else "FAIL no result"
    return out


# ---------------------------------------------------------------- Yosys
def synth_lane(variant: str, w: int, build: Path, params: dict | None = None, cb: int | None = None) -> dict:
    top, par, nodsp = VARIANTS[variant]
    par = dict(par, **(params or {}))
    tag = f"{variant}_w{w}" + "".join(f"_{k}{v}" for k, v in (params or {}).items()) + (f"_cb{cb}" if cb else "")
    src, inc = [str(ROOT / f) for f in LANE_RTL], str(ROOT / "rtl")
    if cb is not None:                       # a multiplier ROM with fewer coefficient bits
        d = build / f"cb{cb}"
        d.mkdir(parents=True, exist_ok=True)
        (d / "mbw_consts.vh").write_text(emit.verilog(cb))
        shutil.copy(ROOT / "rtl" / "mbw_lane_mult.v", d / "mbw_lane_mult.v")
        src, inc = [str(d / "mbw_lane_mult.v")], str(d)
    stat, ltp = build / f"stat_{tag}.txt", build / f"ltp_{tag}.txt"
    chp = " ".join(f"-set {k} {v}" for k, v in dict(W=w, **par).items())
    script = build / f"lane_{tag}.ys"
    script.write_text("\n".join([
        f"read_verilog -I{inc} {' '.join(src)}",
        f"chparam {chp} {top}",
        f"synth_xilinx -family xc7 -top {top} -flatten" + (" -nodsp" if nodsp else ""),
        f"tee -q -o {stat} stat",
        f"tee -q -o {ltp} ltp -noff * t:FDRE %d t:DSP48E1 %d",
    ]) + "\n")
    t0 = time.time()
    r = subprocess.run(["yosys", "-q", "-s", str(script)], cwd=ROOT, capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(r.stderr[-2000:])
    mods = ys.parse_stat(stat.read_text())
    cells = list(mods.values())[-1]
    m = re.search(r"length=(-?\d+)", ltp.read_text())
    return {"variant": variant, "w": w, **(params or {}), **({"cb": cb} if cb else {}),
            **ys.summarise(cells), "path_cells": int(m.group(1)) if m else None, "seconds": round(time.time() - t0, 1)}


# ---------------------------------------------------------------- switching activity of the mapped lanes
TB = """`timescale 1ns / 1ps
module tb_act;
    localparam W = %(w)d;
    reg clk = 1'b0;
    always #5 clk = ~clk;
    reg signed [W+1:0] vr, vi;
    reg [1:0] q; reg [3:0] r; reg s; reg [4:0] idx;
    wire signed [W+24:0] pr, pi;
    lane_net dut (.clk(clk), .en1(1'b1), .en2(1'b1), .vr(vr), .vi(vi), .q(q), .r(r), .s(s), .idx(idx), .pr(pr), .pi(pi));
    integer fd, rc, n, a0, a1, a2, a3, a4, a5;
    initial begin
        fd = $fopen("%(stim)s", "r");
        vr = 0; vi = 0; q = 0; r = 0; s = 0; idx = 0;
        repeat (3) @(negedge clk);
        $dumpfile("%(vcd)s");
        $dumpvars(1, tb_act.dut);
        n = 0;
        while (!$feof(fd)) begin
            rc = $fscanf(fd, "%%d %%d %%d %%d %%d %%d\\n", a0, a1, a2, a3, a4, a5);
            if (rc == 6) begin
                @(negedge clk);
                vr = a0; vi = a1; q = a2; r = a3; s = a4; idx = a5;
                n = n + 1;
            end
        end
        repeat (3) @(negedge clk);
        $display("OPS %%0d", n);
        $finish;
    end
endmodule
"""


def vcd_toggles(path: Path) -> tuple:
    """Bit changes of every dumped net after its first value; (toggles, nets, bits)."""
    width, last, tog = {}, {}, 0
    in_defs = True
    with open(path) as f:
        for line in f:
            if in_defs:
                if line.startswith("$var"):
                    p = line.split()
                    width[p[3]] = int(p[2])
                elif line.startswith("$enddefinitions"):
                    in_defs = False
                continue
            c = line[0]
            if c in "01xz":
                code, val = line[1:].strip(), c
            elif c == "b":
                val, code = line[1:].split()
            else:
                continue
            if code not in width:
                continue
            v = val.rjust(width[code], val[0] if val[0] in "xz" else "0")
            old = last.get(code)
            if old is not None:
                tog += sum(1 for a, b in zip(old, v) if a != b and a in "01" and b in "01")
            last[code] = v
    return tog, len(width), sum(width.values())


def activity(variant: str, w: int, build: Path, stream: list) -> dict:
    top, par, nodsp = VARIANTS[variant]
    d = build / f"act_{variant}"
    d.mkdir(parents=True, exist_ok=True)
    chp = " ".join(f"-set {k} {v}" for k, v in dict(W=w, **par).items())
    (d / "net.ys").write_text("\n".join([
        f"read_verilog -I{ROOT / 'rtl'} {' '.join(str(ROOT / f) for f in LANE_RTL)}",
        f"chparam {chp} {top}",
        f"synth_xilinx -family xc7 -top {top} -flatten" + (" -nodsp" if nodsp else ""),
        f"rename {top} lane_net",
        f"write_verilog -noattr {d / 'lane_net.v'}"]) + "\n")
    r = subprocess.run(["yosys", "-q", "-s", str(d / "net.ys")], cwd=ROOT, capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(r.stderr[-2000:])
    (d / "stim.txt").write_text("".join(" ".join(str(v) for v in row) + "\n" for row in stream))
    (d / "tb.v").write_text(TB % {"w": w, "stim": (d / "stim.txt").as_posix(), "vcd": (d / "act.vcd").as_posix()})
    r = subprocess.run(["iverilog", "-g2012", "-o", str(d / "tb"), str(d / "tb.v"), str(d / "lane_net.v"),
                        str(CELL_DIR / "cells_sim.v")], cwd=ROOT, capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(r.stderr[-2000:])
    r = subprocess.run(["vvp", "-n", str(d / "tb")], cwd=ROOT, capture_output=True, text=True)
    ops = int(re.search(r"OPS (\d+)", r.stdout).group(1))
    tog, nets, bits = vcd_toggles(d / "act.vcd")
    (d / "act.vcd").unlink()
    return {"variant": variant, "w": w, "ops": ops, "toggles": tog, "nets": nets, "net_bits": bits,
            "toggles_per_op": round(tog / ops, 1)}


# ---------------------------------------------------------------- report
def table(rows, cols, head):
    widths = [max(len(h), *(len(str(r[i])) for r in rows)) for i, h in enumerate(head)]
    print("  ".join(h.ljust(wd) for h, wd in zip(head, widths)))
    for r in rows:
        print("  ".join(str(v).rjust(wd) if isinstance(v, (int, float)) else str(v).ljust(wd) for v, wd in zip(r, widths)))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--synth", action="store_true", help="Yosys: lanes, design spaces, whole estimator at W = 16")
    ap.add_argument("--quick", action="store_true", help="with --synth: every lane alone at W = 16 only")
    ap.add_argument("--full", action="store_true", help="with --synth: the whole estimator at W = 8..24 as well")
    ap.add_argument("--activity", action="store_true", help="net toggles per lane operation (Yosys + Icarus)")
    ap.add_argument("--json", default=None, help="write the results here (default results/lanes.json unless --quick)")
    a = ap.parse_args()
    build = ROOT / "build" / "lanes"
    build.mkdir(parents=True, exist_ok=True)
    fails = []
    res = {"tools": {}, "label": LABEL}

    print("== models (python/mbwelch/rotators.py), W = 16")
    mo = models()
    res["models"] = mo
    table([[m, f"{mo[m]['max_rotation_error']:.2e}", mo[m]["fft_snr_w16"], mo[m]["multipliers"], mo[m]["adders"],
            mo[m]["depth1"], mo[m]["rom_bits"]] for m in config.METHODS], None,
          ["lane", "worst rotation error", "FFT SNR dB", "multipliers", "adders", "stage-1 adder depth", "ROM bits"])
    e = [mo[m]["max_rotation_error"] for m in ("mult", "cordic", "fine", "paper")]
    if not (e[0] < e[1] <= e[2] < e[3]):
        fails.append("rotation-error order")
    if mo["equal_accuracy"] != {"paper": 5, "fine": 10}:
        fails.append(f"equal-accuracy CORDIC {mo['equal_accuracy']}")
    print(f"CORDIC micro-rotations for the same worst error: paper's constants {mo['equal_accuracy']['paper']}, "
          f"fine constants {mo['equal_accuracy']['fine']}")

    print("\n== lane files: the same inputs through every lane (vectors/lane_<mode>.txt)")
    lf = lane_files()
    res["lane_files"] = lf
    stream = rotators.lane_stream()
    se = stream_errors(stream)
    res["stream_errors"] = se
    table([[m, f"{v['rel_max']:.2e}", f"{v['rel_rms']:.2e}", se[m]["max_lsb"], se[m]["rms_lsb"]]
           for m, v in lf["methods"].items()], None,
          ["lane", "relative error, max", "rms", "error in LSB (W = 16 operands), max", "rms"])
    print(f"lane files: {lf['lines']} lines ({lf['twiddle_lines']} twiddles with r > 0, {lf['tap_lines']} filter taps), "
          f"same inputs in every file: {lf['same_inputs']}; filter taps identical in every lane: {lf['taps_identical']}; "
          f"LSB errors over the {se['twiddles']} twiddles (r > 0) of {len(stream)} lane operations of an estimator run")
    if not (lf["same_inputs"] and lf["taps_identical"]):
        fails.append("lane files")

    if tool("iverilog"):
        print("\n== RTL lanes in Icarus Verilog")
        rl = rtl_lanes(build)
        res["rtl"] = rl
        for m, v in rl.items():
            print(f"  {m:8s} {v}")
            if not v.startswith("PASS"):
                fails.append(f"rtl lane {m}")
    else:
        print("\niverilog not found: RTL lanes not run")

    if a.synth and tool("yosys"):
        res["tools"]["yosys"] = subprocess.run(["yosys", "-V"], capture_output=True, text=True).stdout.strip()
        ws = [16] if a.quick else [8, 12, 16, 20, 24]
        print(f"\n== every lane alone, Yosys synth_xilinx -family xc7, W = {', '.join(map(str, ws))}")
        lanes = [synth_lane(v, w, build) for w in ws for v in VARIANTS]
        res["lanes"] = lanes
        table([[x["variant"], x["w"], x["LUT"], x["FF"], x["CARRY4"], x["MUXF7"] + x["MUXF8"], x["DSP48E1"], x["path_cells"]]
               for x in lanes], None, ["lane", "W", "LUT", "FF", "CARRY4", "MUXF7/8", "DSP", "cells on longest path"])
        for x in lanes:
            want = 4 if x["variant"] == "mult" else 0
            if x["DSP48E1"] != want and not (x["variant"] == "mult" and x["w"] > 22):
                fails.append(f"DSP count {x['variant']} W={x['w']}: {x['DSP48E1']}")
        if not a.quick:
            print("\n== CORDIC micro-rotations (W = 16)")
            res["cordic_sweep"] = [synth_lane("cordic", 16, build, {"NI": n}) for n in (4, 5, 6, 8, 10, 12, 14, 16)]
            table([[x["NI"], x["LUT"], x["FF"], x["CARRY4"], x["path_cells"]] for x in res["cordic_sweep"]], None,
                  ["NI", "LUT", "FF", "CARRY4", "cells on longest path"])
            print(f"\n== multiplier coefficient fraction bits, LUT multipliers (W = 16; {rotators.CB} bits: the mult_lut lane above)")
            res["mult_sweep"] = [synth_lane("mult_lut", 16, build, cb=cb) for cb in (4, 6, 8, 10, 12)]
            table([[x["cb"], x["LUT"], x["FF"], x["CARRY4"], x["path_cells"]] for x in res["mult_sweep"]], None,
                  ["coefficient bits", "LUT", "FF", "CARRY4", "cells on longest path"])
            print("\n== the whole estimator with each lane (scripts/yosys_synth.py)")
            tws = [8, 10, 12, 16, 24] if a.full else [16]
            tops = []
            for w in tws:
                for v, (_, par, nodsp) in VARIANTS.items():
                    mode = "mult" if v.startswith("mult") else v
                    r = ys.run(w, mode, build, nodsp)
                    tops.append({"variant": v, "w": w, **r["total"],
                                 "lane_LUT": r["modules"]["mbw_lane"][0]["LUT"], "lane_FF": r["modules"]["mbw_lane"][0]["FF"],
                                 "seconds": r["seconds"]})
            res["top"] = tops
            table([[x["variant"], x["w"], x["LUT"], x["lane_LUT"], x["FF"], x["CARRY4"], x["RAMB18E1"] + x["RAMB36E1"],
                    x["DSP48E1"]] for x in tops], None, ["lane", "W", "LUT", "of which the lane", "FF", "CARRY4", "BRAM", "DSP"])
    elif a.synth:
        print("\nyosys not found: synthesis not run")

    if a.activity and tool("yosys") and tool("iverilog") and (CELL_DIR / "cells_sim.v").exists():
        print(f"\n== net toggles per lane operation: {len(stream)} operations of an estimator run (ECoG-like, W = 16, "
              "three chunks: 96 twiddles per chunk, 256 FD taps and 256 window taps per segment)")
        acts = [activity(v, 16, build, stream) for v in VARIANTS]
        res["activity"] = {"ops": len(stream), "rows": acts,
                           "note": "zero-delay simulation of the Yosys-mapped netlist with Yosys's Xilinx cell models; "
                                   "bit changes of every net of the lane (outputs of LUT, CARRY4, MUXF, FF and DSP cells); "
                                   "no glitches; switching inside DSP slices is not counted"}
        table([[x["variant"], x["nets"], x["net_bits"], x["toggles"], x["toggles_per_op"]] for x in acts], None,
              ["lane", "nets", "net bits", "toggles", "toggles per operation"])

    print()
    if fails:
        print("FAIL: " + "; ".join(fails))
    else:
        print("PASS: every lane is bit-exact with its model, the taps agree across lanes, the accuracy order holds"
              + ("; DSP use as expected" if a.synth and tool("yosys") else ""))
    out = a.json or (None if a.quick or not a.synth else str(ROOT / "results" / "lanes.json"))
    if out:
        res["tools"]["iverilog"] = subprocess.run(["iverilog", "-V"], capture_output=True, text=True).stdout.splitlines()[0] \
            if tool("iverilog") else None
        Path(out).write_text(json.dumps(res, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o)) + "\n")
        print(f"wrote {Path(out).relative_to(ROOT) if Path(out).is_relative_to(ROOT) else out}")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
