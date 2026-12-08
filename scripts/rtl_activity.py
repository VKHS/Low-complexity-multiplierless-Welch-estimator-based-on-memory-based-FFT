#!/usr/bin/env python3
"""Switching activity and a waveform trace of the RTL, measured in Icarus Verilog.

    python3 scripts/rtl_activity.py [--set w16_paper_hann_k4]

A monitor module (written to build/activity/mbw_activity.v) watches the registers and memory
ports of mbw_top through hierarchical references and counts, at every clock, the bits that
change (popcount of old xor new), per block and per controller phase.  The counts are a
switching-activity measure related to dynamic power; they are not a power measurement.  The
monitor also writes a clock-by-clock trace of the handshake, the phase, the lane and the
memory ports for the first clocks of the run (results/rtl_trace.csv).

Results: results/rtl_activity.json.
"""
from __future__ import annotations

import argparse
import csv
import json
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PHASES = ["LOAD", "FFT", "M1", "FD", "WIN"]

# block -> [(hierarchical name below the DUT, width expression)]
BLOCKS = {
    "banks M_1..M_4": [(f"bk_wd[{i}]", "2*W") for i in range(4)] + [(f"g_bank[{i}].u_bank.rdata", "2*W") for i in range(4)]
                      + [(f"bk_wa[{i}]", "4") for i in range(4)] + [(f"bk_ra[{i}]", "4") for i in range(4)],
    "butterfly": [(f"b_r[{i}]", "W") for i in range(4)] + [(f"b_i[{i}]", "W") for i in range(4)]
                 + [(f"y_r[{i}]", "W") for i in range(4)] + [(f"y_i[{i}]", "W") for i in range(4)]
                 + [(f"z_r[{i}]", "W") for i in range(4)] + [(f"z_i[{i}]", "W") for i in range(4)],
    "CCSSI lane": [("ln_vr", "W+2"), ("ln_vi", "W+2"), ("g_lane.u_lane.gr", "W+10"), ("g_lane.u_lane.gi", "W+10"),
                   ("g_lane.u_lane.pr", "W+25"), ("g_lane.u_lane.pi", "W+25"), ("la_r", "W+27"), ("la_i", "W+27")],
    "M_5, D and Y buffers": [("m5_wd", "2*W"), ("u_m5.rdata", "2*W"), ("db_wd", "2*W"), ("u_db.rdata", "2*W"),
                             ("yb_wd", "2*W"), ("u_yb.rdata", "2*W")],
    "FD shift register": [(f"sr_r[{i}]", "W") for i in range(8)] + [(f"sr_i[{i}]", "W") for i in range(8)],
    "window register": [(f"wr_r[{i}]", "W") for i in range(5)] + [(f"wr_i[{i}]", "W") for i in range(5)]
                       + [("yw_r", "W"), ("yw_i", "W")],
    "square, Save/Add": [("sq_r", "2*W"), ("sq_i", "2*W"), ("q_term", "2*W"), ("ac_wd", "2*W"), ("u_ac.rdata", "2*W"),
                         ("out_psd", "2*W")],
    "control": [("pc", "9"), ("st", "3"), ("f_bn", "5"), ("fd_n", "7"), ("w_k", "8"), ("seg", "15")],
}
TRACE = [("in_valid", "1"), ("in_ready", "1"), ("phase", "3"), ("lt_v0", "1"), ("bk_we", "4"), ("m5_we", "1"),
         ("db_we", "1"), ("yb_we", "1"), ("ac_we", "1"), ("out_valid", "1"), ("out_bin", "7")]


def monitor(trace_clocks: int, w: int) -> str:
    lines = ["`timescale 1ns / 1ps", "module mbw_activity;", f"    localparam W = {w};",
             "    integer cnt [0:%d];" % (len(BLOCKS) * 5 - 1), "    integer clk_in [0:4];", "    integer fd, i, ph, cyc;",
             "    // bits that are certainly 1 (X before a register is first written counts as no change)",
             "    function integer pop; input [127:0] v; integer k; begin pop = 0;",
             "        for (k = 0; k < 128; k = k + 1) pop = pop + ((v[k] === 1'b1) ? 1 : 0); end endfunction",
             "    initial begin for (i = 0; i < %d; i = i + 1) cnt[i] = 0; for (i = 0; i < 5; i = i + 1) clk_in[i] = 0;"
             % (len(BLOCKS) * 5), "        cyc = 0; fd = $fopen(\"%s\", \"w\");" % "TRACEFILE",
             "        $fwrite(fd, \"%s\\n\"); end" % ",".join(["clock"] + [n for n, _ in TRACE])]
    sigs = []
    for b, (name, members) in enumerate(BLOCKS.items()):
        for j, (s, w) in enumerate(members):
            reg = f"p_{b}_{j}"
            lines.append(f"    reg [{w}-1:0] {reg};")
            sigs.append((b, reg, f"tb_mbw_top.dut.{s}"))
    lines.append("    always @(posedge tb_mbw_top.clk) if (!tb_mbw_top.rst) begin")
    lines.append("        ph = tb_mbw_top.dut.st; clk_in[ph] = clk_in[ph] + 1;")
    for b, reg, s in sigs:
        lines.append(f"        cnt[{b}*5 + ph] = cnt[{b}*5 + ph] + pop({reg} ^ {s}); {reg} = {s};")
    fmt = ",".join(["%0d"] * (1 + len(TRACE)))
    args = ", ".join(["cyc"] + [f"tb_mbw_top.dut.{n}" for n, _ in TRACE])
    lines.append(f"        if (cyc < {trace_clocks}) $fwrite(fd, \"{fmt}\\n\", {args});")
    lines.append("        cyc = cyc + 1;")
    lines.append("    end")
    lines.append("    always @(tb_mbw_top.nseen) if (tb_mbw_top.nseen >= tb_mbw_top.nout && tb_mbw_top.nout > 0) begin")
    lines.append("        $display(\"ACT_CLOCKS %0d %0d %0d %0d %0d\", clk_in[0], clk_in[1], clk_in[2], clk_in[3], clk_in[4]);")
    lines.append("        for (i = 0; i < %d; i = i + 1) $display(\"ACT %%0d %%0d\", i, cnt[i]);" % (len(BLOCKS) * 5))
    lines.append("        $fclose(fd);")
    lines.append("    end")
    lines.append("endmodule")
    return "\n".join(lines) + "\n"


def measure(e: dict, name: str, lp: int, trace_clocks: int):
    build = ROOT / "build" / "activity" / f"lp{lp}"
    build.mkdir(parents=True, exist_ok=True)
    trace = build / "trace.csv"
    (build / "mbw_activity.v").write_text(monitor(trace_clocks, e["w"]).replace("TRACEFILE", trace.as_posix()))
    (build / "lp.v").write_text(f"module lp_override; defparam tb_mbw_top.dut.LP = {lp}; endmodule\n")
    exe = build / "tb"
    r = subprocess.run(["iverilog", "-g2005", "-I", "rtl", f"-Ptb_mbw_top.W={e['w']}", f"-Ptb_mbw_top.MODE={e['mode_id']}",
                        "-o", str(exe), "sim/tb_mbw_top.v", "rtl/mbw_top.v", "rtl/mbw_lane.v", "rtl/mbw_lane_mult.v",
                        "rtl/mbw_lane_cordic.v", "rtl/mbw_ram.v",
                        str(build / "mbw_activity.v"), str(build / "lp.v")], cwd=ROOT, capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(r.stderr[-3000:])
    r = subprocess.run(["vvp", "-n", str(exe), f"+VEC=vectors/{name}", f"+NIN={e['n_in']}", f"+NOUT={e['n_out']}",
                        f"+WIN={e['window_id']}", f"+LOG2K={e['log2k']}"], cwd=ROOT, capture_output=True, text=True)
    return r.stdout.splitlines(), trace


def parse(out, w):
    status = [ln for ln in out if ln.startswith(("PASS", "FAIL"))]
    clocks = [int(v) for v in [ln for ln in out if ln.startswith("ACT_CLOCKS")][0].split()[1:]]
    cnt = {}
    for ln in out:
        if ln.startswith("ACT "):
            _, i, v = ln.split()
            cnt[int(i)] = int(v)
    blocks = {}
    for b, (name, members) in enumerate(BLOCKS.items()):
        bits = sum(eval(wd.replace("W", str(w))) for _, wd in members)
        per = {PHASES[p]: cnt[b * 5 + p] for p in range(5)}
        blocks[name] = {"bits": bits, "toggles": per, "total": sum(per.values()),
                        "toggles_per_clock": {PHASES[p]: round(cnt[b * 5 + p] / clocks[p], 3) if clocks[p] else 0
                                              for p in range(5)}}
    return (status[-1] if status else "?"), clocks, blocks


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", default="w16_paper_hann_k4")
    ap.add_argument("--trace-clocks", type=int, default=4000)
    a = ap.parse_args()
    if shutil.which("iverilog") is None:
        print("iverilog not found")
        return 2
    man = json.loads((ROOT / "vectors" / "manifest.json").read_text())["sets"]
    e = man[a.set]
    w = e["w"]
    runs = {}
    for lp in (1, 0):
        out, trace = measure(e, a.set, lp, a.trace_clocks)
        runs[lp] = parse(out, w) + (trace,)
    status, clocks, blocks, trace = runs[1]
    status0, _, blocks0, _ = runs[0]
    for name in blocks:
        blocks[name]["total_without_lp"] = blocks0[name]["total"]
    chunks = e["n_in"] // 64
    res = {"set": a.set, "w": w, "mode": e["mode"], "window": e["window"], "status": status,
           "status_without_lp": status0, "clocks_per_phase": dict(zip(PHASES, clocks)), "chunks": chunks,
           "blocks": blocks, "total": sum(v["total"] for v in blocks.values()),
           "total_without_lp": sum(v["total_without_lp"] for v in blocks.values()),
           "tool": subprocess.run(["iverilog", "-V"], capture_output=True, text=True).stdout.splitlines()[0],
           "note": "bit changes of the listed registers and memory ports, counted at every clock in Icarus Verilog; "
                   "LP = 1: read enables, lane clock enables, operand isolation; LP = 0: free-running"}
    (ROOT / "results" / "rtl_activity.json").write_text(json.dumps(res, indent=1) + "\n")
    shutil.copy(trace, ROOT / "results" / "rtl_trace.csv")
    tot = res["total"]
    print(status, "|", status0)
    for name, v in blocks.items():
        print(f"{name:22s} {v['bits']:5d} bits  {v['total']:9d} toggles ({100 * v['total'] / tot:5.1f} %)   "
              f"without LP {v['total_without_lp']:9d}")
    print(f"total {tot} with LP, {res['total_without_lp']} without ({100 * (1 - tot / res['total_without_lp']):.1f} % fewer)")
    with open(ROOT / "results" / "rtl_trace.csv") as f:
        print(f"trace: {sum(1 for _ in csv.reader(f)) - 1} clocks")
    return 0


if __name__ == "__main__":
    sys.exit(main())
