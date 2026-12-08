#!/usr/bin/env python3
"""Fault injection: can the golden vectors find a wrong RTL?

    python3 scripts/mutation_test.py

Each mutant changes one thing in a copy of rtl/ (a rounding rule, a sign, an index, a constant,
a clock); it is simulated in Icarus Verilog against four vector sets and must fail at least
one of them.  One mutant is equivalent by design (another bank address map that is still a
bijection within each bank) and must pass every set: the vectors check behaviour, not the
choice of addresses.  Results: results/mutations.json.
"""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))

SETS = ["w16_paper_hann_k4", "w10_fine_blackman_k2", "w14_paper_hann_k2_gaps", "w12_paper_rect_k1"]


def _rom_line(mode_bit: int, idx: int, value: int) -> str:
    from mbwelch import ccssi, emit
    bits = emit._pack(ccssi.term_fields(value, ccssi.T_N, ccssi.SH_N), 4)
    return f"{{1'b{mode_bit}, 5'd{idx}}}: mbw_nrom = 24'b{bits};"


def mutants():
    from mbwelch import ccssi
    n7 = ccssi.constant_set("paper").N[7]
    old_rom = _rom_line(0, 7, n7)
    new_rom = _rom_line(0, 7, n7 + 4)
    return [
        ("SS rounding: truncation instead of von Neumann", "mbw_top.v",
         "vnh = {v[W:2], v[1] | v[0]};", "vnh = {v[W:2], v[1]};", True),
        ("bank map: digit sum without n2", "mbw_top.v",
         "bank_of = i[1:0] + i[3:2] + i[5:4];", "bank_of = i[1:0] + i[3:2];", True),
        ("M1: wrong digit reversal", "mbw_top.v",
         "digrev = {k[1:0], k[3:2], k[5:4]};", "digrev = {k[3:2], k[1:0], k[5:4]};", True),
        ("BF2-2: sign of the trivial -j", "mbw_top.v",
         "wire signed [W+1:0] t23r = b_r[2] + b_i[3]", "wire signed [W+1:0] t23r = b_r[2] - b_i[3]", True),
        ("twiddles: direction reversed", "mbw_top.v",
         "twctl = big ? {e[5:4] + 2'd1, 4'd0 - e[3:0], 1'b1} : {e[5:4], e[3:0], 1'b0};",
         "twctl = big ? {e[5:4] + 2'd1, 4'd0 - e[3:0], 1'b0} : {e[5:4], e[3:0], 1'b1};", True),
        (f"CCSSI: paper normaliser N_7 = {n7 + 4} instead of {n7}", "mbw_consts.vh", old_rom, new_rom, True),
        ("lane: (-j) of the trivial rotation as (+j)", "mbw_lane.v",
         "2'd1:    begin ur =  xi; ui = -xr; end", "2'd1:    begin ur = -xi; ui =  xr; end", True),
        ("FD filter: taps c1 and c2 swapped", "mbw_top.v",
         "ln_ix = 5'd9 + {3'b000, fd_d};", "ln_ix = 5'd9 + {3'b000, fd_d[0], fd_d[1]};", True),
        ("FD filter: +j instead of -j", "mbw_top.v",
         "fo_r <= sat_w(lr_i); fo_i <= sat_w(-lr_r);", "fo_r <= sat_w(-lr_i); fo_i <= sat_w(lr_r);", True),
        ("FD filter: shift register filled with seven words", "mbw_top.v",
         "wire       fd_rd  = (st == S_FD) && ((pc <= 9'd7)", "wire       fd_rd  = (st == S_FD) && ((pc <= 9'd6)", True),
        ("window: register reads one word late", "mbw_top.v",
         "(w_k[6:0] + 7'd3)", "(w_k[6:0] + 7'd4)", True),
        ("Save/Add: rounding constant dropped", "mbw_top.v",
         "((p_sum + ({{2*W{1'b0}}, 1'b1} << (cfg_log2k - 4'd1))) >> cfg_log2k)", "(p_sum >> cfg_log2k)", True),
        ("Save/Add: first segment of a group not cleared", "mbw_top.v",
         "wire [2*W-1:0] s_new  = (seg_first ? {2*W{1'b0}} : ac_rd) + q_term;",
         "wire [2*W-1:0] s_new  = ac_rd + q_term;", True),
        ("M_5 never updated", "mbw_top.v", "m5_we = m_v2;", "m5_we = 1'b0;", True),
        ("FD phase one clock longer (values unchanged, every output one clock late)", "mbw_top.v",
         "S_FD: begin", "S_FD: begin /* mutant */", None),
        ("bank address map transposed (still a bijection: equivalent)", "mbw_top.v",
         "addr_of = {i[5:4], i[3:2]};", "addr_of = {i[3:2], i[5:4]};", False),
    ]


def apply(src_dir: Path, dst: Path, fname: str, old: str, new: str) -> None:
    if dst.exists():
        shutil.rmtree(dst)
    shutil.copytree(src_dir, dst)
    p = dst / fname
    s = p.read_text()
    if old not in s:
        raise RuntimeError(f"pattern not found in {fname}: {old}")
    p.write_text(s.replace(old, new, 1))


def main() -> int:
    if shutil.which("iverilog") is None:
        print("iverilog not found")
        return 2
    man = json.loads((ROOT / "vectors" / "manifest.json").read_text())["sets"]
    build = ROOT / "build" / "mutants"
    build.mkdir(parents=True, exist_ok=True)
    rows, bad = [], 0
    for i, (desc, fname, old, new, should_fail) in enumerate(mutants()):
        d = build / f"m{i:02d}"
        if should_fail is None:          # the clock mutant: the FD phase ends at 268 instead of 267
            apply(ROOT / "rtl", d, fname, "S_FD: begin", "S_FD: begin")
            p = d / fname
            s = p.read_text()
            s = s.replace("if (pc == 9'd267) begin pc <= 9'd0; st <= S_WIN;", "if (pc == 9'd268) begin pc <= 9'd0; st <= S_WIN;", 1)
            p.write_text(s)
            should_fail = True
        else:
            apply(ROOT / "rtl", d, fname, old, new)
        results = {}
        for name in SETS:
            e = man[name]
            exe = d / f"tb_{name}"
            r = subprocess.run(["iverilog", "-g2005", "-I", str(d), f"-Ptb_mbw_top.W={e['w']}",
                                f"-Ptb_mbw_top.MODE={e['mode_id']}", "-o", str(exe), str(ROOT / "sim" / "tb_mbw_top.v"),
                                str(d / "mbw_top.v"), str(d / "mbw_lane.v"), str(d / "mbw_lane_mult.v"),
                                str(d / "mbw_lane_cordic.v"), str(d / "mbw_ram.v")],
                               capture_output=True, text=True)
            if r.returncode:
                results[name] = "compile error"
                continue
            r = subprocess.run(["vvp", "-n", str(exe), f"+VEC={ROOT / 'vectors' / name}", f"+NIN={e['n_in']}",
                                f"+NOUT={e['n_out']}", f"+WIN={e['window_id']}", f"+LOG2K={e['log2k']}"],
                               capture_output=True, text=True, timeout=600)
            line = [ln for ln in r.stdout.splitlines() if ln.startswith(("PASS", "FAIL"))]
            results[name] = line[-1].split(":", 1)[-1].strip() if line and line[-1].startswith("FAIL") else \
                ("PASS" if line and line[-1].startswith("PASS") else "no verdict")
        failed = [n for n, v in results.items() if v != "PASS"]
        ok = bool(failed) if should_fail else not failed
        bad += 0 if ok else 1
        rows.append({"id": i, "mutation": desc, "file": fname, "expected": "fail" if should_fail else "pass",
                     "detected_by": failed, "results": results, "as_expected": ok})
        print(f"{'ok ' if ok else 'BAD'} m{i:02d} {desc:72s} failing sets: {len(failed)}/{len(SETS)}")
    (ROOT / "results" / "mutations.json").write_text(json.dumps({"sets": SETS, "mutants": rows}, indent=1) + "\n")
    print(f"\n{len(rows) - bad} of {len(rows)} mutants behave as expected")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
