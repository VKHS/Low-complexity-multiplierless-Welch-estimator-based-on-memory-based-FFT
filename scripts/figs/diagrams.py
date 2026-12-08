"""Block diagrams: the estimator, the memory-based FFT, the CCSSI lane, the filters, the
schedule and the verification flow.  Every number in them (widths, clocks, taps, banks,
constants) is read from the models (``mbwelch``) or from the results files."""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

import numpy as np
from matplotlib.patches import Circle, Polygon, Rectangle

from mbwelch import ccssi, fft64, schedule

from . import style as S

ROOT = Path(__file__).resolve().parents[2]


# ------------------------------------------------------------------ primitives
def mem(ax, x, y, w, h, title, sub=None, fs=8.6):
    S.box(ax, x, y, w, h, "", fill=S.MEM_FILL, edge=S.MEM_EDGE, lw=1.1, radius=0.05)
    if not sub:
        S.label(ax, x + w / 2, y + h / 2, title, fs=fs, color=S.INK, bold=True)
        return
    n = sub.count("\n") + 1
    if n == 1:
        S.label(ax, x + w / 2, y + h / 2 + 0.14, title, fs=fs, color=S.INK, bold=True)
        S.label(ax, x + w / 2, y + h / 2 - 0.17, sub, fs=fs - 1.4, color=S.INK2)
        return
    line = 0.27 * (fs - 1.4) / 7.2
    tot = 0.3 + n * line
    top = y + h / 2 + tot / 2
    S.label(ax, x + w / 2, top - 0.15, title, fs=fs, color=S.INK, bold=True)
    S.label(ax, x + w / 2, top - 0.3 - n * line / 2 - 0.02, sub, fs=fs - 1.4, color=S.INK2)


def blk(ax, x, y, w, h, title, sub=None, fill=S.BF_FILL, edge=S.BF_EDGE, fs=8.6, sub_fs=None):
    S.box(ax, x, y, w, h, "", fill=fill, edge=edge, lw=1.2, radius=0.06)
    n = sub.count("\n") + 1 if sub else 0
    line = 0.27 * (sub_fs or fs - 1.4) / 7.2               # height of one sub line
    tot = 0.3 + n * line
    top = y + h / 2 + tot / 2
    S.label(ax, x + w / 2, top - 0.15, title, fs=fs, color=S.INK, bold=True)
    if sub:
        S.label(ax, x + w / 2, top - 0.3 - n * line / 2 - 0.02, sub, fs=sub_fs or fs - 1.4, color=S.INK2)


def wire(ax, pts, color=S.INK, lw=1.1, ls="-", arrow=True, ms=8):
    S.path(ax, pts, color=color, lw=lw, ls=ls, arrow_end=arrow, ms=ms)


def tag(ax, x, y, s, fs=7.2, color=S.INK2, ha="center", **kw):
    S.label(ax, x, y, s, fs=fs, color=color, ha=ha, **kw)


def sr_cells(ax, x0, y, n, cell, h, fill=S.MEM_FILL, edge=S.MEM_EDGE, labels=None, fs=6.8):
    for i in range(n):
        S.box(ax, x0 + i * cell, y - h / 2, cell, h, "", fill=fill, edge=edge, lw=0.8, radius=0.0, style="rect")
        if labels:
            S.label(ax, x0 + (i + 0.5) * cell, y, labels[i], fs=fs, color=S.INK)
    return x0 + n * cell


def vmux(ax, x, y, w=0.36, h=1.2, text=None):
    ax.add_patch(Polygon([(x - w / 2, y - h / 2), (x - w / 2, y + h / 2), (x + w / 2, y + h / 2 - 0.16),
                          (x + w / 2, y - h / 2 + 0.16)], closed=True, facecolor=S.CTL_FILL,
                         edgecolor=S.CTL_EDGE, lw=1.0, zorder=4))
    if text:
        S.label(ax, x, y, text, fs=6.6, color=S.INK2, rotation=90)


def adder(ax, x, y, r=0.17, text="+", fill=S.BF_FILL, edge=S.BF_EDGE):
    ax.add_patch(Circle((x, y), r, facecolor=fill, edgecolor=edge, lw=1.1, zorder=4))
    S.label(ax, x, y, text, fs=9, color=edge, bold=True)


def title(ax, x, y, s, sub=None):
    S.label(ax, x, y, s, fs=11, color=S.INK, bold=True, ha="left")
    if sub:
        S.label(ax, x, y - 0.36, sub, fs=8.4, color=S.INK2, ha="left")


# ------------------------------------------------------------------ 1. the estimator
def system_overview(out) -> None:
    fig, ax = S.canvas(20.0, 9.6, scale=0.62)
    W = "W"
    title(ax, 0.2, 9.3, "One shared CCSSI lane does every multiplication of the Welch estimator",
          "128-point PSD, 50 % overlap, from 64-sample chunks: memory-based radix-2\u00b2 FFT, half-bin merge, "
          "frequency-domain window, square, Save/Add (no multiplier, no DSP slice)")

    # ---------------------------------------------------------------- controller
    S.box(ax, 0.2, 7.75, 19.6, 0.72, "", fill=S.CTL_FILL, edge=S.CTL_EDGE, lw=1.0, radius=0.06)
    S.label(ax, 0.4, 8.11, "Controller", fs=8.6, bold=True, ha="left", color=S.INK)
    ph = schedule.phases("hann")
    x, span = 2.0, 13.6
    tot = sum(n for _, n in ph)
    cols = {"LOAD": "#ffffff", "FFT": S.BF_FILL, "M1": S.MEM_FILL, "FD": S.MR_FILL, "WIN": S.HL_FILL}
    for name, n in ph:
        w = span * n / tot
        S.box(ax, x, 7.86, w - 0.05, 0.5, f"{name}  {n}", fill=cols[name], edge=S.CTL_EDGE, fs=7.6, lw=0.8,
              radius=0.03)
        x += w
    S.label(ax, 19.65, 8.25, f"{schedule.chunk_clocks('hann')} clocks per chunk", fs=7.8, ha="right", color=S.INK)
    S.label(ax, 19.65, 7.97, f"({schedule.chunk_clocks('blackman')} with the Blackman window)", fs=7.2, ha="right")

    Y = 5.35
    # ---------------------------------------------------------------- input and banks
    S.label(ax, 0.25, Y + 0.32, "x(n)", fs=9, bold=True, ha="left", color=S.INK)
    tag(ax, 0.25, Y - 0.3, f"{W} bit", ha="left")
    wire(ax, [(0.25, Y), (1.05, Y)])
    blk(ax, 1.05, Y - 0.7, 1.55, 1.4, "input", "commutator", fill=S.IO_FILL, edge=S.INK2)
    bx, bw, bh = 3.15, 1.42, 0.62
    ys = [Y + 1.05, Y + 0.33, Y - 0.39, Y - 1.11]
    for i, yy in enumerate(ys):
        mem(ax, bx, yy - bh / 2, bw, bh, f"M_{i + 1}", "16 \u00d7 2W bit", fs=8.2)
        wire(ax, [(2.6, Y), (2.9, Y), (2.9, yy), (bx, yy)], lw=0.9, ms=6)
    tag(ax, 1.5, Y - 1.05, "bank = n\u2080+n\u2081+n\u2082 mod 4", fs=7.0)
    tag(ax, 1.5, Y - 1.3, "address = 4n\u2082 + n\u2081", fs=7.0)
    # barrel shifter
    blk(ax, 4.85, Y - 1.45, 0.75, 2.9, "", fill=S.CTL_FILL, edge=S.CTL_EDGE)
    S.label(ax, 5.225, Y, "barrel shifter", fs=8, rotation=90, bold=True, color=S.INK)
    for yy in ys:
        wire(ax, [(bx + bw, yy), (4.85, yy)], lw=0.9, ms=6)
    # butterfly
    blk(ax, 6.05, Y - 1.45, 2.55, 2.9, "", fill=S.BF_FILL, edge=S.BF_EDGE)
    S.label(ax, 7.32, Y + 1.18, "radix-2\u00b2 butterfly", fs=8.6, bold=True, color=S.INK)
    for yy in ys:
        wire(ax, [(5.6, yy), (6.05, yy)], lw=0.9, ms=6)
    S.box(ax, 6.2, Y - 0.95, 0.85, 1.75, "SS\n\u00f72\nBF2-1", fill=S.HL_FILL, edge=S.HL_EDGE, fs=7.4, lw=0.9)
    S.box(ax, 7.2, Y - 0.15, 0.45, 0.45, "\u2212j", fill="#ffffff", edge=S.BF_EDGE, fs=8, lw=0.9)
    S.box(ax, 7.75, Y - 0.95, 0.75, 1.75, "SS\n\u00f72\nBF2-2", fill=S.HL_FILL, edge=S.HL_EDGE, fs=7.4, lw=0.9)
    tag(ax, 7.32, Y - 1.22, "von Neumann \u00f72")
    # ---------------------------------------------------------------- the lane
    lx, lw_, ly0, lh = 10.3, 4.6, Y - 2.15, 4.0
    S.box(ax, lx, ly0, lw_, lh, "", fill=S.MR_FILL, edge=S.MR_EDGE, lw=1.6, radius=0.08)
    S.label(ax, lx + lw_ / 2, ly0 + lh - 0.28, "CCSSI processing element (one lane)", fs=8.8, bold=True, color=S.INK)
    steps = [("(\u2212j)^q", "swap / negate"), ("a_r u,  b_r u", "4 branches"),
             ("\u00d7 N_idx", "4 shift-add terms"), ("exact product", f"{W}+25 bits")]
    for i, (a, b) in enumerate(steps):
        yy = ly0 + lh - 0.85 - i * 0.72
        S.box(ax, lx + 0.25, yy - 0.27, lw_ - 0.5, 0.54, "", fill="#ffffff", edge=S.MR_EDGE, lw=0.8, radius=0.04)
        S.label(ax, lx + 0.4, yy, a, fs=8, bold=True, ha="left", color=S.INK)
        S.label(ax, lx + lw_ - 0.4, yy, b, fs=7.2, color=S.INK2, ha="right")
        if i:
            wire(ax, [(lx + lw_ / 2, yy + 0.45), (lx + lw_ / 2, yy + 0.27)], lw=0.8, ms=5)
    tag(ax, lx + lw_ / 2, ly0 + 0.42, "term ROMs: a_r, b_r (r = 0..8),", fs=7)
    tag(ax, lx + lw_ / 2, ly0 + 0.18, "25 normalisers and filter taps", fs=7)
    # CCSSI selector
    vmux(ax, 9.55, Y, h=2.6)
    S.label(ax, 9.55, Y - 1.62, "CCSSI\nselector", fs=7.2, color=S.INK2)
    wire(ax, [(8.6, Y + 0.4), (9.37, Y + 0.4)], lw=1.0, ms=6)
    tag(ax, 9.0, Y + 0.62, "y\u2081 y\u2082 y\u2083", fs=7.0)
    wire(ax, [(9.73, Y), (lx, Y)], lw=1.2)
    # rounding unit
    blk(ax, 15.4, Y - 0.65, 1.95, 1.3, "acc + round", "saturate to W", fill=S.HL_FILL, edge=S.HL_EDGE, fs=8)
    wire(ax, [(lx + lw_, Y), (15.4, Y)], lw=1.2)
    # write back to banks
    wire(ax, [(17.35, Y + 0.3), (17.7, Y + 0.3), (17.7, Y + 1.95), (3.8, Y + 1.95), (3.8, ys[0] + bh / 2)],
         color=S.BF_EDGE, lw=1.1)
    tag(ax, 11.0, Y + 2.12, "twiddled words written back in place (CH-1, CH-2); CH-3 writes the butterfly outputs",
        color=S.BF_EDGE)
    wire(ax, [(8.6, Y + 0.95), (8.9, Y + 0.95), (8.9, Y + 1.95)], color=S.BF_EDGE, lw=1.0, arrow=False)

    # ---------------------------------------------------------------- merge path (lower row)
    Y2 = 1.55
    mem(ax, 0.6, Y2 - 0.45, 1.9, 0.9, "M_5", "previous chunk X\u2081", fs=8.4)
    blk(ax, 3.0, Y2 - 0.75, 1.95, 1.5, "BF selector", "E = (X\u2081+X\u2082)/2\nD = (X\u2081\u2212X\u2082)/2",
        fill=S.BF_FILL, edge=S.BF_EDGE, fs=8, sub_fs=7.2)
    wire(ax, [(2.5, Y2), (3.0, Y2)], lw=1.0)
    wire(ax, [(3.83, ys[-1] - bh / 2), (3.83, Y2 + 1.5), (3.98, Y2 + 1.5), (3.98, Y2 + 0.75)], lw=1.0, ms=6)
    tag(ax, 3.68, Y2 + 1.62, "X\u2082(k), digit-reversed address", ha="right")
    wire(ax, [(3.5, Y2 - 0.75), (3.5, Y2 - 1.15), (1.55, Y2 - 1.15), (1.55, Y2 - 0.45)], lw=0.9, ms=6)
    tag(ax, 2.55, Y2 - 1.32, "M_5 \u2190 X\u2082 (next segment)")
    # D buffer and FD filter
    mem(ax, 5.4, Y2 - 0.45, 1.45, 0.9, "D buffer", "64 words", fs=8.2)
    wire(ax, [(4.95, Y2), (5.4, Y2)], lw=1.0)
    S.box(ax, 7.25, Y2 - 0.95, 3.4, 1.9, "", fill="#fff8f3", edge=S.MR_EDGE, lw=1.1, radius=0.06)
    S.label(ax, 8.95, Y2 + 0.62, "FD (approximate) filter", fs=8.4, bold=True, color=S.INK)
    sr_cells(ax, 7.63, Y2 + 0.15, 8, 0.33, 0.36, labels=["-3", "-2", "-1", "0", "1", "2", "3", "4"], fs=6.4)
    tag(ax, 8.95, Y2 - 0.3, "D(n\u2212p) \u2212 D(n+1+p), tap c_p")
    tag(ax, 8.95, Y2 - 0.62, "4 clocks per odd bin, then \u2212j")
    wire(ax, [(6.85, Y2), (7.25, Y2)], lw=1.0)
    # Y buffer
    mem(ax, 11.2, Y2 - 0.45, 1.55, 0.9, "Y buffer", "E even, O odd", fs=8.2)
    wire(ax, [(4.6, Y2 - 0.75), (4.6, Y2 - 1.12), (11.97, Y2 - 1.12), (11.97, Y2 - 0.45)], lw=0.9, ms=6)
    tag(ax, 8.95, Y2 - 1.29, "E(k) \u2192 Y(2k)")
    wire(ax, [(10.65, Y2), (11.2, Y2)], lw=1.0)
    tag(ax, 10.92, Y2 + 0.18, "O(n)")
    # window filter
    S.box(ax, 13.2, Y2 - 0.95, 2.6, 1.9, "", fill="#f7f5fe", edge=S.HL_EDGE, lw=1.1, radius=0.06)
    S.label(ax, 14.5, Y2 + 0.62, "window filter", fs=8.4, bold=True, color=S.INK)
    sr_cells(ax, 13.67, Y2 + 0.15, 5, 0.33, 0.36, labels=["-2", "-1", "0", "1", "2"], fs=6.4)
    tag(ax, 14.5, Y2 - 0.3, "taps h\u2080, h\u2081, h\u2082")
    tag(ax, 14.5, Y2 - 0.62, "2 or 3 clocks per bin")
    wire(ax, [(12.75, Y2), (13.2, Y2)], lw=1.0)
    # square and Save/Add
    blk(ax, 16.2, Y2 - 0.6, 1.3, 1.2, "square", "re\u00b2 + im\u00b2", fill=S.BF_FILL, edge=S.BF_EDGE, fs=8)
    wire(ax, [(15.8, Y2), (16.2, Y2)], lw=1.0)
    blk(ax, 17.9, Y2 - 0.8, 1.9, 1.6, "Save/Add", "+ round(P/K)\n128 \u00d7 2W bit", fill=S.MEM_FILL,
        edge=S.MEM_EDGE, fs=8, sub_fs=7.2)
    wire(ax, [(17.5, Y2), (17.9, Y2)], lw=1.0)
    wire(ax, [(18.85, Y2 - 0.8), (18.85, Y2 - 1.2)], lw=1.2)
    S.label(ax, 19.75, Y2 - 1.38, "PSD(k): 2W bit, k = 0..127", fs=8.2, bold=True, color=S.INK, ha="right")
    # lane links of the filters (dashed: the lane is shared in time)
    wire(ax, [(8.95, Y2 + 0.95), (8.95, 2.85), (11.6, 2.85), (11.6, ly0)], color=S.MR_EDGE, lw=1.0, ls=(0, (3, 2)))
    wire(ax, [(14.5, Y2 + 0.95), (14.5, 2.85), (13.6, 2.85), (13.6, ly0)], color=S.MR_EDGE, lw=1.0, ls=(0, (3, 2)))
    tag(ax, 12.6, 2.68, "lane shared in time", color=S.MR_EDGE)
    tag(ax, 10.2, 2.68, "FD taps", color=S.MR_EDGE)
    tag(ax, 15.3, 2.68, "window taps", color=S.MR_EDGE)
    S.save(fig, out)


# ------------------------------------------------------------------ 2. memory-based FFT
# Pipeline of one butterfly in rtl/mbw_top.v (clock offsets after the read is issued):
# f_iss (read) -> f1_v (BF2-1) -> f2_v (-j, BF2-2) -> f_ls one-hot: y1, y2, y3 enter the lane on
# three clocks -> lane stage 1 (en1) -> stage 2 (en2) -> lt_v2: round, saturate into z -> f_wv: write.
FFT_PIPE = [("read 4 banks", 0, 1), ("BF2-1, \u00f72", 1, 1), ("\u2212j, BF2-2, \u00f72", 2, 1),
            ("lane: rotate (a + jsb)", 3, 3), ("lane: \u00d7 N", 4, 3), ("round, saturate", 5, 3),
            ("write 4 banks", 8, 1)]


def fft_banks(out) -> None:
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(13.0, 7.9))
    bank_cols = [S.S1, S.S2, S.S3, S.S4]
    tints = ["#dcebfc", "#fde5d8", "#d4f3ec", "#ece8fc"]
    sub_digits = str.maketrans("0123456789", "\u2080\u2081\u2082\u2083\u2084\u2085\u2086\u2087\u2088\u2089")
    W64 = "W" + "64".translate(sub_digits)

    # ---------------- (a) index map
    ax = fig.add_axes([0.03, 0.58, 0.44, 0.33])
    ax.set_xlim(-1.3, 16.1)
    ax.set_ylim(-1.15, 4.1)
    ax.axis("off")
    for i in range(64):
        b, a = int(fft64.bank(i)), int(fft64.address(i))
        ax.add_patch(Rectangle((a, 3 - b), 0.94, 0.94, facecolor=tints[b], edgecolor=bank_cols[b], lw=0.8))
        ax.text(a + 0.47, 3 - b + 0.47, str(i), ha="center", va="center", fontsize=7.6, color=S.INK)
    for b in range(4):
        ax.text(-0.2, 3 - b + 0.47, f"M_{b + 1}", ha="right", va="center", fontsize=8.6, color=bank_cols[b],
                fontweight="bold")
    for a in range(0, 16):
        ax.text(a + 0.47, -0.12, str(a), ha="center", va="top", fontsize=7.2, color=S.INK2)
    ax.text(8.0, -0.78, "address 4n\u2082 + n\u2081 within the bank", ha="center", va="top", fontsize=8,
            color=S.INK2)
    S.panel_label(ax, "a", x=-0.02, y=1.09)
    ax.text(0.03, 1.09, "Sample i = 16n\u2082 + 4n\u2081 + n\u2080 sits in bank (n\u2080 + n\u2081 + n\u2082) mod 4",
            transform=ax.transAxes, fontsize=9.5, va="center")

    # ---------------- (b) conflict-free operand sets
    ax = fig.add_axes([0.52, 0.55, 0.47, 0.39])
    ax.axis("off")
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 6.1)
    S.panel_label(ax, "b", x=-0.02, y=1.0)
    ax.text(0.03, 1.0, "Each butterfly reads one word from every bank, in all three passes",
            transform=ax.transAxes, fontsize=9.5, va="center")
    rows = fft64.schedule()
    y = 5.45
    for p, (name, rule) in enumerate([("CH-1", f"operands t + 16m;  y_q \u00d7 {W64}^(t\u00b7q)"),
                                      ("CH-2", f"operands 16u + v + 4m;  y_q \u00d7 {W64}^(4v\u00b7q)"),
                                      ("CH-3", "operands 16u + 4v + m, no twiddle")]):
        ax.text(0.0, y, name, fontsize=9, fontweight="bold", color=S.INK, va="center")
        ax.text(0.95, y, rule, fontsize=8, color=S.INK2, va="center")
        y -= 0.42
        for t in (1, 6, 11):
            r = rows[16 * p + t]
            ax.text(0.95, y, f"t = {t:2d}", fontsize=7.8, color=S.INK2, va="center")
            for m, (i, b) in enumerate(zip(r["indices"], r["banks"])):
                xx = 2.0 + m * 1.45
                ax.add_patch(Rectangle((xx - 0.05, y - 0.17), 1.3, 0.34, facecolor=tints[b], edgecolor=bank_cols[b],
                                       lw=0.8))
                ax.text(xx + 0.6, y, f"{i:2d} \u2192 M_{b + 1}", fontsize=7.6, va="center", ha="center")
            ax.text(7.95, y, f"barrel shift {r['rotate']}", fontsize=7.6, color=S.INK2, va="center")
            y -= 0.37
        y -= 0.14

    # ---------------- (c) radix-2^2 butterfly
    ax = fig.add_axes([0.03, 0.05, 0.44, 0.42])
    ax.axis("off")
    ax.set_xlim(0, 10)
    ax.set_ylim(-0.25, 5.3)
    S.panel_label(ax, "c", x=-0.02, y=1.03)
    ax.text(0.03, 1.03, "Radix-2\u00b2 butterfly: two radix-2 stages, each halving, so the FFT returns X/64",
            transform=ax.transAxes, fontsize=9.5, va="center")
    ys = [4.3, 3.2, 2.1, 1.0]
    for yy, s_ in zip(ys, ["a\u2080", "a\u2081", "a\u2082", "a\u2083"]):
        ax.text(0.45, yy, s_, fontsize=9.5, va="center", ha="right")
    x1, x2 = 0.6, 3.0
    for (i, j) in ((0, 2), (1, 3)):
        for yy in (ys[i], ys[j]):
            ax.plot([x1, x2], [yy, yy], color=S.INK2, lw=0.9)
        ax.plot([x1, x2], [ys[i], ys[j]], color=S.BF_EDGE, lw=1.0)
        ax.plot([x1, x2], [ys[j], ys[i]], color=S.BF_EDGE, lw=1.0)
    S.box(ax, 3.05, 0.6, 0.85, 4.1, "\u00f72", fill=S.HL_FILL, edge=S.HL_EDGE, fs=9, lw=0.9)
    ax.text(1.8, 4.85, "BF2-1", fontsize=8.8, fontweight="bold", ha="center", color=S.BF_EDGE)
    x3, x4 = 4.75, 7.15
    for yy in ys:
        ax.plot([3.9, x3], [yy, yy], color=S.INK2, lw=0.9)
    S.box(ax, 4.05, ys[3] - 0.22, 0.55, 0.44, "\u2212j", fill="#ffffff", edge=S.BF_EDGE, fs=8.6, lw=0.9)
    for (i, j) in ((0, 1), (2, 3)):
        for yy in (ys[i], ys[j]):
            ax.plot([x3, x4], [yy, yy], color=S.INK2, lw=0.9)
        ax.plot([x3, x4], [ys[i], ys[j]], color=S.BF_EDGE, lw=1.0)
        ax.plot([x3, x4], [ys[j], ys[i]], color=S.BF_EDGE, lw=1.0)
    S.box(ax, 7.2, 0.6, 0.85, 4.1, "\u00f72", fill=S.HL_FILL, edge=S.HL_EDGE, fs=9, lw=0.9)
    ax.text(5.95, 4.85, "BF2-2", fontsize=8.8, fontweight="bold", ha="center", color=S.BF_EDGE)
    for yy, s_ in zip(ys, ["y\u2080", "y\u2082", "y\u2081", "y\u2083"]):
        ax.plot([8.05, 8.4], [yy, yy], color=S.INK2, lw=0.9)
        ax.text(8.5, yy, s_, fontsize=9.5, va="center")
    ax.text(9.0, 4.3, "\u2192 banks", fontsize=7.8, color=S.INK2, va="center")
    ax.text(9.0, 2.1, "\u2192 CCSSI\n   lane\n(CH-1, CH-2)", fontsize=7.8, color=S.MR_EDGE, va="center")
    ax.text(5.0, 0.05, "\u00f72 is the von Neumann half (v \u226b 1) | (v & 1): unbiased, one OR gate per word,"
            " and a half-sum of two W-bit words always fits W bits", fontsize=7.6, color=S.INK2, ha="center")

    # ---------------- (d) pass timing with one lane (offsets from rtl/mbw_top.v)
    ax = fig.add_axes([0.62, 0.07, 0.37, 0.37])
    S.panel_label(ax, "d", x=-0.35, y=1.115)
    ax.text(-0.3, 1.115, "One butterfly every 3 clocks keeps the lane busy in CH-1 and CH-2",
            transform=ax.transAxes, fontsize=9.5, va="center")
    nrow = len(FFT_PIPE)
    ax.set_ylim(-0.6, nrow - 0.4)
    ax.set_yticks(range(nrow))
    ax.set_yticklabels([r[0] for r in FFT_PIPE][::-1], fontsize=7.8)
    ax.set_xlim(-0.5, 24.5)
    ax.set_xticks(range(0, 25, 3))
    ax.set_xlabel("clock from the start of CH-1", fontsize=8.5)
    ax.grid(axis="y", lw=0)
    ax.grid(axis="x", lw=0.5, color="#e6e6e6")
    cols = [S.S1, S.S2, S.S3, S.S4, "#9c9c9c", S.S1]
    for n in range(6):
        c = cols[n]
        t0 = 3 * n
        for row, (nm, off, w) in enumerate(FFT_PIPE):
            x0 = t0 + off
            if x0 >= 24.5:
                continue
            ax.add_patch(Rectangle((x0, nrow - 1 - row - 0.32), min(w, 24.5 - x0) - 0.08, 0.64, facecolor=c,
                                   alpha=0.78, edgecolor="white", lw=0.6))
        ax.text(t0 + 0.42, nrow - 1 + 0.55, f"t={n}", fontsize=7, ha="center", color=c, va="bottom")
    ax.set_ylim(-0.6, nrow + 0.2)
    S.save(fig, out)


# ------------------------------------------------------------------ 3. the CCSSI lane
def lane(out) -> None:
    fig, ax = S.canvas(20.0, 8.6, scale=0.6)
    title(ax, 0.2, 8.25, "The CCSSI lane: a rotation by a Gaussian integer, then a radius normaliser, all by shift-and-add",
          "p = ((\u2212j)^q (a_r + j s b_r) v) \u00b7 N_idx, exact; the consumer rounds once (half up, E = 14) and saturates to W bits")
    Y = 4.0
    # stage brackets
    for x0, x1, txt in ((1.6, 9.1, "stage 1 (en1): quadrant and rotation"), (9.5, 14.5, "stage 2 (en2): normaliser")):
        ax.plot([x0, x0, x1, x1], [7.0, 7.12, 7.12, 7.0], color=S.CTL_EDGE, lw=0.9)
        S.label(ax, (x0 + x1) / 2, 7.33, txt, fs=7.6, color=S.INK2)
    # inputs
    S.label(ax, 0.3, Y + 0.72, "v_re", fs=8.6, bold=True, ha="left", color=S.INK)
    S.label(ax, 0.3, Y - 0.18, "v_im", fs=8.6, bold=True, ha="left", color=S.INK)
    wire(ax, [(0.3, Y + 0.45), (1.6, Y + 0.45)])
    wire(ax, [(0.3, Y - 0.45), (1.6, Y - 0.45)])
    tag(ax, 0.3, Y - 1.25, "W+2 bit, from the", ha="left")
    tag(ax, 0.3, Y - 1.5, "pre-adder", ha="left")
    blk(ax, 1.6, Y - 1.0, 1.7, 2.0, "(\u2212j)^q", "swap / negate\nq = 0..3", fill=S.IO_FILL, edge=S.INK2, fs=8.6)
    # four branches
    names = [("a_r \u00b7 u_re", 2.85), ("b_r \u00b7 u_im", 1.75), ("a_r \u00b7 u_im", -0.35), ("b_r \u00b7 u_re", -1.45)]
    for nm, dy in names:
        yy = Y + dy - 0.6
        S.box(ax, 3.9, yy - 0.42, 3.4, 0.84, "", fill=S.MR_FILL, edge=S.MR_EDGE, lw=1.0, radius=0.05)
        S.label(ax, 4.1, yy + 0.16, nm, fs=8.2, bold=True, ha="left", color=S.INK)
        S.label(ax, 4.1, yy - 0.18, "\u00b1(u \u226a s\u2081) \u00b1 (u \u226a s\u2082)", fs=7.4, color=S.INK2, ha="left")
        wire(ax, [(3.3, Y), (3.6, Y), (3.6, yy), (3.9, yy)], lw=0.8, ms=5)
    adder(ax, 8.0, Y + 1.7, text="\u00b1")
    adder(ax, 8.0, Y - 1.4, text="\u00b1")
    wire(ax, [(7.3, Y + 2.25), (7.75, Y + 2.25), (7.85, Y + 1.85)], lw=0.9, ms=6)
    wire(ax, [(7.3, Y + 1.15), (7.75, Y + 1.15), (7.85, Y + 1.55)], lw=0.9, ms=6)
    wire(ax, [(7.3, Y - 0.95), (7.75, Y - 0.95), (7.85, Y - 1.25)], lw=0.9, ms=6)
    wire(ax, [(7.3, Y - 2.05), (7.75, Y - 2.05), (7.85, Y - 1.55)], lw=0.9, ms=6)
    # formulas in the free middle band
    S.label(ax, 7.6, Y + 0.32, "g_re = a\u00b7u_re \u2212 s\u00b7b\u00b7u_im", fs=7.6, color=S.INK, ha="left")
    S.label(ax, 7.6, Y - 0.05, "g_im = a\u00b7u_im + s\u00b7b\u00b7u_re", fs=7.6, color=S.INK, ha="left")
    S.label(ax, 7.6, Y - 0.42, "s = \u22121 rotates by \u2212\u03b8, s = +1 by +\u03b8", fs=7.0, color=S.INK2, ha="left")
    # stage-1 registers, normaliser, stage-2 registers
    for k, (yy, nm) in enumerate([(Y + 1.7, "g_re"), (Y - 1.4, "g_im")]):
        S.box(ax, 8.55, yy - 0.5, 0.5, 1.0, "", fill=S.IO_FILL, edge=S.INK2, lw=0.9, radius=0.03)
        S.label(ax, 8.8, yy, "reg", fs=7.2, rotation=90, color=S.INK2)
        wire(ax, [(8.17, yy), (8.55, yy)], lw=0.9, ms=6)
        S.box(ax, 9.5, yy - 0.75, 4.1, 1.5, "", fill=S.MR_FILL, edge=S.MR_EDGE, lw=1.0, radius=0.05)
        S.label(ax, 9.7, yy + 0.45, f"N_idx \u00b7 {nm}", fs=8.2, bold=True, ha="left", color=S.INK)
        S.label(ax, 9.7, yy + 0.08, "\u00b1(g \u226a e\u2081) \u00b1 (g \u226a e\u2082)", fs=7.4, color=S.INK2, ha="left")
        S.label(ax, 9.7, yy - 0.28, "\u00b1(g \u226a e\u2083) \u00b1 (g \u226a e\u2084)", fs=7.4, color=S.INK2, ha="left")
        wire(ax, [(9.05, yy), (9.5, yy)], lw=0.9, ms=6)
        S.box(ax, 13.9, yy - 0.5, 0.5, 1.0, "", fill=S.IO_FILL, edge=S.INK2, lw=0.9, radius=0.03)
        S.label(ax, 14.15, yy, "reg", fs=7.2, rotation=90, color=S.INK2)
        wire(ax, [(13.6, yy), (13.9, yy)], lw=0.9, ms=6)
        wire(ax, [(14.4, yy), (14.95, yy)], lw=1.0)
        S.label(ax, 15.05, yy, ["p_re", "p_im"][k], fs=8.6, bold=True, ha="left", color=S.INK)
    tag(ax, 15.05, Y + 1.25, "W+25 bit", ha="left")
    tag(ax, 15.05, Y - 1.85, "W+25 bit", ha="left")
    # ROMs
    S.box(ax, 3.9, 0.3, 3.4, 0.9, "Gaussian ROM (r): a_r, b_r\n2 terms each, shift 0..7", fill=S.CTL_FILL,
          edge=S.CTL_EDGE, fs=7.4, lw=0.9)
    S.box(ax, 9.5, 0.3, 4.1, 0.9, "normaliser ROM (idx): 25 constants\n4 terms each, shift 0..15", fill=S.CTL_FILL,
          edge=S.CTL_EDGE, fs=7.4, lw=0.9)
    # constant table
    cs_p, cs_f = ccssi.constant_set("paper"), ccssi.constant_set("fine")
    tx = 16.25
    S.label(ax, tx, 6.85, "r   angle     paper (Table 1)      fine", fs=7.2, bold=True, ha="left", family="monospace",
            color=S.INK)
    for r in range(9):
        (a, b), (c, d) = cs_p.G[r], cs_f.G[r]
        line = f"{r} {r * 180 / 32:6.3f}\u00b0 {a:>3d}+j{b:<2d} N={cs_p.N[r]:<5d} {c:>2d}+j{d:<2d} N={cs_f.N[r]}"
        S.label(ax, tx, 6.5 - r * 0.33, line, fs=7.0, ha="left", family="monospace", color=S.INK)
    S.label(ax, tx, 3.38, "N in units of 2\u207b\u00b9\u2074; idx 9..12 hold the FD taps c_p,", fs=7.0, ha="left")
    S.label(ax, tx, 3.08, "idx 13..24 the window taps h\u2080, h\u2081, h\u2082", fs=7.0, ha="left")
    worst_p = max(cs_p.rotation_error(r) for r in range(9))
    worst_f = max(cs_f.rotation_error(r) for r in range(9))
    S.label(ax, tx, 2.6, f"worst rotation error: paper {worst_p:.3f}, fine {worst_f:.4f}", fs=7.2, ha="left",
            color=S.INK, bold=True)
    S.label(ax, tx, 2.22, "W\u2086\u2084^e with e = 16Q + e\u2032: r = e\u2032, s = \u22121, q = Q if e\u2032 \u2264 8;", fs=7.0,
            ha="left")
    S.label(ax, tx, 1.92, "otherwise r = 16 \u2212 e\u2032, s = +1, q = Q + 1", fs=7.0, ha="left")
    S.save(fig, out)


# ------------------------------------------------------------------ 4. schedule and RTL trace
PHASE_COL = {"LOAD": "#d9d9d9", "FFT": S.S1, "M1": S.S3, "FD": S.S2, "WIN": S.S4}
PHASE_NAMES = ["LOAD", "FFT", "M1", "FD", "WIN"]


def _trace():
    rows = list(csv.DictReader(open(ROOT / "results" / "rtl_trace.csv")))

    def col(name):
        return np.array([int(r[name]) if r[name].isdigit() else 0 for r in rows])
    return col


def _bus(ax, t, v, y0, h=0.62, fs=7.0, color=S.INK, fill="#ffffff"):
    """Draw a bus as hexagonal cells, one per run of equal values; the value is printed inside."""
    sl = 0.25
    start = 0
    for i in range(1, len(v) + 1):
        if i == len(v) or v[i] != v[start]:
            a, b = t[start], t[i - 1] + 1
            pts = [(a, y0 + h / 2), (a + sl, y0 + h), (b - sl, y0 + h), (b, y0 + h / 2), (b - sl, y0), (a + sl, y0)]
            idle = v[start] == ""
            ax.add_patch(Polygon(pts, closed=True, facecolor="#f4f4f4" if idle else fill,
                                 edgecolor=S.NEUTRAL if idle else color, lw=0.9, hatch="////" if idle else None))
            if b - a >= 1.5 and not idle:
                ax.text((a + b) / 2, y0 + h / 2, str(v[start]), ha="center", va="center", fontsize=fs, color=color)
            start = i


def schedule_fig(out) -> None:
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(13.0, 10.2))
    gs = fig.add_gridspec(3, 1, height_ratios=[0.72, 1.15, 0.92], hspace=0.52)
    # ---------------- (a) phases of one chunk
    ax = fig.add_subplot(gs[0])
    S.panel_label(ax, "a", x=-0.01, y=1.04)
    ax.set_title(f"A chunk takes {schedule.chunk_clocks('hann')} clocks ({schedule.chunk_clocks('blackman')} with the "
                 "Blackman window); the lane is busy in FFT, FD and WIN", loc="left", fontsize=9.5, fontweight="normal")
    for row, win in enumerate(("blackman", "hann")):
        x = 0
        for name, n in schedule.phases(win):
            ax.add_patch(Rectangle((x, row - 0.3), n, 0.6, facecolor=PHASE_COL[name], alpha=0.9, edgecolor="white", lw=1))
            ax.text(x + n / 2, row, f"{name}\n{n}", ha="center", va="center", fontsize=7.6,
                    color="white" if name != "LOAD" else S.INK)
            x += n
        ax.text(x + 8, row, f"{x} clocks", va="center", fontsize=8, color=S.INK2)
    x = 0
    for b in schedule.chunk_budget("hann"):
        if b["lane_ops"]:
            ax.text(x + b["clocks"] / 2, 1.5, f"{b['lane_ops']} lane ops", ha="center", fontsize=7.4, color=S.MR_EDGE)
        x += b["clocks"]
    ax.set_yticks([0, 1])
    ax.set_yticklabels(["Blackman", "rect, Hann,\nHamming"], fontsize=8)
    ax.set_xlim(0, 1010)
    ax.set_ylim(-0.55, 1.8)
    ax.set_xlabel("clock within one chunk", fontsize=8.5)
    ax.grid(axis="y", lw=0)
    u = schedule.lane_utilisation("hann")
    ax.text(1005, -0.45, f"lane busy {100 * u['utilisation']:.1f} % of the clocks (Hann)", ha="right", fontsize=7.6,
            color=S.MR_EDGE)

    # ---------------- (b) the RTL trace, first 4000 clocks
    col = _trace()
    clk = col("clock")
    phase = col("phase")
    ax = fig.add_subplot(gs[1])
    S.panel_label(ax, "b", x=-0.01, y=1.04)
    ax.set_title("Icarus Verilog trace of mbw_top (W = 16, Hann, K = 4): five chunks, four segments, then the PSD",
                 loc="left", fontsize=9.5, fontweight="normal")
    sig = [("in_ready", col("in_ready"), S.INK2), ("lane busy", col("lt_v0"), S.MR_EDGE),
           ("bank writes", (col("bk_we") > 0).astype(int), S.S1), ("M_5 / D writes", col("m5_we") | col("db_we"), S.S3),
           ("Y buffer writes", col("yb_we"), S.S1), ("Save/Add writes", col("ac_we"), S.S4),
           ("out_valid", col("out_valid"), S.INK)]
    n = len(sig)
    start = 0
    for i in range(1, len(phase) + 1):
        if i == len(phase) or phase[i] != phase[start]:
            nm = PHASE_NAMES[phase[start]]
            ax.add_patch(Rectangle((clk[start], n + 0.15), clk[i - 1] - clk[start] + 1, 0.7, facecolor=PHASE_COL[nm],
                                   alpha=0.9, edgecolor="white", lw=0.5))
            if clk[i - 1] - clk[start] > 90:
                ax.text((clk[start] + clk[i - 1]) / 2, n + 0.5, nm, ha="center", va="center", fontsize=6.8,
                        color="white" if phase[start] else S.INK)
            start = i
    # chunk and segment captions above the phase band
    first = schedule.CHUNK_FIRST
    per = schedule.chunk_clocks("hann")
    edges = [0, first] + [first + per * k for k in range(1, 6)]
    caps = ["chunk 1", "chunk 2: segment 1", "chunk 3: segment 2", "chunk 4: segment 3", "chunk 5: segment 4 \u2192 PSD"]
    for k, cap in enumerate(caps):
        a, b = edges[k], min(edges[k + 1], clk[-1])
        ax.plot([a + 4, a + 4, b - 4, b - 4], [n + 1.0, n + 1.12, n + 1.12, n + 1.0], color=S.CTL_EDGE, lw=0.8)
        ax.text((a + b) / 2, n + 1.3, cap, ha="center", va="bottom", fontsize=7.2, color=S.INK2)
    for k, (nm, v, c) in enumerate(sig):
        y0 = n - 1 - k
        ax.fill_between(clk, y0 + 0.1, y0 + 0.1 + 0.66 * v, step="post", color=c, alpha=0.9, lw=0)
    ax.set_yticks([n - 1 - k + 0.43 for k in range(n)] + [n + 0.5])
    ax.set_yticklabels([nm for nm, _, _ in sig] + ["phase"], fontsize=7.8)
    ax.set_xlim(clk[0], clk[-1] + 1)
    ax.set_ylim(-0.1, n + 1.9)
    ax.set_xlabel("clock", fontsize=8.5)
    ax.grid(axis="y", lw=0)
    z0, z1 = 3160, 3198
    ax.add_patch(Rectangle((z0, -0.05), z1 - z0, n + 0.95, facecolor="none", edgecolor=S.INK, lw=0.9, ls=(0, (2, 1.5))))
    ax.text(z0 - 6, 0.45, "zoom in c", ha="right", va="center", fontsize=7.2, color=S.INK)

    # ---------------- (c) zoom: the first PSD words leave the Save/Add memory
    ax = fig.add_subplot(gs[2])
    S.panel_label(ax, "c", x=-0.01, y=1.04)
    c = schedule.win_clocks_per_bin("hann")
    ax.set_title(f"Zoom: in WIN of the fourth segment, bin k leaves at WIN clock 12 + c + c\u00b7k (c = {c}), "
                 "one PSD word every {c} clocks".replace("{c}", str(c)), loc="left", fontsize=9.5, fontweight="normal")
    m = (clk >= z0) & (clk < z1)
    t = clk[m]
    rows_ = [("clk", "clk", None), ("phase", "bus", np.array([PHASE_NAMES[p] for p in phase[m]])),
             ("lane busy", "bit", col("lt_v0")[m]), ("Save/Add write", "bit", col("ac_we")[m]),
             ("out_valid", "bit", col("out_valid")[m]), ("out_bin", "bus", None)]
    ov = col("out_valid")[m]
    seen = np.cumsum(ov) > 0                    # out_bin holds its reset value until the first valid word
    rows_[-1] = ("out_bin", "bus", np.array([str(b) if sn else "" for b, sn in zip(col("out_bin")[m], seen)]))
    nr = len(rows_)
    for k, (nm, kind, v) in enumerate(rows_):
        y0 = nr - 1 - k
        if kind == "clk":
            xs, ys = [], []
            for cc in range(z0, z1):
                xs += [cc, cc + 0.5, cc + 0.5, cc + 1]
                ys += [1, 1, 0, 0]
            ax.plot(xs, y0 + 0.12 + 0.6 * np.array(ys), color=S.INK2, lw=0.9)
        elif kind == "bus":
            if nm == "phase":
                _bus(ax, t, v, y0 + 0.1, fill="#f2effd", color=S.S4)
            else:
                _bus(ax, t, v, y0 + 0.1)
        else:
            ax.step(np.append(t, t[-1] + 1), y0 + 0.12 + 0.6 * np.append(v, v[-1]), where="post",
                    color=S.S1 if nm != "lane busy" else S.MR_EDGE, lw=1.3)
    first_out = int(t[np.argmax(col("out_valid")[m] > 0)])
    win_start = int(t[np.argmax(phase[m] == 4)])
    ax.annotate("", xy=(first_out, 1.45), xytext=(win_start, 1.45),
                arrowprops=dict(arrowstyle="<->", color=S.INK2, lw=0.8))
    ax.text((first_out + win_start) / 2, 1.53, f"{first_out - win_start} clocks from the start of WIN to bin 0",
            ha="center", va="bottom", fontsize=7.2, color=S.INK2)
    ax.set_yticks([nr - 1 - k + 0.42 for k in range(nr)])
    ax.set_yticklabels([nm for nm, _, _ in rows_], fontsize=7.8)
    ax.set_xlim(z0, z1)
    ax.set_ylim(-0.15, nr)
    ax.set_xlabel("clock", fontsize=8.5)
    ax.grid(axis="y", lw=0)
    ax.grid(axis="x", lw=0.4, color="#ececec")
    S.save(fig, out)


# ------------------------------------------------------------------ 5. verification
SIG_SHORT = {"ecog_like": "ECoG-like", "fnirs_like": "fNIRS-like", "white": "white", "tones": "tones", "pink": "pink",
             "iq": "complex tones", "stress": "full-scale steps", "ar2": "AR(2)"}
FLOW_COLS = [("rtl", "RTL\nLP=1"), ("lp0", "RTL\nLP=0"), ("hls", "HLS\nC-sim"), ("octave", "MATLAB\nOctave"),
             ("js", "page\nJS")]


def _ver(s: str, last: bool = False) -> str:
    import re
    v = re.findall(r"\d+\.\d+(?:\.\d+)?", s)
    return (v[-1] if last else v[0]) if v else s


def _status(flows, flow, name):
    f = flows.get(flow, {})
    if f.get("ok") is None:
        return None
    v = f.get("sets", {}).get(name)
    if v is None:
        return None
    return v.startswith("PASS")


def verification(out) -> None:
    import matplotlib.pyplot as plt
    from mbwelch import vectors as V
    man = json.loads((ROOT / "vectors" / "manifest.json").read_text())
    ver = json.loads((ROOT / "results" / "verification.json").read_text())
    mut = json.loads((ROOT / "results" / "mutations.json").read_text())
    flows = ver["flows"]
    nsets = len(man["sets"])
    nwords = sum(e["n_out"] for e in man["sets"].values())
    nlane = sum(v["lines"] for v in man["lanes"].values())
    fig = plt.figure(figsize=(13.0, 12.0))
    gs = fig.add_gridspec(2, 2, height_ratios=[0.62, 1.2], width_ratios=[1.18, 1.0], hspace=0.14, wspace=0.08)

    # ---------------- (a) the flow
    ax = fig.add_subplot(gs[0, :])
    ax.set_xlim(0, 20)
    ax.set_ylim(0, 5.2)
    ax.axis("off")
    S.panel_label(ax, "a", x=0.0, y=1.0)
    ax.text(0.03, 1.0, f"One Python model writes the golden vectors; four implementations must reproduce every word "
            f"({nsets} sets, {nwords} PSD words, {nlane} lane outputs)", transform=ax.transAxes, fontsize=9.5,
            va="center")
    blk(ax, 0.3, 1.5, 3.3, 2.4, "Python model", "bit-accurate (numpy int64)\ncycle-accurate schedule\n"
        f"{flows['python']['sets'].get('unit tests', '')}", fill=S.BF_FILL, edge=S.BF_EDGE, fs=9, sub_fs=7.4)
    mem(ax, 4.5, 1.8, 2.7, 1.8, "vectors/", "inputs, PSD words,\nclock of every word,\nSHA-256 manifest", fs=9)
    wire(ax, [(3.6, 2.7), (4.5, 2.7)], lw=1.4)
    targets = [("rtl", "Verilog RTL (Icarus)", "every word, its bin, its clock;\nagain with LP = 0", S.S1),
               ("hls", "HLS C++ (g++ C-sim)", "every word and its bin,\none chunk per call", S.S2),
               ("octave", "MATLAB (GNU Octave)", "every word and\nevery lane output", S.S3),
               ("js", "results page (Node)", "replays a set and checks\nthe SHA-256 of the files", S.S4)]
    for i, (key, nm, sub, c) in enumerate(targets):
        y = 4.35 - i * 1.18
        S.box(ax, 8.6, y - 0.47, 5.15, 0.94, "", fill="#ffffff", edge=c, lw=1.3, radius=0.06)
        S.label(ax, 8.8, y + 0.2, nm, fs=8.6, bold=True, ha="left", color=S.INK)
        S.label(ax, 8.8, y - 0.2, sub, fs=7.0, color=S.INK2, ha="left")
        f = flows.get(key, {})
        n = len(f.get("sets", {}))
        if f.get("ok") is None:
            st, col = "not run", S.NEUTRAL
        else:
            good = sum(1 for v in f["sets"].values() if v.startswith("PASS"))
            st, col = f"{good}/{n} pass", ("#1a9850" if f["ok"] else "#d73027")
        S.label(ax, 13.6, y + 0.2, st, fs=8.2, bold=True, ha="right", color=col)
        wire(ax, [(7.2, 2.7), (7.9, 2.7), (7.9, y), (8.6, y)], lw=1.0, ms=6)
    S.box(ax, 14.2, 0.95, 5.6, 3.9, "", fill=S.CTL_FILL, edge=S.CTL_EDGE, lw=1.0, radius=0.06)
    S.label(ax, 14.4, 4.5, "Also checked", fs=8.8, bold=True, ha="left", color=S.INK)
    lint = flows.get("lint", {})
    nl = sum(1 for v in lint.get("sets", {}).values() if v.startswith("PASS"))
    det = sum(1 for m in mut["mutants"] if m["expected"] == "fail" and m["as_expected"])
    nf = sum(1 for m in mut["mutants"] if m["expected"] == "fail")
    lines = [f"Verilator lint -Wall: {nl} of {len(lint.get('sets', {}))} builds clean",
             "(W = 8, 16, 24; MODE 0 … 3, every lane)",
             f"fault injection: {det} of {nf} RTL mutants caught (c),",
             "1 equivalent mutant passes, as it must",
             "Yosys synth_xilinx for W = 8..24, both sets",
             "generated ROMs and vectors equal a rebuild",
             f"tools: Icarus Verilog {_ver(ver['tools']['iverilog'])}, Verilator {_ver(ver['tools']['verilator'])},",
             f"g++ {_ver(ver['tools']['g++'], last=True)}, GNU Octave {_ver(ver['tools']['octave'])}, "
             f"Python {ver['tools']['python']}"]
    for i, ln in enumerate(lines):
        S.label(ax, 14.4, 4.05 - i * 0.39, ln, fs=7.3, ha="left", color=S.INK2 if i % 2 else S.INK)

    # ---------------- (b) sets x flows
    ax = fig.add_subplot(gs[1, 0])
    S.panel_label(ax, "b", x=-0.01, y=1.04)
    ax.text(0.03, 1.04, "Every vector set passes in every implementation", transform=ax.transAxes, fontsize=9.5,
            va="center")
    rows = [(f"lane_{m}", None) for m in man["lanes"]] + [(n, e) for n, e in man["sets"].items()]
    spec = {n: (recs, gk) for n, _, recs, gk in V.SETS}
    cols = [("set", 3.6), ("input", 2.75), ("chunks", 1.1), ("words", 0.95)] + [(lab, 1.0) for _, lab in FLOW_COLS]
    xs = np.cumsum([0] + [w for _, w in cols])
    ax.set_xlim(0, xs[-1])
    ax.set_ylim(len(rows) + 1.25, -0.3)
    ax.axis("off")
    for j, (lab, w) in enumerate(cols):
        ax.text(xs[j] + (0.08 if j < 4 else w / 2), 0.25, lab, ha="left" if j < 4 else "center", va="center",
                fontsize=7.4 if j < 4 else 6.7, fontweight="bold", color=S.INK)
    for i, (name, e) in enumerate(rows):
        y = i + 1.15
        if i % 2 == 0:
            ax.add_patch(Rectangle((0, y - 0.5), xs[-1], 1.0, facecolor="#f6f6f6", edgecolor="none", zorder=0))
        if e is None:
            mode = name.split("_")[1]
            desc = f"{man['lanes'][mode]['lines']} lane outputs"
            words, chunks = "", ""
            label = f"lane_{mode}"
        else:
            recs, gk = spec[name]
            desc = " + ".join(SIG_SHORT.get(sg, sg) for sg, _, _ in recs) + (", pauses" if gk else "")
            chunks = " + ".join(str(ch) for _, ch, _ in recs)
            words = str(e["n_out"])
            label = f"W={e['w']} {e['mode']} {e['window']} K={1 << e['log2k']}"
        ax.text(0.08, y - 0.17, name, fontsize=6.7, va="center", family="monospace", color=S.INK)
        if e is not None:
            ax.text(0.08, y + 0.2, label, fontsize=6.4, va="center", color=S.INK2)
        ax.text(xs[1] + 0.08, y, desc, fontsize=6.8, va="center", color=S.INK2)
        ax.text(xs[2] + 0.08, y, chunks, fontsize=7.0, va="center", color=S.INK2)
        ax.text(xs[3] + 0.08, y, words, fontsize=7.0, va="center", color=S.INK)
        for j, (key, _) in enumerate(FLOW_COLS):
            st = _status(flows, key, name)
            if key == "hls" and e is None:
                st = "n/a"
            x0 = xs[4 + j]
            if st is True:
                ax.add_patch(Rectangle((x0 + 0.12, y - 0.38), cols[4 + j][1] - 0.24, 0.76, facecolor="#d9f0d3",
                                       edgecolor="#1a9850", lw=0.7))
                ax.text(x0 + cols[4 + j][1] / 2, y, "✓", ha="center", va="center", fontsize=9, color="#1a9850",
                        fontweight="bold")
            elif st is False:
                ax.add_patch(Rectangle((x0 + 0.12, y - 0.38), cols[4 + j][1] - 0.24, 0.76, facecolor="#fddbc7",
                                       edgecolor="#d73027", lw=0.7))
                ax.text(x0 + cols[4 + j][1] / 2, y, "✗", ha="center", va="center", fontsize=9, color="#d73027")
            else:
                ax.text(x0 + cols[4 + j][1] / 2, y, "n/a" if st == "n/a" else "not run", ha="center", va="center",
                        fontsize=6.4, color=S.NEUTRAL)
    ax.text(0.08, len(rows) + 1.0, "chunks of 64 samples per record; the RTL also checks the clock of every "
            "word; the HLS kernel has no separate lane test", fontsize=6.6, color=S.INK2, va="center")

    # ---------------- (c) mutants x sets
    ax = fig.add_subplot(gs[1, 1])
    S.panel_label(ax, "c", x=-0.01, y=1.04)
    sets = mut["sets"]
    ms = mut["mutants"]
    minfail = min(sum(1 for v in m["results"].values() if not v.startswith("PASS")) for m in ms
                  if m["expected"] == "fail")
    ax.text(0.03, 1.04, f"Fault injection: each of the {nf} mutants fails at least {minfail} of the {len(sets)} sets",
            transform=ax.transAxes, fontsize=9.5, va="center")
    widths = [6.4] + [1.2] * len(sets)
    xs = np.cumsum([0] + widths)
    ax.set_xlim(0, xs[-1])
    ax.set_ylim(len(ms) + 0.9, -0.6)
    ax.axis("off")
    for j, sname in enumerate(sets):
        e = man["sets"][sname]
        ax.text(xs[1 + j] + widths[1 + j] / 2, 0.0, f"W={e['w']}\n{e['window'][:5]}\nK={1 << e['log2k']}", ha="center",
                va="center", fontsize=6.6, color=S.INK, linespacing=1.05)
    ax.text(0.05, 0.0, "mutation of the RTL (rtl/)", fontsize=7.4, fontweight="bold", va="center", color=S.INK)
    for i, m in enumerate(ms):
        y = i + 1.0
        short = re.sub(r"\s*\([^()]*\s[^()]*\)$", "", m["mutation"]) + (" (equivalent)" if m["expected"] == "pass" else "")
        ax.text(0.05, y, short, fontsize=6.6, va="center", color=S.INK if m["expected"] == "fail" else S.INK2)
        for j, sname in enumerate(sets):
            res = m["results"][sname]
            x0 = xs[1 + j]
            if res.startswith("PASS"):
                if m["expected"] == "pass":
                    fc, ec, txt, tc = "#d9f0d3", "#1a9850", "pass", "#1a9850"
                else:
                    fc, ec, txt, tc = "#fee8a8", "#d08c00", "blind", "#8a5a00"
            else:
                nums = [int(t.split()[0]) for t in res.split(", ")[:3]]
                total = int(res.split(", ")[3].split("/")[1].split()[0])
                bad = max(nums)
                frac = bad / total
                fc = plt.cm.Reds(0.25 + 0.6 * frac)
                ec, tc = "#b2182b", "white" if frac > 0.5 else S.INK
                kind = "clk" if nums[1] > nums[0] else ""
                txt = f"{bad}{' ' + kind if kind else ''}"
            ax.add_patch(Rectangle((x0 + 0.06, y - 0.42), widths[1 + j] - 0.12, 0.84, facecolor=fc, edgecolor=ec,
                                   lw=0.6))
            ax.text(x0 + widths[1 + j] / 2, y, txt, ha="center", va="center", fontsize=6.6, color=tc)
    ax.text(0.05, len(ms) + 0.7, "cell: PSD words that differ (value, or clock where marked clk); blind: the "
            "mutant passes this set", fontsize=6.6, color=S.INK2, va="center")
    S.save(fig, out)


# ------------------------------------------------------------------ 6. three ways to multiply in the lane
_SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def sci(x: float, d: int = 2) -> str:
    """3.29e-05 -> '3.29·10⁻⁵' (plain numbers for 0.1 <= |x| < 1000)."""
    if x == 0 or 0.1 <= abs(x) < 1000:
        return f"{x:.{d + 1}g}"
    m, e = f"{x:.{d}e}".split("e")
    return f"{m}·10{str(int(e)).translate(_SUP)}"


def _lane_stats():
    """Numbers for the side panels of the lane diagram: models (results/methods.json) and
    Yosys / activity (results/lanes.json); missing files give dashes."""
    def load(name):
        p = ROOT / "results" / name
        return json.loads(p.read_text()) if p.exists() else {}
    me, la = load("methods.json"), load("lanes.json")
    fft16 = {r["method"]: r["snr"] for r in me.get("fft", []) if r["w"] == 16}
    syn = {x["variant"]: x for x in la.get("lanes", []) if x["w"] == 16}
    act = {x["variant"]: x for x in la.get("activity", {}).get("rows", [])}
    return me, fft16, syn, act


def lane_methods(out) -> None:
    from mbwelch import rotators
    me, fft16, syn, act = _lane_stats()
    ni, gg = rotators.NI, rotators.GUARD
    fig, ax = S.canvas(23.4, 14.2, scale=0.6)
    title(ax, 0.2, 13.85, "Three ways to multiply in the lane: ordinary multiplication, CORDIC and CCSSI",
          "the same ports, the same two-clock latency and the same output scale (E = 14, one rounding in the consumer): "
          "mbw_top takes any of them (MODE = 2, 3, 0 or 1)")
    rows = [("mult", 10.75, "Ordinary multiplication", "p = ((−j)^q v)(C + j s S)"),
            ("cordic", 6.55, f"CORDIC, NI = {ni}", "x, y ← rotate by ±atan 2⁻ⁱ, then ·K"),
            ("ccssi", 2.35, "CCSSI", "p = ((−j)^q (a + j s b) v) · N")]
    for key, Y, name, formula in rows:
        S.box(ax, 0.15, Y - 1.95, 23.1, 3.9, "", fill="#fbfbfb", edge="#e2e2e2", lw=0.8, radius=0.08, z=0)
        S.label(ax, 0.4, Y + 1.55, name, fs=10, bold=True, ha="left", color=S.INK)
        S.label(ax, 0.4, Y + 1.18, formula, fs=7.6, ha="left", color=S.INK2)
        S.label(ax, 0.4, Y + 0.25, "v", fs=9, bold=True, ha="left", color=S.INK)
        wire(ax, [(0.65, Y), (2.2, Y)])
        tag(ax, 0.4, Y - 0.35, "W+2 bit", ha="left")
        blk(ax, 2.2, Y - 0.75, 1.35, 1.5, "(−j)^q", "swap /\nnegate", fill=S.IO_FILL, edge=S.INK2, fs=8.4)

    # ---------------------------------------------------------------- ordinary multiplication
    Y = 10.75
    prods = [("u_re × C", Y + 1.05), ("u_im × S", Y + 0.35), ("u_im × C", Y - 0.35), ("u_re × S", Y - 1.05)]
    for nm, yy in prods:
        S.box(ax, 4.25, yy - 0.29, 2.6, 0.58, "", fill=S.HL_FILL, edge=S.HL_EDGE, lw=1.0, radius=0.05)
        S.label(ax, 4.42, yy, nm, fs=8.0, bold=True, ha="left", color=S.INK)
        S.label(ax, 6.7, yy, "⊗", fs=11, color=S.HL_EDGE, ha="right")
        wire(ax, [(3.55, Y), (3.9, Y), (3.9, yy), (4.25, yy)], lw=0.8, ms=5)
    S.box(ax, 7.15, Y - 1.4, 0.45, 2.8, "", fill=S.IO_FILL, edge=S.INK2, lw=0.9, radius=0.03)
    S.label(ax, 7.375, Y, "reg (stage 1)", fs=7.0, rotation=90, color=S.INK2)
    for _, yy in prods:
        wire(ax, [(6.85, yy), (7.15, yy)], lw=0.8, ms=5)
    for yy, s_ in ((Y + 0.7, "∓"), (Y - 0.7, "±")):
        adder(ax, 8.25, yy, text=s_)
        wire(ax, [(7.6, yy + 0.35), (7.95, yy + 0.35), (8.1, yy + 0.12)], lw=0.8, ms=5)
        wire(ax, [(7.6, yy - 0.35), (7.95, yy - 0.35), (8.1, yy - 0.12)], lw=0.8, ms=5)
        S.box(ax, 8.75, yy - 0.3, 0.45, 0.6, "", fill=S.IO_FILL, edge=S.INK2, lw=0.9, radius=0.03)
        S.label(ax, 8.975, yy, "reg", fs=6.8, rotation=90, color=S.INK2)
        wire(ax, [(8.42, yy), (8.75, yy)], lw=0.8, ms=5)
        wire(ax, [(9.2, yy), (9.65, yy)], lw=0.9, ms=6)
    S.label(ax, 9.75, Y + 0.7, "p_re", fs=8.4, bold=True, ha="left", color=S.INK)
    S.label(ax, 9.75, Y - 0.7, "p_im", fs=8.4, bold=True, ha="left", color=S.INK)
    S.box(ax, 10.9, Y - 1.55, 5.6, 3.1, "", fill=S.CTL_FILL, edge=S.CTL_EDGE, lw=0.8, radius=0.05)
    for k, line in enumerate([
            "coefficient ROM (idx): 25 × (C, S), 16 + 16 bit",
            "idx 0..8: cos, sin(rπ/32) · 2¹⁴ (rounded)",
            "idx 9..24: FD and window taps, S = 0",
            "p_re = u_re·C − s·u_im·S",
            "p_im = u_im·C + s·u_re·S",
            "four (W+3) × 16-bit multipliers:",
            "DSP48E1 slices, or LUTs with -nodsp"]):
        S.label(ax, 11.1, Y + 1.25 - k * 0.4, line, fs=7.2, ha="left", color=S.INK if k in (0, 3, 4) else S.INK2)

    # ---------------------------------------------------------------- CORDIC
    Y = 6.55
    blk(ax, 3.85, Y + 0.15, 0.75, 0.8, "≪" + str(gg), None, fill=S.IO_FILL, edge=S.INK2, fs=8.0)
    wire(ax, [(3.55, Y), (3.7, Y), (3.7, Y + 0.55), (3.85, Y + 0.55)], lw=0.9, ms=6)
    xs = [5.0, 6.45, 8.6]
    labels = ["i = 0", "i = 1", f"i = {ni - 1}"]
    for x0, lb in zip(xs, labels):
        S.box(ax, x0, Y - 0.05, 1.15, 1.25, "", fill=S.MR_FILL, edge=S.MR_EDGE, lw=1.0, radius=0.05)
        S.label(ax, x0 + 0.575, Y + 0.95, lb, fs=7.6, bold=True, color=S.INK)
        S.label(ax, x0 + 0.575, Y + 0.55, "x ∓ y≫i", fs=6.8, color=S.INK2)
        S.label(ax, x0 + 0.575, Y + 0.22, "y ± x≫i", fs=6.8, color=S.INK2)
        adder(ax, x0 + 0.575, Y - 0.95, r=0.2, text="∓")
        wire(ax, [(x0 + 0.575, Y - 0.75), (x0 + 0.575, Y - 0.05)], lw=0.8, color=S.MR_EDGE, ms=5)
        S.label(ax, x0 + 0.92, Y - 0.42, "σ", fs=7.0, color=S.MR_EDGE)
    wire(ax, [(4.6, Y + 0.55), (5.0, Y + 0.55)], lw=0.9, ms=6)
    wire(ax, [(6.15, Y + 0.55), (6.45, Y + 0.55)], lw=0.9, ms=6)
    wire(ax, [(7.6, Y + 0.55), (7.85, Y + 0.55)], lw=0.9, arrow=False)
    S.label(ax, 8.22, Y + 0.55, "…", fs=11, color=S.INK)
    wire(ax, [(8.35, Y + 0.55), (8.6, Y + 0.55)], lw=0.9, ms=6)
    # z path
    blk(ax, 3.9, Y - 1.6, 0.95, 0.7, "θ ROM", None, fill=S.CTL_FILL, edge=S.CTL_EDGE, fs=7.2)
    wire(ax, [(4.85, Y - 1.25), (5.37, Y - 1.25), (5.37, Y - 1.1)], lw=0.8, ms=5, color=S.CTL_EDGE)
    for a_, b_ in ((5.775, 6.82), (7.225, 7.85)):
        wire(ax, [(a_ + 0.2, Y - 0.95), (b_ - 0.0, Y - 0.95)], lw=0.8, ms=5, color=S.CTL_EDGE)
    S.label(ax, 8.22, Y - 0.95, "…", fs=11, color=S.INK)
    S.label(ax, 6.0, Y - 1.62, "z ∓ atan 2⁻ⁱ  (angle path, 18 bit)", fs=6.8, ha="left", color=S.INK2)
    # bypass, stage-1 register, normaliser
    vmux(ax, 10.3, Y + 0.55, h=1.3, text="r = 0")
    wire(ax, [(9.75, Y + 0.55), (10.12, Y + 0.55)], lw=0.9, ms=6)
    wire(ax, [(4.8, Y + 0.55), (4.8, Y + 1.45), (10.0, Y + 1.45), (10.0, Y + 0.95), (10.12, Y + 0.95)], lw=0.7, ms=5,
         color=S.INK2)
    ax.plot([4.8], [Y + 0.55], "o", ms=3.2, color=S.INK, zorder=6)
    tag(ax, 7.0, Y + 1.66, "bypass: r = 0 and every filter tap", fs=6.6)
    S.box(ax, 10.75, Y - 0.15, 0.45, 1.4, "", fill=S.IO_FILL, edge=S.INK2, lw=0.9, radius=0.03)
    S.label(ax, 10.975, Y + 0.55, "reg", fs=6.8, rotation=90, color=S.INK2)
    wire(ax, [(10.48, Y + 0.55), (10.75, Y + 0.55)], lw=0.9, ms=6)
    S.box(ax, 11.5, Y - 0.25, 2.75, 1.6, "", fill=S.MR_FILL, edge=S.MR_EDGE, lw=1.0, radius=0.05)
    S.label(ax, 11.65, Y + 1.0, "N · x, N · y", fs=8.0, bold=True, ha="left", color=S.INK)
    S.label(ax, 11.65, Y + 0.62, "4 shifted copies", fs=6.9, ha="left", color=S.INK2)
    S.label(ax, 11.65, Y + 0.3, f"N = K_{ni} = {rotators.cordic_k()}", fs=6.9, ha="left", color=S.INK2)
    S.label(ax, 11.65, Y - 0.0, "or a tap, or 2¹⁴", fs=6.9, ha="left", color=S.INK2)
    wire(ax, [(11.2, Y + 0.55), (11.5, Y + 0.55)], lw=0.9, ms=6)
    blk(ax, 14.5, Y + 0.15, 0.75, 0.8, "≫" + str(gg), None, fill=S.IO_FILL, edge=S.INK2, fs=8.0)
    wire(ax, [(14.25, Y + 0.55), (14.5, Y + 0.55)], lw=0.9, ms=6)
    S.box(ax, 15.45, Y - 0.15, 0.45, 1.4, "", fill=S.IO_FILL, edge=S.INK2, lw=0.9, radius=0.03)
    S.label(ax, 15.675, Y + 0.55, "reg", fs=6.8, rotation=90, color=S.INK2)
    wire(ax, [(15.25, Y + 0.55), (15.45, Y + 0.55)], lw=0.9, ms=6)
    wire(ax, [(15.9, Y + 0.55), (16.25, Y + 0.55)], lw=0.9, ms=6)
    S.label(ax, 16.32, Y + 0.55, "p", fs=8.4, bold=True, ha="left", color=S.INK)
    tag(ax, 11.5, Y - 0.62, f"x / y path W+{4 + gg} bit, {gg} guard bits", fs=6.6, ha="left")

    # ---------------------------------------------------------------- CCSSI
    Y = 2.35
    br = [("a_r · u_re", Y + 1.05), ("b_r · u_im", Y + 0.35), ("a_r · u_im", Y - 0.35), ("b_r · u_re", Y - 1.05)]
    for nm, yy in br:
        S.box(ax, 4.25, yy - 0.29, 2.6, 0.58, "", fill=S.MR_FILL, edge=S.MR_EDGE, lw=1.0, radius=0.05)
        S.label(ax, 4.42, yy, nm, fs=8.0, bold=True, ha="left", color=S.INK)
        S.label(ax, 6.72, yy, "2 terms", fs=6.6, ha="right", color=S.INK2)
        wire(ax, [(3.55, Y), (3.9, Y), (3.9, yy), (4.25, yy)], lw=0.8, ms=5)
    tag(ax, 4.25, Y - 1.62, "each branch: ±u≪s₁ ± u≪s₂, shifts from the Gaussian ROM", fs=6.6, ha="left")
    for yy, s_ in ((Y + 0.7, "∓"), (Y - 0.7, "±")):
        adder(ax, 7.35, yy, text=s_)
        wire(ax, [(6.85, yy + 0.35), (7.05, yy + 0.35), (7.2, yy + 0.12)], lw=0.8, ms=5)
        wire(ax, [(6.85, yy - 0.35), (7.05, yy - 0.35), (7.2, yy - 0.12)], lw=0.8, ms=5)
        S.box(ax, 7.85, yy - 0.3, 0.45, 0.6, "", fill=S.IO_FILL, edge=S.INK2, lw=0.9, radius=0.03)
        S.label(ax, 8.075, yy, "reg", fs=6.8, rotation=90, color=S.INK2)
        wire(ax, [(7.52, yy), (7.85, yy)], lw=0.8, ms=5)
        S.box(ax, 8.65, yy - 0.3, 2.9, 0.6, "", fill=S.MR_FILL, edge=S.MR_EDGE, lw=1.0, radius=0.05)
        S.label(ax, 8.8, yy, "N_idx · g: 4 shifted copies", fs=7.0, ha="left", color=S.INK)
        wire(ax, [(8.3, yy), (8.65, yy)], lw=0.8, ms=5)
        S.box(ax, 11.85, yy - 0.3, 0.45, 0.6, "", fill=S.IO_FILL, edge=S.INK2, lw=0.9, radius=0.03)
        S.label(ax, 12.075, yy, "reg", fs=6.8, rotation=90, color=S.INK2)
        wire(ax, [(11.55, yy), (11.85, yy)], lw=0.8, ms=5)
        wire(ax, [(12.3, yy), (12.7, yy)], lw=0.9, ms=6)
    S.label(ax, 12.8, Y + 0.7, "p_re", fs=8.4, bold=True, ha="left", color=S.INK)
    S.label(ax, 12.8, Y - 0.7, "p_im", fs=8.4, bold=True, ha="left", color=S.INK)
    S.box(ax, 13.65, Y - 1.55, 2.85, 3.1, "", fill=S.CTL_FILL, edge=S.CTL_EDGE, lw=0.8, radius=0.05)
    for k, line in enumerate(["Gaussian ROM (r):", "a_r, b_r: 2 terms each,", "shift 0..7", "normaliser ROM (idx):",
                              "25 constants, 4 terms,", "shift 0..15"]):
        S.label(ax, 13.8, Y + 1.25 - k * 0.45, line, fs=7.0, ha="left", color=S.INK if k in (0, 3) else S.INK2)

    # ---------------------------------------------------------------- side panels: what each lane costs
    def side(key_model, key_syn, Y):
        x0 = 16.85
        S.box(ax, x0, Y - 1.75, 6.2, 3.5, "", fill="#ffffff", edge="#d6d6d6", lw=0.8, radius=0.06)
        c = me.get("cost", {}).get(key_model, {})
        mx = me.get("rotation", {}).get(key_model, {}).get("max")
        lines = [("worst rotation error", sci(mx) if mx is not None else "—"),
                 ("FFT SNR, W = 16", f"{fft16[key_model]:.1f} dB" if key_model in fft16 else "—"),
                 ("multipliers / adders", f"{c.get('multipliers', '—')} / {c.get('adders', '—')}"),
                 ("stage-1 depth (adders)", str(c.get("depth1", "—")))]
        ea = me.get("cordic", {}).get("equal_accuracy")
        if key_model == "cordic" and ea:
            lines.append(("NI for the worst error of Table 1 / fine", f"{ea['paper']} / {ea['fine']}"))
        for k_ in key_syn:
            s_ = syn.get(k_)
            tagname = {"mult": "DSP", "mult_lut": "LUT mult."}.get(k_, "")
            if s_:
                lines.append((f"Yosys W = 16{' (' + tagname + ')' if tagname else ''}",
                              f"{s_['LUT']} LUT, {s_['FF']} FF, {s_['DSP48E1']} DSP"))
                lines.append(("  cells on longest path", str(s_["path_cells"])))
        a_ = [act[k_] for k_ in key_syn if k_ in act]
        if a_:
            lines.append(("net toggles per operation" + (" (DSP / LUT)" if len(a_) > 1 else ""),
                          " / ".join(f"{x['toggles_per_op']:.0f}" for x in a_)))
        for k_, (lab, val) in enumerate(lines[:9]):
            S.label(ax, x0 + 0.2, Y + 1.45 - k_ * 0.37, lab, fs=7.0, ha="left", color=S.INK2)
            S.label(ax, x0 + 6.0, Y + 1.45 - k_ * 0.37, val, fs=7.2, ha="right", color=S.INK, bold=k_ < 2)
    side("mult", ["mult", "mult_lut"], 10.75)
    side("cordic", ["cordic"], 6.55)
    S.box(ax, 16.85, 2.35 - 1.75, 6.2, 3.5, "", fill="#ffffff", edge="#d6d6d6", lw=0.8, radius=0.06)
    lines = []
    for m in ("paper", "fine"):
        mx = me.get("rotation", {}).get(m, {}).get("max")
        s_ = syn.get(m)
        lines.append((f"{'Table 1' if m == 'paper' else 'fine'}: worst error / FFT SNR",
                      (f"{sci(mx)} / {fft16[m]:.1f} dB" if mx is not None and m in fft16 else "—")))
        if s_:
            lines.append((f"  Yosys W = 16", f"{s_['LUT']} LUT, {s_['FF']} FF, {s_['DSP48E1']} DSP"))
            lines.append(("  cells on longest path", str(s_["path_cells"])))
    c = me.get("cost", {}).get("paper", {})
    lines.append(("multipliers / adders", f"{c.get('multipliers', '—')} / {c.get('adders', '—')}"))
    lines.append(("stage-1 depth (adders)", str(c.get("depth1", "—"))))
    a_ = [act[k_] for k_ in ("paper", "fine") if k_ in act]
    if a_:
        lines.append(("net toggles per operation (Table 1 / fine)", " / ".join(f"{x['toggles_per_op']:.0f}" for x in a_)))
    for k_, (lab, val) in enumerate(lines[:9]):
        S.label(ax, 17.05, 2.35 + 1.45 - k_ * 0.37, lab, fs=7.0, ha="left", color=S.INK2)
        S.label(ax, 22.85, 2.35 + 1.45 - k_ * 0.37, val, fs=7.2, ha="right", color=S.INK, bold="worst error" in lab)
    S.save(fig, out)
