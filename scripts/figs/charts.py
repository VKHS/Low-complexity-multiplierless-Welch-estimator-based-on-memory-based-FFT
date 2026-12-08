"""Charts of the experiments.  Every number comes from results/*.json (written by
``python -m mbwelch experiments`` and the scripts in scripts/) or is computed here from the
models in ``mbwelch``; nothing is typed in, except the values quoted from the paper, which are
drawn in grey and labelled as quoted."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

from mbwelch import config, estimator, images, merge, reference, signals, window
from mbwelch.config import Config

from . import style as S

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results"

# Values quoted from the paper (JCSC 31(15) 2220003, 2022)
PAPER_TABLE2 = {"taps": [3, 4, 5, 6, 7, 8], "snr_db": [8.14, 37.86, 15.21, 50.08, 20.67, 51.46]}
PAPER_TABLE5 = {"DSP": 0, "LUT": 2448, "FF": 2474, "throughput_msps": 120, "power_mw": 96}

SIGNAL_LABEL = {"ecog_like": "ECoG-like (fs = 1 kHz)", "fnirs_like": "fNIRS-like (fs = 10 Hz)",
                "pink": "pink noise (1/f)", "white": "white noise", "tones": "three tones, 0 / −20 / −40 dB",
                "brown": "brown noise (1/f²)", "ar2": "AR(2) resonance"}
WIN_COLOR = {"rect": S.NEUTRAL, "hann": S.INK, "hamming": S.S3, "blackman": S.S4}
WIN_LABEL = {"rect": "rectangular", "hann": "Hann", "hamming": "Hamming", "blackman": "Blackman"}


def load(name: str) -> dict:
    return json.loads((RES / f"{name}.json").read_text())


def _title(ax, s, fs=9.2):
    ax.set_title(s, loc="left", fontsize=fs, fontweight="normal")


def _mode_line(ax, x, y, mode, ls="-", label=None, ms=5.5, lw=1.6, alpha=1.0, z=3):
    c = S.MODE_COLOR[mode]
    mk = "o" if mode == "paper" else "s"
    ax.plot(x, y, ls=ls, color=c, lw=lw, marker=mk, ms=ms if ls == "-" else ms - 1,
            markerfacecolor=c if ls == "-" else "white", markeredgecolor=c, markeredgewidth=1.1,
            label=label, alpha=alpha, zorder=z)


# ------------------------------------------------------------------ accuracy against word length
def accuracy(out) -> None:
    acc, fft = load("accuracy"), load("fft")
    fig, axs = plt.subplots(2, 3, figsize=(13.0, 7.9))
    axs = axs.ravel()
    # (a) the FFT alone
    ax = axs[0]
    plateau = {}
    for mode in config.MODES:
        rows = [r for r in fft["rows"] if r["mode"] == mode]
        w = [r["w"] for r in rows]
        snr = [r["snr"] for r in rows]
        _mode_line(ax, w, snr, mode)
        plateau[mode] = float(np.median([r["snr"] for r in rows if r["w"] >= 16]))
        ax.axhline(plateau[mode], color=S.MODE_COLOR[mode], lw=0.7, ls=":", zorder=1)
        ax.text(24.4, plateau[mode] + 1.2, f"{plateau[mode]:.1f} dB", ha="right", va="bottom", fontsize=7.6,
                color=S.MODE_COLOR[mode])
    ax.set_xlabel("word length W (bits)")
    ax.set_ylabel("SNR of the 64-point FFT (dB)")
    ax.set_xticks(range(8, 25, 4))
    _title(ax, f"FFT alone: the Table 1 rotations cap the SNR at\n{plateau['paper']:.1f} dB, the fine constants at "
               f"{plateau['fine']:.1f} dB")
    S.panel_label(ax, "a", x=-0.16, y=1.13)
    # (b..f) PSD SQNR per signal
    for k, sig in enumerate(["ecog_like", "fnirs_like", "pink", "white", "tones"]):
        ax = axs[k + 1]
        lim = acc["merge_only"][sig]
        for mode in config.MODES:
            rows = sorted([r for r in acc["rows"] if r["signal"] == sig and r["mode"] == mode], key=lambda r: r["w"])
            w = [r["w"] for r in rows]
            _mode_line(ax, w, [r["sqnr_float"] for r in rows], mode)
            _mode_line(ax, w, [r["sqnr_exact"] for r in rows], mode, ls="--")
        ax.axhline(lim, color=S.QUOTED, lw=1.0, ls=":", zorder=1)
        ax.text(24.4, lim + 2.2, f"merge limit {lim:.1f} dB", fontsize=7.4, color=S.INK2, va="bottom", ha="right")
        ax.set_xlabel("word length W (bits)")
        ax.set_ylabel("PSD SQNR (dB)")
        ax.set_xticks(range(8, 25, 4))
        lo = min(r["sqnr_exact"] for r in acc["rows"] if r["signal"] == sig)
        hi = max(r["sqnr_float"] for r in acc["rows"] if r["signal"] == sig)
        ax.set_ylim(min(0, lo - 4), hi + 8)
        top = {m: max(r["sqnr_exact"] for r in acc["rows"] if r["signal"] == sig and r["mode"] == m)
               for m in config.MODES}
        lo_, hi_ = min(top.values()), max(top.values())
        span = f"{lo_:.1f} dB" if hi_ - lo_ < 0.15 else f"{lo_:.1f}\u2013{hi_:.1f} dB"
        _title(ax, f"{SIGNAL_LABEL[sig]}\nagainst exact Welch: {span}, merge limit {lim:.1f} dB")
        S.panel_label(ax, "bcdef"[k], x=-0.16, y=1.13)
    handles = [Line2D([], [], color=S.S1, marker="o", lw=1.6, label="paper's constants (Table 1)"),
               Line2D([], [], color=S.S2, marker="s", lw=1.6, label="fine constants"),
               Line2D([], [], color=S.INK2, lw=1.6, label="against the float model of the same algorithm"),
               Line2D([], [], color=S.INK2, lw=1.6, ls="--", marker="o", markerfacecolor="white",
                      label="against exact Welch (time-domain window, FFT-128)"),
               Line2D([], [], color=S.QUOTED, lw=1.0, ls=":", label="float model against exact Welch (merge limit)")]
    fig.legend(handles=handles, loc="upper center", ncol=3, fontsize=8, bbox_to_anchor=(0.5, 1.035), frameon=False)
    fig.tight_layout(rect=(0, 0, 1, 0.95), h_pad=2.2, w_pad=1.6)
    S.save(fig, out)


# ------------------------------------------------------------------ PSD examples
W_COLOR = {12: S.S1, 16: S.S4}


def _example(name: str, ws=(12, 16), log2k: int = 3, chunks: int = 129, seed: int = 3) -> dict:
    """Mean spectra (PSD words / 4^(W-1): full-scale units) of one synthetic record at two word lengths."""
    base = signals.make(name, 64 * chunks, seed)
    k = 1 << log2k
    out = {}
    for w in ws:
        x = signals.quantize(base, w)
        ex = reference.welch_exact(x, "hann", k)
        fl = reference.welch_float_model(x, "hann", k)
        unit = float(4 ** (w - 1))
        d = {"exact": ex.mean(axis=0) / unit, "float": fl.mean(axis=0) / unit, "lsb": 1.0 / unit,
             "sqnr_float": reference.sqnr_db(ex, fl)}
        for mode in config.MODES:
            r = estimator.welch_fixed(x, None, Config(w, mode, "hann", log2k))
            d[mode] = r.psd.astype(float).mean(axis=0) / unit
            d["sqnr_" + mode] = reference.sqnr_db(ex, r.psd)
        out[w] = d
    return out


def psd_examples(out) -> None:
    fig, axs = plt.subplots(2, 2, figsize=(13.0, 7.0), gridspec_kw={"height_ratios": [2.1, 1.0], "hspace": 0.1,
                                                                     "wspace": 0.2})
    ws = (12, 16)
    for col, name in enumerate(["ecog_like", "fnirs_like"]):
        d = _example(name, ws)
        fs = signals.FS[name]
        f = np.arange(65) * fs / 128

        def phys(v):
            return estimator.to_physical(v, fs, "hann")
        ex = phys(d[16]["exact"])
        ax = axs[0, col]
        ax.plot(f, 10 * np.log10(ex), color=S.EXACT, lw=2.6, label="exact Welch (time-domain Hann, FFT-128)", zorder=2)
        ax.plot(f, 10 * np.log10(phys(d[16]["float"])), color=S.FLOAT, lw=1.3, ls="--",
                label="float model of the algorithm (8-tap merge)", zorder=3)
        zeros = {}
        for w in ws:
            p = phys(d[w]["paper"])
            zeros[w] = int(np.sum(d[w]["paper"][:65] == 0))
            ax.plot(f, 10 * np.log10(np.where(p > 0, p, np.nan)), color=W_COLOR[w], lw=1.1,
                    label=f"hardware, paper's constants, W = {w}", zorder=4)
            lsb = 10 * np.log10(phys(np.full(128, d[w]["lsb"]))[1])
            ax.axhline(lsb, color=W_COLOR[w], lw=0.8, ls=":", zorder=1)
            left = name == "ecog_like" and w == 12
            ax.text(fs / 2 * (0.12 if left else 0.995), lsb + 1.2, f"one PSD word at W = {w}",
                    ha="left" if left else "right", va="bottom", fontsize=7.2, color=W_COLOR[w])
        lo = min(10 * np.log10(ex.min()), 10 * np.log10(phys(np.full(128, d[16]["lsb"]))[1]))
        ax.set_ylim(lo - 8, 10 * np.log10(ex.max()) + 6)
        ax.set_xlim(0, fs / 2)
        ax.set_ylabel("PSD (dB re full scale²/Hz)")
        ax.tick_params(labelbottom=False)
        tab = ("SQNR against exact Welch (dB)\n" + "          W = 12  W = 16\n" +
               "".join(f"{m:9s} {d[12]['sqnr_' + m]:6.1f}  {d[16]['sqnr_' + m]:6.1f}\n" for m in config.MODES) +
               f"float     {d[16]['sqnr_float']:6.1f}")
        ax.text(0.015, 0.03, tab, transform=ax.transAxes, fontsize=7.0, family="monospace", va="bottom", color=S.INK,
                bbox=dict(facecolor="white", edgecolor="#d9d9d9", lw=0.6, boxstyle="round,pad=0.4"))
        dev = 10 * np.log10(d[16]["float"][:65] / d[16]["exact"][:65])
        kmax = int(np.argmax(dev))
        if name == "ecog_like":
            ttl = (f"ECoG-like, fs = 1 kHz, Hann, K = 8: the 8-tap merge lifts the weak\nbins by up to "
                   f"{dev[kmax]:.1f} dB ({f[kmax]:.0f} Hz), in the float model as in the hardware")
        else:
            z = "every bin is resolved" if zeros[16] == 0 else f"{zeros[16]} bins read 0"
            ttl = (f"fNIRS-like, fs = 10 Hz, Hann, K = 8: at W = 12, {zeros[12]} of 65 bins fall\nbelow one PSD "
                   f"word and read 0; at W = 16 {z}")
        _title(ax, ttl, fs=8.8)
        S.panel_label(ax, "ab"[col], x=-0.09, y=1.12)
        ax2 = axs[1, col]
        ax2.plot(f, dev, color=S.FLOAT, ls="--", lw=1.3, label="float model")
        for w in ws:
            p = d[w]["paper"][:65]
            ax2.plot(f, 10 * np.log10(np.where(p > 0, p, np.nan) / d[w]["exact"][:65]), color=W_COLOR[w], lw=1.1,
                     label=f"hardware, W = {w}")
            zk = np.where(p == 0)[0]
            if len(zk):
                ax2.plot(f[zk], np.full(len(zk), -5.4), "v", color=W_COLOR[w], ms=4.5, clip_on=False,
                         label=f"W = {w}: word 0 (below one LSB)")
        ax2.axhline(0, color=S.EXACT, lw=0.8)
        ax2.set_xlim(0, fs / 2)
        ax2.set_ylim(-6, 22)
        ax2.set_xlabel("frequency (Hz)")
        ax2.set_ylabel("dB from exact Welch")
        ax2.legend(fontsize=7.0, ncol=2, loc="upper left" if name == "ecog_like" else "upper right")
    h, l_ = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l_, loc="upper center", ncol=4, fontsize=7.8, bbox_to_anchor=(0.5, 1.03), frameon=False)
    fig.align_ylabels(axs[:, 0])
    S.save(fig, out)


# ------------------------------------------------------------------ the half-bin merge
def fd_merge(out) -> None:
    fd = load("fd")
    fig, axs = plt.subplots(1, 3, figsize=(13.0, 4.1), gridspec_kw={"width_ratios": [1.0, 1.05, 1.05], "wspace": 0.3})
    # (a) the kernel
    ax = axs[0]
    d = np.arange(-15, 17)
    kk = np.abs(merge.kernel_exact(d))
    kept = (d >= -3) & (d <= 4)
    ax.vlines(d[~kept], 0, kk[~kept], color=S.NEUTRAL, lw=1.2)
    ax.plot(d[~kept], kk[~kept], "o", color=S.NEUTRAL, ms=3.2)
    ax.vlines(d[kept], 0, kk[kept], color=S.S2, lw=1.8)
    ax.plot(d[kept], kk[kept], "o", color=S.S2, ms=4.5)
    dd = np.linspace(-15, 16, 1200)
    env = 1 / (np.pi * np.abs(dd - 0.5) + 1e-9)
    env[env > 0.68] = np.nan
    ax.plot(dd, env, color=S.INK2, lw=0.8, ls=":", zorder=1)
    ax.set_ylim(0, 0.9)
    ax.set_xlim(-15.8, 16.8)
    ax.set_xlabel("bin offset d of D(n + d)")
    ax.set_ylabel("|K(d)|")
    e8 = merge.kept_energy(8)
    ax.text(5.2, 0.45, f"8 taps (d = \u22123..4)\nkeep {100 * e8:.2f} % of the\nkernel energy", fontsize=7.8, color=S.S2)
    ax.text(0.5, 0.86, "K(d) = (1 + j cot(\u03c0(d \u2212 \u00bd)/64))/64", fontsize=7.6, color=S.INK, ha="center", va="top")
    ax.text(0.5, 0.79, "dotted: 1/(\u03c0|d \u2212 \u00bd|), the sinc taps", fontsize=7.2, color=S.INK2, ha="center",
            va="top")
    _title(ax, "The half-bin value D(n + ½) needs every bin;\nthe hardware keeps eight")
    S.panel_label(ax, "a", x=-0.13, y=1.13)
    # (b) odd-bin SNR against taps, white noise
    ax = axs[1]
    kinds = [("sinc", S.S1, "o", "sinc taps (hardware)"), ("exact", S.EXACT, "s", "exact K(d), truncated"),
             ("lagrange", S.S3, "^", "Lagrange, half-sample"), ("unidirectional", S.S4, "v", "one-sided taps")]
    for kind, c, mk, lab in kinds:
        rows = sorted([r for r in fd["rows"] if r["signal"] == "white" and r["kind"] == kind], key=lambda r: r["taps"])
        ax.plot([r["taps"] for r in rows], [r["snr_odd"] for r in rows], color=c, marker=mk, ms=4.5, lw=1.3, label=lab)
    b = fd["bound"]
    ax.plot([r["taps"] for r in b], [r["bound_db"] for r in b], color=S.INK, lw=1.0, ls="--",
            label="energy bound −10 log₁₀(1 − kept)")
    q = fd.get("paper_table2", PAPER_TABLE2)
    ax.plot(q["taps"], q["snr_db"], "D", color=S.QUOTED, ms=6, markerfacecolor="white", markeredgewidth=1.4,
            label="paper, Table 2 (quoted)", zorder=5)
    ax.set_xlabel("FD filter taps")
    ax.set_ylabel("SNR of the odd bins (dB)")
    ax.set_xticks(range(2, 13))
    ax.set_ylim(0, 56)
    ax.legend(fontsize=7.0, loc="upper right", bbox_to_anchor=(1.0, 0.86))
    bound8 = next(r["bound_db"] for r in b if r["taps"] == 8)
    _title(ax, f"White noise: no 8-tap kernel exceeds {bound8:.1f} dB;\nTable 2 reports up to {max(q['snr_db']):.1f} dB")
    S.panel_label(ax, "b", x=-0.13, y=1.13)
    # (c) PSD SQNR against taps for several spectra
    ax = axs[2]
    sigs = [("white", S.NEUTRAL), ("pink", S.S3), ("ecog_like", S.S1), ("ar2", S.S4), ("brown", S.S2),
            ("fnirs_like", S.INK)]
    for sig, c in sigs:
        rows = sorted([r for r in fd["rows"] if r["signal"] == sig and r["kind"] == "sinc"], key=lambda r: r["taps"])
        ax.plot([r["taps"] for r in rows], [r["sqnr_psd"] for r in rows], color=c, marker="o", ms=3.8, lw=1.3)
        short = {"white": "white", "pink": "pink (1/f)", "ecog_like": "ECoG-like", "ar2": "AR(2)",
                 "brown": "brown (1/f\u00b2)", "fnirs_like": "fNIRS-like"}[sig]
        ax.text(12.35, rows[-1]["sqnr_psd"], short, color=c, fontsize=7.6, va="center")
    ax.axvline(8, color=S.INK2, lw=0.8, ls=":")
    ax.set_xlabel("FD filter taps (sinc)")
    ax.set_ylabel("PSD SQNR against exact Welch (dB)")
    ax.set_xticks(range(2, 13))
    ax.set_xlim(1.6, 15.2)
    yl = ax.get_ylim()
    ax.text(8.1, yl[1] - 0.5, "hardware", fontsize=7.2, color=S.INK2, va="top")
    _title(ax, "Steep spectra score higher: SQNR weighs the strong\nbins, whose far neighbours carry little power")
    S.panel_label(ax, "c", x=-0.13, y=1.13)
    S.save(fig, out)


# ------------------------------------------------------------------ windows in the frequency domain
def windows_fig(out) -> None:
    win = load("windows")
    rows = {r["window"]: r for r in win["rows"]}
    fig, axs = plt.subplots(1, 3, figsize=(13.0, 4.0), gridspec_kw={"wspace": 0.3})
    ax = axs[0]
    n = np.arange(config.L)
    for name in config.WINDOWS:
        ax.plot(n, window.time_window(name), color=WIN_COLOR[name], lw=1.5,
                label=f"{WIN_LABEL[name]}: {rows[name]['taps']} tap{'s' if rows[name]['taps'] > 1 else ''}")
    ax.set_xlabel("sample n of the 128-point segment")
    ax.set_ylabel("w(n)")
    ax.set_xlim(0, 127)
    ax.set_ylim(0, 1.36)
    ax.set_yticks(np.arange(0, 1.01, 0.2))
    ax.legend(fontsize=7.2, loc="upper center", ncol=2, columnspacing=1.2, handlelength=1.6)
    _title(ax, "Each window is 1, 3 or 5 taps across bins (the\npaper's Table 3), applied after the merge")
    S.panel_label(ax, "a", x=-0.13, y=1.13)
    ax = axs[1]
    for name in config.WINDOWS:
        taps = np.array(rows[name]["taps_int"], dtype=float) / 2 ** config.E
        t = np.arange(config.L)
        wt = taps[0] + 2 * taps[1] * np.cos(2 * np.pi * t / config.L) + 2 * taps[2] * np.cos(4 * np.pi * t / config.L)
        F = np.abs(np.fft.fft(wt, config.L * 32))
        F = 20 * np.log10(F / F.max() + 1e-12)
        fb = np.fft.fftfreq(config.L * 32, 1 / config.L)
        o = np.argsort(fb)
        ax.plot(fb[o], F[o], color=WIN_COLOR[name], lw=1.1,
                label=f"{WIN_LABEL[name]} {rows[name]['highest_sidelobe_db_realised']:.1f} dB")
    ax.set_xlim(-10, 10)
    ax.set_ylim(-100, 26)
    ax.set_yticks(range(-100, 1, 20))
    ax.set_xlabel("frequency offset (bins of 128)")
    ax.set_ylabel("|W(f)| (dB), realised 14-bit taps")
    ax.legend(fontsize=7.0, loc="upper center", ncol=2, columnspacing=1.0, handlelength=1.4,
              title="highest side lobe", title_fontsize=7.0)
    _title(ax, "The 14-bit taps keep the side lobes of each window")
    S.panel_label(ax, "b", x=-0.13, y=1.13)
    ax = axs[2]
    x = np.arange(len(config.WINDOWS))
    width = 0.2
    for j, (mode, ref, hatch) in enumerate([("paper", "float", None), ("fine", "float", None),
                                           ("paper", "exact", "////"), ("fine", "exact", "////")]):
        vals = [rows[nm]["accuracy"][f"ecog_like/{mode}/w16"][ref] for nm in config.WINDOWS]
        c = S.MODE_COLOR[mode]
        ax.bar(x + (j - 1.5) * width, vals, width * 0.92, color=c if ref == "float" else "white", edgecolor=c,
               hatch=hatch, lw=1.0)
    ax.set_xticks(x)
    ax.set_xticklabels([WIN_LABEL[nm] for nm in config.WINDOWS], fontsize=8)
    ax.set_ylabel("PSD SQNR, ECoG-like, W = 16 (dB)")
    ax.legend(handles=[Patch(color=S.S1, label="paper's constants"), Patch(color=S.S2, label="fine constants"),
                       Patch(facecolor=S.NEUTRAL, edgecolor=S.NEUTRAL, label="vs float model"),
                       Patch(facecolor="white", edgecolor=S.INK2, hatch="////", label="vs exact Welch")],
              fontsize=7.0, loc="upper right", ncol=2, columnspacing=1.0)
    top = max(rows[nm]["accuracy"][f"ecog_like/{m}/w16"]["float"] for nm in config.WINDOWS for m in config.MODES)
    ax.set_ylim(0, top * 1.32)
    ex = [rows[nm]["accuracy"][f"ecog_like/{m}/w16"]["exact"] for nm in config.WINDOWS for m in config.MODES]
    _title(ax, f"Against exact Welch every window ends at\n{min(ex):.1f}\u2013{max(ex):.1f} dB with either constant set: "
               "the merge sets it")
    S.panel_label(ax, "c", x=-0.13, y=1.13)
    S.save(fig, out)


# ------------------------------------------------------------------ averaging
def averaging_fig(out) -> None:
    av = load("averaging")
    rows = av["rows"]
    fig, axs = plt.subplots(1, 2, figsize=(10.5, 3.7), gridspec_kw={"wspace": 0.32})
    ax = axs[0]
    k = [r["k"] for r in rows]
    ax.plot(k, [r["theory"] for r in rows], color=S.QUOTED, lw=2.4, label="Welch's formula, Hann, 50 % overlap")
    ax.plot(k, [r["nstd_exact"] for r in rows], "o-", color=S.EXACT, ms=5, lw=1.2, label="exact Welch")
    ax.plot(k, [r["nstd_hw"] for r in rows], "s--", color=S.S1, ms=4.5, lw=1.2, markerfacecolor="white",
            label=f"hardware, paper's constants, W = {av['w']}")
    ax.set_xscale("log", base=2)
    ax.set_yscale("log")
    ax.set_xticks(k)
    ax.set_xticklabels([str(v) for v in k])
    ax.set_yticks([0.15, 0.2, 0.3, 0.4, 0.6, 1.0])
    ax.set_yticklabels(["0.15", "0.2", "0.3", "0.4", "0.6", "1"])
    ax.yaxis.set_minor_formatter(plt.NullFormatter())
    ax.set_xlabel("segments averaged K (Save/Add)")
    ax.set_ylabel("std / mean of a PSD bin (white noise)")
    ax.legend(fontsize=7.6)
    _title(ax, "Save/Add with a shift by log₂K averages as\nWelch predicts: the spread falls as 1/√K")
    S.panel_label(ax, "a", x=-0.15, y=1.13)
    ax = axs[1]
    ax.plot(k, [r["sqnr_float"] for r in rows], "o-", color=S.S1, ms=5, lw=1.4)
    ax.set_xscale("log", base=2)
    ax.set_xticks(k)
    ax.set_xticklabels([str(v) for v in k])
    ax.set_xlabel("segments averaged K")
    ax.set_ylabel("PSD SQNR against the float model (dB)")
    ax.set_ylim(min(r["sqnr_float"] for r in rows) - 3, max(r["sqnr_float"] for r in rows) + 3)
    _title(ax, "One rounding per term costs nothing: the SQNR\neven rises with K as segment errors average out")
    S.panel_label(ax, "b", x=-0.15, y=1.13)
    S.save(fig, out)


# ------------------------------------------------------------------ the constants
def ccssi_constants(out) -> None:
    cc = load("ccssi")
    fig = plt.figure(figsize=(13.0, 7.6))
    gs = fig.add_gridspec(2, 3, width_ratios=[1.25, 1.0, 1.0], hspace=0.48, wspace=0.32)
    # (a) the realised twiddles on the arc
    ax = fig.add_subplot(gs[:, 0])
    th = np.linspace(-2, 50, 300) * np.pi / 180
    ax.plot(np.cos(th), np.sin(th), color=S.INK2, lw=0.8)
    for r in range(9):
        a = r * np.pi / 32
        ax.plot([0.94 * np.cos(a), 1.05 * np.cos(a)], [0.94 * np.sin(a), 1.05 * np.sin(a)], color="#c8c8c8", lw=0.8,
                zorder=1)
        ax.text(1.07 * np.cos(a), 1.07 * np.sin(a), f"r = {r}", fontsize=7.2, color=S.INK2, va="center")
    for mode, mk in (("paper", "o"), ("fine", "s")):
        rows = cc["sets"][mode]["rows"]
        z = np.array([complex(rw["a"], rw["b"]) * rw["N"] / 2 ** cc["limits"]["E"] for rw in rows])
        ax.plot(z.real, z.imag, mk, color=S.MODE_COLOR[mode], ms=6.5 if mode == "paper" else 5,
                markerfacecolor=S.MODE_COLOR[mode] if mode == "paper" else "white", markeredgewidth=1.3,
                label=("Table 1" if mode == "paper" else "fine") + ": (a + jb) N / 2\u00b9\u2074", zorder=4)
    tz = np.exp(1j * np.arange(9) * np.pi / 32)
    ax.plot(tz.real, tz.imag, "x", color=S.EXACT, ms=7, mew=1.4, label="exact exp(jrπ/32)", zorder=5)
    ax.set_aspect("equal")
    ax.set_xlim(0.62, 1.16)
    ax.set_ylim(-0.04, 0.79)
    ax.set_xlabel("real")
    ax.set_ylabel("imaginary")
    ax.legend(fontsize=7.4, loc="lower left", bbox_to_anchor=(0.0, 0.0))
    pr = cc["sets"]["paper"]["rows"]
    worst = max(pr, key=lambda rw: rw["rotation_error"])
    _title(ax, f"Table 1 places r = 5, 6, 7 off their angles\n(r = {worst['r']}: {abs(worst['angle_error']) * 180 / np.pi:.2f}°, "
               f"rotation error {worst['rotation_error']:.3f})")
    S.panel_label(ax, "a", x=-0.12, y=1.07)
    # (b) rotation error per r
    ax = fig.add_subplot(gs[0, 1])
    rr = np.arange(1, 9)
    for j, mode in enumerate(config.MODES):
        rows = cc["sets"][mode]["rows"]
        ax.bar(rr + (j - 0.5) * 0.38, [rows[r]["rotation_error"] for r in rr], 0.36, color=S.MODE_COLOR[mode],
               label=S.MODE_LABEL[mode])
    ax.set_yscale("log")
    ax.set_xticks(rr)
    ax.set_xlabel("angle index r (θ = r · 5.625°)")
    ax.set_ylabel("|G N / 2¹⁴ − exp(jθ)|")
    ax.legend(fontsize=7.2, loc="upper left")
    fe = cc["sets"]["fine"]["cost"]["max_error"]
    _title(ax, f"Worst rotation error {cc['sets']['paper']['cost']['max_error']:.3f} (Table 1)\nagainst {fe:.4f} (fine)")
    S.panel_label(ax, "b", x=-0.2, y=1.15)
    # (c) design space
    ax = fig.add_subplot(gs[0, 2])
    ds = cc["design_space"]
    ax.plot([r["adders"] for r in ds], [r["max_error"] for r in ds], "o-", color=S.NEUTRAL, ms=4, lw=1.1,
            label="common radius 2^P (P = 3..14)")
    for r in ds:
        if r["P"] in (3, 6, 9, 12, 14):
            ax.text(r["adders"] + 1.2, r["max_error"] * 1.15, f"P = {r['P']}", fontsize=6.8, color=S.INK2)
    for mode, mk in (("paper", "*"), ("fine", "*")):
        c = cc["sets"][mode]["cost"]
        ax.plot(c["rotation_adders"] + c["normaliser_adders"], c["max_error"], mk, color=S.MODE_COLOR[mode], ms=13,
                markeredgecolor="white", label=f"{S.MODE_LABEL[mode]}", zorder=5)
    ax.set_yscale("log")
    ax.set_xlabel("shift-add adders, 8 fixed rotations + normalisers")
    ax.set_ylabel("worst rotation error")
    ax.legend(fontsize=7.0, loc="lower left")
    pc, fc = cc["sets"]["paper"]["cost"], cc["sets"]["fine"]["cost"]
    same = pc["rotation_adders"] + pc["normaliser_adders"] == fc["rotation_adders"] + fc["normaliser_adders"]
    ratio = pc["max_error"] / fc["max_error"]
    _title(ax, (f"Same {pc['rotation_adders'] + pc['normaliser_adders']} adders, " if same else "") +
           f"{ratio:.0f}\u00d7 smaller error: the fine set beats\nthe common-radius sets; Table 1 lies far above them")
    S.panel_label(ax, "c", x=-0.2, y=1.15)
    # (d) Fig. 5 gains
    ax = fig.add_subplot(gs[1, 1:])
    g = cc["fig5"]["gains"]
    r_ = [x["r"] for x in g]
    ax.bar(np.array(r_) - 0.2, [x["series"] for x in g], 0.38, color=S.QUOTED, label="blocks of Fig. 5 taken in series")
    ax.bar(np.array(r_) + 0.2, [x["per_R"] for x in g], 0.38, color=S.S4, label="divided by the group radius R")
    ax.axhline(1, color=S.EXACT, lw=0.8)
    ax.set_yscale("log")
    ax.set_ylim(0.7, 600)
    ax.set_xticks(r_)
    ax.set_xticklabels([f"r = {x['r']}\ngroup {x['group']}" for x in g], fontsize=7.4)
    ax.set_ylabel("twiddle gain |G| × scaling")
    ax.legend(fontsize=7.4, loc="upper right")
    _title(ax, f"Fig. 5 as drawn: the twiddle gains spread {cc['fig5']['series_spread']:.1f}× (in series) or "
               f"{cc['fig5']['per_R_spread']:.2f}× (per radius); the models here use one normaliser per angle")
    S.panel_label(ax, "d", x=-0.08, y=1.15)
    S.save(fig, out)


# ------------------------------------------------------------------ photographs, drawn to one scale
def _photo_rows(names, split=4, gap=60):
    shapes = {n: images.load(n).shape for n in names}
    order = sorted(names, key=lambda n: -shapes[n][0])
    rows = [order[:split], order[split:]]
    widths = [sum(shapes[n][1] for n in r) + gap * (len(r) - 1) for r in rows]
    return rows, shapes, widths


def photographs(out) -> None:
    ph = load("photos")
    info = {r["name"]: r for r in ph["rows"]}
    names = [r["name"] for r in ph["rows"]]
    gap, lab = 60, 150
    rows, shapes, widths = _photo_rows(names, gap=gap)
    Wt = max(widths)
    heights = [max(shapes[n][0] for n in r) for r in rows]
    Ht = sum(heights) + lab * len(rows) + 40
    fig = plt.figure(figsize=(13.0, 13.0 * Ht / Wt + 0.6))
    ax = fig.add_axes([0, 0, 1, 1 - 0.6 / (13.0 * Ht / Wt + 0.6)])
    ax.set_xlim(0, Wt)
    ax.set_ylim(0, Ht)
    ax.set_aspect("equal")
    ax.axis("off")
    y = Ht
    for r, wrow, hrow in zip(rows, widths, heights):
        x = (Wt - wrow) / 2
        base = y - hrow
        for n in r:
            img = images.load(n)
            h, w = img.shape
            ax.imshow(img, cmap="gray", vmin=0, vmax=255, extent=(x, x + w, base, base + h), interpolation="lanczos")
            ax.add_patch(Rectangle((x, base), w, h, facecolor="none", edgecolor=S.INK2, lw=0.5))
            i = info[n]
            ax.text(x + w / 2, base - 22, f"{n.replace('_', ' ')}", ha="center", va="top", fontsize=7.6, color=S.INK,
                    fontweight="bold")
            ax.text(x + w / 2, base - 70, f"{w} × {h}, K = {i['k']}", ha="center", va="top", fontsize=7.0,
                    color=S.INK2)
            x += w + gap
        y = base - lab
    fig.suptitle("Twelve test photographs at their own sizes, drawn to one scale: each row of pixels is one record "
                 "of the estimator", x=0.01, ha="left", fontsize=10, y=1.0)
    S.save(fig, out)


def photo_spectra(out) -> None:
    ph = load("photos")
    sp = ph["spectra"]
    names = [r["name"] for r in ph["rows"]]
    fig, axs = plt.subplots(3, 4, figsize=(13.0, 8.8), sharex=True)
    f = np.arange(65) / 128
    k = slice(1, 65)
    lifted, floor12 = 0, []
    for ax, n in zip(axs.ravel(), names):
        s = sp[n]
        ex = np.array(s["exact"])[k]
        fl = np.array(s["float/w16"])[k]
        h12 = np.array(s["paper/w12"])[k]
        h16 = np.array(s["paper/w16"])[k]
        ax.loglog(f[k], ex, color=S.EXACT, lw=2.4, label="exact Welch")
        ax.loglog(f[k], fl, color=S.FLOAT, lw=1.3, ls="--", label="float model (8-tap merge)", zorder=4)
        ax.loglog(f[k], np.where(h12 > 0, h12, np.nan), color=W_COLOR[12], lw=1.0, label="hardware, W = 12", zorder=3)
        ax.loglog(f[k], np.where(h16 > 0, h16, np.nan), color=W_COLOR[16], lw=1.0, label="hardware, W = 16", zorder=3)
        lift = float(np.max(10 * np.log10(fl / ex)))
        lifted += lift > 3
        pos = np.concatenate([ex, fl, h12[h12 > 0]])
        ax.set_ylim(pos.min() / 3, pos.max() * 3)
        ax.text(0.97, 0.95, n.replace("_", " "), transform=ax.transAxes, ha="right", va="top", fontsize=8.2,
                fontweight="bold", color=S.INK)
        ax.text(0.97, 0.85, f"\u03b1 = {s['slope_exact']:.2f} (exact)\n{s['slope_paper/w12']:.2f} / "
                            f"{s['slope_paper/w16']:.2f} (W = 12 / 16)\nmerge lift \u2264 {lift:.1f} dB",
                transform=ax.transAxes, fontsize=6.8, color=S.INK2, va="top", ha="right", linespacing=1.15)
        if float(np.max(np.abs(10 * np.log10(np.where(h12 > 0, h12, np.nan) / fl)))) > 3:
            floor12.append(n.replace("_", " "))
        ax.tick_params(labelsize=7)
    for ax in axs[-1]:
        ax.set_xlabel("cycles per pixel")
    for ax in axs[:, 0]:
        ax.set_ylabel("PSD (8-bit luma\u00b2)")
    h, l_ = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l_, loc="upper center", ncol=4, fontsize=8, bbox_to_anchor=(0.5, 0.965), frameon=False)
    fl12 = (f" (W = 12 adds a rounding floor in {', '.join(floor12)})" if floor12 else "")
    fig.suptitle(f"Row spectra, paper's constants, Hann: the hardware follows the float model of the algorithm{fl12};"
                 f"\nin {lifted} of {len(names)} photographs the 8-tap merge lifts the weak high-frequency bins more "
                 "than 3 dB above exact Welch, at both word lengths", x=0.01, ha="left", fontsize=10, y=1.02)
    fig.tight_layout(rect=(0, 0, 1, 0.93), h_pad=0.6, w_pad=0.8)
    S.save(fig, out)


def photo_sqnr(out) -> None:
    ph = load("photos")
    rows = sorted(ph["rows"], key=lambda r: r["shape"][0] * r["shape"][1])
    ws = ph["ws"]
    cols = [(m, w) for m in config.MODES for w in ws]
    M = np.array([[r["results"][f"{m}/w{w}"]["sqnr_float"] for (m, w) in cols] for r in rows])
    E = np.array([[r["results"][f"paper/w{w}"]["sqnr_exact"] for w in ws] + [r["merge_sqnr"]] for r in rows])
    fig, axs = plt.subplots(1, 2, figsize=(13.0, 6.2), gridspec_kw={"width_ratios": [len(cols), len(ws) + 1],
                                                                     "wspace": 0.08})
    for ax, data, labels, cmap, ttl in (
            (axs[0], M, [f"W = {w}" for (_, w) in cols], "Blues",
             "Against the float model of the algorithm (the cost of the word length)"),
            (axs[1], E, [f"W = {w}" for w in ws] + ["merge\nlimit"], "Greys",
             "Against exact Welch, paper's constants")):
        ax.imshow(data, cmap=cmap, aspect="auto", vmin=np.nanmin(data) - 8, vmax=np.nanmax(data) + 4)
        for i in range(data.shape[0]):
            for j in range(data.shape[1]):
                v = data[i, j]
                frac = (v - (np.nanmin(data) - 8)) / (np.nanmax(data) + 12 - np.nanmin(data))
                ax.text(j, i, f"{v:.1f}", ha="center", va="center", fontsize=7.6,
                        color="white" if frac > 0.62 else S.INK)
        ax.set_xticks(range(data.shape[1]))
        ax.set_xticklabels(labels, fontsize=7.8)
        ax.tick_params(length=0)
        ax.grid(False)
        for sp_ in ax.spines.values():
            sp_.set_visible(False)
        ax.set_title(ttl, loc="left", fontsize=9, fontweight="normal", pad=20)
    axs[0].set_yticks(range(len(rows)))
    axs[0].set_yticklabels([f"{r['name'].replace('_', ' ')}  {r['shape'][1]}×{r['shape'][0]}" for r in rows],
                           fontsize=7.8)
    axs[1].set_yticks([])
    for j, m in enumerate(config.MODES):
        axs[0].text(j * len(ws) + (len(ws) - 1) / 2, -0.62, S.MODE_LABEL[m], ha="center", va="bottom", fontsize=8.2,
                    color=S.MODE_COLOR[m], fontweight="bold")
    axs[0].axvline(len(ws) - 0.5, color="white", lw=3)
    axs[1].axvline(len(ws) - 0.5, color="white", lw=3)
    res = {r["name"]: r["results"] for r in rows}
    per_bit = np.median([(res[n]["paper/w12"]["sqnr_float"] - res[n]["paper/w8"]["sqnr_float"]) / 4 for n in res])
    gain = {m: [res[n][f"{m}/w16"]["sqnr_float"] - res[n][f"{m}/w12"]["sqnr_float"] for n in res] for m in config.MODES}
    fig.suptitle(f"PSD SQNR (dB) of every photograph, rows as records, Hann: about {per_bit:.1f} dB per bit up to "
                 f"W = 12; from W = 12 to 16 the fine constants gain {min(gain['fine']):.0f}\u2013"
                 f"{max(gain['fine']):.0f} dB,\nthe paper's {min(gain['paper']):.0f}\u2013{max(gain['paper']):.0f} dB "
                 "(Table 1 rotation errors); against exact Welch every photograph ends at its merge limit",
                 x=0.01, ha="left", fontsize=10, y=1.05)
    S.save(fig, out)


# ------------------------------------------------------------------ resolution ladder
def ladder_fig(out) -> None:
    ld = load("ladder")
    rows = ld["rows"]
    sizes = list(images.SIZES)
    fig = plt.figure(figsize=(13.0, 8.6))
    gs = fig.add_gridspec(2, 4, height_ratios=[1.0, 1.15], hspace=0.45, wspace=0.42)
    # (a) the ladder of one source, to scale; the labels need about 600 px between centres
    ax = fig.add_subplot(gs[0, :])
    src = "motorcycle"
    items = [it for it in images.ladder() if it["source"] == src]
    xs_, x = [], 0.0
    for i, it in enumerate(items):
        w = it["image"].shape[1]
        if i:
            prev_w = items[i - 1]["image"].shape[1]
            x = max(x + 60, xs_[-1] + prev_w / 2 + 600 - w / 2)
        xs_.append(x)
        x += w
    Wt = xs_[-1] + items[-1]["image"].shape[1]
    Ht = max(it["image"].shape[0] for it in items)
    for x0, it in zip(xs_, items):
        h, w = it["image"].shape
        ax.imshow(it["image"], cmap="gray", vmin=0, vmax=255, extent=(x0, x0 + w, 0, h), interpolation="lanczos")
        ax.add_patch(Rectangle((x0, 0), w, h, facecolor="none", edgecolor=S.INK2, lw=0.5))
        r = next(rw for rw in rows if rw["source"] == src and rw["size"] == it["size"] and rw["mode"] == "paper"
                 and rw["w"] == 12)
        ax.text(x0 + w / 2, -35, f"{it['size']}  {w}×{h}", ha="center", va="top", fontsize=7.8, fontweight="bold")
        ax.text(x0 + w / 2, -100, f"K = {r['k']}, {r['segments']:,} segments", ha="center", va="top", fontsize=7.2,
                color=S.INK2)
    ax.set_xlim(-10, Wt + 10)
    ax.set_ylim(-175, Ht + 10)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.text(0.0, 1.04, "One photograph (motorcycle) at five video sizes, drawn to one scale; retina and Hubble deep "
            "field were run the same way", transform=ax.transAxes, fontsize=9.2, ha="left", va="bottom")
    S.panel_label(ax, "a", x=-0.02, y=1.04)
    markers = {"retina": "o", "hubble_deep_field": "s", "motorcycle": "^"}
    xs = np.arange(len(sizes))

    def series(key, src_, w, mode="paper"):
        return np.array([next(rw[key] for rw in rows if rw["source"] == src_ and rw["size"] == sz and rw["mode"] == mode
                              and rw["w"] == w) for sz in sizes])

    gain = np.concatenate([series("sqnr_float", s_, 16) - series("sqnr_float", s_, 12) for s_ in images.LADDER_SOURCES])
    dex = np.concatenate([np.abs(series("sqnr_exact", s_, 16) - series("sqnr_exact", s_, 12))
                          for s_ in images.LADDER_SOURCES])
    dsl = np.concatenate([np.abs(series("slope_hw", s_, 16) - series("slope_hw", s_, 12)) for s_ in images.LADDER_SOURCES])
    panels = [("sqnr_float", "PSD SQNR against the float model (dB)",
               f"Against the float model: W = 16 adds\n{gain.min():.1f}–{gain.max():.1f} dB; larger K adds more"),
              ("sqnr_exact", "PSD SQNR against exact Welch (dB)",
               f"Against exact Welch: W changes ≤ {dex.max():.1f} dB;\nlarger photographs, larger K, higher SQNR"),
              ("slope", "spectral slope α",
               f"The merge, not W, flattens steep\nspectra: \u03b1 moves \u2264 {dsl.max():.2f} with W"),
              ("clocks_per_pixel", "clocks per pixel",
               "Clocks per pixel grow with K\ntowards 794/64 = 12.4")]
    for j, (key, ylab, ttl) in enumerate(panels):
        ax = fig.add_subplot(gs[1, j])
        for s_ in images.LADDER_SOURCES:
            mk = markers[s_]
            if key == "slope":
                ax.plot(xs, series("slope_exact", s_, 12), color=S.EXACT, marker=mk, lw=1.4, ms=5)
                ax.plot(xs, series("slope_hw", s_, 12), color=W_COLOR[12], marker=mk, lw=1.1, ms=4.5)
                ax.plot(xs, series("slope_hw", s_, 16), color=W_COLOR[16], marker=mk, lw=1.1, ms=4.5, ls="--",
                        markerfacecolor="white")
            elif key == "clocks_per_pixel":
                ax.plot(xs, series(key, s_, 12), color=S.INK2, marker=mk, lw=1.1, ms=5)
            else:
                ax.plot(xs, series(key, s_, 12), color=W_COLOR[12], marker=mk, lw=1.3, ms=5)
                ax.plot(xs, series(key, s_, 16), color=W_COLOR[16], marker=mk, lw=1.3, ms=5, ls="--",
                        markerfacecolor="white")
        if key == "clocks_per_pixel":
            ax.axhline(794 / 64, color=S.QUOTED, lw=0.8, ls=":")
        ax.set_xticks(xs)
        ax.set_xticklabels(sizes, fontsize=7.6)
        ax.set_ylabel(ylab, fontsize=8)
        _title(ax, ttl, fs=8.4)
        S.panel_label(ax, "bcde"[j], x=-0.3, y=1.2)
    handles = [Line2D([], [], color=W_COLOR[12], lw=1.3, label="W = 12, paper's constants"),
               Line2D([], [], color=W_COLOR[16], lw=1.3, ls="--", label="W = 16, paper's constants"),
               Line2D([], [], color=S.EXACT, lw=1.4, label="exact Welch (slope)")]
    handles += [Line2D([], [], color=S.INK2, marker=m, lw=0, label=s_.replace("_", " ")) for s_, m in markers.items()]
    fig.legend(handles=handles, loc="lower center", ncol=6, fontsize=7.8, bbox_to_anchor=(0.5, -0.02), frameon=False)
    S.save(fig, out)


# ------------------------------------------------------------------ implementation
def implementation(out) -> None:
    ys = load("yosys_xc7")
    act = load("rtl_activity")
    bud = load("budget")
    fig = plt.figure(figsize=(13.0, 7.8))
    gs = fig.add_gridspec(2, 2, hspace=0.5, wspace=0.28)
    # (a) LUT and FF against W
    ax = fig.add_subplot(gs[0, 0])
    for mode in config.MODES:
        rr = sorted([r for r in ys if r["mode"] == mode], key=lambda r: r["w"])
        w = [r["w"] for r in rr]
        _mode_line(ax, w, [r["total"]["LUT"] for r in rr], mode, label=f"LUT, {S.MODE_LABEL[mode]}")
        _mode_line(ax, w, [r["total"]["FF"] for r in rr], mode, ls="--", label=f"FF, {S.MODE_LABEL[mode]}")
    ax.axhline(PAPER_TABLE5["LUT"], color=S.QUOTED, lw=1.0, ls="-.")
    ax.axhline(PAPER_TABLE5["FF"], color=S.QUOTED, lw=1.0, ls=":")
    ax.text(8.0, PAPER_TABLE5["FF"] + 170, f"paper, Table 5: {PAPER_TABLE5['LUT']} LUT, {PAPER_TABLE5['FF']} FF "
            "(Artix-7, Vivado; quoted)", ha="left", fontsize=7.2, color=S.INK2)
    ax.set_xlabel("word length W (bits)")
    ax.set_ylabel("cells (Yosys synth_xilinx, xc7)")
    ax.set_xticks([r["w"] for r in ys if r["mode"] == "paper"])
    ax.set_ylim(0, 8400)
    ax.legend(fontsize=7.0, loc="upper left", ncol=2)
    ax.text(0.99, 0.03, "DSP48E1: 0 in every build", transform=ax.transAxes, ha="right", fontsize=7.6, color=S.INK)
    _title(ax, "No DSP slice at any W; logic grows about linearly with W\n(Yosys counts, not Vivado: see the README)")
    S.panel_label(ax, "a", x=-0.12, y=1.15)
    # (b) where the LUTs go (paper's constants)
    ax = fig.add_subplot(gs[0, 1])
    rr = sorted([r for r in ys if r["mode"] == "paper"], key=lambda r: r["w"])
    w = np.arange(len(rr))
    lane = np.array([r["modules"]["mbw_lane"][0]["LUT"] for r in rr])
    tot = np.array([r["total"]["LUT"] for r in rr])
    ax.bar(w, lane, 0.6, color=S.MR_EDGE, label="CCSSI lane (mbw_lane)")
    ax.bar(w, tot - lane, 0.6, bottom=lane, color=S.S1, alpha=0.55, label="control, butterfly, filters, Save/Add")
    for i, r in enumerate(rr):
        ax.text(i, tot[i] + 60, f"{100 * lane[i] / tot[i]:.0f} %", ha="center", fontsize=7.2, color=S.MR_EDGE)
    ax.set_xticks(w)
    ax.set_xticklabels([f"W = {r['w']}" for r in rr], fontsize=7.8)
    ax.set_ylabel("LUT")
    ax.legend(fontsize=7.2, loc="upper left")
    ax.set_ylim(0, tot.max() * 1.25)
    sh = 100 * lane / tot
    _title(ax, f"Paper's constants: the one CCSSI lane takes {sh.min():.0f}\u2013{sh.max():.0f} % of the LUTs;\n"
               "the rest is control, butterfly, filters and Save/Add")
    S.panel_label(ax, "b", x=-0.12, y=1.15)
    # (c) switching activity per block, LP on and off
    ax = fig.add_subplot(gs[1, 0])
    blocks = list(act["blocks"])
    on = np.array([act["blocks"][b]["total"] for b in blocks]) / 1e3
    off = np.array([act["blocks"][b]["total_without_lp"] for b in blocks]) / 1e3
    y = np.arange(len(blocks))
    ax.barh(y + 0.19, off, 0.36, color=S.NEUTRAL, label="low-power measures off (LP = 0)")
    ax.barh(y - 0.19, on, 0.36, color=S.S3, label="low-power measures on (LP = 1)")
    for i in range(len(blocks)):
        if off[i] > on[i] * 1.005:
            ax.text(off[i] + 8, y[i] + 0.19, f"−{100 * (1 - on[i] / off[i]):.0f} %", va="center", fontsize=7.0,
                    color=S.INK)
    ax.set_yticks(y)
    ax.set_yticklabels(blocks, fontsize=7.6)
    ax.invert_yaxis()
    ax.set_xlabel("register-bit toggles (thousands), 14 chunks of w16_paper_hann_k4")
    ax.legend(fontsize=7.2, loc="lower right")
    tot_on, tot_off = act["total"], act["total_without_lp"]
    _title(ax, f"Read enables, operand isolation and gated lane registers:\n{100 * (1 - tot_on / tot_off):.1f} % "
               "fewer toggles in total (Icarus Verilog, measured)")
    S.panel_label(ax, "c", x=-0.32, y=1.15)
    # (d) memory
    ax = fig.add_subplot(gs[1, 1])
    mem = bud["memory"]
    keys = list(mem[0]["bits"])
    cols = [S.S1, S.MEM_EDGE, S.S3, S.S4, S.S2]
    bottom = np.zeros(len(mem))
    xw = np.arange(len(mem))
    for k_, c in zip(keys, cols):
        v = np.array([m["bits"][k_] for m in mem]) / 1024
        ax.bar(xw, v, 0.6, bottom=bottom, color=c, label=f"{k_}: {mem[0]['words'][k_]} words")
        bottom += v
    for i, m in enumerate(mem):
        ax.text(i, bottom[i] + 0.3, f"{m['total_bits'] / 1024:.1f} kbit", ha="center", fontsize=7.2)
    ax.set_xticks(xw)
    ax.set_xticklabels([f"W = {m['w']}" for m in mem], fontsize=7.8)
    ax.set_ylabel("memory (kbit)")
    ax.set_ylim(0, bottom.max() * 1.18)
    ax.legend(fontsize=7.0, loc="upper left")
    _title(ax, "448 words of 2W bits hold a chunk, the previous chunk,\nthe merge buffers and the averages")
    S.panel_label(ax, "d", x=-0.12, y=1.15)
    S.save(fig, out)


# ------------------------------------------------------------------ ordinary multiplication, CORDIC and CCSSI
M_COLOR = {"paper": S.S1, "fine": S.S2, "cordic": S.S3, "mult": S.S4, "mult_lut": S.S4}
M_MARK = {"paper": "o", "fine": "s", "cordic": "^", "mult": "D", "mult_lut": "D"}
M_LABEL = {"paper": "CCSSI, Table 1", "fine": "CCSSI, fine", "cordic": "CORDIC", "mult": "multiplier (DSP)",
           "mult_lut": "multiplier (LUTs)"}


_SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def _sci(x: float, d: int = 1) -> str:
    """0.0765 -> '0.076', 3.29e-05 -> '3.3·10⁻⁵'."""
    if x == 0 or abs(x) >= 1e-3:
        return f"{x:.{d + 1}g}"
    m, e = f"{x:.{d}e}".split("e")
    return f"{m}·10{str(int(e)).translate(_SUP)}"


def _m_line(ax, x, y, m, ls="-", label=None, ms=6, lw=1.7, z=3, hollow=None):
    c = M_COLOR[m]
    hollow = (m == "mult_lut" or ls != "-") if hollow is None else hollow
    ax.plot(x, y, ls=ls, color=c, lw=lw, marker=M_MARK[m], ms=ms, markerfacecolor="white" if hollow else c,
            markeredgecolor=c, markeredgewidth=1.2, label=label, zorder=z)


def lane_accuracy(out) -> None:
    me, la = load("methods"), load("lanes")
    ni = me["cordic"]["ni"]
    cb = me["mult"]["cb"]
    lab = dict(M_LABEL, cordic=f"CORDIC, {ni} micro-rotations", mult=f"multiplier, {cb}-bit coefficients")
    fig = plt.figure(figsize=(13.0, 8.4))
    gs = fig.add_gridspec(2, 2, hspace=0.5, wspace=0.26)
    # (a) rotation error per angle
    ax = fig.add_subplot(gs[0, 0])
    r = np.arange(1, 9)
    for m in ("paper", "fine", "cordic", "mult"):
        _m_line(ax, r, me["rotation"][m]["error"][1:], m, label=lab[m])
    ax.set_yscale("log")
    ax.set_xticks(r)
    ax.set_xticklabels([f"{k}π/32" for k in r], fontsize=7.4)
    ax.set_xlabel("twiddle angle rπ/32 (r = 0 is exact in every lane)")
    ax.set_ylabel("rotation error |realised − exact|")
    ax.set_ylim(2e-6, 2.0)
    ax.legend(loc="upper left", ncol=2, fontsize=7.4)
    e = {m: me["rotation"][m]["max"] for m in config.METHODS}
    _title(ax, f"Worst rotation error: Table 1 {_sci(e['paper'])}, fine {_sci(e['fine'])},\n"
               f"CORDIC-{ni} {_sci(e['cordic'])}, multiplier {_sci(e['mult'])}")
    S.panel_label(ax, "a")
    # (b) accuracy against LUTs (W = 16)
    ax = fig.add_subplot(gs[0, 1])
    lanes16 = {x["variant"]: x for x in la["lanes"] if x["w"] == 16}
    fs = {x["ni"]: x["fft_snr_w16"] for x in me["cordic_sweep"]}
    cs = sorted(la["cordic_sweep"], key=lambda x: x["NI"])
    ax.plot([x["LUT"] for x in cs], [fs[x["NI"]] for x in cs], "-", color=M_COLOR["cordic"], lw=1.4, zorder=2)
    _m_line(ax, [x["LUT"] for x in cs], [fs[x["NI"]] for x in cs], "cordic", ls="none", label="CORDIC, NI micro-rotations")
    for x in cs:
        steep = x["NI"] <= ni
        ax.annotate(f"{x['NI']}", (x["LUT"], fs[x["NI"]]), xytext=(-7, -1) if steep else (4, -10),
                    textcoords="offset points", fontsize=7, color=M_COLOR["cordic"], ha="right" if steep else "left",
                    va="center" if steep else "baseline")
    fm = {x["cb"]: x["fft_snr_w16"] for x in me["mult_sweep"]}
    ms_ = sorted(la["mult_sweep"], key=lambda x: x["cb"]) + [dict(lanes16["mult_lut"], cb=me["mult"]["cb"])]
    ax.plot([x["LUT"] for x in ms_], [fm[x["cb"]] for x in ms_], "--", color=M_COLOR["mult"], lw=1.4, zorder=2)
    _m_line(ax, [x["LUT"] for x in ms_], [fm[x["cb"]] for x in ms_], "mult_lut", ls="none",
            label="multiplier (LUTs), coefficient bits")
    for x in ms_:
        ax.annotate(f"{x['cb']}", (x["LUT"], fm[x["cb"]]), xytext=(-12, 4), textcoords="offset points", fontsize=7,
                    color=M_COLOR["mult"])
    cp = me["ccssi_points"]
    for m in ("paper", "fine"):
        _m_line(ax, [lanes16[m]["LUT"]], [cp[m]["fft_snr_w16"]], m, ls="none", ms=9, label=lab[m], hollow=False)
    md = lanes16["mult"]
    _m_line(ax, [md["LUT"]], [fm[me["mult"]["cb"]]], "mult", ls="none", ms=8, label=f"multiplier (DSP): +{md['DSP48E1']} DSP48E1",
            hollow=False)
    ax.set_xlabel("LUTs of the lane, W = 16 (Yosys synth_xilinx)")
    ax.set_ylabel("FFT SNR at W = 16 (dB)")
    ax.legend(loc="center left", bbox_to_anchor=(0.0, 0.5), fontsize=7.0)
    ax.margins(x=0.06, y=0.08)
    tgt = cp["fine"]["fft_snr_w16"]
    best = {"CORDIC": min((x for x in cs if fs[x["NI"]] >= tgt), key=lambda x: x["LUT"]),
            "LUT mult.": min((x for x in ms_ if fm[x["cb"]] >= tgt), key=lambda x: x["LUT"])}
    _title(ax, f"At the fine set's FFT SNR ({tgt:.1f} dB): CCSSI {lanes16['fine']['LUT']} LUT,\n"
               f"CORDIC-{best['CORDIC']['NI']} {best['CORDIC']['LUT']}, LUT multiplier ({best['LUT mult.']['cb']} bits) "
               f"{best['LUT mult.']['LUT']}")
    S.panel_label(ax, "b")
    # (c) FFT SNR against W
    ax = fig.add_subplot(gs[1, 0])
    rows = me["fft"]
    ws = sorted({x["w"] for x in rows})
    for m in ("paper", "fine", "cordic", "mult"):
        _m_line(ax, ws, [next(x["snr"] for x in rows if x["method"] == m and x["w"] == w) for w in ws], m, label=lab[m])
    ax.set_xticks(ws)
    ax.set_xlabel("word length W")
    ax.set_ylabel("SNR of the 64-point FFT (dB)")
    ax.legend(loc="upper left", fontsize=7.4)
    top = {m: next(x["snr"] for x in rows if x["method"] == m and x["w"] == ws[-1]) for m in config.METHODS}
    _title(ax, f"FFT alone (W = {ws[-1]}): Table 1 {top['paper']:.1f}, fine {top['fine']:.1f}, "
               f"CORDIC {top['cordic']:.1f},\nmultiplier {top['mult']:.1f} dB: the twiddle error sets each plateau")
    S.panel_label(ax, "c")
    # (d) PSD SQNR of the ECoG-like signal
    ax = fig.add_subplot(gs[1, 1])
    ps = [x for x in me["psd"] if x["signal"] == "ecog_like"]
    for m in ("paper", "fine", "cordic", "mult"):
        _m_line(ax, ws, [next(x["sqnr_float"] for x in ps if x["method"] == m and x["w"] == w) for w in ws], m,
                label=f"{lab[m]}")
        _m_line(ax, ws, [next(x["sqnr_exact"] for x in ps if x["method"] == m and x["w"] == w) for w in ws], m,
                ls="--", ms=4.5, lw=1.2)
    ax.set_xticks(ws)
    ax.set_xlabel("word length W")
    ax.set_ylabel("PSD SQNR, ECoG-like (dB)")
    ax.set_ylim(top=101)
    ax.legend(loc="upper left", fontsize=7.2, ncol=1)
    ax.text(0.98, 0.30, "solid: against the float model\ndashed: against exact Welch", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=7.2, color=S.INK2)
    ex16 = [next(x["sqnr_exact"] for x in ps if x["method"] == m and x["w"] == 16) for m in config.METHODS]
    fl16 = {m: next(x["sqnr_float"] for x in ps if x["method"] == m and x["w"] == 16) for m in config.METHODS}
    _title(ax, f"Estimator (Hann, K = {me['k']}), W = 16: every lane {min(ex16):.1f}–{max(ex16):.1f} dB against exact "
               f"Welch\n(the merge sets it); against the float model {fl16['paper']:.1f}, {fl16['fine']:.1f}, "
               f"{fl16['cordic']:.1f}, {fl16['mult']:.1f} dB in legend order")
    S.panel_label(ax, "d")
    S.save(fig, out)


def lane_cost(out) -> None:
    la, me = load("lanes"), load("methods")
    ni = me["cordic"]["ni"]
    lab = dict(M_LABEL, cordic=f"CORDIC, {ni} micro-rotations")
    var = ["paper", "fine", "cordic", "mult_lut", "mult"]
    fig = plt.figure(figsize=(13.0, 8.6))
    gs = fig.add_gridspec(2, 2, hspace=0.52, wspace=0.28)
    # (a) the lane alone against W
    ax = fig.add_subplot(gs[0, 0])
    ws = sorted({x["w"] for x in la["lanes"]})
    for v in var:
        _m_line(ax, ws, [next(x["LUT"] for x in la["lanes"] if x["variant"] == v and x["w"] == w) for w in ws], v,
                label=lab[v], ls="--" if v == "mult_lut" else "-")
    for w in ws:
        d = next(x for x in la["lanes"] if x["variant"] == "mult" and x["w"] == w)
        ax.annotate(f"+{d['DSP48E1']} DSP", (w, d["LUT"]), xytext=(0, 7), textcoords="offset points", ha="center",
                    fontsize=6.8, color=M_COLOR["mult"])
    ax.set_xticks(ws)
    ax.set_xlabel("word length W")
    ax.set_ylabel("LUTs of the lane (Yosys)")
    ax.legend(loc="lower right", bbox_to_anchor=(1.0, 0.13), fontsize=7.2)
    l16 = {x["variant"]: x for x in la["lanes"] if x["w"] == 16}
    _title(ax, f"The lane alone, W = 16: CCSSI {l16['paper']['LUT']} / {l16['fine']['LUT']} LUT, CORDIC "
               f"{l16['cordic']['LUT']},\nLUT multipliers {l16['mult_lut']['LUT']}, DSP multipliers "
               f"{l16['mult']['LUT']} LUT + {l16['mult']['DSP48E1']} DSP")
    S.panel_label(ax, "a")
    # (b) the whole estimator, W = 16
    ax = fig.add_subplot(gs[0, 1])
    tops = {x["variant"]: x for x in la["top"] if x["w"] == 16}
    y = np.arange(len(var))[::-1]
    for yy, v in zip(y, var):
        t = tops[v]
        ax.barh(yy, t["lane_LUT"], color=M_COLOR[v], height=0.62, alpha=0.9 if v != "mult_lut" else 0.55,
                edgecolor=M_COLOR[v], hatch="///" if v == "mult_lut" else None)
        ax.barh(yy, t["LUT"] - t["lane_LUT"], left=t["lane_LUT"], color="#d9d9d9", height=0.62, edgecolor="#bdbdbd")
        ax.text(t["LUT"] + 60, yy, f"{t['LUT']:,} LUT, {t['FF']:,} FF" + (f", {t['DSP48E1']} DSP" if t["DSP48E1"] else ""),
                va="center", fontsize=7.4, color=S.INK)
    ax.set_yticks(y)
    ax.set_yticklabels([lab[v] for v in var], fontsize=7.6)
    ax.set_xlabel("LUTs of mbw_top, W = 16 (coloured: the lane; grey: everything else)")
    ax.set_xlim(0, max(t["LUT"] for t in tops.values()) * 1.42)
    ax.grid(axis="y", visible=False)
    rest = [tops[v]["LUT"] - tops[v]["lane_LUT"] for v in var]
    _title(ax, f"The whole estimator, W = 16: the rest of the design is the same\n"
               f"({min(rest):,}–{max(rest):,} LUT); the lane makes the difference")
    S.panel_label(ax, "b")
    # (c) longest register-to-register path
    ax = fig.add_subplot(gs[1, 0])
    cs = sorted(la["cordic_sweep"], key=lambda x: x["NI"])
    _m_line(ax, [x["NI"] for x in cs], [x["path_cells"] for x in cs], "cordic", label="CORDIC, NI micro-rotations")
    for v, ls in (("paper", "-"), ("fine", "--"), ("mult_lut", ":"), ("mult", "-.")):
        ax.axhline(l16[v]["path_cells"], color=M_COLOR[v], lw=1.3, ls=ls, label=f"{lab[v]}: {l16[v]['path_cells']}")
    ax.set_xlabel("CORDIC micro-rotations NI (W = 16)")
    ax.set_ylabel("cells on the longest register-to-register path")
    ax.legend(loc="upper left", fontsize=7.0)
    slope = (cs[-1]["path_cells"] - cs[0]["path_cells"]) / (cs[-1]["NI"] - cs[0]["NI"])
    _title(ax, f"Longest path (LUT, CARRY4, MUXF cells; Yosys ltp): CORDIC-{ni} "
               f"{next(x['path_cells'] for x in cs if x['NI'] == ni)}\nagainst {l16['fine']['path_cells']} for CCSSI; "
               f"about {slope:.1f} cells per micro-rotation")
    S.panel_label(ax, "c")
    # (d) net toggles per lane operation
    ax = fig.add_subplot(gs[1, 1])
    act = {x["variant"]: x for x in la["activity"]["rows"]}
    y = np.arange(len(var))[::-1]
    for yy, v in zip(y, var):
        a = act[v]
        ax.barh(yy, a["toggles_per_op"], color=M_COLOR[v], height=0.62, alpha=0.9 if v != "mult_lut" else 0.55,
                edgecolor=M_COLOR[v], hatch="///" if v == "mult_lut" else None)
        ax.text(a["toggles_per_op"] * 1.02 + 5, yy, f"{a['toggles_per_op']:.0f} ({a['nets']} nets)", va="center",
                fontsize=7.4, color=S.INK)
    ax.set_yticks(y)
    ax.set_yticklabels([lab[v] for v in var], fontsize=7.6)
    ax.set_xlim(0, max(a["toggles_per_op"] for a in act.values()) * 1.35)
    ax.set_xlabel(f"net toggles per lane operation ({la['activity']['ops']} operations of an estimator run, W = 16)")
    ax.grid(axis="y", visible=False)
    _title(ax, f"Switching activity of the mapped lanes: CCSSI {act['paper']['toggles_per_op']:.0f} / "
               f"{act['fine']['toggles_per_op']:.0f}, CORDIC {act['cordic']['toggles_per_op']:.0f},\n"
               f"LUT multipliers {act['mult_lut']['toggles_per_op']:.0f} (zero delay: no glitches; DSP insides not seen)")
    S.panel_label(ax, "d")
    S.save(fig, out)
