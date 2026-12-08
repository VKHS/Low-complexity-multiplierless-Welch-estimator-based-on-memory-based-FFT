"""The whole estimator, bit-accurate: chunks -> FFT64 -> merge -> window -> square -> Save/Add.

A *record* is a stream of samples that starts with a fresh history (``in_first`` of the RTL).
It is cut into 64-sample chunks (a trailing partial chunk is not processed).  Chunk c >= 1 of
a record forms segment s = c - 1 with chunk c - 1, whose spectrum waits in bank M_5.  Segments
are averaged in groups of K = 2^log2k:

    P(k) = sum over the K segments of  round(|Yw(k)|^2 / K)          (Save/Add unit, Eq. 11)

where Yw = window(merge(X1, X2)) and |Yw|^2 = re^2 + im^2 (Square unit, 2W bits).  Each term is
shifted by log2k before it is added, so the accumulator stays 2W bits and needs no divider
(the "fractioned periodograms" of Sec. 2).  A group that is not complete when the record ends
gives no output.

Scale: Y = DFT128(segment)/128, so P(k) estimates (1/K) sum |DFT128(w x_s)(k)|^2 / 128^2 in
input LSB^2 (two-sided, bins k = 0..127, see ``reference.welch_exact``).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import List

import numpy as np

from . import config, fft64, merge, window
from .config import Config
from .fixedpoint import as_i64, in_range, rnd

N, L = config.N, config.L


def square(yr, yi) -> np.ndarray:
    """|Yw|^2 = re^2 + im^2 (2W bits unsigned)."""
    yr, yi = as_i64(yr), as_i64(yi)
    return yr * yr + yi * yi


def chunks_of(x, w: int) -> np.ndarray:
    x = as_i64(x)
    c = x.shape[-1] // N
    if not in_range(x, w):
        raise ValueError(f"input exceeds {w}-bit range")
    return x[..., : c * N].reshape(x.shape[:-1] + (c, N))


@dataclass
class Result:
    psd: np.ndarray                      # [groups, 128] int64, the output words
    segments: int = 0
    groups: int = 0
    stats: dict = field(default_factory=dict)
    seg_psd: np.ndarray = None           # [segments, 128] |Yw|^2 before the Save/Add shift (debug)


def segment_spectra(xr, xi, cfg: Config, stats=None):
    """Windowed segment spectra Yw (bit-accurate) of one record (or a batch of records)."""
    cr, ci = chunks_of(xr, cfg.w), chunks_of(xi, cfg.w)
    Xr, Xi = fft64.fft64_fixed(cr, ci, cfg.mode, cfg.w, stats)
    yr, yi = merge.merge_fixed(Xr[..., :-1, :], Xi[..., :-1, :], Xr[..., 1:, :], Xi[..., 1:, :], cfg.w, stats)
    return window.window_fixed(yr, yi, cfg.window, cfg.w, stats)


def save_add(p_seg: np.ndarray, log2k: int) -> np.ndarray:
    """Groups of K segments -> PSD words (each term rounded by log2k bits, then summed)."""
    k = 1 << log2k
    s = p_seg.shape[-2]
    g = s // k
    terms = rnd(p_seg[..., : g * k, :], log2k)
    return terms.reshape(p_seg.shape[:-2] + (g, k, L)).sum(axis=-2)


def welch_fixed(xr, xi=None, cfg: Config = Config(), keep_segments: bool = False) -> Result:
    """Bit-accurate PSD of one record (``xr``, ``xi`` integer arrays, W-bit)."""
    xr = as_i64(xr)
    xi = np.zeros_like(xr) if xi is None else as_i64(xi)
    stats: dict = {}
    if xr.shape[-1] < 2 * N:
        return Result(np.zeros((0, L), dtype=np.int64), 0, 0, stats)
    yr, yi = segment_spectra(xr, xi, cfg, stats)
    p_seg = square(yr, yi)
    psd = save_add(p_seg, cfg.log2k)
    return Result(psd, p_seg.shape[-2], psd.shape[-2], stats, p_seg if keep_segments else None)


def welch_records(records: List, cfg: Config) -> Result:
    """Several records one after another (the RTL's ``in_first`` starts each)."""
    out, segs, stats = [], 0, {}
    for rec in records:
        if isinstance(rec, tuple):
            r = welch_fixed(rec[0], rec[1], cfg)
        else:
            r = welch_fixed(rec, None, cfg)
        out.append(r.psd)
        segs += r.segments
        for k, v in r.stats.items():
            stats[k] = stats.get(k, 0) + v
    psd = np.concatenate(out, axis=0) if out else np.zeros((0, L), dtype=np.int64)
    return Result(psd, segs, psd.shape[0], stats)


def to_physical(psd, fs: float, window_name: str) -> np.ndarray:
    """PSD words -> one-sided density in LSB^2/Hz (bins 0..64), for plots.

    P(k) ~ |DFT(w x)|^2 / L^2 ; the density is L |DFT(w x)|^2 / (fs sum w^2) = P L^3/(fs sum w^2)."""
    w = window.time_window(window_name)
    dens = np.asarray(psd, dtype=float) * L ** 3 / (fs * np.sum(w ** 2))
    one = dens[..., : L // 2 + 1].copy()
    one[..., 1:L // 2] *= 2
    return one
