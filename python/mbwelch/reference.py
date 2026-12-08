"""Floating-point references.

``welch_exact``        the Welch estimate itself: 128-sample segments, hop 64, periodic window,
                       P(k) = (1/K) sum_s |DFT128(w x_s)(k)|^2 / 128^2, groups of K segments.
                       Includes nothing of the hardware: the target of the whole design.
``welch_float_model``  the hardware's algorithm in double precision: FFT64 of chunks, merge with
                       the same 8-tap half-bin filter, the same window taps.  The difference to
                       ``welch_exact`` is the merge approximation; the difference between the
                       bit-accurate model and this one is the fixed-point error alone.
"""
from __future__ import annotations

import numpy as np

from . import config, merge, window
from .config import Config

N, L = config.N, config.L


def segments(x) -> np.ndarray:
    x = np.asarray(x)
    c = x.shape[-1] // N
    if c < 2:
        return np.zeros(x.shape[:-1] + (0, L), dtype=x.dtype)
    idx = np.arange(c - 1)[:, None] * N + np.arange(L)[None, :]
    return x[..., idx]


def _groups(p, K: int):
    s = p.shape[-2]
    g = s // K
    return p[..., : g * K, :].reshape(p.shape[:-2] + (g, K, L)).mean(axis=-2)


def welch_exact(x, window_name: str = "hann", K: int = 8) -> np.ndarray:
    """Exact Welch estimate (complex or real x), [groups, 128]."""
    seg = segments(np.asarray(x, dtype=complex))
    w = window.time_window(window_name)
    X = np.fft.fft(seg * w, axis=-1) / L
    return _groups(np.abs(X) ** 2, K)


def segment_spectra_float(x, window_name: str = "hann", taps: int = config.FD_TAPS, kind: str = "sinc",
                          exact_window_taps: bool = True) -> np.ndarray:
    x = np.asarray(x, dtype=complex)
    c = x.shape[-1] // N
    ch = x[..., : c * N].reshape(x.shape[:-1] + (c, N))
    X = np.fft.fft(ch, axis=-1) / N
    Y = merge.merge_float(X[..., :-1, :], X[..., 1:, :], taps, kind)
    return window.window_float(Y, window_name, exact_taps=exact_window_taps)


def welch_float_model(x, window_name: str = "hann", K: int = 8, taps: int = config.FD_TAPS,
                      kind: str = "sinc") -> np.ndarray:
    """The hardware algorithm in double precision (exact twiddles, FD taps and window taps)."""
    Yw = segment_spectra_float(x, window_name, taps, kind)
    return _groups(np.abs(Yw) ** 2, K)


def welch_float_cfg(x, cfg: Config) -> np.ndarray:
    return welch_float_model(x, cfg.window, cfg.k)


def welch_exact_cfg(x, cfg: Config) -> np.ndarray:
    return welch_exact(x, cfg.window, cfg.k)


def sqnr_db(ref, test) -> float:
    """10 log10( sum ref^2 / sum (test - ref)^2 ) over all bins and groups (linear power)."""
    ref = np.asarray(ref, dtype=float)
    err = np.asarray(test, dtype=float) - ref
    den = float(np.sum(err ** 2))
    if den == 0:
        return float("inf")
    return 10 * np.log10(float(np.sum(ref ** 2)) / den)


def snr_complex_db(ref, test) -> float:
    ref = np.asarray(ref, dtype=complex)
    den = float(np.sum(np.abs(np.asarray(test) - ref) ** 2))
    return float("inf") if den == 0 else 10 * np.log10(float(np.sum(np.abs(ref) ** 2)) / den)
