"""Merging two chunk spectra into one segment spectrum (Eqs. 7, 8; Figs. 6, 7).

Two consecutive 64-sample chunks x1 (older) and x2 form one 128-sample segment.  With
X1 = FFT64(x1)/64 and X2 = FFT64(x2)/64, the 128-point DFT of the segment, divided by L = 128, is

    Y(2n)   = (X1(n) + X2(n)) / 2                                              (Eq. 7)
    Y(2n+1) = (X1(n + 1/2) - X2(n + 1/2)) / 2 = D(n + 1/2),  D = (X1 - X2)/2      (Eq. 8)

The half-bin values are the DTFT of the chunk half-way between two FFT bins, a half-sample
fractional delay along the frequency axis.  Exactly,

    D(n + 1/2) = sum_d K(d) D(n + d),   K(d) = (1 + j cot(pi (d - 1/2)/64)) / 64  ~  j / (pi (d - 1/2))

The hardware keeps the eight taps d = -3 ... 4 ("bidirectional": four bins on each side of the
half-bin point, constant group delay; Fig. 6 shows the matching z^-4 of the even path).  The
kernel is antisymmetric about d = 1/2, so the eight taps fold into four coefficients and four
pre-subtractions:

    O(n) = -j sum_{p=0}^{3} c_p [D(n - p) - D(n + 1 + p)],    c_p = 2 / (pi (2p + 1))

(c = 0.6366, 0.2122, 0.1273, 0.0909; the -j is a swap of real and imaginary part and one sign).
Bins are circular (mod 64).
"""
from __future__ import annotations

import math

import numpy as np

from . import ccssi, config
from .fixedpoint import as_i64, rnd, sat, vn_half

N = config.N


# ---------------------------------------------------------------- bit-accurate hardware
def sum_diff(x1r, x1i, x2r, x2i):
    """E = (X1 + X2)/2 and D = (X1 - X2)/2 per component, von Neumann rounding (BF selector + BF2)."""
    x1r, x1i, x2r, x2i = map(as_i64, (x1r, x1i, x2r, x2i))
    return (vn_half(x1r + x2r), vn_half(x1i + x2i)), (vn_half(x1r - x2r), vn_half(x1i - x2i))


def fd_pairs(dr, di, n: int):
    """Pre-subtracted pairs S_p = D(n-p) - D(n+1+p), p = 0..3 (W+1 bits)."""
    out = []
    for p in range(config.FD_TAPS // 2):
        a, b = (n - p) % N, (n + 1 + p) % N
        out.append((dr[..., a] - dr[..., b], di[..., a] - di[..., b]))
    return out


def fd_filter_fixed(dr, di, w: int, stats=None):
    """Odd bins O(n), n = 0..63, from D(k) (bit-accurate: exact lane products, one rounding)."""
    dr, di = as_i64(dr), as_i64(di)
    orr = np.zeros_like(dr)
    oi = np.zeros_like(di)
    for n in range(N):
        accr = np.zeros(dr.shape[:-1], dtype=np.int64)
        acci = np.zeros_like(accr)
        for p, (sr, si) in enumerate(fd_pairs(dr, di, n)):
            pr, pi = ccssi.lane(sr, si, 0, 0, 1, ccssi.FD_C[p], "fine")
            accr = accr + pr
            acci = acci + pi
        ur, ui = rnd(accr, config.E), rnd(acci, config.E)
        vr, vi = ui, -ur                                   # -j * u
        if stats is not None:
            stats["sat_fd"] = stats.get("sat_fd", 0) + int(np.count_nonzero(vr != sat(vr, w))) + \
                int(np.count_nonzero(vi != sat(vi, w)))
        orr[..., n], oi[..., n] = sat(vr, w), sat(vi, w)
    return orr, oi


def merge_fixed(x1r, x1i, x2r, x2i, w: int, stats=None):
    """Segment spectrum Y(k), k = 0..127 (bit-accurate), from two chunk spectra."""
    (er, ei), (dr, di) = sum_diff(x1r, x1i, x2r, x2i)
    orr, oi = fd_filter_fixed(dr, di, w, stats)
    yr = np.empty(er.shape[:-1] + (2 * N,), dtype=np.int64)
    yi = np.empty_like(yr)
    yr[..., 0::2], yi[..., 0::2] = er, ei
    yr[..., 1::2], yi[..., 1::2] = orr, oi
    return yr, yi


# ---------------------------------------------------------------- floating-point kernels (study)
def kernel_exact(d, n: int = N) -> np.ndarray:
    """Exact half-bin interpolation weights K(d) of an n-point DFT."""
    d = np.asarray(d, dtype=float)
    return (1 + 1j / np.tan(np.pi * (d - 0.5) / n)) / n


def fd_kernel(taps: int, kind: str = "sinc"):
    """Half-bin kernel over bin offsets ``d`` -> (d, weights) for ``taps`` taps.

    kind = 'sinc'            j/(pi (d - 1/2)), centred (d = -taps/2+1 .. taps/2 for even taps;
                             odd tap counts keep one more tap below the half-bin point)
           'exact'           the exact weights K(d) truncated to the same taps
           'unidirectional'  sinc weights on d = -(taps-1) .. 0 only (one-sided)
           'lagrange'        maximally flat half-sample interpolator on the centred taps,
                             applied to the sign-alternated spectrum
    """
    if taps < 1:
        raise ValueError("taps >= 1")
    if kind == "unidirectional":
        d = np.arange(-(taps - 1), 1)
    else:
        start = -(taps // 2 - 1) if taps % 2 == 0 else -((taps - 1) // 2)
        d = np.arange(start, start + taps)
    if kind == "sinc" or kind == "unidirectional":
        wgt = 1j / (np.pi * (d - 0.5))
    elif kind == "exact":
        wgt = kernel_exact(d)
    elif kind == "lagrange":
        tau = 0.5
        h = np.array([np.prod([(tau - dj) / (di - dj) for dj in d if dj != di]) for di in d])
        # sign-alternated form: K(d) ~ -j (-1)^d h(d) (see module docstring of the sinc case)
        wgt = -1j * ((-1.0) ** d) * h
    else:
        raise ValueError(kind)
    return d, wgt


def half_bin(Dk, taps: int = config.FD_TAPS, kind: str = "sinc") -> np.ndarray:
    """D(n + 1/2), n = 0..63, from D(k) with a truncated kernel (float, circular)."""
    Dk = np.asarray(Dk, dtype=complex)
    if kind == "full":
        d = np.arange(N)
        out = np.zeros_like(Dk)
        wgt = kernel_exact(d - 0)
        for dd, ww in zip(d, wgt):
            out = out + ww * np.roll(Dk, -dd, axis=-1)
        return out
    d, wgt = fd_kernel(taps, kind)
    out = np.zeros_like(Dk)
    for dd, ww in zip(d, wgt):
        out = out + ww * np.roll(Dk, -int(dd), axis=-1)
    return out


def half_bin_exact(Dk) -> np.ndarray:
    """Exact D(n + 1/2) through the time domain (reference)."""
    Dk = np.asarray(Dk, dtype=complex)
    d = np.fft.ifft(Dk, axis=-1)
    return np.fft.fft(d * np.exp(-1j * np.pi * np.arange(N) / N), axis=-1)


def merge_float(X1, X2, taps: int = config.FD_TAPS, kind: str = "sinc") -> np.ndarray:
    """Floating-point merge of chunk spectra (X = FFT/64) -> Y = DFT128/128."""
    X1 = np.asarray(X1, dtype=complex)
    X2 = np.asarray(X2, dtype=complex)
    E_ = (X1 + X2) / 2
    D_ = (X1 - X2) / 2
    Y = np.empty(X1.shape[:-1] + (2 * N,), dtype=complex)
    Y[..., 0::2] = E_
    Y[..., 1::2] = half_bin_exact(D_) if kind == "exact_full" else half_bin(D_, taps, kind)
    return Y


def kept_energy(taps: int) -> float:
    """Share of the kernel energy (sum |K|^2 = 1) that a centred sinc kernel keeps."""
    d, wgt = fd_kernel(taps, "sinc")
    return float(np.sum(np.abs(wgt) ** 2))


def frequency_response(taps: int = config.FD_TAPS, n: int = 512):
    """Response and group delay of the real symmetric half-sample interpolator h(d) = sinc(d - 1/2)
    (the sign-alternated form of the kernel), d = 0 .. taps-1 as an FIR (Fig. 7)."""
    start = -(taps // 2 - 1)
    d = np.arange(start, start + taps)
    h = np.sinc(d - 0.5)
    wv = np.linspace(0, np.pi, n, endpoint=False)
    E_ = np.exp(-1j * np.outer(wv, np.arange(taps)))
    H = E_ @ h
    with np.errstate(divide="ignore", invalid="ignore"):
        gd = np.real((E_ @ (np.arange(taps) * h)) / H)
    return {"taps": taps, "h": h, "offsets": d, "w": wv, "H": H, "group_delay": gd,
            "c": [2 / (math.pi * (2 * p + 1)) for p in range(taps // 2)]}
