"""Memory-based 64-point FFT: four banks, three radix-4 passes, radix-2^2 butterfly, CCSSI twiddles.

Index and banks
---------------
A sample index i = 16 n2 + 4 n1 + n0 (base-4 digits) lives in bank

    bank(i) = (n0 + n1 + n2) mod 4          address(i) = 4 n2 + n1          (16 words per bank)

The four operands of every radix-4 butterfly differ in exactly one digit, so they sit in four
different banks in every pass (conflict free): one clock reads all four, one clock writes all
four.  The "barrel shifter" rotates the four bank ports by the digit sum of the butterfly's
base index so that lane m of the butterfly sees operand m (Fig. 1, Fig. 8).

Passes (radix-4 decimation in frequency, in place; CH-1, CH-2, CH-3 of the paper)
--------------------------------------------------------------------------------
pass 0, t = 0..15 :  operands  t + 16 m             twiddle of output q:  W64^(t q)
pass 1, t = 4u + v:  operands  16 u + v + 4 m       twiddle of output q:  W64^(4 v q)
pass 2, t = 4u + v:  operands  16 u + 4 v + m       no twiddle
Output q of a butterfly is written where operand q was read.  After pass 2, X(k) sits at the
base-4 digit reversal of k.

Butterfly (Fig. 3): radix-4 = two radix-2 stages with a trivial -j between them, each stage
preceded by safe scaling (v/2, von Neumann rounding), so the FFT returns X/64.
"""
from __future__ import annotations

import numpy as np

from . import config, rotators
from .fixedpoint import as_i64, rnd, sat, vn_half

N = config.N


def digits(i):
    i = as_i64(i)
    return i & 3, (i >> 2) & 3, (i >> 4) & 3


def bank(i):
    n0, n1, n2 = digits(i)
    return (n0 + n1 + n2) & 3


def address(i):
    n0, n1, n2 = digits(i)
    return 4 * n2 + n1


def digit_reverse(k):
    n0, n1, n2 = digits(k)
    return 16 * n0 + 4 * n1 + n2


def butterfly_indices(p: int, t: int):
    """The four operand indices (m = 0..3) of butterfly t of pass p."""
    if p == 0:
        return [t + 16 * m for m in range(4)]
    u, v = t >> 2, t & 3
    if p == 1:
        return [16 * u + v + 4 * m for m in range(4)]
    return [16 * u + 4 * v + m for m in range(4)]


def butterfly_exponents(p: int, t: int):
    """Twiddle exponents e (W64^e) of outputs q = 0..3 of butterfly t of pass p."""
    if p == 0:
        return [t * q for q in range(4)]
    if p == 1:
        return [4 * (t & 3) * q for q in range(4)]
    return [0, 0, 0, 0]


def schedule():
    """Per pass and butterfly: indices, banks, addresses, rotation of the barrel shifter."""
    rows = []
    for p in range(3):
        for t in range(16):
            idx = butterfly_indices(p, t)
            rows.append({"pass": p, "t": t, "indices": idx, "banks": [int(bank(i)) for i in idx],
                         "addresses": [int(address(i)) for i in idx], "rotate": int(bank(idx[0])),
                         "exponents": butterfly_exponents(p, t)})
    return rows


def radix22(a0, a1, a2, a3):
    """Radix-2^2 butterfly with safe scaling, complex operands as (re, im) int64 pairs.

    BF2-1: b0 = (a0+a2)/2, b2 = (a0-a2)/2, b1 = (a1+a3)/2, b3 = (a1-a3)/2
    -j   : b3' = -j b3 = (b3.im, -b3.re)
    BF2-2: y0 = (b0+b1)/2, y2 = (b0-b1)/2, y1 = (b2+b3')/2, y3 = (b2-b3')/2
    (every /2 is von Neumann rounding).  Outputs fit W bits whenever the inputs do.
    """
    def h(x, y, sgn):
        return vn_half(x[0] + sgn * y[0]), vn_half(x[1] + sgn * y[1])

    b0, b2 = h(a0, a2, 1), h(a0, a2, -1)
    b1, b3 = h(a1, a3, 1), h(a1, a3, -1)
    b3j = (b3[1], -b3[0])
    y0, y2 = h(b0, b1, 1), h(b0, b1, -1)
    y1, y3 = h(b2, b3j, 1), h(b2, b3j, -1)
    return y0, y1, y2, y3


def rotate(y, e, mode, w: int, stats=None):
    """Twiddle a butterfly output: round the lane output (CCSSI, or a comparison lane) by E bits
    and saturate.  ``mode`` is a lane name or a callable (vr, vi, e) -> exact lane output."""
    pr, pi = mode(y[0], y[1], e) if callable(mode) else rotators.twiddle(y[0], y[1], e, mode)
    zr, zi = rnd(pr, config.E), rnd(pi, config.E)
    if stats is not None:
        stats["sat_rot"] = stats.get("sat_rot", 0) + int(np.count_nonzero(zr != sat(zr, w))) + \
            int(np.count_nonzero(zi != sat(zi, w)))
    return sat(zr, w), sat(zi, w)


def load_banks(xr, xi):
    """Banks [4, 16] (per batch element) from natural-order samples x[..., 64]."""
    xr, xi = as_i64(xr), as_i64(xi)
    shape = xr.shape[:-1]
    br = np.zeros(shape + (4, 16), dtype=np.int64)
    bi = np.zeros_like(br)
    i = np.arange(N)
    br[..., bank(i), address(i)] = xr
    bi[..., bank(i), address(i)] = xi
    return br, bi


def read_natural(br, bi):
    """Natural-order spectrum X(k) from the banks after the last pass (digit-reversed positions)."""
    k = np.arange(N)
    pos = digit_reverse(k)
    return br[..., bank(pos), address(pos)], bi[..., bank(pos), address(pos)]


def fft64_banks(xr, xi, mode: str, w: int, stats=None, trace=None):
    """Bit-accurate FFT of a batch of chunks; returns the banks after pass 2 (and optional trace)."""
    br, bi = load_banks(xr, xi)
    for p in range(3):
        for t in range(16):
            idx = butterfly_indices(p, t)
            ex = butterfly_exponents(p, t)
            a = [(br[..., bank(i), address(i)], bi[..., bank(i), address(i)]) for i in idx]
            y = radix22(*a)
            out = [y[0]] + [rotate(y[q], ex[q], mode, w, stats) if p < 2 else y[q] for q in (1, 2, 3)]
            for q, i in enumerate(idx):
                br[..., bank(i), address(i)] = out[q][0]
                bi[..., bank(i), address(i)] = out[q][1]
        if trace is not None:
            trace.append((br.copy(), bi.copy()))
    return br, bi


def fft64_fixed(xr, xi, mode: str, w: int, stats=None):
    """Bit-accurate FFT64 of chunks x[..., 64] -> natural-order (Xr, Xi) ~ FFT(x)/64."""
    br, bi = fft64_banks(xr, xi, mode, w, stats)
    return read_natural(br, bi)


def fft64_float(x) -> np.ndarray:
    """Exact reference of the scaled transform: FFT(x)/64."""
    return np.fft.fft(np.asarray(x, dtype=complex), axis=-1) / N
