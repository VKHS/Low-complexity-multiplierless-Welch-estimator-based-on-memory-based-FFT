"""Windowing in the frequency domain (Table 3, Eq. 10).

The segment is windowed after the FFT, by a circular convolution of its spectrum with the few
significant DFT coefficients of the (DFT-even, periodic) window:

    Yw(k) = h0 Y(k) + h1 [Y(k-1) + Y(k+1)] + h2 [Y(k-2) + Y(k+2)]        (k mod 128)

rect (1), Hann (0.5, -0.25), Hamming (0.54, -0.23), Blackman (0.42, -0.25, 0.04): 1, 3, 3 and 5
significant taps.  This equals the DFT of w[n] x[n] for the periodic windows

    hann     w[n] = 0.5  - 0.5  cos(2 pi n / 128)
    hamming  w[n] = 0.54 - 0.46 cos(2 pi n / 128)
    blackman w[n] = 0.42 - 0.5  cos(2 pi n / 128) + 0.08 cos(4 pi n / 128)

The sum of the absolute taps is 1 for every window, so Yw never exceeds the range of Y.
"""
from __future__ import annotations

import numpy as np

from . import ccssi, config
from .fixedpoint import as_i64, rnd, sat

L = config.L


def time_window(name: str, n: int = L) -> np.ndarray:
    h0, h1, h2 = ccssi.WIN_REAL[name]
    t = np.arange(n)
    return h0 + 2 * h1 * np.cos(2 * np.pi * t / n) + 2 * h2 * np.cos(4 * np.pi * t / n)


def window_terms(yr, yi):
    """T0 = Y(k), T1 = Y(k-1) + Y(k+1), T2 = Y(k-2) + Y(k+2) (circular, W+1 bits)."""
    yr, yi = as_i64(yr), as_i64(yi)

    def sh(a, s):
        return np.roll(a, s, axis=-1)

    t0 = (yr, yi)
    t1 = (sh(yr, 1) + sh(yr, -1), sh(yi, 1) + sh(yi, -1))
    t2 = (sh(yr, 2) + sh(yr, -2), sh(yi, 2) + sh(yi, -2))
    return t0, t1, t2


def window_fixed(yr, yi, name: str, w: int, stats=None):
    """Bit-accurate frequency-domain window: three lane products, one rounding, saturation."""
    h = ccssi.WIN_H[name]
    accr = np.zeros_like(as_i64(yr))
    acci = np.zeros_like(accr)
    for d, (tr, ti) in enumerate(window_terms(yr, yi)):
        if h[d] == 0:
            continue
        pr, pi = ccssi.lane(tr, ti, 0, 0, 1, h[d], "fine")
        accr = accr + pr
        acci = acci + pi
    zr, zi = rnd(accr, config.E), rnd(acci, config.E)
    if stats is not None:
        stats["sat_win"] = stats.get("sat_win", 0) + int(np.count_nonzero(zr != sat(zr, w))) + \
            int(np.count_nonzero(zi != sat(zi, w)))
    return sat(zr, w), sat(zi, w)


def window_float(Y, name: str, exact_taps: bool = True) -> np.ndarray:
    """Floating-point frequency-domain window (taps of Table 3; or their E-bit integers)."""
    h = ccssi.WIN_REAL[name] if exact_taps else tuple(v / 2 ** config.E for v in ccssi.WIN_H[name])
    Y = np.asarray(Y, dtype=complex)
    out = h[0] * Y
    if h[1]:
        out = out + h[1] * (np.roll(Y, 1, axis=-1) + np.roll(Y, -1, axis=-1))
    if h[2]:
        out = out + h[2] * (np.roll(Y, 2, axis=-1) + np.roll(Y, -2, axis=-1))
    return out


def window_metrics(name: str) -> dict:
    """Coherent gain, power gain, equivalent noise bandwidth (bins) and highest side lobe (dB)."""
    w = time_window(name, 128)
    cg = w.mean()
    pg = np.mean(w ** 2)
    enbw = pg / cg ** 2
    Wf = np.abs(np.fft.fft(w, 128 * 64))
    Wf = 20 * np.log10(Wf / Wf.max() + 1e-300)
    # main lobe ends at the first local minimum
    k = 1
    while k < len(Wf) // 2 and Wf[k + 1] < Wf[k]:
        k += 1
    sidelobe = float(Wf[k:len(Wf) // 2].max())
    return {"window": name, "taps": ccssi.WIN_TAPS[name], "coherent_gain": float(cg), "power_gain": float(pg),
            "enbw_bins": float(enbw), "highest_sidelobe_db": sidelobe, "mainlobe_half_width_bins": k / 64}
