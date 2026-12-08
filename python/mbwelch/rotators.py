"""Three ways to multiply in the lane: ordinary multiplication, CORDIC and CCSSI.

Every product of the estimator runs through one lane (``ccssi``): the FFT twiddles W64^e and
the taps of the FD filter and of the window.  This module gives the lane two alternative data
paths of the same kind, so that the estimator can be built, simulated and synthesised with each:

``mult``    ordinary multiplication: the trivial rotation (-j)^q, then a complex multiplication
            by a coefficient C_idx + j s S_idx from a ROM.  The 25 coefficients are cos(r pi/32)
            and sin(r pi/32) (r = idx = 0..8) and the filter taps (S = 0), as 16-bit integers with
            E = 14 fraction bits.  Stage 1 holds the four products u_re C, u_im S, u_im C, u_re S
            (four multipliers), stage 2 their sums.
``cordic``  CORDIC: the trivial rotation, then NI micro-rotations by +-atan(2^-i), i = 0..NI-1,
            steered by an angle register z (z_0 = s r pi/32 from an angle ROM, AW fraction bits,
            sigma_i = sign z_i), on operands extended by GUARD fraction bits and truncated at each
            shift.  The micro-rotations are unrolled into stage 1; r = 0 (and every filter tap)
            bypasses them.  Stage 2 is the four-term shift-and-add normaliser of the CCSSI lane:
            N = K_NI = prod 1/sqrt(1 + 2^-2i) for a rotation, the tap for a filter, 2^14 for r = 0;
            then GUARD bits are dropped (arithmetic shift).
``paper``,  CCSSI (``ccssi.lane``): the trivial rotation, a Gaussian integer a_r + j s b_r with
``fine``    two signed digits per coefficient (four shift-and-add branches), then the four-term
            normaliser N_idx.

All three are *plug-compatible*: the same ports, the same two-clock latency and an output with
E = 14 fraction bits that the consumer rounds once and saturates, so the controller, the clock
schedule and the golden-vector flow are the same for every method; only the arithmetic of the
twiddle rotation changes.  The filter taps go through the lane with the identity rotation and the
same tap integers in all methods, so the FD filter and the window give identical results.

``METHODS`` lists the four data paths; ``config.MODES`` keeps the two CCSSI constant sets that the
main experiments compare.
"""
from __future__ import annotations

import math
from functools import lru_cache
from typing import Tuple

import numpy as np

from . import ccssi, config
from .fixedpoint import adders, as_i64, csd

E = config.E

METHODS = config.METHODS
METHOD_ID = config.MODE_ID
LABEL = {"paper": "CCSSI, paper's constants (Table 1)", "fine": "CCSSI, fine constants",
         "mult": "ordinary multiplication", "cordic": "CORDIC"}


def _round(x: float) -> int:
    """Round half up (the same rule as the page model, independent of float tie rules)."""
    return int(math.floor(x + 0.5))


# ---------------------------------------------------------------- ordinary multiplication
#: fraction bits of the coefficient ROM (the same E as every shift-and-add constant)
CB = E


@lru_cache(maxsize=None)
def mult_rom(cb: int = CB) -> Tuple[Tuple[int, int], ...]:
    """Coefficients (C, S) of the multiplier lane by index: 0..8 cos/sin(r pi/32) with ``cb``
    fraction bits (scaled to E), 9..24 the filter taps (S = 0)."""
    rows = []
    for r in range(9):
        th = r * math.pi / 32
        rows.append((_round(math.cos(th) * 2 ** cb) << (E - cb), _round(math.sin(th) * 2 ** cb) << (E - cb)))
    rows += [(v, 0) for _, _, v in ccssi.scale_table("paper")[9:]]
    return tuple(rows)


def lane_mult(vr, vi, q, r, s, idx, cb: int = CB):
    """Exact product ((-j)^q v) (C_idx + j s S_idx) of the multiplier lane (vectorised, int64)."""
    rom = np.array(mult_rom(cb), dtype=np.int64)
    ur, ui = _trivial(vr, vi, q)
    idx = as_i64(idx)
    c, sv = rom[idx, 0], rom[idx, 1] * as_i64(s)
    return ur * c - sv * ui, ui * c + sv * ur


# ---------------------------------------------------------------- CORDIC
#: micro-rotations, guard bits of the x/y path, fraction bits of the angle path.  NI = 10 is the
#: shortest CORDIC whose worst rotation error (1.95e-3) does not exceed that of the fine CCSSI set
#: (2.26e-3): the comparison is at equal accuracy (``equal_accuracy_iterations``).
NI, GUARD, AW = 10, 4, 16
NI_MAX = 16


@lru_cache(maxsize=None)
def cordic_atan(aw: int = AW, n: int = NI_MAX) -> Tuple[int, ...]:
    """atan(2^-i) with ``aw`` fraction bits (radians), i = 0..n-1."""
    return tuple(_round(math.atan(2.0 ** -i) * 2 ** aw) for i in range(n))


@lru_cache(maxsize=None)
def cordic_theta(aw: int = AW) -> Tuple[int, ...]:
    """r pi/32 with ``aw`` fraction bits, r = 0..8 (the angle ROM)."""
    return tuple(_round(r * math.pi / 32 * 2 ** aw) for r in range(9))


def cordic_gain(n: int) -> float:
    """K_n = prod_{i<n} 1/sqrt(1 + 2^-2i): the scale that undoes the CORDIC growth."""
    return float(np.prod([1.0 / math.sqrt(1.0 + 2.0 ** (-2 * i)) for i in range(n)]))


@lru_cache(maxsize=None)
def cordic_k(n: int = NI) -> int:
    """K_n as the best four-signed-digit integer with E fraction bits (stage-2 normaliser)."""
    return ccssi.best_terms(cordic_gain(n))


@lru_cache(maxsize=None)
def cordic_scale_table(n: int = NI) -> Tuple[int, ...]:
    """Stage-2 normalisers of the CORDIC lane by index: 2^E for r = 0, K_n for r = 1..8, taps."""
    return tuple([1 << E] + [cordic_k(n)] * 8 + [v for _, _, v in ccssi.scale_table("paper")[9:]])


def cordic_rotate(ur, ui, r, s, n: int = NI, g: int = GUARD, aw: int = AW):
    """Stage 1 of the CORDIC lane: n micro-rotations of (ur, ui) << g towards s r pi/32
    (r = 0: bypass).  Returns the stage-1 register values (x_n, y_n) (vectorised, int64)."""
    at = cordic_atan(aw)
    th = np.array(cordic_theta(aw), dtype=np.int64)
    x, y = as_i64(ur) << g, as_i64(ui) << g
    x, y = np.broadcast_arrays(x, y)
    r = np.broadcast_to(as_i64(r), x.shape)
    z = th[r] * np.broadcast_to(as_i64(s), x.shape)
    x0, y0 = x.copy(), y.copy()
    for i in range(n):
        d = np.where(z >= 0, 1, -1)
        x, y, z = x - d * (y >> i), y + d * (x >> i), z - d * at[i]
    byp = r == 0
    return np.where(byp, x0, x), np.where(byp, y0, y)


def lane_cordic(vr, vi, q, r, s, idx, n: int = NI, g: int = GUARD, aw: int = AW):
    """Output of the CORDIC lane: ((x_n, y_n) * N_idx) >> g, E = 14 fraction bits."""
    ur, ui = _trivial(vr, vi, q)
    xr, xi = cordic_rotate(ur, ui, r, s, n, g, aw)
    nv = np.array(cordic_scale_table(n), dtype=np.int64)[as_i64(idx)]
    return (xr * nv) >> g, (xi * nv) >> g


def cordic_widths(w: int, n: int = NI, g: int = GUARD, aw: int = AW) -> dict:
    """Register widths of the CORDIC lane: x/y path W + 3 + g + 1 (growth 1/K < 2), z path aw + 2."""
    return {"xy": w + 3 + g + 1, "z": aw + 2, "iterations": n}


# ---------------------------------------------------------------- one interface for all methods
def _trivial(vr, vi, q):
    vr, vi = as_i64(vr), as_i64(vi)
    q = as_i64(q) & 3
    ur = np.select([q == 0, q == 1, q == 2], [vr, vi, -vr], -vi)
    ui = np.select([q == 0, q == 1, q == 2], [vi, -vr, -vi], vr)
    return ur, ui


@lru_cache(maxsize=None)
def scale_table(method: str) -> Tuple[int, ...]:
    """The 25 lane constants of a method (normalisers / taps; for ``mult`` the real coefficient)."""
    if method in config.MODES:
        return tuple(v for _, _, v in ccssi.scale_table(method))
    if method == "mult":
        return tuple(c for c, _ in mult_rom())
    return cordic_scale_table()


def lane(vr, vi, q, r, s, idx, method: str):
    """Lane output of any method for rotation (q, r, s) and constant index idx (s = +-1)."""
    if method in config.MODES:
        return ccssi.lane(vr, vi, q, r, s, np.array(scale_table(method), dtype=np.int64)[as_i64(idx)], method)
    if method == "mult":
        return lane_mult(vr, vi, q, r, s, idx)
    if method == "cordic":
        return lane_cordic(vr, vi, q, r, s, idx)
    raise ValueError(f"method must be one of {METHODS}")


def twiddle(vr, vi, e, method: str):
    """Lane output for the twiddle W64^e (idx = r), before the consumer's rounding."""
    q, r, s = ccssi.twiddle_control(e)
    return lane(vr, vi, q, r, s, r, method)


def twiddle_cordic(n: int, g: int = GUARD):
    """Twiddle function of an n-iteration CORDIC lane (design-space study; ``fft64`` accepts it)."""
    def f(vr, vi, e):
        q, r, s = ccssi.twiddle_control(e)
        return lane_cordic(vr, vi, q, r, s, r, n=n, g=g)
    return f


def twiddle_mult(cb: int):
    """Twiddle function of a multiplier lane with ``cb`` coefficient fraction bits."""
    def f(vr, vi, e):
        q, r, s = ccssi.twiddle_control(e)
        return lane_mult(vr, vi, q, r, s, r, cb=cb)
    return f


def mult_max_error(cb: int) -> float:
    """Worst rotation error of the multiplier lane with ``cb`` coefficient fraction bits."""
    out = 0.0
    for r in range(1, 9):
        c, sv = mult_rom(cb)[r]
        th = r * math.pi / 32
        out = max(out, abs(complex(c, sv) / 2 ** E - complex(math.cos(th), math.sin(th))))
    return out


def twiddle_value(e, method: str, amp: int = 1 << 24) -> np.ndarray:
    """The complex factor a method realises for W64^e, measured with a large real input
    (for ``cordic`` it includes the truncation of the micro-rotations at that amplitude)."""
    e = as_i64(e)
    pr, pi = twiddle(np.full(e.shape, amp, dtype=np.int64), np.zeros(e.shape, dtype=np.int64), e, method)
    return (pr + 1j * pi) / (amp * 2.0 ** E)


def rotation_errors(method: str) -> np.ndarray:
    """|realised - exact| for the rotations r = 0..8 (s = +1)."""
    out = []
    for r in range(9):
        th = r * math.pi / 32
        amp = 1 << 24
        pr, pi = lane(np.int64(amp), np.int64(0), 0, r, 1, r, method)
        out.append(abs(complex(int(pr), int(pi)) / (amp * 2.0 ** E) - complex(math.cos(th), math.sin(th))))
    return np.array(out)


def cordic_max_error(n: int, g: int = GUARD) -> float:
    """Worst rotation error of an n-iteration CORDIC lane (r = 1..8, measured at a large amplitude)."""
    amp = 1 << 24
    out = 0.0
    for r in range(1, 9):
        th = r * math.pi / 32
        xr, xi = cordic_rotate(np.int64(amp), np.int64(0), r, 1, n, g)
        k = cordic_k(n)
        z = complex(int((xr * k) >> g), int((xi * k) >> g)) / (amp * 2.0 ** E)
        out = max(out, abs(z - complex(math.cos(th), math.sin(th))))
    return out


def equal_accuracy_iterations(mode: str = "fine") -> int:
    """Fewest CORDIC micro-rotations whose worst rotation error does not exceed a CCSSI set's."""
    target = max(ccssi.constant_set(mode).rotation_error(r) for r in range(9))
    return next(n for n in range(1, NI_MAX + 1) if cordic_max_error(n) <= target)


# ---------------------------------------------------------------- a workload for the lanes
def lane_stream(sig: str = "ecog_like", chunks: int = 3, w: int = 16, win: str = "hann", method: str = "mult",
                seed: int = 1) -> list:
    """The lane operations of an estimator run, in the order of the RTL schedule: the 96 twiddles
    of every chunk, then the 256 FD taps and the window taps of every segment.  Rows
    (vr, vi, q, r, s, idx) with s in {0, 1}.  The same stream drives every lane in the
    switching-activity comparison (``scripts/compare_lanes.py --activity``)."""
    from . import fft64, merge, signals
    from . import window as wmod
    x = signals.quantize(signals.make(sig, chunks * config.N, seed), w).reshape(chunks, config.N)
    rec = []

    def tw(vr, vi, e):
        rec.append((as_i64(vr).copy(), as_i64(vi).copy(), int(e)))
        return twiddle(vr, vi, e, method)
    Xr, Xi = fft64.fft64_fixed(x, np.zeros_like(x), tw, w)
    base = ccssi.SCALE_INDEX_WIN[win]
    h = ccssi.WIN_H[win]
    rows = []
    for c in range(chunks):
        for vr, vi, e in rec:
            q, r, s = (int(v) for v in ccssi.twiddle_control(e))
            rows.append((int(vr[c]), int(vi[c]), q, r, 1 if s > 0 else 0, r))
        if c == 0:
            continue
        _, (dr, di) = merge.sum_diff(Xr[c - 1], Xi[c - 1], Xr[c], Xi[c])
        for n in range(config.N):
            for p, (sr, si) in enumerate(merge.fd_pairs(dr, di, n)):
                rows.append((int(sr), int(si), 0, 0, 1, ccssi.SCALE_INDEX_FD + p))
        yr, yi = merge.merge_fixed(Xr[c - 1], Xi[c - 1], Xr[c], Xi[c], w)
        terms = wmod.window_terms(yr, yi)
        for k in range(config.L):
            for d in range(3):
                if h[d]:
                    rows.append((int(terms[d][0][k]), int(terms[d][1][k]), 0, 0, 1, base + d))
    return rows


# ---------------------------------------------------------------- what each lane is made of
def cost(method: str, w: int = 16) -> dict:
    """Arithmetic of one lane at word length W: multipliers, adders (two-input adders or
    subtractors of the data path, counted the way the RTL builds them), stage-1 depth in adders,
    and the constant ROM in bits."""
    uw = w + 3
    if method in config.MODES:
        cs = ccssi.constant_set(method)
        return {"multipliers": 0, "adders": 4 + 2 + 2 * 3, "depth1": 2, "depth2": 2,
                "rom_bits": 9 * 2 * ccssi.T_G * 5 + 25 * ccssi.T_N * 6,
                "rom": f"9 Gaussian integers ({ccssi.T_G} terms per coefficient), 25 normalisers / taps ({ccssi.T_N} terms)",
                "operand_bits": uw, "max_error": max(cs.rotation_error(r) for r in range(9))}
    if method == "mult":
        return {"multipliers": 4, "multiplier_size": f"{uw} x 16", "adders": 2, "depth1": 0, "depth2": 1,
                "rom_bits": 25 * 32, "rom": "25 coefficients C + jS, 16 + 16 bits",
                "operand_bits": uw, "max_error": float(max(rotation_errors("mult")))}
    if method == "cordic":
        cw = cordic_widths(w)
        return {"multipliers": 0, "adders": 3 * NI + 2 * 3, "depth1": NI, "depth2": 2,
                "rom_bits": 9 * (AW + 1) + NI * AW + 25 * ccssi.T_N * 6,
                "rom": f"9 angles, {NI} arctangents ({AW} fraction bits), 25 normalisers / taps",
                "operand_bits": cw["xy"], "max_error": float(max(rotation_errors("cordic")))}
    raise ValueError(method)


def adders_of(v: int) -> int:
    return adders(v)


def csd_of(v: int):
    return csd(v)
