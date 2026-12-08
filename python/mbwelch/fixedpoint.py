"""Integer arithmetic of the data path, shared by every model (numpy int64, exact).

Three operations narrow a value; every other operation of the estimator is exact.

``vn_half(v)``  safe scaling of a butterfly output: v / 2 with von Neumann rounding
                ``(v >> 1) | (v & 1)`` - unbiased, one OR gate, and it never overflows
                (the SS units of Fig. 3, before each radix-2 butterfly stage).
``rnd(p, e)``   p / 2^e rounded half up: ``(p + 2^(e-1)) >> e`` (the CCSSI normaliser,
                FD and window outputs, the Save/Add shift).
``sat(v, w)``   clamp to the W-bit two's complement range (rotator, FD and window outputs).

``>>`` is an arithmetic shift (floor) for numpy int64 and Python ints, as in Verilog ``>>>``.
"""
from __future__ import annotations

import numpy as np


def as_i64(x) -> np.ndarray:
    return np.asarray(x, dtype=np.int64)


def vn_half(v):
    """v / 2 with von Neumann rounding (jamming): floor(v / 2) with the LSB forced to 1 if v is odd."""
    v = as_i64(v)
    return (v >> 1) | (v & 1)


def rnd(p, e: int):
    """p / 2^e, rounded half up (e >= 0)."""
    p = as_i64(p)
    if e == 0:
        return p
    return (p + (np.int64(1) << np.int64(e - 1))) >> np.int64(e)


def lo(w: int) -> int:
    return -(1 << (w - 1))


def hi(w: int) -> int:
    return (1 << (w - 1)) - 1


def sat(v, w: int):
    """Clamp to [-2^(w-1), 2^(w-1) - 1]."""
    return np.clip(as_i64(v), lo(w), hi(w))


def sat_count(v, w: int) -> int:
    """How many elements of v lie outside the W-bit range (saturation events)."""
    v = as_i64(v)
    return int(np.count_nonzero((v < lo(w)) | (v > hi(w))))


def in_range(v, w: int) -> bool:
    return sat_count(v, w) == 0


def to_unsigned(v, w: int) -> np.ndarray:
    """Two's complement bit pattern of a W-bit value (for hex vectors)."""
    return as_i64(v) & ((1 << w) - 1)


def from_unsigned(u, w: int) -> np.ndarray:
    u = as_i64(u) & ((1 << w) - 1)
    return np.where(u >= (1 << (w - 1)), u - (1 << w), u)


def csd(v: int):
    """Canonical signed-digit form of an integer: list of (bit, sign), LSB first."""
    out, i = [], 0
    neg = v < 0
    v = abs(int(v))
    while v:
        if v & 1:
            d = 2 - (v & 3)
            out.append((i, -d if neg else d))
            v -= d
        v >>= 1
        i += 1
    return out


def csd_value(terms) -> int:
    return sum(s << b for b, s in terms)


def adders(v: int) -> int:
    """Adders/subtractors of a shift-add constant multiplier: nonzero CSD digits - 1."""
    return max(len(csd(v)) - 1, 0)
