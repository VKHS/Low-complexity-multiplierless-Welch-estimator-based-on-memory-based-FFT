"""The CCSSI unit: combined coefficient selection and shift-and-add constant rotations.

One *lane* of the unit multiplies a complex word ``v`` by a constant of the form

    (-j)^q  *  (a_r + j s b_r)  *  N / 2^E                                    (exact, integer)

* ``(-j)^q``        trivial rotation by a multiple of pi/2: swap / negate (no adder)
* ``a_r + j s b_r`` Gaussian integer whose angle approximates r*pi/32, r = 0 ... 8
                    (s = -1 rotates clockwise, s = +1 counter-clockwise): shift-and-add
                    multiplications by a_r and b_r, the angle selected by multiplexers
                    (MCR: two angles share one network, Table 1)
* ``N``             normaliser (radius scale) with E = 14 fraction bits: shift-and-add

and returns the *exact* product.  The consumer rounds it once (``fixedpoint.rnd``) and
saturates to W bits.  Every multiplication of the estimator runs through these lanes
(Sec. 2: "one central PE unit handles FFT computation, merger of FFTs by fractional delay
filter, and windowing"): the FFT twiddles W64^e use ``(q, r, s)`` and N = 1/|G_r|; the FD
filter and the window filter use the identity rotation (q = r = 0) and their taps as N.

Constant sets
-------------
``paper``  the Gaussian integers of Table 1 and Fig. 4: 10+j1, 10+j2 (MCR, pi/32 and pi/16),
           10+j3, 12+j5 (MCR, 3pi/32, pi/8), 2+j1 (SCR, 5pi/32), 10+j6, 10+j7 (MCR, 3pi/16,
           7pi/32), 2+j2 (SCR, pi/4).  Their radii differ (2.24 ... 13.0), so every angle has
           its own normaliser N_r ~ 2^E / |G_r| (four signed digits).
``fine``   chosen for this repository for the same lane: the Gaussian integers with at most two
           signed digits per coefficient (radius <= 160) whose rotation error, with the best
           four-digit normaliser, is smallest (``search_fine``): worst error 2.3e-3 instead of
           7.7e-2.

Hardware limits of the lane: two signed digits for a_r and b_r (shifts 0..7) and four for a
normaliser or filter tap (shifts 0..15).  Every constant of both sets, of the FD filter and of
the windows is the best value within these limits (``best_terms``).

Fig. 5 of the paper draws five radius scale-up blocks (x * 0.625, 0.625, 0.5, 0.375, 1.5) and
five scale-down blocks (x * 10, 10, 2, 12, 3), i.e. the group radii R = 10, 10, 2, 12, 3 of
Table 1 ("R. size").  As drawn they do not give one gain for all angles (``fig5_gains``), so
the models use the per-angle normalisers above; ``fig5_blocks`` keeps the drawn shift sets.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, Tuple

import numpy as np

from . import config
from .fixedpoint import adders, as_i64, csd

E = config.E

# ---------------------------------------------------------------- Table 1 / Fig. 4
PAPER_G: Dict[int, Tuple[int, int]] = {
    0: (1, 0),
    1: (10, 1), 2: (10, 2), 3: (10, 3), 4: (12, 5),
    5: (2, 1), 6: (10, 6), 7: (10, 7), 8: (2, 2),
}
#: rotation groups of Table 1: (method, angles r, radius "R. size")
PAPER_GROUPS = {
    "a": ("MCR", (1, 2), 10),
    "b": ("MCR", (3, 4), 10),
    "c": ("SCR", (5,), 2),
    "d": ("MCR", (6, 7), 12),
    "e": ("SCR", (8,), 3),
}
#: Fig. 5 as drawn: scale-up shift sets (right shifts, value = sum 2^-s) and scale-down shift
#: sets (left shifts, value = sum 2^s); shift 0 is the unshifted input
FIG5_UP = {"a": (3, 1), "b": (3, 1), "c": (1,), "d": (3, 2), "e": (0, 1)}
FIG5_DOWN = {"a": (3, 1), "b": (3, 1), "c": (1,), "d": (3, 2), "e": (0, 1)}


def fig5_blocks() -> dict:
    """Values of the radius blocks as drawn in Fig. 5."""
    out = {}
    for g in PAPER_GROUPS:
        up = sum(2.0 ** -s for s in FIG5_UP[g])
        down = float(sum(2 ** s for s in FIG5_DOWN[g]))
        out[g] = {"up": up, "down": down, "radius": PAPER_GROUPS[g][2]}
    return out


def fig5_gains() -> dict:
    """Gain of each rotation of the paper's set under the two readings of Fig. 5.

    ``up*|G|*down`` (blocks in series around the rotation) and ``|G|/R`` (the rotation divided
    by the group radius R = down).  A twiddle factor needs the same gain for every angle."""
    b = fig5_blocks()
    rows = []
    for g, (_, rs, _) in PAPER_GROUPS.items():
        for r in rs:
            m = math.hypot(*PAPER_G[r])
            rows.append({"group": g, "r": r, "radius": m, "series": b[g]["up"] * m * b[g]["down"],
                         "per_R": m / b[g]["down"]})
    return {"rows": rows,
            "series_spread": max(x["series"] for x in rows) / min(x["series"] for x in rows),
            "per_R_spread": max(x["per_R"] for x in rows) / min(x["per_R"] for x in rows)}


# ---------------------------------------------------------------- constant sets
#: hardware limits of one lane: CSD terms of a_r and b_r, and of a normaliser / tap
T_G, T_N = 2, 4
SH_G, SH_N = 7, 15            # largest shift of a Gaussian term / of a normaliser term


def best_terms(x: float, t_max: int = T_N, e: int = E, max_shift: int = SH_N) -> int:
    """Integer closest to x * 2^e that has at most ``t_max`` nonzero signed digits (shifts 0..max_shift)."""
    import itertools
    target = x * 2 ** e
    best = None
    for t in range(1, t_max + 1):
        for ps in itertools.combinations(range(max_shift + 1), t):
            for sg in itertools.product((1, -1), repeat=t):
                v = sum(sg_ << p for sg_, p in zip(sg, ps))
                err = abs(v - target)
                if best is None or err < best[0] or (err == best[0] and abs(v) < abs(best[1])):
                    best = (err, v)
    return int(best[1])


#: repository's set ("fine"): the best Gaussian integers with at most two signed digits per
#: coefficient and radius <= 160, each with its best four-digit normaliser (``search_fine``)
FINE_G = {0: (1, 0), 1: (30, 3), 2: (15, 3), 3: (56, 17), 4: (80, 33), 5: (15, 8), 6: (3, 2),
          7: (17, 14), 8: (9, 9)}


def fine_G(P: int = 0) -> Dict[int, Tuple[int, int]]:
    return dict(FINE_G)


def radius_set(P: int) -> Dict[int, Tuple[int, int]]:
    """Gaussian integers on the common radius 2^P (rounded), for the design-space study."""
    out = {0: (1, 0)}
    for r in range(1, 9):
        th = r * math.pi / 32
        out[r] = (int(round(2 ** P * math.cos(th))), int(round(2 ** P * math.sin(th))))
    return out


@dataclass(frozen=True)
class ConstantSet:
    """Gaussian integers ``G[r]`` and twiddle normalisers ``N[r]`` (E fraction bits), r = 0..8."""
    name: str
    G: Tuple[Tuple[int, int], ...]
    N: Tuple[int, ...]

    def angle(self, r: int) -> float:
        return math.atan2(self.G[r][1], self.G[r][0])

    def angle_error(self, r: int) -> float:
        return self.angle(r) - r * math.pi / 32

    def gain(self, r: int) -> float:
        return math.hypot(*self.G[r]) * self.N[r] / 2 ** E

    def rotation_error(self, r: int) -> float:
        """|realised rotation - e^{j r pi/32}| (the relative error of a twiddle product)."""
        a, b = self.G[r]
        z = complex(a, b) * self.N[r] / 2 ** E
        return abs(z - complex(math.cos(r * math.pi / 32), math.sin(r * math.pi / 32)))

    def adders(self, r: int) -> dict:
        a, b = self.G[r]
        return {"a": adders(a), "b": adders(b), "N": adders(self.N[r])}

    def table(self) -> list:
        rows = []
        for r in range(9):
            a, b = self.G[r]
            rows.append({"r": r, "angle": r * math.pi / 32, "a": a, "b": b, "N": self.N[r],
                         "radius": math.hypot(a, b), "angle_error": self.angle_error(r),
                         "gain": self.gain(r), "rotation_error": self.rotation_error(r),
                         "csd_a": csd(a), "csd_b": csd(b), "csd_N": csd(self.N[r]), **{
                             f"adders_{k}": v for k, v in self.adders(r).items()}})
        return rows


def _with_normalisers(name: str, g: Dict[int, Tuple[int, int]]) -> ConstantSet:
    G = tuple(g[r] for r in range(9))
    N = tuple([1 << E] + [best_terms(1.0 / math.hypot(*G[r])) for r in range(1, 9)])
    return ConstantSet(name, G, N)


SETS = {"paper": _with_normalisers("paper", PAPER_G), "fine": _with_normalisers("fine", FINE_G)}


def constant_set(mode: str) -> ConstantSet:
    return SETS[mode]


def search_fine(r_max: float = 160.0, keep: int = 400) -> Dict[int, Tuple[int, int]]:
    """Exhaustive search behind FINE_G: for each angle r pi/32, among Gaussian integers whose
    coefficients have at most two signed digits (shifts 0..9) and whose radius is <= r_max,
    the one with the smallest rotation error after its best four-digit normaliser."""
    vals = set()
    for i in range(10):
        vals.add(1 << i)
        for j in range(i):
            vals.update(((1 << i) + (1 << j), (1 << i) - (1 << j)))
    vals = sorted(v for v in vals if 0 < v <= 512)
    out = {0: (1, 0)}
    for r in range(1, 9):
        th = r * math.pi / 32
        cand = []
        for a in vals:
            for b in vals + [0]:
                m = math.hypot(a, b)
                if m <= r_max:
                    ae = abs(math.atan2(b, a) - th)
                    if ae < 2e-3:
                        cand.append((ae, a, b))
        cand.sort()
        best = None
        for _, a, b in cand[:keep]:
            n = best_terms(1.0 / math.hypot(a, b))
            err = abs(complex(a, b) * n / 2 ** E - complex(math.cos(th), math.sin(th)))
            if best is None or err < best[0]:
                best = (err, (a, b))
        out[r] = best[1]
    return out


# ---------------------------------------------------------------- FD and window taps
#: half-bin (fractional-delay) filter: O(n) = -j sum_p c_p [D(n-p) - D(n+1+p)],
#: c_p = 2 / (pi (2p+1)) = |sinc(p + 1/2)|, p = 0 .. FD_TAPS/2 - 1 (eight taps, Fig. 6/7)
FD_C_REAL = tuple(2.0 / (math.pi * (2 * p + 1)) for p in range(config.FD_TAPS // 2))
FD_C = tuple(best_terms(c) for c in FD_C_REAL)

#: frequency-domain window kernels (Table 3): Xw(k) = h0 X(k) + h1 [X(k-1)+X(k+1)] + h2 [X(k-2)+X(k+2)]
WIN_REAL = {
    "rect": (1.0, 0.0, 0.0),
    "hann": (0.5, -0.25, 0.0),
    "hamming": (0.54, -0.23, 0.0),
    "blackman": (0.42, -0.25, 0.04),
}
WIN_H = {k: tuple(best_terms(c) if c else 0 for c in v) for k, v in WIN_REAL.items()}
WIN_TAPS = {"rect": 1, "hann": 3, "hamming": 3, "blackman": 5}


def scale_table(mode: str) -> list:
    """Every normaliser of the lane, in the order of the generated hardware tables:
    twiddle N[0..8], FD c[0..3], window taps h0, h1, h2 of rect, hann, hamming, blackman."""
    cs = constant_set(mode)
    rows = [("tw", r, cs.N[r]) for r in range(9)]
    rows += [("fd", p, c) for p, c in enumerate(FD_C)]
    for w in config.WINDOWS:
        rows += [(f"win_{w}", d, h) for d, h in enumerate(WIN_H[w])]
    return rows


SCALE_INDEX_FD = 9
SCALE_INDEX_WIN = {w: 13 + 3 * i for i, w in enumerate(config.WINDOWS)}


def term_fields(v: int, t_max: int, max_shift: int):
    """CSD terms of v as (enable, sign(1 = minus), shift) triples, padded to t_max."""
    t = sorted(csd(v), key=lambda q: q[0])
    if len(t) > t_max or any(b > max_shift for b, _ in t):
        raise ValueError(f"{v} needs {len(t)} terms / shift {max((b for b, _ in t), default=0)}")
    return [(1, 1 if s < 0 else 0, b) for b, s in t] + [(0, 0, 0)] * (t_max - len(t))


# ---------------------------------------------------------------- twiddle decomposition
def twiddle_control(e):
    """W64^e = (-j)^q * (Gaussian rotation r, direction s) for integer exponents e (vectorised).

    r16 = e mod 16 <= 8:  (-j)^Q e^{-j r16 pi/32}            -> q = Q,     r = r16,      s = -1
    r16 > 8:              (-j)^{Q+1} e^{+j (16 - r16) pi/32} -> q = Q + 1, r = 16 - r16, s = +1
    """
    e = as_i64(e) & 63
    Q = e >> 4
    r16 = e & 15
    big = r16 > 8
    q = np.where(big, (Q + 1) & 3, Q)
    r = np.where(big, 16 - r16, r16)
    s = np.where(big, 1, -1)
    return q, r, s


# ---------------------------------------------------------------- one lane (exact)
def lane(vr, vi, q, r, s, n_int, mode: str):
    """Exact lane product: ((-j)^q (a_r + j s b_r) (vr + j vi)) * n_int (vectorised, int64)."""
    cs = constant_set(mode)
    A = np.array([g[0] for g in cs.G], dtype=np.int64)
    B = np.array([g[1] for g in cs.G], dtype=np.int64)
    vr, vi = as_i64(vr), as_i64(vi)
    q = as_i64(q) & 3
    # trivial rotation (-j)^q
    ur = np.select([q == 0, q == 1, q == 2], [vr, vi, -vr], -vi)
    ui = np.select([q == 0, q == 1, q == 2], [vi, -vr, -vi], vr)
    a = A[as_i64(r)]
    sb = B[as_i64(r)] * as_i64(s)
    pr = a * ur - sb * ui
    pi = a * ui + sb * ur
    n_int = as_i64(n_int)
    return pr * n_int, pi * n_int


def twiddle(vr, vi, e, mode: str):
    """Exact product of v and the approximated twiddle factor W64^e (before rounding)."""
    q, r, s = twiddle_control(e)
    N = np.array(constant_set(mode).N, dtype=np.int64)
    return lane(vr, vi, q, r, s, N[r], mode)


def twiddle_value(e, mode: str) -> np.ndarray:
    """The complex number that the lane realises for W64^e (for accuracy studies)."""
    pr, pi = twiddle(np.ones_like(as_i64(e)), np.zeros_like(as_i64(e)), e, mode)
    return (pr + 1j * pi) / 2 ** E


# ---------------------------------------------------------------- design space
def design_space(P_range=range(3, 15)) -> list:
    """Common-radius sets G_r = round(2^P e^{j r pi/32}) (normaliser = one shift): worst
    rotation error and shift-add cost of a_r, b_r (r = 1..8) for each P."""
    rows = []
    for P in P_range:
        g = radius_set(P)
        errs, cost, terms = [], 0, 0
        for r in range(1, 9):
            a, b = g[r]
            z = complex(a, b) / 2 ** P
            errs.append(abs(z - complex(math.cos(r * math.pi / 32), math.sin(r * math.pi / 32))))
            cost += adders(a) + adders(b) + 2
            terms = max(terms, len(csd(a)), len(csd(b)))
        rows.append({"P": P, "max_error": max(errs), "rms_error": float(np.sqrt(np.mean(np.square(errs)))),
                     "adders": cost, "max_terms": terms})
    return rows


def set_cost(mode: str) -> dict:
    """Shift-add cost of a constant set if every rotation had its own fixed network."""
    cs = constant_set(mode)
    rot = sum(adders(cs.G[r][0]) + adders(cs.G[r][1]) + 2 for r in range(1, 9))
    nrm = sum(adders(cs.N[r]) for r in range(1, 9))
    return {"rotation_adders": rot, "normaliser_adders": nrm,
            "max_error": max(cs.rotation_error(r) for r in range(1, 9)),
            "max_terms_G": max(max(len(csd(a)), len(csd(b))) for a, b in cs.G),
            "max_terms_N": max(len(csd(n)) for n in cs.N)}
