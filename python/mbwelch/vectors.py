"""Golden vectors: the same files drive the RTL, the HLS and the MATLAB test benches.

For every set ``<name>``:

``<name>_in.hex``   one input sample per line, 64-bit hex: gap[63:57] | first[56] | re (W bits) <<
                    W | im (W bits), packed as gap << (2W+1) | first << 2W | re_u << W | im_u.
                    ``gap`` = idle clocks the source waits before it offers the sample.
``<name>_in.txt``   the same in decimal: gap first re im
``<name>_out.hex``  one expected PSD word per line (2W bits, hex)
``<name>_out.txt``  bin psd clock (decimal; clock = cycle at which out_valid shows the word)
``lane_<mode>.txt`` one lane (CCSSI paper / fine, multiplier, CORDIC): vr vi q r s idx pr pi,
                    every rotation and every constant, the same inputs for every lane

``manifest.json`` lists the sets with their configuration, sizes, the clock of the first output
and SHA-256 digests.  ``python -m mbwelch vectors`` rebuilds everything; the tests check that
the committed files equal a rebuild.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

from . import config, rotators, schedule, signals
from .config import Config
from .estimator import welch_fixed

ROOT = Path(__file__).resolve().parents[2]
VEC = ROOT / "vectors"


def _iq(n, w, seed):
    rng = np.random.default_rng(seed)
    t = np.arange(n)
    z = 0.6 * np.exp(2j * np.pi * 0.11 * t) + 0.25 * np.exp(-2j * np.pi * 0.31 * t + 1.0) + \
        0.05 * (rng.normal(size=n) + 1j * rng.normal(size=n))
    z = z / np.max(np.abs(z)) * 0.95 * (2 ** (w - 1) - 1)
    return np.round(z.real).astype(np.int64), np.round(z.imag).astype(np.int64)


def _stress(n, w, seed):
    rng = np.random.default_rng(seed)
    hi, lo = (1 << (w - 1)) - 1, -(1 << (w - 1))
    x = np.where(rng.uniform(size=n) < 0.5, hi, lo).astype(np.int64)
    x[: n // 4] = np.where(np.arange(n // 4) % 2 == 0, lo, hi)       # alternating full scale
    x[n // 4: n // 2] = lo                                              # constant minimum
    return x


SETS = [
    # name, cfg, records [(signal, chunks, seed)], gap pattern
    ("w16_paper_hann_k4", Config(16, "paper", "hann", 2), [("ecog_like", 9, 1), ("ecog_like", 5, 2)], None),
    ("w16_fine_hann_k4", Config(16, "fine", "hann", 2), [("ecog_like", 9, 1), ("ecog_like", 5, 2)], None),
    ("w10_paper_hamming_k2", Config(10, "paper", "hamming", 1), [("fnirs_like", 7, 3)], None),
    ("w10_fine_blackman_k2", Config(10, "fine", "blackman", 1), [("white", 7, 4)], None),
    ("w12_paper_rect_k1", Config(12, "paper", "rect", 0), [("tones", 5, 5)], None),
    ("w12_fine_hamming_k8", Config(12, "fine", "hamming", 3), [("pink", 9, 6)], None),
    ("w24_fine_blackman_k2", Config(24, "fine", "blackman", 1), [("ecog_like", 5, 7)], None),
    ("w8_paper_hann_k1", Config(8, "paper", "hann", 0), [("tones", 4, 8)], None),
    ("w16_paper_blackman_k4_iq", Config(16, "paper", "blackman", 2), [("iq", 9, 9)], None),
    ("w16_fine_rect_k2_stress", Config(16, "fine", "rect", 1), [("stress", 5, 10)], None),
    ("w14_paper_hann_k2_gaps", Config(14, "paper", "hann", 1), [("ar2", 6, 11), ("pink", 5, 12)], "random"),
    # comparison lanes (rotators): the same records as sets above, so the outputs can be compared
    ("w16_mult_hann_k4", Config(16, "mult", "hann", 2), [("ecog_like", 9, 1), ("ecog_like", 5, 2)], None),
    ("w16_cordic_hann_k4", Config(16, "cordic", "hann", 2), [("ecog_like", 9, 1), ("ecog_like", 5, 2)], None),
    ("w24_mult_blackman_k2", Config(24, "mult", "blackman", 1), [("ecog_like", 5, 7)], None),
    ("w8_cordic_hann_k1", Config(8, "cordic", "hann", 0), [("tones", 4, 8)], None),
]


def record_samples(sig: str, chunks: int, seed: int, w: int):
    n = chunks * config.N
    if sig == "iq":
        return _iq(n, w, seed)
    if sig == "stress":
        return _stress(n, w, seed), np.zeros(n, dtype=np.int64)
    return signals.quantize(signals.make(sig, n, seed), w), np.zeros(n, dtype=np.int64)


def build_set(name, cfg: Config, recs, gaps_kind):
    xs, firsts, gaps = [], [], []
    psd = []
    stats = {}
    rng = np.random.default_rng(77)          # fixed seed: the pause pattern is part of the golden vectors
    for (sig, chunks, seed) in recs:
        xr, xi = record_samples(sig, chunks, seed, cfg.w)
        r = welch_fixed(xr, xi, cfg)
        psd.append(r.psd)
        for k, v in r.stats.items():
            stats[k] = stats.get(k, 0) + v
        f = np.zeros(xr.size, dtype=np.int64)
        f[0] = 1
        if gaps_kind == "random":
            g = rng.integers(0, 4, size=xr.size) * (rng.uniform(size=xr.size) < 0.3)
        else:
            g = np.zeros(xr.size, dtype=np.int64)
        xs.append((xr, xi))
        firsts.append(f)
        gaps.append(g)
    xr = np.concatenate([a for a, _ in xs])
    xi = np.concatenate([b for _, b in xs])
    first = np.concatenate(firsts)
    gap = np.concatenate(gaps).astype(np.int64)
    psd = np.concatenate(psd, axis=0)
    tl = schedule.simulate(gap, first, cfg.log2k, cfg.window)
    assert len(tl.out_cycle) == psd.size, (name, len(tl.out_cycle), psd.size)
    return {"xr": xr, "xi": xi, "first": first, "gap": gap, "psd": psd.reshape(-1),
            "bins": np.tile(np.arange(config.L), psd.shape[0]), "cycles": np.array(tl.out_cycle),
            "stats": stats, "timeline": tl}


def _hex(v, digits):
    return f"{int(v):0{digits}x}"


def write_set(name, cfg, d, out=VEC) -> dict:
    w = cfg.w
    m = (1 << w) - 1
    words = (d["gap"] << (2 * w + 1)) | (d["first"] << (2 * w)) | ((d["xr"] & m) << w) | (d["xi"] & m)
    files = {
        f"{name}_in.hex": "\n".join(_hex(v, 16) for v in words) + "\n",
        f"{name}_in.txt": "\n".join(f"{g} {f} {a} {b}" for g, f, a, b in zip(d["gap"], d["first"], d["xr"], d["xi"])) + "\n",
        f"{name}_out.hex": "\n".join(_hex(v, (2 * w + 3) // 4) for v in d["psd"]) + "\n",
        f"{name}_out.txt": "\n".join(f"{b} {p} {c}" for b, p, c in zip(d["bins"], d["psd"], d["cycles"])) + "\n",
    }
    for fn, txt in files.items():
        (out / fn).write_text(txt)
    return {
        "w": w, "mode": cfg.mode, "mode_id": cfg.mode_id, "window": cfg.window, "window_id": cfg.window_id,
        "log2k": cfg.log2k, "n_in": int(d["xr"].size), "n_out": int(d["psd"].size),
        "groups": int(d["psd"].size // config.L), "records": int(d["first"].sum()),
        "first_out_clock": int(d["cycles"][0]) if d["cycles"].size else -1,
        "last_out_clock": int(d["cycles"][-1]) if d["cycles"].size else -1,
        "end_clock": int(d["timeline"].end), "saturations": {k: int(v) for k, v in d["stats"].items()},
        "files": {fn: hashlib.sha256(txt.encode()).hexdigest() for fn, txt in files.items()},
    }


def lane_vectors(mode: str, n_rand: int = 6, seed: int = 0) -> str:
    """Lane outputs for every rotation (q, r, s) and every normaliser / tap index (the same
    inputs for every lane: the seed does not depend on the mode)."""
    rng = np.random.default_rng(seed)
    w = 24
    lines = []
    lim = (1 << (w + 1)) - 1
    cases = [(q, r, s, r) for q in range(4) for r in range(9) for s in (0, 1)]
    cases += [(0, 0, 1, i) for i in range(9, 25)]
    for q, r, s, idx in cases:
        vals = [(lim, -lim - 1), (-lim - 1, lim)] + [tuple(rng.integers(-lim - 1, lim + 1, size=2)) for _ in range(n_rand)]
        for vr, vi in vals:
            pr, pi = rotators.lane(np.int64(vr), np.int64(vi), q, r, 1 if s else -1, idx, mode)
            lines.append(f"{vr} {vi} {q} {r} {s} {idx} {int(pr)} {int(pi)}")
    return "\n".join(lines) + "\n"


def build(out: Path = VEC) -> dict:
    out.mkdir(parents=True, exist_ok=True)
    man = {}
    for name, cfg, recs, gaps in SETS:
        d = build_set(name, cfg, recs, gaps)
        man[name] = write_set(name, cfg, d, out)
    lanes = {}
    for mode in config.METHODS:
        txt = lane_vectors(mode)
        (out / f"lane_{mode}.txt").write_text(txt)
        lanes[mode] = {"file": f"lane_{mode}.txt", "mode_id": config.MODE_ID[mode], "lines": txt.count("\n"),
                       "sha256": hashlib.sha256(txt.encode()).hexdigest()}
    manifest = {"sets": man, "lanes": lanes, "format": __doc__.strip().splitlines()[0]}
    (out / "manifest.json").write_text(json.dumps(manifest, indent=1) + "\n")
    return manifest


def check(out: Path = VEC) -> list:
    """Names of committed vector files that differ from a rebuild (empty when up to date)."""
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        build(Path(td))
        bad = []
        for p in sorted(Path(td).iterdir()):
            q = out / p.name
            if not q.exists() or q.read_bytes() != p.read_bytes():
                bad.append(p.name)
        return bad
