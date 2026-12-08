"""Test signals.

The paper evaluates the hardware on an ECoG record and an fNIR (optical brain monitoring) record
of the BNCI Horizon 2020 database (data codes S02 and S01, Figs. 9 and 11).  Those records are
not part of this repository.  The experiments use synthetic signals with the same character,
named after it, and ``load_record`` reads a downloaded record (CSV, NPY or MAT):

``ecog_like``  1/f^1.8 background, alpha (10 Hz) and beta (22 Hz) rhythms, high-gamma bursts,
               50 Hz line noise, slow baseline wander; fs = 1000 Hz
``fnirs_like`` large optical offset, drift, haemodynamic responses to a block design,
               Mayer waves (0.1 Hz), respiration (0.25 Hz), cardiac pulsation (1.1 Hz) and its
               harmonic, sensor noise; fs = 10 Hz
``white``, ``pink``, ``brown``, ``ar2`` (narrow-band), ``tones`` (three tones in noise)

``quantize(x, w)`` scales a signal to a peak of ``headroom * (2^(w-1) - 1)`` and rounds it to
W-bit integers: every comparison in this repository is made on the same integer input.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

FS = {"ecog_like": 1000.0, "fnirs_like": 10.0}


def _powerlaw(n, beta, rng):
    f = np.fft.rfftfreq(n)
    f[0] = f[1]
    spec = (rng.normal(size=f.size) + 1j * rng.normal(size=f.size)) / f ** (beta / 2)
    spec[0] = 0
    x = np.fft.irfft(spec, n)
    return x / x.std()


def white(n, seed=0):
    return np.random.default_rng(seed).uniform(-1, 1, n)


def pink(n, seed=0):
    return _powerlaw(n, 1.0, np.random.default_rng(seed))


def brown(n, seed=0):
    return _powerlaw(n, 2.0, np.random.default_rng(seed))


def ar2(n, seed=0, f0=0.17, r=0.97):
    rng = np.random.default_rng(seed)
    e = rng.normal(size=n + 200)
    a1, a2 = 2 * r * np.cos(2 * np.pi * f0), -r * r
    y = np.zeros_like(e)
    for i in range(2, e.size):
        y[i] = a1 * y[i - 1] + a2 * y[i - 2] + e[i]
    return y[200:]


def tones(n, seed=0, freqs=(0.0625, 0.21, 0.3828), amps=(1.0, 0.1, 0.01), noise=1e-3):
    rng = np.random.default_rng(seed)
    t = np.arange(n)
    x = sum(a * np.cos(2 * np.pi * f * t + rng.uniform(0, 2 * np.pi)) for f, a in zip(freqs, amps))
    return x + noise * rng.normal(size=n)


def ecog_like(n, seed=0, fs=FS["ecog_like"]):
    rng = np.random.default_rng(seed)
    t = np.arange(n) / fs
    x = 1.0 * _powerlaw(n, 1.8, rng)
    alpha = (1 + 0.5 * np.sin(2 * np.pi * 0.3 * t + rng.uniform(0, 6))) * np.cos(2 * np.pi * 10.0 * t)
    beta = 0.35 * np.cos(2 * np.pi * 22.0 * t + rng.uniform(0, 6))
    gamma = 0.25 * rng.normal(size=n)
    b, a_ = _bandpass(70, 110, fs)
    gamma = _filt(b, a_, gamma) * (rng.uniform(size=n // 200 + 1).repeat(200)[:n] > 0.6)
    line = 0.3 * np.cos(2 * np.pi * 50.0 * t)
    wander = 0.8 * np.sin(2 * np.pi * 0.2 * t + rng.uniform(0, 6))
    return x + 0.8 * alpha + beta + gamma + line + wander


def fnirs_like(n, seed=0, fs=FS["fnirs_like"]):
    rng = np.random.default_rng(seed)
    t = np.arange(n) / fs
    drift = 0.1 * t / max(t[-1], 1) + 0.03 * _powerlaw(n, 2.0, rng)
    hrf_t = np.arange(0, 30, 1 / fs)
    hrf = (hrf_t / 5.0) ** 5 * np.exp(-(hrf_t - 5.0) / 1.0) * np.exp(-5) * 1.0
    hrf /= hrf.max()
    stim = np.zeros(n)
    stim[(np.arange(n) % int(40 * fs)) < int(15 * fs)] = 1.0
    resp = np.convolve(stim, hrf)[:n] / (hrf.sum())
    mayer = 0.02 * np.sin(2 * np.pi * 0.1 * t + rng.uniform(0, 6))
    resp_ = 0.015 * np.sin(2 * np.pi * 0.25 * t + rng.uniform(0, 6))
    card = 0.01 * np.sin(2 * np.pi * 1.1 * t) + 0.004 * np.sin(2 * np.pi * 2.2 * t + 1.0)
    return 0.3 + drift + 0.06 * resp + mayer + resp_ + card + 0.002 * rng.normal(size=n)


def _bandpass(lo, hi, fs):
    # second-order resonator band-pass (no scipy needed)
    f0 = np.sqrt(lo * hi) / fs
    bw = (hi - lo) / fs
    r = 1 - np.pi * bw
    a = np.array([1.0, -2 * r * np.cos(2 * np.pi * f0), r * r])
    b = np.array([1 - r, 0.0, -(1 - r)])
    return b, a


def _filt(b, a, x):
    y = np.zeros_like(x)
    for i in range(x.size):
        acc = b[0] * x[i]
        if i >= 1:
            acc += b[1] * x[i - 1] - a[1] * y[i - 1]
        if i >= 2:
            acc += b[2] * x[i - 2] - a[2] * y[i - 2]
        y[i] = acc
    return y


GENERATORS = {"ecog_like": ecog_like, "fnirs_like": fnirs_like, "white": white, "pink": pink,
              "brown": brown, "ar2": ar2, "tones": tones}


def make(name: str, n: int, seed: int = 0) -> np.ndarray:
    return GENERATORS[name](n, seed=seed)


def quantize(x, w: int, headroom: float = 0.9, center: bool = False) -> np.ndarray:
    """Scale to a peak of headroom * (2^(w-1) - 1) and round to W-bit integers."""
    x = np.asarray(x, dtype=float)
    if center:
        x = x - x.mean()
    peak = np.max(np.abs(x))
    if peak == 0:
        return np.zeros(x.shape, dtype=np.int64)
    q = np.round(x / peak * headroom * ((1 << (w - 1)) - 1)).astype(np.int64)
    return np.clip(q, -(1 << (w - 1)), (1 << (w - 1)) - 1)


def load_record(path, column: int = 0) -> np.ndarray:
    """Read a recorded signal (CSV/TXT: one column; NPY; MAT: first numeric array)."""
    p = Path(path)
    if p.suffix in (".csv", ".txt"):
        a = np.loadtxt(p, delimiter="," if p.suffix == ".csv" else None, ndmin=2)
        return a[:, column]
    if p.suffix == ".npy":
        return np.load(p).reshape(-1)
    if p.suffix == ".mat":
        from scipy.io import loadmat
        m = loadmat(p)
        for k, v in m.items():
            if not k.startswith("__") and isinstance(v, np.ndarray) and v.dtype.kind in "fiu" and v.size > 128:
                return v.reshape(v.shape[0], -1)[:, column] if v.ndim > 1 else v.reshape(-1)
    raise ValueError(f"cannot read {p}")
