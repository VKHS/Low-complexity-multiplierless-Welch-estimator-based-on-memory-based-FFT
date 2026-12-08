"""Photographs at several sizes as test signals of the estimator.

Every row of a photograph is a record of the estimator (``in_first`` on its first pixel): the
row is cut into 64-pixel chunks, consecutive chunks form 128-pixel segments with 50 % overlap,
and the Save/Add unit averages K segments.  The mean of the PSD words of all rows is the
horizontal power spectrum of the photograph; the columns give the vertical one.  A natural
photograph has a power spectrum close to 1/f^alpha with alpha near 2, a good test of the
dynamic range of a short word length.

Native-size set (grey, 8 bits; colour photographs converted with the ITU-R BT.601 luma
weights), all from the scikit-image sample data:

    camera, cell, coffee, chelsea, rocket, motorcycle (left view of stereo_motorcycle), clock,
    hubble_deep_field, retina, immunohistochemistry, coins, page

Resolution ladder: QCIF 176 x 144, CIF 352 x 288, VGA 640 x 480, 720p 1280 x 720 and 1080p
1920 x 1080 versions of three photographs (centre crop to the aspect ratio, Lanczos resampling).

Input word: x = (luma - 128) * 2^(W - 8), the full W-bit range; a row is cut to a multiple of
64 pixels (at most 63 pixels of a row are not used).
"""
from __future__ import annotations

from functools import lru_cache

import numpy as np

from . import config, estimator, reference, schedule
from .config import Config

NATIVE = ("camera", "cell", "coffee", "chelsea", "rocket", "motorcycle", "clock",
          "hubble_deep_field", "retina", "immunohistochemistry", "coins", "page")
LADDER_SOURCES = ("retina", "hubble_deep_field", "motorcycle")
SIZES = {"QCIF": (144, 176), "CIF": (288, 352), "VGA": (480, 640), "720p": (720, 1280), "1080p": (1080, 1920)}


def luma(rgb: np.ndarray) -> np.ndarray:
    """ITU-R BT.601 luma of an 8-bit RGB image, rounded to 8 bits."""
    rgb = np.asarray(rgb, dtype=float)[..., :3]
    y = 0.299 * rgb[..., 0] + 0.587 * rgb[..., 1] + 0.114 * rgb[..., 2]
    return np.clip(np.round(y), 0, 255).astype(np.uint8)


@lru_cache(maxsize=None)
def load(name: str) -> np.ndarray:
    """8-bit grey version of a test photograph (read-only array)."""
    from skimage import data
    img = data.stereo_motorcycle()[0] if name == "motorcycle" else getattr(data, name)()
    img = np.asarray(img)
    if img.dtype != np.uint8:
        img = np.clip(np.round(img * 255 if img.max() <= 1.0 else img), 0, 255).astype(np.uint8)
    out = luma(img) if img.ndim == 3 else img
    out.setflags(write=False)
    return out


def resample(img: np.ndarray, size: tuple) -> tuple:
    """Centre crop to the aspect ratio of ``size`` (rows, cols), then Lanczos resampling.
    Returns the image and the scale factor (output pixels per source pixel, linear)."""
    from PIL import Image
    h, w = img.shape
    th, tw = size
    if w * th > h * tw:
        cw, ch = round(h * tw / th), h
    else:
        cw, ch = w, round(w * th / tw)
    r0, c0 = (h - ch) // 2, (w - cw) // 2
    crop = img[r0:r0 + ch, c0:c0 + cw]
    out = Image.fromarray(np.ascontiguousarray(crop)).resize((tw, th), Image.LANCZOS)
    return np.asarray(out, dtype=np.uint8), tw / cw


def ladder() -> list:
    out = []
    for src in LADDER_SOURCES:
        base = load(src)
        for label, size in SIZES.items():
            img, scale = resample(base, size)
            out.append({"source": src, "size": label, "shape": img.shape, "scale": scale, "image": img})
    return out


def rows_as_records(img: np.ndarray, w: int, axis: int = 1) -> np.ndarray:
    """Rows (axis = 1) or columns (axis = 0) as W-bit records cut to a multiple of 64 pixels."""
    a = np.asarray(img, dtype=np.int64)
    if axis == 0:
        a = a.T
    n = (a.shape[1] // config.N) * config.N
    return (a[:, :n] - 128) << (w - 8)


def log2k_for(length: int, k_max: int = 16) -> int:
    """The largest K = 2^log2k <= min(k_max, segments of one record)."""
    seg = length // config.N - 1
    k = 1
    while k * 2 <= min(seg, k_max):
        k *= 2
    return int(np.log2(k))


def spectrum(img: np.ndarray, w: int, mode: str, window: str = "hann", axis: int = 1, k_max: int = 16) -> dict:
    """Hardware, floating-point model and exact Welch spectra of a photograph."""
    x = rows_as_records(img, w, axis)
    lk = log2k_for(x.shape[1], k_max)
    cfg = Config(w, mode, window, lk)
    r = estimator.welch_fixed(x, None, cfg)
    fl = reference.welch_float_model(x, window, cfg.k)
    ex = reference.welch_exact(x, window, cfg.k)
    hw = r.psd.astype(float)
    return {
        "records": int(x.shape[0]), "length": int(x.shape[1]), "log2k": lk, "k": cfg.k,
        "groups": int(hw.shape[0] * hw.shape[1]), "segments": int(r.segments * x.shape[0]),
        "hw": hw.reshape(-1, config.L).mean(axis=0), "float": fl.reshape(-1, config.L).mean(axis=0),
        "exact": ex.reshape(-1, config.L).mean(axis=0),
        "sqnr_float": reference.sqnr_db(fl, hw), "sqnr_exact": reference.sqnr_db(ex, hw),
        "merge_sqnr": reference.sqnr_db(ex, fl), "saturations": r.stats,
        "clocks": schedule.clocks_for(x.shape[0] * x.shape[1], x.shape[0], window),
    }


def slope(psd: np.ndarray, k_lo: int = 2, k_hi: int = 48) -> float:
    """alpha of P(f) ~ f^-alpha by a least-squares fit over bins k_lo .. k_hi (one-sided)."""
    k = np.arange(k_lo, k_hi + 1)
    p = np.maximum(np.asarray(psd, dtype=float)[k], 1e-30)
    a, _ = np.polyfit(np.log10(k), np.log10(p), 1)
    return float(-a)
