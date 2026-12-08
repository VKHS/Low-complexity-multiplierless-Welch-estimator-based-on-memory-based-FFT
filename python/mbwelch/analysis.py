"""Experiments of the repository (``python -m mbwelch experiments`` writes ``results/*.json``).

Every number comes from the bit-accurate model (identical to the RTL, HLS and MATLAB outputs on
the golden vectors), the floating-point references, the cycle-accurate schedule, or a tool
run recorded in its own file (Yosys, Icarus).  Nothing is estimated or projected.

accuracy     SQNR of the PSD against word length (8 ... 24) for both constant sets and several
             signals, against the exact Welch estimate and against the floating-point model
fft          SNR of the 64-point FFT against word length
fd           the half-bin (fractional-delay) merge: SNR of the odd bins and PSD SQNR against the
             number of taps and the kind of kernel, with the bound of the truncated kernel
windows      the four frequency-domain windows: taps, ENBW, side lobes, accuracy
averaging    variance of the estimate against K, and the Save/Add rounding error
ccssi        both constant sets, Fig. 5 as drawn, the common-radius design space
photos       twelve photographs at their own sizes: SQNR per photograph, spectra, slopes, clocks
ladder       three scenes from QCIF to 1080p
budget       clocks per phase, lane utilisation, memory bits
methods      the lane built four ways (CCSSI with both constant sets, ordinary multiplication,
             CORDIC): rotation error per angle, FFT SNR and PSD SQNR against word length, the
             design spaces of the CORDIC (micro-rotations) and of the multiplier (coefficient bits)
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np

from . import ccssi, config, estimator, fft64, images, merge, reference, rotators, schedule, signals, window
from .config import Config

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results"

SIGNALS = ("ecog_like", "fnirs_like", "white", "pink", "tones")
WS = tuple(range(8, 25, 2))


def _f(x, nd=3):
    return None if x is None else (float("inf") if math.isinf(x) else round(float(x), nd))


# ---------------------------------------------------------------- accuracy against word length
def accuracy(n_chunks: int = 129, log2k: int = 3, win: str = "hann", seed: int = 3) -> dict:
    rows = []
    merge_only = {}
    for sig in SIGNALS:
        x0 = signals.make(sig, n_chunks * config.N, seed)
        for w in WS:
            x = signals.quantize(x0, w)
            ex = reference.welch_exact(x, win, 1 << log2k)
            fl = reference.welch_float_model(x, win, 1 << log2k)
            if w == WS[-1]:
                merge_only[sig] = _f(reference.sqnr_db(ex, fl))
            for mode in config.MODES:
                r = estimator.welch_fixed(x, None, Config(w, mode, win, log2k))
                rows.append({"signal": sig, "mode": mode, "w": w, "sqnr_exact": _f(reference.sqnr_db(ex, r.psd)),
                             "sqnr_float": _f(reference.sqnr_db(fl, r.psd)),
                             "saturations": sum(r.stats.values())})
    return {"window": win, "k": 1 << log2k, "chunks": n_chunks, "rows": rows, "merge_only": merge_only,
            "fs": signals.FS}


def fft_accuracy(n: int = 400, seed: int = 1) -> dict:
    rng = np.random.default_rng(seed)
    rows = []
    for w in WS:
        x = rng.integers(-(1 << (w - 1)), 1 << (w - 1), size=(n, config.N))
        ref = fft64.fft64_float(x)
        for mode in config.MODES:
            st = {}
            Xr, Xi = fft64.fft64_fixed(x, np.zeros_like(x), mode, w, st)
            rows.append({"mode": mode, "w": w, "snr": _f(reference.snr_complex_db(ref, Xr + 1j * Xi)),
                         "saturations": st.get("sat_rot", 0)})
    limit = {m: _f(-20 * math.log10(max(ccssi.constant_set(m).rotation_error(r) for r in range(9)))) for m in config.MODES}
    return {"chunks": n, "rows": rows, "worst_rotation_error_db": limit}


# ---------------------------------------------------------------- the half-bin merge
def fd_study(taps=range(2, 13), kinds=("sinc", "exact", "lagrange", "unidirectional"),
             sigs=("white", "pink", "brown", "ecog_like", "fnirs_like", "ar2"), seed: int = 5) -> dict:
    rows = []
    n_chunks = 129
    for sig in sigs:
        x = signals.make(sig, n_chunks * config.N, seed)
        c = x.size // config.N
        ch = x[: c * config.N].reshape(c, config.N)
        X = np.fft.fft(ch, axis=-1) / config.N
        D = (X[:-1] - X[1:]) / 2
        odd_exact = merge.half_bin_exact(D)
        ex = reference.welch_exact(x, "hann", 8)
        for kind in kinds:
            for t in taps:
                odd = merge.half_bin(D, t, kind)
                fl = reference.welch_float_model(x, "hann", 8, taps=t, kind=kind)
                rows.append({"signal": sig, "kind": kind, "taps": t,
                             "snr_odd": _f(reference.snr_complex_db(odd_exact, odd)),
                             "sqnr_psd": _f(reference.sqnr_db(ex, fl))})
    bound = [{"taps": t, "kept_energy": _f(merge.kept_energy(t), 5),
              "bound_db": _f(-10 * math.log10(1 - merge.kept_energy(t)))} for t in taps]
    resp = merge.frequency_response(8)
    return {"rows": rows, "bound": bound,
            "paper_table2": {"taps": [3, 4, 5, 6, 7, 8], "snr_db": [8.14, 37.86, 15.21, 50.08, 20.67, 51.46]},
            "hardware_taps": {"c_real": [_f(c, 6) for c in ccssi.FD_C_REAL], "c_int": list(ccssi.FD_C),
                              "h": [_f(v, 6) for v in resp["h"]], "offsets": resp["offsets"].tolist()}}


# ---------------------------------------------------------------- windows
def window_study(seed: int = 7) -> dict:
    rows = []
    x0 = signals.make("tones", 129 * config.N, seed)
    e0 = signals.make("ecog_like", 129 * config.N, seed)
    for name in config.WINDOWS:
        m = window.window_metrics(name)
        h_int = ccssi.WIN_H[name]
        # side lobe of the realised (integer) taps
        wv = h_int[0] / 2 ** config.E + 2 * h_int[1] / 2 ** config.E * np.cos(2 * np.pi * np.arange(128) / 128) + \
            2 * h_int[2] / 2 ** config.E * np.cos(4 * np.pi * np.arange(128) / 128)
        Wf = np.abs(np.fft.fft(wv, 128 * 64))
        Wf = 20 * np.log10(Wf / Wf.max() + 1e-300)
        k = int(round(m["mainlobe_half_width_bins"] * 64))
        sl_int = float(Wf[k:len(Wf) // 2].max())
        acc = {}
        for sig, x00 in (("tones", x0), ("ecog_like", e0)):
            for mode in config.MODES:
                for w in (12, 16):
                    x = signals.quantize(x00, w)
                    r = estimator.welch_fixed(x, None, Config(w, mode, name, 3))
                    acc[f"{sig}/{mode}/w{w}"] = {
                        "exact": _f(reference.sqnr_db(reference.welch_exact(x, name, 8), r.psd)),
                        "float": _f(reference.sqnr_db(reference.welch_float_model(x, name, 8), r.psd))}
        rows.append({**{k_: (_f(v, 4) if isinstance(v, float) else v) for k_, v in m.items()},
                     "taps_real": list(ccssi.WIN_REAL[name]), "taps_int": list(h_int),
                     "highest_sidelobe_db_realised": _f(sl_int, 2), "clocks_per_bin": schedule.win_clocks_per_bin(name),
                     "accuracy": acc})
    return {"rows": rows}


# ---------------------------------------------------------------- averaging K
def averaging(seed: int = 11, w: int = 16, n_groups: int = 64) -> dict:
    rows = []
    for lk in range(0, 7):
        k = 1 << lk
        n_chunks = n_groups * k + 1
        x = signals.quantize(signals.make("white", n_chunks * config.N, seed), w)
        ex = reference.welch_exact(x, "hann", k)
        r = estimator.welch_fixed(x, None, Config(w, "fine", "hann", lk))
        fl = reference.welch_float_model(x, "hann", k)
        band = slice(4, 60)
        nstd_ex = float(np.mean(np.std(ex[:, band], axis=0) / np.mean(ex[:, band], axis=0)))
        nstd_hw = float(np.mean(np.std(r.psd[:, band], axis=0) / np.mean(r.psd[:, band], axis=0)))
        rows.append({"log2k": lk, "k": k, "groups": int(r.psd.shape[0]), "nstd_exact": _f(nstd_ex, 4),
                     "nstd_hw": _f(nstd_hw, 4), "theory": _f(1 / math.sqrt(k) * math.sqrt(1 + 2 * 0.1667 ** 2 * (k - 1) / k), 4),
                     "sqnr_float": _f(reference.sqnr_db(fl, r.psd))})
    return {"w": w, "window": "hann", "signal": "white", "rows": rows,
            "note": "theory: Welch's variance ratio for a Hann window with 50 % overlap, sqrt((1 + 2 rho^2 (K-1)/K) / K), rho = 0.167"}


# ---------------------------------------------------------------- CCSSI constants
def ccssi_study() -> dict:
    sets = {}
    for mode in config.MODES:
        cs = ccssi.constant_set(mode)
        rows = []
        for t in cs.table():
            rows.append({"r": t["r"], "angle_deg": _f(math.degrees(t["angle"]), 4), "a": t["a"], "b": t["b"],
                         "N": t["N"], "radius": _f(t["radius"], 4), "angle_error": _f(t["angle_error"], 6),
                         "gain_error": _f(t["gain"] - 1, 6), "rotation_error": _f(t["rotation_error"], 6),
                         "terms_a": len(t["csd_a"]), "terms_b": len(t["csd_b"]), "terms_N": len(t["csd_N"])})
        sets[mode] = {"rows": rows, "cost": ccssi.set_cost(mode)}
    g5 = ccssi.fig5_gains()
    return {"sets": sets, "fig5": {"blocks": ccssi.fig5_blocks(), "gains": [{k: _f(v, 4) if isinstance(v, float) else v
                                                                           for k, v in r.items()} for r in g5["rows"]],
                                   "series_spread": _f(g5["series_spread"], 3), "per_R_spread": _f(g5["per_R_spread"], 3)},
            "design_space": [{k: _f(v, 7) if isinstance(v, float) else v for k, v in r.items()} for r in ccssi.design_space()],
            "groups": {g: {"method": m, "angles": list(rs), "radius": R} for g, (m, rs, R) in ccssi.PAPER_GROUPS.items()},
            "limits": {"T_G": ccssi.T_G, "T_N": ccssi.T_N, "SH_G": ccssi.SH_G, "SH_N": ccssi.SH_N, "E": config.E}}


# ---------------------------------------------------------------- photographs
def photos(ws=(8, 10, 12, 16), win: str = "hann", spectra_ws=(12, 16)) -> dict:
    rows, spectra = [], {}
    for name in images.NATIVE:
        img = images.load(name)
        row = {"name": name, "shape": list(img.shape), "results": {}}
        for w in ws:
            for mode in config.MODES:
                s = images.spectrum(img, w, mode, win, axis=1)
                row["results"][f"{mode}/w{w}"] = {"sqnr_float": _f(s["sqnr_float"]), "sqnr_exact": _f(s["sqnr_exact"]),
                                                   "saturations": sum(s["saturations"].values())}
                if mode == "paper" and w == ws[0]:
                    row.update({"records": s["records"], "length": s["length"], "k": s["k"], "groups": s["groups"],
                                "segments": s["segments"], "clocks": s["clocks"], "merge_sqnr": _f(s["merge_sqnr"])})
                if w in spectra_ws:
                    sp = spectra.setdefault(name, {})
                    # one-sided spectra (bins 0..64) in units of the 8-bit luma: divide by 4^(W - 8)
                    unit = float(4 ** (w - 8))
                    sp[f"{mode}/w{w}"] = (s["hw"][:65] / unit).tolist()
                    sp["exact"] = (s["exact"][:65] / unit).tolist()
                    sp[f"float/w{w}"] = (s["float"][:65] / unit).tolist()
                    sp["slope_exact"] = _f(images.slope(s["exact"]))
                    sp[f"slope_{mode}/w{w}"] = _f(images.slope(s["hw"]))
        v = images.spectrum(img, 12, "paper", win, axis=0)
        spectra[name]["vertical_exact"] = (v["exact"][:65] / 16.0).tolist()
        spectra[name]["vertical_paper/w12"] = (v["hw"][:65] / 16.0).tolist()
        spectra[name]["slope_vertical"] = _f(images.slope(v["exact"]))
        rows.append(row)
    return {"window": win, "ws": list(ws), "spectra_ws": list(spectra_ws), "rows": rows, "spectra": spectra,
            "input": "x = (luma - 128) * 2^(W - 8)", "spectra_unit": "8-bit luma squared (PSD words / 4^(W - 8))"}


def ladder(win: str = "hann", ws=(12, 16)) -> dict:
    rows = []
    for item in images.ladder():
        img = item["image"]
        for w, mode in [(w, m) for w in ws for m in config.MODES]:
            s = images.spectrum(img, w, mode, win, axis=1)
            x = images.rows_as_records(img, w, 1)
            lk = images.log2k_for(x.shape[1])
            ex = reference.welch_exact(x, win, 1 << lk).reshape(-1, config.L)
            band = slice(4, 60)
            spread = float(np.mean(np.std(ex[:, band], axis=0) / np.mean(ex[:, band], axis=0)))
            rows.append({"source": item["source"], "size": item["size"], "shape": list(img.shape),
                         "scale": _f(item["scale"], 4), "w": w, "mode": mode, "k": s["k"], "groups": s["groups"],
                         "segments": s["segments"], "sqnr_float": _f(s["sqnr_float"]), "sqnr_exact": _f(s["sqnr_exact"]),
                         "slope_exact": _f(images.slope(s["exact"])), "slope_hw": _f(images.slope(s["hw"])),
                         "group_spread": _f(spread, 4), "clocks": s["clocks"],
                         "clocks_per_pixel": _f(s["clocks"] / (img.shape[0] * img.shape[1]), 4)})
    return {"window": win, "ws": list(ws), "rows": rows}


# ---------------------------------------------------------------- implementation budget
def budget() -> dict:
    out = {}
    for name in ("hann", "blackman"):
        out[name] = {"phases": schedule.chunk_budget(name), "chunk_clocks": schedule.chunk_clocks(name),
                     "first_chunk_clocks": schedule.CHUNK_FIRST,
                     "samples_per_clock": _f(schedule.samples_per_clock(name), 5),
                     "lane": {k: _f(v, 4) if isinstance(v, float) else v for k, v in schedule.lane_utilisation(name).items()}}
    mem = []
    for w in (10, 12, 16, 24):
        words = {"M_1..M_4 (banks)": 4 * 16, "M_5": 64, "D buffer": 64, "Y buffer": 128, "Save/Add": 128}
        mem.append({"w": w, "words": words, "bits": {k: v * 2 * w for k, v in words.items()},
                    "total_bits": sum(v * 2 * w for v in words.values())})
    out["memory"] = mem
    return out


# ---------------------------------------------------------------- the lanes compared
def _realised(method: str, r: int, fn=None) -> complex:
    amp = 1 << 24
    if fn is None:
        pr, pi = rotators.lane(np.int64(amp), np.int64(0), 0, r, 1, r, method)
    else:
        pr, pi = fn(np.int64(amp), np.int64(0), r)
    return complex(int(pr), int(pi)) / (amp * 2.0 ** config.E)


def methods(n_fft: int = 400, n_chunks: int = 129, log2k: int = 3, win: str = "hann", seed: int = 3) -> dict:
    """The lane four ways in the same estimator (the controller, the schedule and every other
    block unchanged): rotation error, FFT SNR and PSD SQNR against word length, and the design
    spaces of the CORDIC (micro-rotations) and the multiplier (coefficient fraction bits)."""
    out = {"methods": list(config.METHODS), "label": dict(rotators.LABEL), "window": win, "k": 1 << log2k,
           "chunks": n_chunks, "fft_chunks": n_fft,
           "cordic": {"ni": rotators.NI, "guard": rotators.GUARD, "aw": rotators.AW, "k": rotators.cordic_k(),
                      "gain": _f(rotators.cordic_gain(rotators.NI), 9), "theta": list(rotators.cordic_theta()),
                      "atan": list(rotators.cordic_atan()),
                      "equal_accuracy": {m: rotators.equal_accuracy_iterations(m) for m in config.MODES}},
           "mult": {"cb": rotators.CB, "rom": [list(x) for x in rotators.mult_rom()]}}
    rot = {}
    for m in config.METHODS:
        z = [_realised(m, r) for r in range(9)]
        ideal = [complex(math.cos(r * math.pi / 32), math.sin(r * math.pi / 32)) for r in range(9)]
        rot[m] = {"error": [_f(abs(a - b), 9) for a, b in zip(z, ideal)],
                  "angle_error_deg": [_f(math.degrees(math.atan2(a.imag, a.real) - r * math.pi / 32), 6)
                                      for r, a in enumerate(z)],
                  "gain_error": [_f(abs(a) - 1.0, 9) for a in z]}
        rot[m]["max"] = max(rot[m]["error"])
    out["rotation"] = rot
    # FFT alone: the same random chunks as fft_accuracy
    rng = np.random.default_rng(1)
    rows = []
    for w in WS:
        x = rng.integers(-(1 << (w - 1)), 1 << (w - 1), size=(n_fft, config.N))
        ref = fft64.fft64_float(x)
        for m in config.METHODS:
            st = {}
            Xr, Xi = fft64.fft64_fixed(x, np.zeros_like(x), m, w, st)
            rows.append({"method": m, "w": w, "snr": _f(reference.snr_complex_db(ref, Xr + 1j * Xi)),
                         "saturations": st.get("sat_rot", 0)})
    out["fft"] = rows
    # the whole estimator: PSD SQNR against the float model and against exact Welch
    rows = []
    for sig in SIGNALS:
        x0 = signals.make(sig, n_chunks * config.N, seed)
        for w in WS:
            x = signals.quantize(x0, w)
            ex = reference.welch_exact(x, win, 1 << log2k)
            fl = reference.welch_float_model(x, win, 1 << log2k)
            for m in config.METHODS:
                r = estimator.welch_fixed(x, None, Config(w, m, win, log2k))
                rows.append({"signal": sig, "method": m, "w": w, "sqnr_exact": _f(reference.sqnr_db(ex, r.psd)),
                             "sqnr_float": _f(reference.sqnr_db(fl, r.psd)), "saturations": sum(r.stats.values())})
    out["psd"] = rows
    # design spaces: FFT SNR at W = 16 and 24 on the first 100 chunks of the same kind
    rng = np.random.default_rng(2)
    xs = {w: rng.integers(-(1 << (w - 1)), 1 << (w - 1), size=(100, config.N)) for w in (16, 24)}

    def fft_snr(fn, w):
        Xr, Xi = fft64.fft64_fixed(xs[w], np.zeros_like(xs[w]), fn, w)
        return _f(reference.snr_complex_db(fft64.fft64_float(xs[w]), Xr + 1j * Xi))
    out["cordic_sweep"] = [{"ni": n, "max_error": _f(rotators.cordic_max_error(n), 9), "k": rotators.cordic_k(n),
                            "adders": 3 * n + 6, "fft_snr_w16": fft_snr(rotators.twiddle_cordic(n), 16),
                            "fft_snr_w24": fft_snr(rotators.twiddle_cordic(n), 24)} for n in range(1, rotators.NI_MAX + 1)]
    out["mult_sweep"] = [{"cb": cb, "max_error": _f(rotators.mult_max_error(cb), 9),
                          "fft_snr_w16": fft_snr(rotators.twiddle_mult(cb), 16),
                          "fft_snr_w24": fft_snr(rotators.twiddle_mult(cb), 24)} for cb in range(2, rotators.CB + 1)]
    out["ccssi_points"] = {m: {"max_error": rot[m]["max"],
                               "fft_snr_w16": fft_snr(lambda vr, vi, e, m=m: rotators.twiddle(vr, vi, e, m), 16),
                               "fft_snr_w24": fft_snr(lambda vr, vi, e, m=m: rotators.twiddle(vr, vi, e, m), 24)}
                           for m in config.MODES}
    out["cost"] = {m: rotators.cost(m, 16) for m in config.METHODS}
    return out


# ---------------------------------------------------------------- all
def run_all(out: Path = RES, quick: bool = False, only=None) -> dict:
    out.mkdir(parents=True, exist_ok=True)
    jobs = {"accuracy": accuracy, "fft": fft_accuracy, "fd": fd_study, "windows": window_study,
            "averaging": averaging, "ccssi": ccssi_study, "budget": budget, "photos": photos, "ladder": ladder,
            "methods": methods}
    if quick:
        jobs = {k: v for k, v in jobs.items() if k not in ("photos", "ladder")}
    if only:
        unknown = set(only) - set(jobs)
        if unknown:
            raise ValueError(f"unknown experiments: {sorted(unknown)}; choose from {sorted(jobs)}")
        jobs = {k: v for k, v in jobs.items() if k in only}
    done = {}
    for name, fn in jobs.items():
        t0 = time.time()
        res = fn()
        (out / f"{name}.json").write_text(json.dumps(res, indent=1, default=_json_default) + "\n")
        done[name] = round(time.time() - t0, 1)
        print(f"{name:10s} {done[name]:6.1f} s")
    return done


def _json_default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, tuple):
        return list(o)
    raise TypeError(type(o))
