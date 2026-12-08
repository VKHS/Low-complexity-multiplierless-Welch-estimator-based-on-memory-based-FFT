"""The build record of the results page (``artifact/data/evidence.json``).

``collect(root)`` gathers every number that the page shows, each with its basis:

* ``built``    computed by this package (the experiments in ``results/*.json`` and the models)
* ``ci``       established by a flow outside Python and recorded in ``results/`` by its script
               (Icarus Verilog, Verilator, g++ HLS C simulation, GNU Octave, Yosys)
* ``paper``    quoted from the paper, not re-measured
* ``pending``  not measured yet (shown in red)

Nothing is estimated or projected.  ``cross_checks`` are consistency checks that must hold for
the page to be built (the generated ROMs and vectors equal a rebuild, the schedule and the
vectors agree, the recorded flows passed).
"""
from __future__ import annotations

import hashlib
import json
import math
import platform
from pathlib import Path

import numpy as np

from . import __version__, ccssi, config, emit, rotators, schedule, vectors

PAPER = {
    "title": "Low Complexity Multiplierless Welch Estimator Based on Memory-Based FFT",
    "authors": "AbdolVahab Khalili Sadaghiani, Samad Sheikhaei and Behjat Forouzandeh",
    "journal": "Journal of Circuits, Systems and Computers",
    "volume": "31", "issue": "15", "article": "2220003", "year": 2022,
    "doi": "10.1142/S0218126622200031",
    # Table 2: SNR of the FD filter against its taps (random signal)
    "table2": {"taps": [3, 4, 5, 6, 7, 8], "snr_db": [8.14, 37.86, 15.21, 50.08, 20.67, 51.46]},
    # Table 3: significant taps of the windows in the frequency domain
    "table3": {"rect": 1, "hann": 3, "hamming": 3, "blackman": 5},
    # Table 4: SQNR at WL = 10 (BNCI records S02 ECoG and S01 fNIR)
    "table4": {"methods": ["[5]", "[6]", "[7]", "[8]", "[9]", "[10]", "[11]", "Radix-2,4", "Unrolled CORDIC",
                           "Single CORDIC", "Proposed"],
               "ecog": [9, 9.2, 9.4, 8.7, 8.9, 9.3, 9.6, 9.9, 9.9, 9.9, 10.6],
               "fnir": [20.3, 20.7, 20.5, 20.4, 21.8, 22.1, 22.7, 23.4, 23.4, 23.4, 24.7]},
    # Table 5: resources on Artix-7 (reproduced by the authors), DSP, LUT, FF, Msps, mW
    "table5": [
        ["Welch estimator of [5]", 188, 3257, 3148, 178, 187],
        ["Welch estimator with the FFT of [6]", 164, 2124, 3471, 213, 179],
        ["Welch estimator with the FFT of [7]", 188, 3778, 4041, 209, 195],
        ["Welch estimator with the FFT of [8]", 175, 2964, 3056, 89, 124],
        ["Welch estimator with the FFT of [9]", 122, 2684, 1947, 115, 148],
        ["Welch estimator with the FFT of [10]", 194, 2278, 1872, 221, 234],
        ["Welch estimator with the FFT of [11]", 60, 2249, 3026, 126, 205],
        ["Welch estimator with the Radix-2-4 FFT", 64, 2443, 2575, 85, 188],
        ["Welch estimator with the FFT based on Unrolled CORDIC", 0, 2563, 2712, 97, 138],
        ["Welch estimator with the FFT based on Single CORDIC", 0, 2486, 2648, 75, 119],
        ["Proposed Welch estimator", 0, 2448, 2474, 120, 96],
    ],
}
SOURCE_GLOBS = ("python/mbwelch/*.py", "rtl/*.v", "rtl/*.vh", "sim/*.v", "hls/src/*", "hls/tb/*", "matlab/*.m")


def _r(x, d=4):
    if x is None:
        return None
    if isinstance(x, float) and (math.isinf(x) or math.isnan(x)):
        return None
    return round(float(x), d)


def digest_files(root: Path, globs=SOURCE_GLOBS) -> dict:
    h = hashlib.sha256()
    files = sorted({p for g in globs for p in root.glob(g) if p.is_file()})
    for p in files:
        h.update(p.relative_to(root).as_posix().encode())
        h.update(b"\0")
        h.update(p.read_bytes())
    return {"sha256": h.hexdigest(), "files": len(files), "globs": list(globs)}


def _environment() -> dict:
    env = {"python": platform.python_version(), "numpy": np.__version__}
    for mod, key in (("skimage", "scikit-image"), ("PIL", "pillow")):
        try:
            env[key] = __import__(mod).__version__
        except Exception:                                    # noqa: BLE001 - optional packages
            env[key] = None
    return env


def _load(res: Path, name: str):
    p = res / f"{name}.json"
    return json.loads(p.read_text()) if p.exists() else None


def _constants() -> dict:
    out = {"E": config.E, "limits": {"T_G": ccssi.T_G, "T_N": ccssi.T_N, "SH_G": ccssi.SH_G, "SH_N": ccssi.SH_N},
           "fd_c": list(ccssi.FD_C), "win_h": {k: list(v) for k, v in ccssi.WIN_H.items()},
           "win_real": {k: list(v) for k, v in ccssi.WIN_REAL.items()}, "sets": {}}
    for mode in config.MODES:
        cs = ccssi.constant_set(mode)
        rows = []
        for r in range(9):
            a, b = cs.G[r]
            rows.append({"r": r, "a": a, "b": b, "N": cs.N[r], "angle_error_deg": _r(math.degrees(cs.angle_error(r)), 4),
                         "rotation_error": _r(cs.rotation_error(r), 7), "gain": _r(cs.gain(r), 7)})
        cost = ccssi.set_cost(mode)
        out["sets"][mode] = {"rows": rows, "cost": {k: (_r(v, 7) if isinstance(v, float) else v) for k, v in cost.items()},
                             "scale_table": [v for _, _, v in ccssi.scale_table(mode)]}
    out["mult"] = {"cb": rotators.CB, "rom": [list(x) for x in rotators.mult_rom()]}
    out["cordic"] = {"ni": rotators.NI, "guard": rotators.GUARD, "aw": rotators.AW, "theta": list(rotators.cordic_theta()),
                     "atan": list(rotators.cordic_atan()), "k": rotators.cordic_k(),
                     "scale_table": list(rotators.cordic_scale_table())}
    return out


def collect(root: Path, results: Path | None = None, log=print) -> dict:
    root = Path(root)
    res = Path(results) if results else root / "results"
    acc, fft, fd, win, avg = (_load(res, n) for n in ("accuracy", "fft", "fd", "windows", "averaging"))
    cc, bud, ph, ld = (_load(res, n) for n in ("ccssi", "budget", "photos", "ladder"))
    ys, act, mut, ver = (_load(res, n) for n in ("yosys_xc7", "rtl_activity", "mutations", "verification"))
    me, la = _load(res, "methods"), _load(res, "lanes")
    man = json.loads((root / "vectors" / "manifest.json").read_text())
    log("results loaded")

    ev = {"meta": {
        "repository": "low-complexity-multiplierless-welch-estimator-based-on-memory-based-fft",
        "package_version": __version__,
        "source": digest_files(root),
        "vectors": {"manifest_sha256": hashlib.sha256((root / "vectors" / "manifest.json").read_bytes()).hexdigest(),
                    "sets": len(man["sets"]), "psd_words": sum(e["n_out"] for e in man["sets"].values()),
                    "lane_products": sum(v["lines"] for v in man["lanes"].values())},
        "environment": _environment(),
    }, "paper": PAPER}

    ev["constants"] = _constants()
    ev["schedule"] = {
        "phases": {w: [{"phase": p, "clocks": n} for p, n in schedule.phases(w)] for w in ("hann", "blackman")},
        "chunk_clocks": {w: schedule.chunk_clocks(w) for w in ("hann", "blackman")},
        "first_chunk_clocks": schedule.CHUNK_FIRST,
        "samples_per_clock": {w: _r(schedule.samples_per_clock(w), 5) for w in ("hann", "blackman")},
        "lane": {w: {k: _r(v, 4) for k, v in schedule.lane_utilisation(w).items()} for w in ("hann", "blackman")},
        "out_offset": "12 + c + c k (c = 3 Blackman, 2 otherwise)",
        "budget": bud,
    }
    ev["accuracy"] = acc
    ev["fft"] = fft
    if fd is not None:
        ev["fd"] = {"bound": fd["bound"], "hardware_taps": fd["hardware_taps"],
                    "white": [r for r in fd["rows"] if r["signal"] == "white"],
                    "sinc": [r for r in fd["rows"] if r["kind"] == "sinc"]}
    ev["windows"] = win
    ev["averaging"] = avg
    if cc is not None:
        ev["ccssi"] = {"design_space": cc["design_space"], "fig5": cc["fig5"], "groups": cc["groups"]}
    if ph is not None:
        ev["photos"] = {"window": ph["window"], "ws": ph["ws"], "input": ph["input"],
                        "rows": ph["rows"],
                        "slopes": {n: {k: v for k, v in s.items() if k.startswith("slope")} for n, s in ph["spectra"].items()},
                        "merge_lift_db": {n: _r(float(np.max(10 * np.log10(np.array(s["float/w16"][1:]) /
                                                                          np.array(s["exact"][1:])))), 2)
                                          for n, s in ph["spectra"].items()}}
    ev["ladder"] = ld
    ev["implementation"] = {
        "yosys": [{"w": r["w"], "mode": r["mode"], **{k: r["total"][k] for k in ("LUT", "FF", "CARRY4", "LUTRAM_cells",
                                                                                  "RAMB18E1", "DSP48E1")},
                   "lane_lut": r["modules"]["mbw_lane"][0]["LUT"], "tool": r["tool"]} for r in ys] if ys else None,
        "activity": ({"set": act["set"], "total": act["total"], "total_without_lp": act["total_without_lp"],
                      "blocks": {b: {"bits": v["bits"], "total": v["total"], "total_without_lp": v["total_without_lp"]}
                                 for b, v in act["blocks"].items()}, "tool": act.get("tool")} if act else None),
        "memory": bud["memory"] if bud else None,
    }
    if me is not None:
        ev["methods"] = {"label": me["label"], "cordic": {k: me["cordic"][k] for k in ("ni", "guard", "aw", "k", "gain",
                                                                                     "equal_accuracy")},
                         "rotation": {m: {"max": v["max"], "error": v["error"]} for m, v in me["rotation"].items()},
                         "fft": me["fft"], "psd": [r for r in me["psd"] if r["signal"] in ("ecog_like", "tones")],
                         "cost": me["cost"], "cordic_sweep": me["cordic_sweep"], "mult_sweep": me["mult_sweep"],
                         "ccssi_points": me["ccssi_points"], "window": me["window"], "k": me["k"],
                         "mult_cb": me["mult"]["cb"], "chunks": me["chunks"], "fft_chunks": me["fft_chunks"]}
    if la is not None:
        ev["lanes"] = {k: la.get(k) for k in ("lanes", "top", "cordic_sweep", "mult_sweep", "activity", "lane_files",
                                              "stream_errors", "tools")}
    ev["verification"] = {
        "manifest": {n: {k: e[k] for k in ("w", "mode", "window", "log2k", "n_in", "n_out", "records",
                                            "first_out_clock", "last_out_clock")} for n, e in man["sets"].items()},
        "flows": ({k: {"ok": v["ok"], "checks": len(v.get("sets", {})),
                       "passed": sum(1 for s in v.get("sets", {}).values() if str(s).startswith("PASS")),
                       "note": v.get("note"), "sets": v.get("sets", {})} for k, v in ver["flows"].items()}
                  if ver else None),
        "tools": ver["tools"] if ver else None,
        "mutations": mut,
    }

    # ------------------------------------------------------------ cross-checks
    checks = []

    def chk(cid, ok, what):
        checks.append({"id": cid, "ok": bool(ok), "what": what})

    chk("generated", not emit.check(), "rtl/mbw_consts.vh, hls/src/mbw_consts.h, matlab/mbw_consts.m equal a rebuild")
    chk("vectors", not vectors.check(), "vectors/ equal a rebuild from the model")
    first = [e["first_out_clock"] for e in man["sets"].values()]
    chk("schedule", all(isinstance(c, int) and c > schedule.CHUNK_FIRST for c in first),
        "every set has its first output after the first chunk")
    if ver:
        bad = [k for k, v in ver["flows"].items() if v["ok"] is False]
        chk("flows", not bad, "no recorded flow failed" + (f" (failed: {bad})" if bad else ""))
    if mut:
        chk("mutations", all(m["as_expected"] for m in mut["mutants"]), "every RTL mutant behaved as expected")
    ev["cross_checks"] = checks
    ev["claims"] = claims(ev)
    return ev


def claims(ev: dict) -> list:
    """The statements of the page, each with its evidence and basis."""
    c = []
    m = ev["meta"]["vectors"]
    sch = ev["schedule"]
    cons = ev["constants"]["sets"]
    add = lambda basis, text, evidence: c.append({"id": f"C{len(c) + 1}", "basis": basis, "claim": text,  # noqa: E731
                                                  "evidence": evidence})
    add("built", f"{m['sets']} golden vector sets ({m['psd_words']} PSD words, word lengths 8 to 24, every lane: CCSSI with "
        "both constant sets, ordinary multiplication and CORDIC; all four windows, K = 1 to 8, complex input, input pauses, "
        f"two records) and {m['lane_products']} lane outputs come from the bit-accurate Python model; this page replays them "
        "with its own model.",
        "python -m mbwelch vectors; vectors/manifest.json")
    fl = (ev["verification"]["flows"] or {})
    for key, text in (("rtl", "The Verilog RTL reproduces every PSD word, its bin and the clock at which it appears "
                              "(Icarus Verilog), and every lane product."),
                      ("lp0", "The RTL with its low-power measures switched off (LP = 0) gives the same words at the "
                              "same clocks."),
                      ("hls", "The Vitis HLS C++ kernel reproduces every PSD word in a g++ C simulation."),
                      ("octave", "The MATLAB model reproduces every PSD word and lane product in GNU Octave.")):
        f = fl.get(key)
        if f and f["ok"] is not None:
            add("ci", f"{text} {f['passed']} of {f['checks']} test benches pass.",
                {"rtl": "scripts/run_rtl.py", "lp0": "scripts/run_rtl.py --lp 0", "hls": "scripts/run_hls_csim.py",
                 "octave": "matlab/run_tests.m"}[key] + "; results/verification.json")
    p, f_ = cons["paper"]["cost"], cons["fine"]["cost"]
    add("built", f"No multiplier: every product is a shift-and-add in one CCSSI lane (Gaussian coefficients with at most "
        f"{ev['constants']['limits']['T_G']} signed digits, normalisers and taps with at most "
        f"{ev['constants']['limits']['T_N']}); the FFT, the half-bin merge and the window share the lane.",
        "python/mbwelch/ccssi.py; rtl/mbw_lane.v")
    ys = ev["implementation"]["yosys"]
    if ys:
        w16 = next(r for r in ys if r["w"] == 16 and r["mode"] == "paper")
        add("ci", f"Yosys (synth_xilinx, 7-series) maps the RTL with {max(r['DSP48E1'] for r in ys)} DSP48E1 at every word "
            f"length; W = 16 with the paper's constants: {w16['LUT']} LUT, {w16['FF']} FF, {w16['RAMB18E1']} RAMB18 "
            "(Yosys counts, not Vivado).", "scripts/yosys_synth.py; results/yosys_xc7.json")
    add("built", f"One chunk of 64 samples takes {sch['chunk_clocks']['hann']} clocks ({sch['chunk_clocks']['blackman']} with "
        f"the Blackman window), the first chunk of a record {sch['first_chunk_clocks']}: "
        f"{sch['samples_per_clock']['hann']} samples per clock; the lane is busy "
        f"{100 * sch['lane']['hann']['utilisation']:.1f} % of the clocks. The RTL meets this schedule word for word.",
        "python/mbwelch/schedule.py; the clock column of vectors/*_out.txt")
    fft = ev["fft"]
    if fft:
        pl = {mo: float(np.median([r["snr"] for r in fft["rows"] if r["mode"] == mo and r["w"] >= 16])) for mo in ("paper", "fine")}
        add("built", f"The rotations of Table 1 cap the SNR of the 64-point FFT at {pl['paper']:.1f} dB (worst rotation error "
            f"{p['max_error']:.4f}); the repository's fine constants reach {pl['fine']:.1f} dB (error {f_['max_error']:.5f}) "
            f"with the same {p['rotation_adders'] + p['normaliser_adders']} shift-add adders.",
            "python -m mbwelch experiments; results/fft.json, results/ccssi.json")
    acc = ev["accuracy"]
    if acc:
        mo = acc["merge_only"]
        add("built", "Against exact Welch (time-domain window, 128-point FFT) the PSD SQNR levels off at the limit of the "
            f"8-tap half-bin merge: ECoG-like {mo['ecog_like']:.1f} dB, fNIRS-like {mo['fnirs_like']:.1f} dB, pink "
            f"{mo['pink']:.1f} dB, white {mo['white']:.1f} dB, tones {mo['tones']:.1f} dB; the word length moves it "
            "only below about W = 12.", "results/accuracy.json")
    fd = ev.get("fd")
    if fd:
        b8 = next(r for r in fd["bound"] if r["taps"] == 8)
        add("built", f"Eight taps keep {100 * b8['kept_energy']:.2f} % of the half-bin kernel energy, which bounds the "
            f"expected odd-bin SNR on white noise at {b8['bound_db']:.2f} dB for any 8-tap kernel; the 37.86, 50.08 and "
            "51.46 dB of Table 2 for 4, 6 and 8 taps are not reproduced.", "python/mbwelch/merge.py; results/fd.json")
    cc = ev.get("ccssi")
    if cc:
        add("built", f"Fig. 5 as drawn does not give one twiddle gain: the gains spread {cc['fig5']['series_spread']:.1f}x "
            f"(blocks in series) or {cc['fig5']['per_R_spread']:.2f}x (divided by the group radius); the models use one "
            "normaliser per angle.", "python/mbwelch/ccssi.py (fig5_gains); results/ccssi.json")
    avg = ev["averaging"]
    if avg:
        dev = max(abs(r["nstd_hw"] / r["theory"] - 1) for r in avg["rows"])
        add("built", f"Save/Add (each term rounded by log2 K bits) averages as Welch predicts: the spread of a PSD bin "
            f"follows Welch's formula for K = 1 to {avg['rows'][-1]['k']} within {100 * dev:.1f} %.",
            "results/averaging.json")
    ph = ev.get("photos")
    if ph:
        rows = ph["rows"]
        f12 = [r["results"]["paper/w12"]["sqnr_float"] for r in rows]
        lifted = sum(1 for v in ph["merge_lift_db"].values() if v > 3)
        add("built", f"Twelve photographs at their own sizes ({min(r['shape'][1] for r in rows)} to "
            f"{max(r['shape'][1] for r in rows)} pixels wide, every row a record): at W = 12 the PSD SQNR against the "
            f"float model of the algorithm is {min(f12):.1f} to {max(f12):.1f} dB; against exact Welch each stops at its merge limit "
            f"({min(r['merge_sqnr'] for r in rows):.1f} to {max(r['merge_sqnr'] for r in rows):.1f} dB); in {lifted} of "
            f"{len(rows)} the merge lifts weak high-frequency bins by more than 3 dB.", "results/photos.json")
    ld = ev.get("ladder")
    if ld:
        add("built", "Resolution ladder QCIF to 1080p (three photographs, W = 12 and 16): larger frames allow larger K "
            "and reach higher SQNR; the spectral slope of steep, upsampled frames is flattened by the merge at both word "
            "lengths.", "results/ladder.json")
    act = ev["implementation"]["activity"]
    if act:
        add("ci", f"Read enables, operand isolation and gated lane registers cut the register toggles by "
            f"{100 * (1 - act['total'] / act['total_without_lp']):.1f} % ({act['set']}, Icarus Verilog).",
            "scripts/rtl_activity.py; results/rtl_activity.json")
    mut = ev["verification"]["mutations"]
    if mut:
        nf = sum(1 for x in mut["mutants"] if x["expected"] == "fail")
        det = sum(1 for x in mut["mutants"] if x["expected"] == "fail" and x["as_expected"])
        add("ci", f"Fault injection: {det} of {nf} RTL mutants fail the vectors; one equivalent mutant (another bijective "
            "bank address map) passes, as it must.", "scripts/mutation_test.py; results/mutations.json")
    me = ev.get("methods")
    if me:
        e, ni = {k: v["max"] for k, v in me["rotation"].items()}, me["cordic"]["ni"]
        f16 = {r["method"]: r["snr"] for r in me["fft"] if r["w"] == 16}
        ex16 = [r["sqnr_exact"] for r in me["psd"] if r["signal"] == "ecog_like" and r["w"] == 16]
        add("built", f"The lane is also built with ordinary multiplication (four multipliers, 16-bit coefficients) and with a "
            f"CORDIC ({ni} micro-rotations, {me['cordic']['guard']} guard bits), with the same ports and latency: the worst "
            f"twiddle error is {e['paper']:.1e} (CCSSI, Table 1), {e['fine']:.1e} (CCSSI, fine), {e['cordic']:.1e} (CORDIC) "
            f"and {e['mult']:.1e} (multiplier); the FFT SNR at W = 16 is {f16['paper']:.1f}, {f16['fine']:.1f}, "
            f"{f16['cordic']:.1f} and {f16['mult']:.1f} dB.", "python/mbwelch/rotators.py; results/methods.json")
        add("built", f"A CORDIC needs {me['cordic']['equal_accuracy']['paper']} micro-rotations to match the twiddle accuracy "
            f"of Table 1 and {me['cordic']['equal_accuracy']['fine']} to match the fine constants; against exact Welch every "
            f"lane gives the same PSD SQNR (ECoG-like, W = 16: {min(ex16):.1f} to {max(ex16):.1f} dB), set by the merge.",
            "python/mbwelch/rotators.py (equal_accuracy_iterations); results/methods.json")
    la = ev.get("lanes")
    if la and la.get("lanes"):
        l16 = {x["variant"]: x for x in la["lanes"] if x["w"] == 16}
        add("ci", f"Yosys, the lane alone at W = 16: CCSSI {l16['paper']['LUT']} LUT (Table 1) / {l16['fine']['LUT']} (fine), "
            f"CORDIC {l16['cordic']['LUT']}, LUT multipliers {l16['mult_lut']['LUT']}, DSP multipliers {l16['mult']['LUT']} LUT "
            f"+ {l16['mult']['DSP48E1']} DSP48E1; longest register-to-register path {l16['fine']['path_cells']} cells (CCSSI), "
            f"{l16['cordic']['path_cells']} (CORDIC), {l16['mult_lut']['path_cells']} (LUT multipliers).",
            "scripts/compare_lanes.py; results/lanes.json")
        if la.get("activity"):
            a = {x["variant"]: x["toggles_per_op"] for x in la["activity"]["rows"]}
            add("ci", f"Net toggles per lane operation of an estimator run (mapped netlists, zero delay): CCSSI {a['paper']:.0f} "
                f"/ {a['fine']:.0f}, CORDIC {a['cordic']:.0f}, LUT multipliers {a['mult_lut']:.0f}, DSP multipliers "
                f"{a['mult']:.0f} (outside the DSP slices).", "scripts/compare_lanes.py --activity; results/lanes.json")
    t5 = next(r for r in PAPER["table5"] if r[0] == "Proposed Welch estimator")
    add("paper", f"Table 5 of the paper (Artix-7, Vivado): {t5[1]} DSP, {t5[2]} LUT, {t5[3]} FF, {t5[4]} Msps, {t5[5]} mW.",
        "the paper, Table 5")
    add("pending", "Vivado figures of this repository's RTL (LUT, FF, BRAM, maximum clock, power) on Artix-7: not "
        "measured yet.", "scripts/vivado_synth.tcl; artifact/data/fpga_measured.json")
    return c


def to_json(ev: dict) -> str:
    return json.dumps(ev, indent=1, ensure_ascii=False, default=_default) + "\n"


def _default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    raise TypeError(type(o))
