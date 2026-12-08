"""Command line: ``python -m mbwelch <command>``.

    info          constant sets, Fig. 5 note, clocks per chunk, accuracy at a few word lengths
    emit          rewrite rtl/mbw_consts.vh, hls/src/mbw_consts.h, matlab/mbw_consts.m
    vectors       rewrite the golden vectors (vectors/)
    check         generated sources and vectors equal a rebuild
    experiments   results/*.json (about a minute; --quick skips the photographs,
                  --only=photos,ladder runs the named experiments)
"""
from __future__ import annotations

import sys

import numpy as np


def info() -> None:
    from . import ccssi, config, estimator, reference, schedule, signals
    from .config import Config
    for mode in config.MODES:
        cs = ccssi.constant_set(mode)
        print(f"{mode:5s} constants (r: a + jb, N / 2^14, rotation error):")
        for t in cs.table()[1:]:
            print(f"    r = {t['r']}  {t['a']:3d} + j{t['b']:<3d}  N = {t['N']:5d}  error {t['rotation_error']:.2e}")
    g = ccssi.fig5_gains()
    print(f"Fig. 5 as drawn: twiddle gains spread by a factor {g['series_spread']:.2f} (blocks in series) or "
          f"{g['per_R_spread']:.2f} (divided by the group radius); the models use per-angle normalisers.")
    print(f"clocks per chunk: {schedule.chunk_clocks('hann')} (rect, Hann, Hamming), {schedule.chunk_clocks('blackman')} "
          f"(Blackman); first chunk of a record {schedule.CHUNK_FIRST}; "
          f"{schedule.samples_per_clock('hann'):.4f} samples per clock")
    x0 = signals.make("ecog_like", 64 * 129, 3)
    for w in (10, 12, 16):
        x = signals.quantize(x0, w)
        ex = reference.welch_exact(x, "hann", 8)
        fl = reference.welch_float_model(x, "hann", 8)
        row = []
        for mode in config.MODES:
            r = estimator.welch_fixed(x, None, Config(w, mode, "hann", 3))
            row.append(f"{mode} {reference.sqnr_db(ex, r.psd):5.1f} / {reference.sqnr_db(fl, r.psd):5.1f} dB")
        print(f"ECoG-like, W = {w}: SQNR against exact Welch / float model: " + ";  ".join(row))
    np.set_printoptions()


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    cmd = argv[0] if argv else "info"
    if cmd == "info":
        info()
    elif cmd == "emit":
        from . import emit
        print("\n".join(emit.write()))
    elif cmd == "vectors":
        from . import vectors
        m = vectors.build()
        print(f"{len(m['sets'])} vector sets, {sum(e['n_out'] for e in m['sets'].values())} PSD words")
    elif cmd == "check":
        from . import emit, vectors
        bad = emit.check() + vectors.check()
        print("up to date" if not bad else "differ: " + ", ".join(bad))
        return 1 if bad else 0
    elif cmd == "experiments":
        from . import analysis
        only = next((a.split("=", 1)[1].split(",") for a in argv if a.startswith("--only=")), None)
        analysis.run_all(quick="--quick" in argv, only=only)
    else:
        print(__doc__)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
