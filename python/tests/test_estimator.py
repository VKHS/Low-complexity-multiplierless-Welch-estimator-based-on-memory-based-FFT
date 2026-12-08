import numpy as np
import pytest

from mbwelch import estimator, reference, schedule, signals
from mbwelch.config import Config


@pytest.mark.parametrize("mode", ["paper", "fine"])
@pytest.mark.parametrize("window", ["rect", "hann", "hamming", "blackman"])
def test_fixed_tracks_float_model(mode, window):
    x = signals.quantize(signals.make("ecog_like", 64 * 33, 1), 16)
    cfg = Config(16, mode, window, 2)
    r = estimator.welch_fixed(x, None, cfg)
    fl = reference.welch_float_model(x, window, 4)
    assert r.psd.shape == fl.shape == (8, 128)
    assert reference.sqnr_db(fl, r.psd) > (55 if mode == "paper" else 60)
    assert r.stats == {"sat_rot": 0, "sat_fd": 0, "sat_win": 0}


def test_float_model_with_exact_merge_is_welch():
    rng = np.random.default_rng(0)
    x = rng.normal(size=64 * 17)
    Yw = reference.segment_spectra_float(x, "hann", kind="exact_full")
    P = np.abs(Yw) ** 2
    ex = reference.welch_exact(x, "hann", 1)
    assert np.allclose(P, ex)


def test_save_add_shifts_each_term():
    p = np.array([[[3] * 128, [5] * 128, [8] * 128, [1] * 128]], dtype=np.int64)
    out = estimator.save_add(p, 2)      # round(3/4)+round(5/4)+round(8/4)+round(1/4) = 1+1+2+0
    assert out.shape == (1, 1, 128) and np.all(out == 4)


def test_records_and_incomplete_groups():
    x = signals.quantize(signals.make("pink", 64 * 6, 2), 12)
    cfg = Config(12, "paper", "hann", 1)
    a = estimator.welch_fixed(x, None, cfg)              # 6 chunks -> 5 segments -> 2 groups
    assert a.groups == 2 and a.segments == 5
    b = estimator.welch_records([x[:64 * 3], x[64 * 3:]], cfg)   # 2 + 2 segments -> 2 groups
    assert b.groups == 2


def test_complex_input_magnitude_bound_never_saturates():
    rng = np.random.default_rng(3)
    w = 12
    ph = rng.uniform(0, 2 * np.pi, 64 * 9)
    z = (2 ** (w - 1) - 1) * np.exp(1j * ph)
    r = estimator.welch_fixed(np.round(z.real).astype(int), np.round(z.imag).astype(int), Config(w, "fine", "rect", 0))
    assert r.stats.get("sat_rot", 0) == 0


def test_schedule_constants():
    assert schedule.FFT == 127 and schedule.M1 == 66 and schedule.FD == 268
    assert schedule.chunk_clocks("hann") == 794 and schedule.chunk_clocks("blackman") == 922
    assert schedule.CHUNK_FIRST == 257


def test_schedule_output_clocks():
    n = 64 * 5
    tl = schedule.simulate(np.zeros(n, dtype=int), np.r_[1, np.zeros(n - 1, dtype=int)], 1, "hann")
    # chunks 0..4: outputs after segments 2 and 4 (K = 2)
    assert len(tl.out_cycle) == 2 * 128
    first = 64 + 127 + 66                                     # chunk 0 only fills M_5
    full = 64 + 127 + 66 + 268 + 269                          # a chunk that forms a segment
    win2 = first + full + 64 + 127 + 66 + 268                 # WIN phase of segment 1 (completes K = 2)
    assert tl.out_cycle[0] == win2 + schedule.out_offset("hann", 0) == 1590
    assert np.all(np.diff(tl.out_cycle[:128]) == 2)


def test_lane_utilisation():
    u = schedule.lane_utilisation("hann")
    assert u["lane_ops_per_chunk"] == 96 + 256 + 256 and 0.7 < u["utilisation"] < 0.8
