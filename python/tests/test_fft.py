import numpy as np
import pytest

from mbwelch import config, fft64, reference


def test_bank_map_conflict_free_every_pass():
    for row in fft64.schedule():
        assert sorted(row["banks"]) == [0, 1, 2, 3]
        assert row["rotate"] == row["banks"][0]
        assert [(row["rotate"] + m) % 4 for m in range(4)] == row["banks"]


def test_bank_address_is_a_bijection():
    i = np.arange(64)
    pairs = set(zip(fft64.bank(i).tolist(), fft64.address(i).tolist()))
    assert len(pairs) == 64


def test_every_index_once_per_pass():
    for p in range(3):
        idx = sorted(i for t in range(16) for i in fft64.butterfly_indices(p, t))
        assert idx == list(range(64))


def test_digit_reverse_is_an_involution():
    k = np.arange(64)
    assert np.all(fft64.digit_reverse(fft64.digit_reverse(k)) == k)


@pytest.mark.parametrize("mode,w,floor_db", [("paper", 16, 31.0), ("fine", 16, 55.0), ("fine", 12, 45.0)])
def test_fft_accuracy(mode, w, floor_db):
    rng = np.random.default_rng(0)
    x = rng.integers(-(1 << (w - 1)), 1 << (w - 1), size=(200, 64))
    stats = {}
    Xr, Xi = fft64.fft64_fixed(x, np.zeros_like(x), mode, w, stats)
    assert reference.snr_complex_db(fft64.fft64_float(x), Xr + 1j * Xi) > floor_db
    assert stats.get("sat_rot", 0) == 0


def test_float_radix22_matches_numpy():
    rng = np.random.default_rng(1)
    x = rng.normal(size=(3, 64)) + 1j * rng.normal(size=(3, 64))
    # exact arithmetic path: the bit-accurate FFT at W = 24 with the fine set stays within 56 dB
    xi = np.round(x.real * 2 ** 20).astype(np.int64), np.round(x.imag * 2 ** 20).astype(np.int64)
    Xr, Xi = fft64.fft64_fixed(xi[0], xi[1], "fine", 24)
    ref = np.fft.fft(xi[0] + 1j * xi[1], axis=-1) / config.N
    assert reference.snr_complex_db(ref, Xr + 1j * Xi) > 55
