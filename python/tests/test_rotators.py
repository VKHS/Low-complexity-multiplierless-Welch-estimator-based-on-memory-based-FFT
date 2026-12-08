"""The comparison lanes: ordinary multiplication and CORDIC (python/mbwelch/rotators.py)."""
import math

import numpy as np
import pytest

from mbwelch import ccssi, config, estimator, fft64, reference
from mbwelch import rotators as R
from mbwelch.config import Config
from mbwelch.fixedpoint import csd

RNG = np.random.default_rng(11)
VR, VI = RNG.integers(-(1 << 17), 1 << 17, size=(2, 300))


def _rot(q, r, s):
    """(-j)^q e^{j s r pi/32} as an exact Python complex (for comparisons)."""
    return (-1j) ** q * complex(math.cos(s * r * math.pi / 32), math.sin(s * r * math.pi / 32))


def test_mult_rom():
    rom = R.mult_rom()
    for r in range(9):
        c, s = rom[r]
        assert abs(c / 2 ** 14 - math.cos(r * math.pi / 32)) <= 2 ** -15
        assert abs(s / 2 ** 14 - math.sin(r * math.pi / 32)) <= 2 ** -15
    assert [c for c, _ in rom[9:]] == [v for _, _, v in ccssi.scale_table("paper")[9:]]
    assert all(s == 0 for _, s in rom[9:])
    assert all(-(1 << 15) <= v < (1 << 15) for row in rom for v in row)          # 16-bit ROM


def test_mult_lane_is_the_exact_complex_product():
    for q in range(4):
        for r in range(9):
            for s in (-1, 1):
                pr, pi = R.lane_mult(VR, VI, q, r, s, r)
                c, sv = R.mult_rom()[r]
                for k in range(0, 300, 37):
                    u = (int(VR[k]) + 1j * int(VI[k])) * (-1j) ** q
                    ur, ui = int(round(u.real)), int(round(u.imag))
                    assert int(pr[k]) == ur * c - s * sv * ui
                    assert int(pi[k]) == ui * c + s * sv * ur


def test_cordic_bypass_and_taps_are_exact():
    for idx in [0] + list(range(9, 25)):
        pr, pi = R.lane_cordic(VR, VI, 0, 0, 1, idx)
        n = R.cordic_scale_table()[idx]
        assert np.array_equal(pr, VR * n) and np.array_equal(pi, VI * n)


def test_filter_taps_identical_in_every_lane():
    for idx in range(9, 25):
        outs = [R.lane(VR, VI, 0, 0, 1, idx, m) for m in config.METHODS]
        for pr, pi in outs[1:]:
            assert np.array_equal(pr, outs[0][0]) and np.array_equal(pi, outs[0][1])


def test_cordic_gain_and_constant():
    assert abs(R.cordic_gain(R.NI) - 0.6072533) < 1e-6
    k = R.cordic_k()
    assert len(csd(k)) <= ccssi.T_N
    assert abs(k / 2 ** 14 - R.cordic_gain(R.NI)) < 2 ** -11


def test_cordic_rotates_towards_the_twiddle():
    for r in range(1, 9):
        for s in (-1, 1):
            pr, pi = R.lane_cordic(VR, VI, 1, r, s, r)
            z = (pr + 1j * pi) / 2 ** 14
            ref = (VR + 1j * VI) * _rot(1, r, s)
            assert np.max(np.abs(z - ref) / np.abs(ref)) < 2.5e-3


def test_cordic_error_falls_with_iterations():
    e = [R.cordic_max_error(n) for n in range(1, 17)]
    assert all(b < a for a, b in zip(e[:11], e[1:12]))           # halves per micro-rotation until the K limit
    assert e[-1] < 3e-4                                            # four-digit K sets the floor


def test_equal_accuracy_iterations():
    assert R.equal_accuracy_iterations("paper") == 5
    assert R.equal_accuracy_iterations("fine") == R.NI == 10


def test_rotation_error_order():
    e = {m: R.rotation_errors(m).max() for m in config.METHODS}
    assert e["mult"] < e["cordic"] <= e["fine"] < e["paper"]
    assert e["mult"] < 4e-5


def test_twiddle_values_of_the_multiplier():
    for e in range(64):
        z = R.twiddle_value(np.array([e]), "mult")[0]
        assert abs(z - np.exp(-2j * np.pi * e / 64)) < 4e-5


def test_fft_snr_order_and_floor():
    x = np.random.default_rng(3).integers(-(1 << 15), 1 << 15, size=(60, 64))
    ref = fft64.fft64_float(x)
    snr = {}
    for m in config.METHODS:
        Xr, Xi = fft64.fft64_fixed(x, np.zeros_like(x), m, 16)
        snr[m] = reference.snr_complex_db(ref, Xr + 1j * Xi)
    assert snr["paper"] < snr["fine"] < snr["cordic"] < snr["mult"]
    assert snr["mult"] > 68


@pytest.mark.parametrize("method", ["mult", "cordic"])
def test_estimator_with_a_comparison_lane(method):
    x = np.random.default_rng(4).integers(-(1 << 13), 1 << 13, size=64 * 9)
    ref = estimator.welch_fixed(x, None, Config(16, "fine", "hann", 2)).psd
    r = estimator.welch_fixed(x, None, Config(16, method, "hann", 2)).psd
    assert r.shape == ref.shape
    assert reference.sqnr_db(ref, r) > 40


def test_lane_stream():
    rows = R.lane_stream(chunks=2)
    assert len(rows) == 2 * 96 + 256 + 256
    assert all(0 <= row[5] <= 24 and row[4] in (0, 1) for row in rows)
