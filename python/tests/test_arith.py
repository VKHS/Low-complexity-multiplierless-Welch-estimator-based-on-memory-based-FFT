import numpy as np
import pytest

from mbwelch import ccssi, config
from mbwelch.fixedpoint import csd, csd_value, rnd, sat, vn_half


def test_vn_half_is_floor_with_jammed_lsb():
    v = np.arange(-1000, 1001)
    h = vn_half(v)
    assert np.all(h == (np.floor(v / 2).astype(np.int64) | (v & 1)))
    assert np.all(np.abs(h - v / 2) <= 0.5)


@pytest.mark.parametrize("w", [8, 16, 24])
def test_vn_half_of_butterfly_sums_never_overflows(w):
    lo, hi = -(1 << (w - 1)), (1 << (w - 1)) - 1
    for a in (lo, hi, 0, 1, -1):
        for b in (lo, hi, 0, 1, -1, -lo):          # -lo: a negated W-bit word (the -j of BF2-2)
            for s in (vn_half(a + b), vn_half(a - b)):
                assert lo <= int(s) <= hi or b == -lo and a == lo


def test_rnd_half_up():
    assert list(rnd(np.array([-3, -2, -1, 0, 1, 2, 3]), 1)) == [-1, -1, 0, 0, 1, 1, 2]
    assert int(rnd(np.int64(5), 0)) == 5


def test_sat():
    assert list(sat(np.array([-200, -128, 127, 200]), 8)) == [-128, -128, 127, 127]


def test_csd_roundtrip():
    for v in list(range(-300, 300)) + [16384, 10432, -3768]:
        t = csd(v)
        assert csd_value(t) == v
        bits = [b for b, _ in t]
        assert all(b2 - b1 >= 2 for b1, b2 in zip(bits, bits[1:]))   # no adjacent nonzero digits


def test_paper_set_is_table_1():
    cs = ccssi.constant_set("paper")
    assert cs.G[1:] == ((10, 1), (10, 2), (10, 3), (12, 5), (2, 1), (10, 6), (10, 7), (2, 2))


@pytest.mark.parametrize("mode", config.MODES)
def test_constants_fit_the_lane(mode):
    cs = ccssi.constant_set(mode)
    for a, b in cs.G:
        ccssi.term_fields(a, ccssi.T_G, ccssi.SH_G)
        ccssi.term_fields(b, ccssi.T_G, ccssi.SH_G)
    for _, _, v in ccssi.scale_table(mode):
        ccssi.term_fields(v, ccssi.T_N, ccssi.SH_N)


def test_constant_accuracy():
    p, f = ccssi.constant_set("paper"), ccssi.constant_set("fine")
    assert max(p.rotation_error(r) for r in range(9)) == pytest.approx(0.0765, abs=1e-3)
    assert max(f.rotation_error(r) for r in range(9)) < 2.3e-3
    for cs in (p, f):
        assert cs.rotation_error(0) == 0
        for r in range(1, 9):
            assert abs(cs.gain(r) - 1) < 6e-3


def test_fine_set_is_the_search_result():
    assert ccssi.search_fine() == ccssi.FINE_G


def test_filter_taps():
    assert ccssi.FD_C == (10432, 3472, 2086, 1488)
    for c, cr in zip(ccssi.FD_C, ccssi.FD_C_REAL):
        assert abs(c / 2 ** config.E / cr - 1) < 2e-3
    assert ccssi.WIN_H["hann"] == (8192, -4096, 0)
    assert ccssi.WIN_H["rect"] == (16384, 0, 0)
    for name, taps in ccssi.WIN_H.items():
        for h, hr in zip(taps, ccssi.WIN_REAL[name]):
            assert abs(h / 2 ** config.E - hr) < 1e-4


@pytest.mark.parametrize("mode", config.MODES)
def test_twiddle_decomposition(mode):
    e = np.arange(64)
    z = ccssi.twiddle_value(e, mode)
    exact = np.exp(-2j * np.pi * e / 64)
    err = np.abs(z - exact)
    assert err.max() < (0.077 if mode == "paper" else 2.3e-3)
    assert max(err[0], err[16], err[32], err[48]) < 1e-15                    # trivial rotations exact


def test_fig5_does_not_give_one_gain():
    g = ccssi.fig5_gains()
    assert g["series_spread"] > 2 and g["per_R_spread"] > 1.3
