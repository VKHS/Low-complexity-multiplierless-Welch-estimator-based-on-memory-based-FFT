import numpy as np
import pytest

from mbwelch import ccssi, config, merge, reference, window


def test_merge_exact_identity():
    rng = np.random.default_rng(0)
    x = rng.normal(size=(4, 128)) + 1j * rng.normal(size=(4, 128))
    X1, X2 = np.fft.fft(x[:, :64]) / 64, np.fft.fft(x[:, 64:]) / 64
    Y = merge.merge_float(X1, X2, kind="exact_full")
    assert np.allclose(Y, np.fft.fft(x) / 128, atol=1e-12)


def test_exact_kernel_reproduces_half_bin():
    rng = np.random.default_rng(1)
    D = np.fft.fft(rng.normal(size=64))
    assert np.allclose(merge.half_bin(D, kind="full"), merge.half_bin_exact(D), atol=1e-9)


def test_hardware_form_equals_sinc_kernel():
    # -j sum_p c_p [D(n-p) - D(n+1+p)] == sum_d j/(pi (d - 1/2)) D(n+d), d = -3..4
    rng = np.random.default_rng(2)
    D = rng.normal(size=64) + 1j * rng.normal(size=64)
    hw = np.array([-1j * sum(c * (D[(n - p) % 64] - D[(n + 1 + p) % 64]) for p, c in enumerate(ccssi.FD_C_REAL))
                   for n in range(64)])
    assert np.allclose(hw, merge.half_bin(D, 8, "sinc"))


def test_kept_energy_bound():
    assert merge.kept_energy(8) == pytest.approx(0.9496, abs=1e-3)
    assert -10 * np.log10(1 - merge.kept_energy(8)) == pytest.approx(12.98, abs=0.02)


def test_fd_group_delay_is_constant_for_even_taps():
    r = merge.frequency_response(8)
    gd = r["group_delay"][5:-5]
    assert np.allclose(gd, 3.5, atol=1e-6)


@pytest.mark.parametrize("name", config.WINDOWS)
def test_frequency_domain_window_equals_time_window(name):
    rng = np.random.default_rng(3)
    x = rng.normal(size=128) + 1j * rng.normal(size=128)
    Y = np.fft.fft(x) / 128
    assert np.allclose(window.window_float(Y, name), np.fft.fft(x * window.time_window(name)) / 128)


def test_window_never_grows_the_range():
    for name, taps in ccssi.WIN_H.items():
        assert abs(taps[0]) + 2 * abs(taps[1]) + 2 * abs(taps[2]) <= 2 ** config.E + 2


def test_merge_fixed_tracks_float():
    rng = np.random.default_rng(4)
    w = 16
    x = rng.integers(-(1 << 14), 1 << 14, size=(20, 128))
    from mbwelch import fft64
    X1 = fft64.fft64_fixed(x[:, :64], np.zeros((20, 64), dtype=np.int64), "fine", w)
    X2 = fft64.fft64_fixed(x[:, 64:], np.zeros((20, 64), dtype=np.int64), "fine", w)
    yr, yi = merge.merge_fixed(X1[0], X1[1], X2[0], X2[1], w)
    Yf = merge.merge_float(X1[0] + 1j * X1[1], X2[0] + 1j * X2[1], 8, "sinc")
    assert reference.snr_complex_db(Yf, yr + 1j * yi) > 50
