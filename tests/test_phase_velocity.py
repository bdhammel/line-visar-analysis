"""Tests for the phase-to-velocity step: get_phase and get_velocity_map.

Run from the repository root with `python -m pytest`.
"""

import numpy as np
import pytest

import visar_core_analysis as core

VPF = 2.0  # km/s per fringe


def image(data, xmax=10.0, ymax=1.0):
    img = core.ImageData(data)
    img.set_dimensions(xmin=0.0, xmax=xmax, ymin=0.0, ymax=ymax)
    return img


def reference(n_cols):
    """Stand-in for the reference selection; only its width is used."""
    return image(np.zeros((1, n_cols)), xmax=1.0)


def velocity_from_quadratures(real, imag, n_ref):
    phase = core.get_phase(image(real), image(imag))
    return core.get_velocity_map(phase, reference(n_ref), VPF)


def test_zero_amplitude_pixel_gives_no_nan():
    ny, nx = 8, 50
    phase = np.tile(np.linspace(0, 3*np.pi, nx), (ny, 1))
    real, imag = np.cos(phase), np.sin(phase)
    real[3, 20] = 0.0
    imag[3, 20] = 0.0

    vmap = velocity_from_quadratures(real, imag, n_ref=5)

    assert np.isfinite(vmap.data).all()


def test_velocity_map_is_as_wide_as_its_time_axis():
    ny, nx = 4, 30
    real, imag = np.ones((ny, nx)), np.zeros((ny, nx))

    vmap = velocity_from_quadratures(real, imag, n_ref=5)

    assert vmap.data.shape == (ny, nx)
    assert len(vmap.x) == vmap.data.shape[1]
    assert len(vmap.y) == vmap.data.shape[0]


# Phase steps per time column of 0.05 rad (slow) and 2.0 rad (fast). The fast
# ramp is above the pi/2 per column that an arctan phase can follow and below
# the pi that arctan2 with np.unwrap can follow.
@pytest.mark.parametrize("rad_per_col", [0.05, 2.0], ids=["slow", "fast"])
def test_fringe_pattern_with_linear_phase_ramp_recovers_velocity(rad_per_col):
    """Run a synthetic streak image through the FFT filter and phase step.

    The image has 16 fringes across the slit, so the fringe frequency sits
    exactly on an FFT bin. Its phase is constant for the first n_ref time
    columns (the reference) and then rises linearly, so the known velocity
    is VPF * phase / (2 pi).
    """
    ny, nx, n_ref = 256, 200, 40
    fringes = 16
    y = np.linspace(0, 1, ny, endpoint=False)
    cols = np.arange(nx)
    true_phase = rad_per_col*np.clip(cols - n_ref, 0, None)
    true_velocity = VPF*true_phase/(2*np.pi)
    data = 1 + np.cos(2*np.pi*fringes*y[:, None] + true_phase[None, :])

    raw = core.ImageData(data)
    # ymax chosen so set_dimensions spaces y at 1/ny, matching the fringes
    raw.set_dimensions(xmin=0.0, xmax=10.0, ymin=0.0, ymax=(ny - 1)/ny)
    spec = core.SpectrogramData()
    spec.apply_fft(raw)
    k0 = fringes  # fringes per unit length
    filtered, _, _ = core.filter_spectrogram(
        spec, str_frequency=k0/2, end_frequency=3*k0/2
    )
    real, imag = core.do_inv_fft(filtered, raw)
    phase = core.get_phase(real, imag)
    vmap = core.get_velocity_map(phase, reference(n_ref), VPF)

    assert vmap.data.shape == data.shape
    # The input is noiseless and the fringe sits on an FFT bin, so the only
    # error is float round-off: the first run's worst error was below 1e-12
    # km/s for both ramps. 1e-9 km/s leaves room for other platforms, while a
    # missed fringe (VPF), a half fringe (VPF / 2) or a one-column shift
    # (VPF * rad_per_col / 2 pi, at least 0.016 km/s) fails.
    np.testing.assert_allclose(
        vmap.data, np.broadcast_to(true_velocity, data.shape), atol=1e-9
    )


def test_pixel_to_physical_inverts_physical_to_pixel():
    img = core.ImageData(np.zeros((3, 5)))  # 3 rows (y) by 5 columns (x)
    img.set_dimensions(xmin=0.0, xmax=4.0, ymin=10.0, ymax=12.0)

    assert img.pixel_to_physical(4, 2) == (4.0, 12.0)
    assert img.physical_to_pixel(*img.pixel_to_physical(3, 1)) == (3, 1)


def test_aspect_is_rows_over_columns():
    assert core.ImageData(np.zeros((3, 5))).aspect == pytest.approx(3/5)
