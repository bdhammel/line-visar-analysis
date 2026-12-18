"""End-to-end check that the analysis recovers a known simulated velocity.

The simulator draws a streak image of a target that jumps from rest to a
known velocity at T_STEP, seen through an etalon with velocity per fringe
VPF. The test replays the analysis on that image with selections written
from the simulated geometry, the way a saved analysis replays without
prompts, and checks the velocity before and after the jump. Run from the
repository root:

    uv run pytest
"""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402
from PIL import Image  # noqa: E402

from line_visar import simulate as sim  # noqa: E402
from line_visar.core import ImageData  # noqa: E402
from line_visar.interactive import automated_anaysis  # noqa: E402

VPF = 2.0  # km/s per fringe
T_STEP = 3.0  # ns: where Target.step jumps

# Jumps of half a fringe up and down, so each direction of the phase unwrap
# is exercised. A jump of 1.5 fringes or more loses a whole fringe in this
# simulation; the interactive analysis restores it with a manual 2 pi shift,
# which a replay does not apply.
JUMPS = [1.0, -1.0]  # km/s

# Time windows clear of the jump. The velocity starts to move about 0.04 ns
# before T_STEP (streak slit blur) and settles about 0.16 ns after it
# (etalon delay of 0.133 ns plus the blur).
BEFORE = (0.0, T_STEP - 0.1)
AFTER = (T_STEP + 0.3, 10.0)

# Tolerance on the recovered velocity, in km/s. No requirement sets one. In
# the first run the worst lineout error was 1.1e-5 km/s in every case, so
# 1e-3 km/s leaves a wide margin for numerical changes and still fails a
# velocity shifted or scaled by 0.1% of the jump.
TOL = 1e-3

# Rows a time column is shifted by at the end of the sweep in the background
# case: a quarter fringe, which biases the late velocity by about VPF / 4.
SHEAR_ROWS = 32


@pytest.fixture(scope="module", params=JUMPS, ids=["rising", "falling"])
def step_shot(request):
    """Simulated streak image of a step target: (image, time, space, jump)."""
    v_jump = request.param
    etalon = sim.Etalon(1, 1.5195)
    etalon.set_VPF(VPF, lambda0=0.532)
    target = sim.Target(
        velocity_equation=lambda t, y: sim.Target.step(
            t, y, max_velocity=v_jump
        )
    )
    ray = target.reflect_off_target(sim.Ray(pulse_length=10))
    sweep = sim.Interferometer(etalon=etalon).output(ray, target)
    return sweep, ray.pulse_length, ray.beam_width, v_jump


@pytest.fixture(scope="module")
def reference_shot():
    """Simulated 8-bit reference image of a stationary target."""
    ref = sim.reference_shot(save=False)
    plt.close("all")
    return ref


def shear(img, max_shift):
    """Shift time column j by round(max_shift * j / (n - 1)) rows.

    This stands in for a sweep distortion shared by the shot and its
    reference. The bottom max_shift rows are cropped so no row wraps.
    """
    ny, nx = img.shape
    shifts = np.round(np.linspace(0, max_shift, nx)).astype(int)
    rows = np.arange(ny - max_shift)[:, None] + shifts[None, :]
    return img[rows, np.arange(nx)[None, :]]


def box(t, y, c0, c1, r0, r1):
    """Selection over columns c0:c1 and rows r0:r1, as a selector dumps it."""
    return {
        "str_ij": (c0, r0),
        "end_ij": (c1, r1),
        "str_xy": (t[c0], y[r0]),
        "end_xy": (t[c1 - 1], y[r1 - 1]),
    }


def analysis_params(sweep, t, y, background_file=None):
    """Hand-written analysis selections for a simulated shot.

    The data box covers the whole image, the reference box the time before
    the jump, and the frequency band spans half to 1.5 times the fringe
    wavenumber, read from the reference region's FFT.
    """
    ny, nx = sweep.shape
    ref_cols = int(np.searchsorted(t, BEFORE[1]))
    k = np.fft.rfftfreq(ny, d=y[1] - y[0])
    spectrum = np.abs(np.fft.rfft(sweep[:, :ref_cols], axis=0)).mean(axis=1)
    k_fringe = k[1:][np.argmax(spectrum[1:])]
    return {
        "data_selection": box(t, y, 0, nx, 0, ny),
        "ref_fringe_selection": box(t, y, 0, ref_cols, 0, ny),
        "freq_selection": [k_fringe / 2, 3 * k_fringe / 2],
        "VPF": VPF,
        "background_file": background_file,
        "streak_dims": {
            "xmin": t[0],
            "xmax": t[-1],
            "ymin": y[0],
            "ymax": y[-1],
        },
    }


def run_analysis(sweep, t, y, background_file=None):
    raw = ImageData(sweep)
    raw.set_dimensions(xmin=t[0], xmax=t[-1], ymin=y[0], ymax=y[-1])
    params = analysis_params(sweep, t, y, background_file)
    return automated_anaysis(params, raw_data=raw)


def lineout(vmap):
    """Average the velocity map over the central half of its rows.

    get_velocity_map has returned a map one column shorter than its time
    axis, having dropped the first column with np.diff. Aligning the times
    from the end holds whether or not the map is as wide as its time axis.
    """
    ny, nx = vmap.data.shape
    v = vmap.data[ny // 4 : 3 * ny // 4].mean(axis=0)
    return vmap.x[-nx:], v


def window(t, v, span):
    selected = v[(t >= span[0]) & (t <= span[1])]
    assert selected.size > 100
    return selected


def assert_recovers_step(vmap, v_jump):
    assert np.isfinite(vmap.data).all()
    t, v = lineout(vmap)
    np.testing.assert_allclose(window(t, v, BEFORE), 0.0, atol=TOL)
    np.testing.assert_allclose(window(t, v, AFTER), v_jump, atol=TOL)


def test_recovers_step_velocity(step_shot):
    sweep, t, y, v_jump = step_shot
    assert_recovers_step(run_analysis(sweep, t, y), v_jump)


def test_background_subtraction_removes_shared_distortion(
    step_shot, reference_shot, tmp_path
):
    sweep, t, y, v_jump = step_shot
    data = shear(sweep, SHEAR_ROWS)
    y = y[: data.shape[0]]
    ref_file = tmp_path / "reference.png"
    Image.fromarray(shear(reference_shot, SHEAR_ROWS)).save(ref_file)

    # Without the background the shear biases the late velocity, so this case
    # fails if the subtraction does nothing.
    t_raw, v_raw = lineout(run_analysis(data, t, y))
    assert window(t_raw, v_raw, (8.0, 10.0)).min() > v_jump + VPF / 8

    vmap = run_analysis(data, t, y, background_file=str(ref_file))
    assert_recovers_step(vmap, v_jump)
