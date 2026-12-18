"""Tests for the interactive prompts and selector key and pick handlers

input() is fed with monkeypatch, and the selector handlers are called with fake
event objects, so the tests run headless.
"""
import types
from pathlib import Path
from unittest import mock

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402

import visar_analysis  # noqa: E402
import visar_core_analysis as core  # noqa: E402
from etalons import Etalon  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parent.parent


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


@pytest.fixture
def feed_input(monkeypatch):
    """Answer input() calls with the given strings, in order

    Returns the list of prompts input() was called with.
    """

    def feed(*answers):
        remaining = iter(answers)
        prompts = []

        def fake_input(prompt=""):
            prompts.append(prompt)
            try:
                return next(remaining)
            except StopIteration:
                raise AssertionError(
                    "input() called more times than expected, at prompt "
                    "{!r}".format(prompt)
                )

        monkeypatch.setattr("builtins.input", fake_input)
        return prompts

    return feed


@pytest.fixture
def etalons():
    return [Etalon(1.0, 1.5195), Etalon(11.4366, 1.5195)]


@pytest.fixture
def line():
    _, ax = plt.subplots()
    line, = ax.plot(np.arange(5.), np.arange(5.)**2, picker=5)
    return line


def key(name):
    return types.SimpleNamespace(key=name)


def pick(*indices):
    return types.SimpleNamespace(ind=np.array(indices, dtype=int))


# vpf_from_etalon


def test_custom_etalon_returns_entered_vpf(feed_input, etalons):
    """GitHub issue #3: choosing "custom" raised IndexError"""
    prompts = feed_input(str(len(etalons)), "5.4603")
    assert core.vpf_from_etalon(etalons) == 5.4603
    assert len(prompts) == 2


def test_etalon_choice_reprompts_on_bad_input(feed_input, etalons):
    prompts = feed_input("", "abc", "1.5", "-1", "3", "1")
    assert core.vpf_from_etalon(etalons) == etalons[1].vpf
    assert len(prompts) == 6


def test_custom_vpf_reprompts_on_bad_input(feed_input, etalons):
    prompts = feed_input(str(len(etalons)), "", "fast", "2.5")
    assert core.vpf_from_etalon(etalons) == 2.5
    assert len(prompts) == 4


def test_etalon_menu_prints_thickness_in_mm(feed_input, etalons, capsys):
    feed_input("0")
    core.vpf_from_etalon(etalons)
    out = capsys.readouterr().out
    assert "1.0 mm" in out
    assert "11.44 mm" in out
    assert "e+03" not in out and "e+04" not in out


# IndexSelector and DataSelector1D handlers


@pytest.mark.parametrize("name", ["a", "g", "escape", None])
def test_index_selector_ignores_keys_other_than_enter(line, name):
    selector = core.IndexSelector(line)
    with mock.patch.object(selector, "disconnect") as disconnect:
        selector._key_press(key(name))
    disconnect.assert_not_called()


@pytest.mark.parametrize("name", ["enter", "return"])
def test_index_selector_disconnects_on_enter(line, name):
    selector = core.IndexSelector(line)
    with mock.patch.object(selector, "disconnect") as disconnect:
        selector._key_press(key(name))
    disconnect.assert_called_once()


def test_empty_pick_is_ignored(line):
    selector = core.IndexSelector(line)
    selector._on_pick(pick())
    assert selector.get_index() is None
    assert selector._line is None


def test_pick_records_first_index_and_draws_line(line):
    selector = core.IndexSelector(line)
    selector._on_pick(pick(2, 3))
    assert selector.get_index() == 2
    assert selector._line is not None


def test_frequency_picker_moves_on_only_at_enter(line):
    """DataSelector1D, the frequency picker, overrides _key_press"""
    selector = core.DataSelector1D(line)
    selector._on_pick(pick(1))
    selector._key_press(key("a"))
    assert selector.starting_cursor is True

    selector._key_press(key("enter"))
    assert selector.starting_cursor is False

    selector._on_pick(pick(3))
    selector._key_press(key("x"))
    assert not hasattr(selector, "ending_index")

    selector._key_press(key("enter"))
    assert selector.get_indices() == (1, 3)


# ask_yes_no and the yes/no prompts in analyze


@pytest.mark.parametrize(
    "answer, expected",
    [("", False), ("   ", False), ("n", False), ("no", False),
     ("maybe", False), ("y", True), ("Yes", True), (" y ", True)],
)
def test_ask_yes_no(feed_input, answer, expected):
    feed_input(answer)
    assert core.ask_yes_no("Invert?") is expected


def run_analyze(monkeypatch):
    """Run analyze with every step except the yes/no prompts mocked out

    The line-out gives a velocity trace of ones. Returns the mocked core module
    and analyze's result.
    """
    time, velocity = np.arange(4.), np.ones(4)
    fake_core = mock.MagicMock()
    fake_core.ask_yes_no = core.ask_yes_no
    fake_core.select_working_data.return_value = (
        mock.MagicMock(), mock.MagicMock()
    )
    fake_core.filter_spectrogram.return_value = (mock.MagicMock(), 0., 1.)
    fake_core.do_inv_fft.return_value = (mock.MagicMock(), mock.MagicMock())
    fake_core.vpf_from_etalon.return_value = 2.
    fake_core.get_velocity.return_value = (time, velocity, mock.MagicMock())
    fake_core.add_fringe_shift.side_effect = lambda t, v, vpf: (t, v + vpf)

    monkeypatch.setattr(visar_analysis, "core", fake_core)
    monkeypatch.setattr(visar_analysis, "save_parameters", mock.MagicMock())
    monkeypatch.chdir(REPO_ROOT)  # analyze reads the json configs from cwd

    return fake_core, visar_analysis.analyze()


def test_analyze_finishes_when_every_answer_is_empty(monkeypatch, feed_input):
    prompts = feed_input("", "", "")
    fake_core, (_, velocity, _) = run_analyze(monkeypatch)
    assert len(prompts) == 3
    np.testing.assert_array_equal(velocity, np.ones(4))
    fake_core.prompt_for_path.assert_called_once()  # only the data file
    fake_core.add_fringe_shift.assert_not_called()


def test_analyze_inverts_and_shifts_on_yes(monkeypatch, feed_input):
    feed_input("n", "y", "y", "yes", "")
    fake_core, (_, velocity, _) = run_analyze(monkeypatch)
    assert fake_core.add_fringe_shift.call_count == 2
    np.testing.assert_array_equal(velocity, np.full(4, -1. + 2*2.))


# add_fringe_shift


@pytest.mark.parametrize("direction, sign", [("u", 1), ("Down", -1)])
def test_fringe_shift_reprompts_on_bad_answers(
    monkeypatch, feed_input, direction, sign
):
    time, velocity = np.arange(6.), np.zeros(6)
    core.plot_velocity(time, velocity, picker=True)
    picker = mock.MagicMock()
    picker.get_indices.return_value = (2, 4)
    monkeypatch.setattr(core, "DataSelector1D", lambda line: picker)

    prompts = feed_input("", "", "sideways", direction, "", "two", "2")
    new_time, new_velocity = core.add_fringe_shift(time, velocity, vpf=1.5)

    assert len(prompts) == 7
    np.testing.assert_array_equal(new_time, [0, 1, 4, 5])
    np.testing.assert_array_equal(new_velocity, [0, 0, sign*3, sign*3])
