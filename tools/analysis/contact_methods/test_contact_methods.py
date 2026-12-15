"""Checks of the contact-methods recorder and methods. Run by path:

    uv run pytest tools/analysis/contact_methods/test_contact_methods.py -q -o addopts=''
"""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

import record  # noqa: E402

from darkmapper.config import RunConfig  # noqa: E402

TRUTH_WORDS = ("base", "link", "contact", "point", "wall")


@pytest.fixture(scope="module")
def short_case():
    case = dict(name="t", map="short_dead_end.txt", start=[1.0, 0.0, 0.0], split="dev")
    return record.sweep_case(RunConfig(), case, 0)


def test_sensor_rows_carry_no_truth(short_case):
    sens, truth, runs = short_case
    assert not [k for k in sens if any(w in k for w in TRUTH_WORDS)]
    assert set(truth) == {"base", "links", "link_contact", "base_contact", "point_index",
                          "point_link", "point_xy"}
    assert [r["face"] for r in runs] == [True, False]
    n = len(sens["frame"])
    assert all(len(sens[k]) == n for k in record.SENSOR_KEYS)
    assert len(truth["base"]) == n


def test_target_ends_cover_both_sweeps(short_case):
    sens, _, _ = short_case
    ends = list(zip(sens["end_run"], sens["end_target"]))
    assert ends == [(r, t) for r in (0, 1) for t in range(84)]
    assert set(sens["end_outcome"]) <= {"contact", "settled", "timeout"}


def test_efforts_are_the_servo_force_of_the_step(short_case):
    """Read before mj_forward: with the ideal servo and no effort noise the effort is the
    position servo's force of the step's last substep, so it is within the torque limit and
    saturates against walls."""
    sens, truth, _ = short_case
    effort = np.asarray(sens["effort"])
    assert np.abs(effort).max() <= 2.0 + 1e-9
    touching = np.asarray(truth["link_contact"]).any(1)
    assert np.isclose(np.abs(effort[touching]).max(), 2.0)


def test_start_in_a_wall_is_refused():
    case = dict(name="t", map="short_dead_end.txt", start=[2.0, 0.0, 0.0], split="dev")
    with pytest.raises(ValueError, match="starts in contact"):
        record.sweep_case(RunConfig(), case, 0)
