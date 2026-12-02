import numpy as np
import pytest

from sim_swim.analysis.bundle_persistence import (
    assess_post_relaxation,
    overlap_time_fraction,
)
from sim_swim.analysis.bundle_rotation import post_relaxation_turns


def test_time_coverage_weights_uneven_saved_intervals_and_reports_transitions():
    result = overlap_time_fraction(
        np.array([0.0, 0.2, 0.8, 1.0]), np.array([True, True, False, False]), 0.1, 1.0
    )
    assert result["fraction_supported_by_both_poses"] == pytest.approx(1 / 9)
    assert result["fraction_including_transitions"] == pytest.approx(7 / 9)


def test_three_post_relaxation_turns_can_be_resolved_during_backward_travel():
    times = np.linspace(0.0, 4.0, 81)
    rotation = [
        {
            "t_s": t,
            **{
                f"flag{i}_phase_rad": s * t * 2 * np.pi
                for i, s in enumerate((-1, 1, 1))
            },
            **{f"flag{i}_valid": 1 for i in range(3)},
        }
        for t in times
    ]
    turns = post_relaxation_turns(
        rotation, 3, times, -times, dt_s=4e-6, allow_reverse=True
    )
    result = assess_post_relaxation(times, np.ones(len(times), dtype=bool), turns)
    assert result["status"] == "meets_provisional_criterion"
    assert result["resolved_complete_turns"] == [2, 2, 2]
    assert result["flag_directions"] == [-1, 1, 1]
    assert result["evaluation_window_s"] == [2, 4]
    for flag in turns["flags"]:
        flag["cycles"].clear()
    assert (
        assess_post_relaxation(times, np.zeros(len(times), dtype=bool), turns)["status"]
        == "pending_turn_coverage"
    )
