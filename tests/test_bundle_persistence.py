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


def test_opening_bounds_are_clipped_to_each_complete_turn_after_relaxation():
    times = np.array([0.0, 2.0, 2.2, 2.5, 2.7, 3.0, 3.4, 4.0])
    qualifies = np.array([False, True, True, False, False, True, True, True])
    turns = {
        "common_start_s": 2.1,
        "flags": [
            {
                "direction": direction,
                "cycles": [
                    {
                        "start_s": 2.1,
                        "end_s": 2.6,
                        "direction": direction,
                        "geometry_phase_resolved": True,
                    },
                    {
                        "start_s": 2.6,
                        "end_s": 3.4,
                        "direction": direction,
                        "geometry_phase_resolved": direction == 1,
                    },
                ],
            }
            for direction in (-1, 1, 1)
        ],
    }
    result = assess_post_relaxation(times, qualifies, turns)
    assert result["status"] == "misses_provisional_criterion"
    assert result["longest_opening_supported_by_both_poses_s"] == pytest.approx(0.2)
    assert result["longest_opening_including_transitions_s"] == pytest.approx(0.8)
    assert result["resolved_complete_turns"] == [1, 2, 2]
    first, second = result["resolved_turns_by_flag"][1]
    for turn, supported, possible, opening in (
        (first, 0.2, 0.8, 0.1),
        (second, 0.5, 0.875, 0.1),
    ):
        assert turn["fraction_supported_by_both_poses"] == pytest.approx(supported)
        assert turn["fraction_including_transitions"] == pytest.approx(possible)
        assert turn["longest_opening_supported_by_both_poses_s"] == pytest.approx(
            opening
        )
        assert turn["longest_opening_including_transitions_s"] == pytest.approx(0.4)


def test_pair_turn_evidence_uses_only_the_same_two_filaments():
    times = np.linspace(0.0, 4.0, 81)
    rotation = [
        {
            "t_s": t,
            "flag0_phase_rad": 2 * np.pi * t,
            "flag2_phase_rad": 2 * np.pi * t,
            "flag0_valid": 1,
            "flag2_valid": 1,
        }
        for t in times
    ]
    report = post_relaxation_turns(
        rotation, 3, times, times, dt_s=4e-6, allow_reverse=True, flag_indices=(0, 2)
    )
    assert [flag["flag"] for flag in report["flags"]] == [0, 2]
    pair = assess_post_relaxation(
        times, np.ones(len(times), dtype=bool), report, expected_filaments=2
    )
    assert pair["evaluation_window_s"] == [2, 4]
    assert pair["resolved_complete_turns"] == [2, 2]
