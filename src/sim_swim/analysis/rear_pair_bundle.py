"""Describe the persistence and saved material motion of one rear filament pair."""

import numpy as np

from sim_swim.analysis.bundle_persistence import (
    assess_post_relaxation,
    overlap_time_fraction,
)


def _phase_motion(times, phases_rad):
    phases_rad = np.asarray(phases_rad)
    if len(times) < 2:
        return None
    if not np.isfinite(phases_rad).all():
        return None
    increments = np.diff(phases_rad) / (2 * np.pi)
    durations = np.diff(times)
    net_turns = float(increments.sum())
    absolute_turns = float(np.abs(increments).sum())
    mean_rate = net_turns / float(durations.sum())
    return {
        "net_turns": net_turns,
        "absolute_turns": absolute_turns,
        "fraction_cancelled": min(1.0, max(0.0, 1 - abs(net_turns) / absolute_turns))
        if absolute_turns
        else None,
        "angular_rate_rms_deviation_turns_per_s": float(
            np.sqrt(
                np.average((increments / durations - mean_rate) ** 2, weights=durations)
            )
        ),
    }


def _pair_intervals(times, mask, phases, lengths, endpoints, distances):
    if len(times) < 2:
        return {"longest_same_pair_interval": None}
    supported = mask[:-1] & mask[1:]
    transitions = np.flatnonzero(np.diff(np.r_[False, supported, False]))
    longest = None
    if len(transitions):
        starts, stops = transitions[::2], transitions[1::2]
        index = int(np.argmax(times[stops] - times[starts]))
        start, stop = int(starts[index]), int(stops[index])
        segment = slice(start, stop + 1)
        longest = {
            "start_s": float(times[start]),
            "end_s": float(times[stop]),
            "duration_s": float(times[stop] - times[start]),
            "minimum_overlap_um": float(np.min(lengths[segment])),
            "median_rear_start_um": float(np.median(endpoints[segment, 0])),
            "median_rear_end_um": float(np.median(endpoints[segment, 1])),
            "median_max_pair_axis_distance_um": float(np.median(distances[segment])),
            "saved_phase_motion": [
                _phase_motion(times[segment], phase[segment]) for phase in phases.T
            ],
            "saved_relative_phase_motion": _phase_motion(
                times[segment], phases[segment, 1] - phases[segment, 0]
            ),
        }
    return {
        **overlap_time_fraction(times, mask, float(times[0]), float(times[-1])),
        "longest_same_pair_interval": longest,
    }


def summarize_rear_pair(times, geometry, phases, turn_report, thresholds_um, limits):
    """Compare overlap thresholds with and without the reference angle limits."""
    length = np.array([row["distal_rear_bundle_length_um"] for row in geometry])
    endpoints = np.array(
        [
            [row[f"distal_rear_bundle_{end}_um"] for end in ("start", "end")]
            for row in geometry
        ]
    )
    distances = np.array(
        [row["distal_pair_0_1_rear_bundle_max_um"] for row in geometry]
    )
    pair_angle = np.array([row["distal_pair_angle_max_deg"] for row in geometry])
    rear_angle = np.array([row["distal_bundle_rear_angle_deg"] for row in geometry])
    within_angles = (pair_angle <= limits.pair_angle_deg) & (
        rear_angle <= limits.rear_angle_deg
    )
    comparisons = []
    for threshold in thresholds_um:
        within_width = length >= threshold
        comparison = {"minimum_overlap_um": threshold}
        for name, mask in (
            ("width_only", within_width),
            ("width_and_reference_angles", within_width & within_angles),
        ):
            comparison[name] = {
                **_pair_intervals(times, mask, phases, length, endpoints, distances),
                "after_pair_relaxation": assess_post_relaxation(
                    times, mask, turn_report, expected_filaments=2
                ),
            }
        comparisons.append(comparison)
    return {"overlap_comparisons": comparisons}
