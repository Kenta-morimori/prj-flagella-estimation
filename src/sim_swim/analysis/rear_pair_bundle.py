"""Describe the persistence and saved material motion of one rear filament pair."""

import numpy as np

from sim_swim.analysis.bundle_persistence import (
    assess_post_relaxation,
    overlap_time_fraction,
)
from sim_swim.sim.rotation_diagnostics import axial_spin_increment, rigid_fit


def saved_distal_phase_rad(positions, body_indices, flagella_indices, start_bead):
    """Accumulate resolved distal axial spin between archived poses in the body frame."""
    increments = np.full((len(positions) - 1, len(flagella_indices)), np.nan)
    distal_groups = [ids[start_bead:] for ids in flagella_indices]
    body_trace_floor = 1 + 2 * np.cos(0.25)
    for index, (before, after) in enumerate(
        zip(positions[:-1], positions[1:], strict=True)
    ):
        before_body, after_body = before[body_indices], after[body_indices]
        rotation, _ = rigid_fit(before_body, after_body)
        if np.trace(rotation) <= body_trace_floor:
            continue
        aligned = (after - after_body.mean(axis=0)) @ rotation + before_body.mean(
            axis=0
        )
        for column, distal in enumerate(distal_groups):
            if len(distal) >= 3:
                increments[index, column], _ = axial_spin_increment(
                    before[distal], aligned[distal]
                )
    resolved = np.isfinite(increments)
    phase = np.cumsum(np.where(resolved, increments, 0.0), axis=0)
    phase[~resolved] = np.nan
    return np.vstack((np.zeros(len(flagella_indices)), phase))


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


def _distal_pair_motion(times, trace, directions):
    directed_increments = np.diff(trace, axis=0) * directions / (2 * np.pi)
    return {
        "saved_motion_by_filament": [_phase_motion(times, phase) for phase in trace.T],
        "saved_reverse_turns_by_filament": np.maximum(-directed_increments, 0)
        .sum(axis=0)
        .tolist(),
        "saved_relative_phase_range_turns": float(
            np.ptp(trace[:, 1] - trace[:, 0]) / (2 * np.pi)
        ),
    }


def _distal_after_relaxation(times, phases, turn_report, comparisons):
    start = turn_report.get("common_start_s")
    if start is None or not times[0] <= start < times[-1]:
        return {"status": "pending_pair_relaxation"}
    trace_times = np.r_[start, times[times > start]]
    trace = np.column_stack(
        [np.interp(trace_times, times, phase) for phase in phases.T]
    )
    unresolved = np.flatnonzero(~np.isfinite(trace).all(axis=1))
    first_unresolved_s = None
    if unresolved.size:
        first = unresolved[0]
        first_unresolved_s = float(trace_times[first])
        trace_times, trace = trace_times[:first], trace[:first]
        if len(trace_times) < 2:
            return {
                "status": "unresolved_saved_distal_phase",
                "start_s": start,
                "first_unresolved_s": first_unresolved_s,
            }

    directions = np.array([flag["direction"] for flag in turn_report["flags"]])
    directed_turns = trace * directions / (2 * np.pi)
    complete_windows = []
    begin = start
    while begin < trace_times[-1]:
        bounds = np.r_[begin, trace_times[trace_times > begin]]
        turns = np.column_stack(
            [np.interp(bounds, trace_times, phase) for phase in directed_turns.T]
        )
        relative = turns - turns[0]
        if not np.all(relative.max(axis=0) >= 1):
            break
        passage = []
        for phase in relative.T:
            upper = np.flatnonzero(phase >= 1)[0]
            passage.append(
                float(
                    np.interp(
                        1, phase[upper - 1 : upper + 1], bounds[upper - 1 : upper + 1]
                    )
                )
            )
        end = max(passage)
        window_times = np.r_[bounds[bounds < end], end]
        window_trace = np.column_stack(
            [np.interp(window_times, trace_times, phase) for phase in trace.T]
        )
        complete_windows.append(
            {
                "start_s": begin,
                "end_s": end,
                "first_turn_end_s_by_filament": passage,
                **_distal_pair_motion(window_times, window_trace, directions),
                "overlap_comparisons": [
                    {
                        "minimum_overlap_um": threshold,
                        **{
                            name: overlap_time_fraction(times, mask, begin, end)
                            for name, mask in masks.items()
                        },
                    }
                    for threshold, masks in comparisons
                ],
            }
        )
        begin = end
    status = "available" if complete_windows else "pending_complete_pair_window"
    if first_unresolved_s is not None:
        status = "unresolved_saved_distal_phase"
    return {
        "status": status,
        "first_unresolved_s": first_unresolved_s,
        "start_s": start,
        "end_s": float(trace_times[-1]),
        "directions": directions.tolist(),
        **_distal_pair_motion(trace_times, trace, directions),
        "complete_pair_windows": complete_windows,
    }


def summarize_rear_pair(
    times, geometry, phases, turn_report, thresholds_um, limits, *, distal_phases=None
):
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
    overlap_masks = []
    for threshold in thresholds_um:
        within_width = length >= threshold
        comparison = {"minimum_overlap_um": threshold}
        masks = {
            "width_only": within_width,
            "width_and_reference_angles": within_width & within_angles,
        }
        overlap_masks.append((threshold, masks))
        for name, mask in masks.items():
            comparison[name] = {
                **_pair_intervals(times, mask, phases, length, endpoints, distances),
                "after_pair_relaxation": assess_post_relaxation(
                    times, mask, turn_report, expected_filaments=2
                ),
            }
        comparisons.append(comparison)
    report = {"overlap_comparisons": comparisons}
    if distal_phases is not None:
        report["saved_distal_after_pair_relaxation"] = _distal_after_relaxation(
            times, distal_phases, turn_report, overlap_masks
        )
    return report
