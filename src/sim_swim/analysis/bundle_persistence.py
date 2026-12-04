"""Time coverage of a posterior bundle and its per-filament material turns."""

import numpy as np


def overlap_time_fraction(times, qualifies, start_s, end_s):
    """Weight adjacent pose intervals by time, leaving transitions unresolved."""
    if not times[0] - 1e-9 <= start_s < end_s <= times[-1] + 1e-9:
        raise ValueError("Bundle evaluation window is outside the saved trajectory")
    start = np.maximum(times[:-1], start_s)
    end = np.minimum(times[1:], end_s)
    duration = np.maximum(end - start, 0.0)
    both = qualifies[:-1] & qualifies[1:]
    either = qualifies[:-1] | qualifies[1:]
    total = end_s - start_s
    return {
        "fraction_supported_by_both_poses": float(
            np.clip(duration[both].sum() / total, 0, 1)
        ),
        "fraction_including_transitions": float(
            np.clip(duration[either].sum() / total, 0, 1)
        ),
    }


def _longest_opening(times, interval_mask, start_s, end_s):
    edges = np.flatnonzero(np.diff(np.r_[False, interval_mask, False]))
    starts = np.maximum(times[edges[::2]], start_s)
    ends = np.minimum(times[edges[1::2]], end_s)
    return float(np.max(ends - starts, initial=0.0))


def _bundle_interval_diagnostics(times, qualifies, start_s, end_s):
    fractions = overlap_time_fraction(times, qualifies, start_s, end_s)
    confirmed_open = ~(qualifies[:-1] | qualifies[1:])
    possibly_open = ~(qualifies[:-1] & qualifies[1:])
    return {
        **fractions,
        "longest_opening_supported_by_both_poses_s": _longest_opening(
            times, confirmed_open, start_s, end_s
        ),
        "longest_opening_including_transitions_s": _longest_opening(
            times, possibly_open, start_s, end_s
        ),
    }


def overlap_window_metrics(times, qualifies, window, start_s, end_s):
    coverage = overlap_time_fraction(times, qualifies, start_s, end_s)
    metrics = {f"distal_rear_bundle_{name}": value for name, value in coverage.items()}
    for name in window[0]:
        if name == "distal_axis_spread_max_um" or (
            name.startswith(
                ("distal_width_qualified_", "distal_rear_bundle_", "distal_pair_")
            )
            and name.endswith("_um")
        ):
            values = np.array([row.get(name, np.nan) for row in window])
            valid = values[np.isfinite(values)]
            metrics[name + "_median"] = (
                float(np.median(valid)) if len(valid) else np.nan
            )
    for i, j in ((0, 1), (0, 2), (1, 2)):
        if f"flag{j}_phase_rad" in window[0]:
            drift = np.array(
                [
                    row[f"flag{j}_phase_rad"] - row[f"flag{i}_phase_rad"]
                    for row in window
                ]
            )
            valid = np.isfinite(drift).all()
            metrics[f"relative_phase_{i}_{j}_start_rad"] = (
                float(drift[0]) if valid else np.nan
            )
            metrics[f"relative_phase_{i}_{j}_end_rad"] = (
                float(drift[-1]) if valid else np.nan
            )
            metrics[f"relative_phase_{i}_{j}_range_rad"] = (
                float(np.ptp(drift)) if valid else np.nan
            )
    return metrics


def assess_post_relaxation(
    times, qualifies, turn_report, *, minimum_fraction=0.9, expected_filaments=3
):
    """Assess coverage from the shared relaxation endpoint through the last pose."""
    start = turn_report.get("common_start_s")
    flags = turn_report.get("flags", [])
    if len(flags) != expected_filaments or start is None or start >= times[-1]:
        return {
            "status": "pending_turn_coverage",
            "reason": turn_report.get("status"),
            "phase_coverage": flags,
        }
    resolved_turns = [
        [
            {
                "start_s": cycle["start_s"],
                "end_s": cycle["end_s"],
                "direction": cycle["direction"],
                **_bundle_interval_diagnostics(
                    times, qualifies, cycle["start_s"], cycle["end_s"]
                ),
            }
            for cycle in flag["cycles"]
            if cycle["geometry_phase_resolved"]
        ]
        for flag in flags
    ]
    counts = [len(turns) for turns in resolved_turns]
    diagnostics = _bundle_interval_diagnostics(
        times, qualifies, start, float(times[-1])
    )
    if min(counts) == 0:
        status = "pending_turn_coverage"
    elif diagnostics["fraction_supported_by_both_poses"] >= minimum_fraction:
        status = "meets_provisional_criterion"
    elif diagnostics["fraction_including_transitions"] < minimum_fraction:
        status = "misses_provisional_criterion"
    else:
        status = "pending_transition_resolution"
    return {
        "status": status,
        "evaluation_window_s": [start, float(times[-1])],
        "minimum_fraction": minimum_fraction,
        "flag_directions": [flag["direction"] for flag in flags],
        "resolved_complete_turns": counts,
        "resolved_turns_by_flag": resolved_turns,
        **diagnostics,
    }
