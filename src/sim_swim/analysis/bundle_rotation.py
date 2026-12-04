"""Reusable post-run bundle geometry and material-motion diagnostics.

Run common development_evaluation first. This report adds no acceptance gate
and never re-simulates archived states.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from dataclasses import asdict, replace
from itertools import combinations
from pathlib import Path

import numpy as np

from sim_swim.analysis.body_turns import body_material_turns, signed_turn_boundaries
from sim_swim.analysis.bundle_persistence import (
    assess_post_relaxation,
    overlap_window_metrics,
)
from sim_swim.analysis.distal_bundle import (
    DistalBundleLimits,
    add_cycle_geometry,
    distal_bundle_geometry,
)
from sim_swim.analysis.motion_components import axial_motion_components_um
from sim_swim.analysis.multi_run_campaign import load_yaml
from sim_swim.analysis.rear_pair_bundle import (
    saved_distal_phase_rad,
    summarize_rear_pair,
)
from sim_swim.dynamics.forces import _principal_axis_or_none
from sim_swim.model.builder import ModelBuilder
from sim_swim.sim.debug_summary import (
    _bundle_metrics,
    _flag_helix_bundle_radius_stats_um,
)
from sim_swim.sim.helix_axis import (
    angle_deg_between,
    estimate_body_axis,
    estimate_flag_helix_axis,
    helix_axis_alignment_metrics,
)
from sim_swim.sim.params import SimulationConfig


def section_spreads(points: np.ndarray, indices: list[np.ndarray]) -> dict[str, float]:
    """Cross-filament distances at matched normalized chain contour positions.

    These include root offsets and helical radius; they do not define touching
    or a topological bundle. No world-axis projection is used.
    """
    values = {}
    for fraction in (0.25, 0.5, 0.75, 1.0):
        samples = []
        for ids in indices:
            chain = points[ids[1:]]
            arc = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(chain, axis=0), axis=1))]
            samples.append(
                [np.interp(fraction * arc[-1], arc, chain[:, k]) for k in range(3)]
            )
        samples = np.asarray(samples)
        radius = np.linalg.norm(samples - samples.mean(0), axis=1)
        values[f"contour_{fraction:.2f}_spread_um"] = float(
            np.sqrt(np.mean(radius**2)) * 1e6
        )
    return values


def motor_root_lateral_arms_um(
    points: np.ndarray, indices: list[np.ndarray]
) -> np.ndarray:
    """Saved-state first segment arms relative to the motor's fitted flag axis."""
    arms = np.full(len(indices), np.nan)
    for flag_id, ids in enumerate(indices):
        chain = points[ids]
        axis = _principal_axis_or_none(chain)
        if axis is None or len(chain) < 2:
            continue
        segment = chain[0] - chain[1]
        arms[flag_id] = np.linalg.norm(segment - np.dot(segment, axis) * axis) * 1e6
    return arms


def archive_sample_indices(times, positions_m, *, dt_s, position_tolerance_m):
    """Keep the final representative of roundoff-equivalent archive samples.

    A regular output sample and the final integrator state may differ by a
    few picoseconds. Differentiating that interval amplifies coordinate noise.
    Keep real internal steps and reject inconsistent states at the same time.
    This affects derived diagnostics only; never rewrite the source archive.
    """
    if dt_s <= 0 or position_tolerance_m <= 0:
        raise ValueError("Archive sampling tolerances must be positive")
    if len(times) != len(positions_m) or len(times) < 2:
        raise ValueError("Archive needs matching time/position samples")
    if not np.isfinite(times).all() or not np.isfinite(positions_m).all():
        raise ValueError("Archive samples must be finite")
    gaps = np.diff(times)
    if np.any(gaps < 0):
        raise ValueError("Archive timestamps must not go backwards")
    near_duplicate = gaps <= dt_s * 1e-3
    position_change = np.linalg.norm(np.diff(positions_m, axis=0), axis=-1).max(axis=1)
    if np.any(near_duplicate & (position_change > position_tolerance_m)):
        raise ValueError("Inconsistent near-duplicate archive states")
    selected = np.flatnonzero(np.r_[~near_duplicate, True])
    if len(selected) < 2:
        raise ValueError("Archive needs at least two distinct sample times")
    return selected


def write_csv(path, rows):
    with path.open("w", newline="") as f:
        # Per-flag fields differ across counts in a multi-condition campaign.
        fields = list(dict.fromkeys(key for row in rows for key in row))
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def observation_windows(
    end_s: float, additional: tuple[tuple[float, float], ...] = ()
) -> list[tuple[float, float]]:
    """Keep historical windows and cover the actual end of a longer archive."""
    end = round(end_s, 9)
    candidates = [
        (0.0, end),
        (0.0, 0.2),
        (0.2, 0.5),
        (0.5, 0.75),
        (0.75, 1.0),
        (max(0.0, end - 0.5), end),
        (max(0.0, end - 0.25), end),
    ]
    for lo, hi in additional:
        if not 0 <= lo < hi <= end:
            raise ValueError(
                f"Window {lo} to {hi} s is outside the 0 to {end} s archive"
            )
        candidates.append((lo, hi))
    return list(dict.fromkeys((lo, hi) for lo, hi in candidates if 0 <= lo < hi <= end))


def cumulative_axial_displacement_um(
    centers_m: np.ndarray, body_axes: np.ndarray
) -> np.ndarray:
    """Integrate center displacement along the changing forward axis at saved frames."""
    mean_axes = 0.5 * (body_axes[:-1] + body_axes[1:])
    steps_um = np.sum(np.diff(centers_m, axis=0) * mean_axes, axis=1) * 1e6
    return np.r_[0.0, np.cumsum(steps_um)]


def completed_rotation_cycles(rows: list[dict], n_flags: int) -> tuple[list[dict], str]:
    """Compare full signed best-fit-spin turns, without asserting stationarity.

    Flag 0 is the reference clock. Reversals, missing phase or an invalid flag
    prevent a cycle report. No phase unwrapping, gap filling or partial cycles.
    """
    phase = np.array([r["flag0_phase_rad"] for r in rows], dtype=float)
    times = np.array([r["t_s"] for r in rows], dtype=float)
    if (
        not all(r[f"flag{i}_valid"] for r in rows for i in range(n_flags))
        or not np.isfinite(phase).all()
    ):
        return [], "unavailable: invalid rotation phase"
    direction = np.sign(phase[-1] - phase[0])
    progress = direction * (phase - phase[0])
    # A completed run can append its final state after the last regular archive
    # sample.  The two timestamps differ by roundoff while the phase is identical.
    # Exclude only that near-duplicate from the strictly monotone phase clock;
    # a real plateau or reversal over an archive interval remains unavailable.
    near_duplicate = (
        (np.diff(times) >= 0)
        & (np.diff(times) <= 1e-9)
        & (np.abs(np.diff(progress)) <= 1e-12)
    )
    keep = np.r_[True, ~near_duplicate]
    clock_times = times[keep]
    clock_progress = progress[keep]
    if direction == 0 or np.any(np.diff(clock_progress) <= 0):
        return [], "unavailable: non-monotone rotation"
    if np.max(np.diff(clock_progress)) >= np.pi / 2:
        return [], "unavailable: geometry sampling does not resolve a rotation cycle"
    turns = int(np.floor(clock_progress[-1] / (2 * np.pi)))
    if turns < 1:
        return [], "unavailable: less than one completed turn"
    boundaries = np.interp(
        np.arange(turns + 1) * 2 * np.pi, clock_progress, clock_times
    )
    records = []
    for i, (start, end) in enumerate(zip(boundaries[:-1], boundaries[1:]), 1):
        selected = [r for r in rows if start <= r["t_s"] <= end]
        record = {
            "condition_id": rows[0]["condition_id"],
            "cycle": i,
            "direction": int(direction),
            "start_s": float(start),
            "end_s": float(end),
            "period_s": float(end - start),
            "samples": len(selected),
        }
        for key in (
            "bundle_radius_mean_um",
            "helix_pair_angle_mean_deg",
            "bundle_rear_angle_deg",
            "contour_0.75_spread_um",
            "contour_1.00_spread_um",
            "speed_um_s",
            "forward_speed_um_s",
        ):
            if not all(key in row for row in rows):
                continue
            values = np.array([r[key] for r in rows])
            first, last = np.interp([start, end], times, values)
            record[key + "_start"] = float(first)
            record[key + "_end"] = float(last)
            record[key + "_boundary_change"] = float(last - first)
            record[key + "_mean"] = (
                float(np.mean([r[key] for r in selected])) if selected else float("nan")
            )
        if all("cumulative_forward_displacement_um" in row for row in rows):
            first, last = np.interp(
                [start, end],
                times,
                [r["cumulative_forward_displacement_um"] for r in rows],
            )
            record["forward_displacement_um"] = float(last - first)
        elif all("forward_speed_um_s" in row for row in rows):
            sample_times = np.r_[start, times[(times > start) & (times < end)], end]
            forward_speed = np.interp(
                sample_times,
                times,
                [r["forward_speed_um_s"] for r in rows],
            )
            record["forward_displacement_um"] = float(
                np.sum(
                    0.5
                    * (forward_speed[:-1] + forward_speed[1:])
                    * np.diff(sample_times)
                )
            )
        for flag in range(n_flags):
            values = np.array([r[f"flag{flag}_phase_rad"] for r in rows])
            first, last = np.interp([start, end], times, values)
            record[f"flag{flag}_net_turns"] = float((last - first) / (2 * np.pi))
        records.append(record)
    return records, "available: complete best-fit-spin turns; no stationarity gate"


def interpolate_at_first_passages(
    turns: np.ndarray, targets: np.ndarray, values: np.ndarray
) -> np.ndarray:
    """Sample values on the original intervals that first reach the given turns."""
    peak = np.maximum.accumulate(turns)
    if np.any((targets < turns[0]) | (targets > peak[-1]) | ~np.isfinite(targets)):
        raise ValueError("First-passage targets must fall within the observed advance")
    high = np.searchsorted(peak, targets, side="left")
    low = np.maximum(high - 1, 0)
    fraction = np.divide(
        targets - turns[low],
        turns[high] - turns[low],
        out=np.zeros(len(targets)),
        where=high != low,
    )
    interpolated = values[low] + fraction * (values[high] - values[low])
    return np.where(
        fraction == 0, values[low], np.where(fraction == 1, values[high], interpolated)
    )


def _positive_turn_boundaries(times, turns):
    """Interpolate first passages of consecutive +1 turns on the original trace."""
    relative = turns - turns[0]
    targets = np.arange(1, int(relative.max()) + 1)
    return interpolate_at_first_passages(relative, targets, times)


def post_relaxation_turns(
    rotation,
    n_flags,
    geometry_times,
    forward_um,
    *,
    dt_s,
    allow_reverse=False,
    flag_indices=None,
):
    """Measure axial displacement between material-phase first passages per flag."""
    flag_indices = (
        tuple(range(n_flags)) if flag_indices is None else tuple(flag_indices)
    )
    times = np.array([float(r["t_s"]) for r in rotation])
    phase = np.array(
        [[float(r[f"flag{i}_phase_rad"]) for i in flag_indices] for r in rotation]
    )
    if not np.isfinite(phase).all() or not all(
        int(r[f"flag{i}_valid"]) for r in rotation for i in flag_indices
    ):
        return {"status": "unavailable: invalid rotation phase"}
    gaps = np.diff(times)
    if len(times) < 2 or not np.isfinite(times).all() or np.any(gaps < 0):
        raise ValueError("Rotation needs ordered finite timestamps")
    duplicate = gaps <= dt_s * 1e-3
    if np.any(np.abs(np.diff(phase, axis=0)[duplicate]) > 1e-12):
        raise ValueError("Inconsistent near-duplicate rotation samples")
    keep = np.r_[~duplicate, True]
    times, turns = times[keep], phase[keep] / (2 * np.pi)
    if len(times) < 2 or np.any(np.abs(np.diff(turns, axis=0)) >= 0.25):
        return {"status": "unavailable: unresolved rotation sampling"}

    boundaries = [_positive_turn_boundaries(times, trace) for trace in turns.T]
    directions = np.ones(len(flag_indices), dtype=int)
    if allow_reverse:
        for i, trace in enumerate(turns.T):
            reverse = _positive_turn_boundaries(times, -trace)
            forward = boundaries[i]
            if len(reverse) >= 2 and (len(forward) < 2 or reverse[1] < forward[1]):
                directions[i] = -1
                boundaries[i] = reverse
    flags = [
        {
            "flag": flag_indices[i],
            **(
                {
                    "direction": int(directions[i]),
                    "whole_resolved_turns_in_direction": len(crossings),
                }
                if allow_reverse
                else {"whole_positive_turns": len(crossings)}
            ),
            "whole_net_turns": float(trace[-1] - trace[0]),
            "whole_max_retreat_turns": float(
                np.max(np.maximum.accumulate(trace) - trace)
            ),
        }
        for i, (trace, crossings) in enumerate(zip(turns.T, boundaries))
    ]
    result = {"flags": flags, "common_start_s": None}
    if any(len(crossings) < 2 for crossings in boundaries):
        result["status"] = (
            "insufficient coverage: not all flags completed two turns in one direction"
            if allow_reverse
            else "insufficient coverage: not all flags completed two positive turns"
        )
        return result

    start = max(crossings[1] for crossings in boundaries)
    result.update(common_start_s=float(start), status="available")
    later = times > start
    post_times = np.r_[start, times[later]]
    for flag, trace in zip(flags, turns.T):
        post = np.r_[np.interp(start, times, trace), trace[later]]
        turn_boundaries = (
            signed_turn_boundaries(post_times, post)
            if allow_reverse
            else [(end, 1) for end in _positive_turn_boundaries(post_times, post)]
        )
        flag["post_net_turns"] = float(post[-1] - post[0])
        flag["post_max_retreat_turns"] = float(
            np.max(np.maximum.accumulate(post) - post)
        )
        flag["cycles"] = []

        # Check total phase travel between geometry samples, including reversals
        # visible only in the more frequent rotation diagnostics.
        travel = np.r_[0.0, np.cumsum(np.abs(np.diff(trace)))]
        geometry_travel = np.diff(np.interp(geometry_times, times, travel))
        begin = start
        for end, direction in turn_boundaries:
            first = max(0, geometry_times.searchsorted(begin, side="right") - 1)
            last = geometry_times.searchsorted(end, side="left")
            covered = geometry_times[0] <= begin and end <= geometry_times[-1]
            resolved = covered and np.all(geometry_travel[first:last] < 0.25)
            displacement = None
            if resolved:
                x0, x1 = np.interp([begin, end], geometry_times, forward_um)
                displacement = float(x1 - x0)
            flag["cycles"].append(
                {
                    "start_s": float(begin),
                    "end_s": float(end),
                    **({"direction": direction} if allow_reverse else {}),
                    "period_s": float(end - begin),
                    "forward_displacement_um": displacement,
                    "geometry_phase_resolved": bool(resolved),
                }
            )
            begin = end
    if any(not flag["cycles"] for flag in flags):
        result["status"] = (
            "insufficient coverage: post-relaxation turn missing for at least one flag"
        )
    return result


def last_six_cycle_summary(cycles, times, distal_width_um):
    """Compare three consecutive pairs on one flag's post-relaxation clock."""
    if len(cycles) < 6:
        return None
    tail = cycles[-6:]
    periods = [cycle["period_s"] for cycle in tail]
    blocks = []
    for first, second in zip(tail[::2], tail[1::2], strict=True):
        start, end = first["start_s"], second["end_s"]
        forward = None
        width = None
        if first["geometry_phase_resolved"] and second["geometry_phase_resolved"]:
            forward = (
                first["forward_displacement_um"] + second["forward_displacement_um"]
            ) / 2
            if distal_width_um is not None:
                interior = times[(times > start) & (times < end)]
                grid = np.r_[start, interior, end]
                samples = np.interp(grid, times, distal_width_um)
                if np.isfinite(samples).all():
                    width = float(np.trapezoid(samples, grid) / (end - start))
        blocks.append(
            {
                "start_s": start,
                "end_s": end,
                "mean_period_s": (end - start) / 2,
                "mean_forward_displacement_per_turn_um": forward,
                "time_mean_distal_width_um": width,
            }
        )
    return {"period_cv": float(np.std(periods) / np.mean(periods)), "blocks": blocks}


def analyze(
    run_dir: Path,
    evaluation_dir: Path,
    output_dir: Path,
    additional_windows: tuple[tuple[float, float], ...] = (),
    *,
    material_turns: bool = False,
    distal_bundle: DistalBundleLimits | None = None,
    motion_split_bead: int | None = None,
    rear_pair_overlaps_um: tuple[float, ...] = (),
):
    # Compact summaries and common QC precede archives.
    from sim_swim.analysis.model_development_evaluation import (
        load_run_qc,
        resolve_condition_output_dir,
    )

    raw_manifest = (run_dir / "run_manifest.json").read_bytes()
    manifest = json.loads(raw_manifest)
    manifest_sha256 = hashlib.sha256(raw_manifest).hexdigest()
    qc = load_run_qc(evaluation_dir, run_dir, manifest, manifest_sha256)
    if rear_pair_overlaps_um and distal_bundle is None:
        raise ValueError("Rear pair comparisons require distal bundle limits")
    if any(not np.isfinite(v) or v <= 0 for v in rear_pair_overlaps_um):
        raise ValueError("Rear pair overlap thresholds must be finite and positive")
    pair_limits = (
        replace(distal_bundle, min_overlap_um=min(rear_pair_overlaps_um))
        if rear_pair_overlaps_um
        else None
    )
    output_dir.mkdir(parents=True, exist_ok=True)
    baseline = SimulationConfig.from_dict(load_yaml(Path(manifest["base_config"])))
    all_rows = []
    windows = []
    cycles = []
    provenance = []
    turn_reports = {}
    bundle_assessments = {}
    pair_assessments = {}
    for record in manifest["conditions"]:
        cid = record["condition_id"]
        path = resolve_condition_output_dir(
            run_dir=run_dir, record=record, source_condition_id=cid
        )
        summary = json.loads((path / "run_summary.json").read_text())
        if (
            qc[cid]["screen_status"] != "pass"
            or summary["execution"]["status"] != "completed"
        ):
            provenance.append(
                {"condition_id": cid, "status": "excluded: common QC/completion"}
            )
            continue
        cfg = baseline.with_overrides(record["config_overrides"])
        model = ModelBuilder(cfg).build()
        with np.load(path / "state_archive.npz", allow_pickle=False) as archive:
            times = archive["t"]
            positions = archive["bead_positions_um"] * 1e-6
        archive_state_count = len(times)
        selected = archive_sample_indices(
            times,
            positions,
            dt_s=cfg.tau_s * cfg.dt_star,
            position_tolerance_m=cfg.b_m * 1e-6,
        )
        times, positions = times[selected], positions[selected]
        rotation = list(csv.DictReader((path / "rotation_diagnostics.csv").open()))
        rt = np.array([float(r["t_s"]) for r in rotation])
        selection = np.array([np.argmin(abs(rt - t)) for t in times])
        offset = float(np.max(abs(rt[selection] - times)))
        if offset > cfg.tau_s * cfg.dt_star + 1e-10:
            raise ValueError("rotation/archive timestamps do not match")
        phases = np.array(
            [
                [
                    float(rotation[j][f"flag{i}_phase_rad"])
                    for i in range(cfg.flagella.n_flagella)
                ]
                for j in selection
            ]
        )
        valid = np.array(
            [
                [
                    bool(int(rotation[j][f"flag{i}_valid"]))
                    for i in range(cfg.flagella.n_flagella)
                ]
                for j in selection
            ]
        )
        phases[~valid] = np.nan
        angular_speed = np.gradient(phases, times, axis=0)
        centers = positions[:, model.body_indices].mean(1)
        bodies = [
            estimate_body_axis(p, model.body_layer_indices, model.body_indices)
            for p in positions
        ]
        forward_axes = np.array([body.axis for body in bodies])
        forward_um = cumulative_axial_displacement_um(centers, forward_axes)
        if pair_limits is not None:
            distal_phases = saved_distal_phase_rad(
                positions,
                model.body_indices,
                model.flagella_indices,
                pair_limits.start_bead,
            )
            pairs = []
            for pair in combinations(range(cfg.flagella.n_flagella), 2):
                geometry = [
                    distal_bundle_geometry(
                        p,
                        [model.flagella_indices[i] for i in pair],
                        body.rear_direction,
                        pair_limits,
                        body_indices=model.body_indices,
                    )
                    for p, body in zip(positions, bodies, strict=True)
                ]
                pair_turns = post_relaxation_turns(
                    rotation,
                    cfg.flagella.n_flagella,
                    times,
                    forward_um,
                    dt_s=cfg.dt_s,
                    allow_reverse=True,
                    flag_indices=pair,
                )
                slots = cfg.flagella.attachment_slots
                pairs.append(
                    {
                        "flag_indices": list(pair),
                        "attachment_slots": [slots[i] for i in pair]
                        if slots is not None and len(slots) == cfg.flagella.n_flagella
                        else None,
                        **summarize_rear_pair(
                            times,
                            geometry,
                            phases[:, pair],
                            pair_turns,
                            rear_pair_overlaps_um,
                            pair_limits,
                            distal_phases=distal_phases[:, pair],
                        ),
                    }
                )
            pair_assessments[cid] = pairs
        motion_cumulative = {}
        if motion_split_bead is not None:
            increments = [
                axial_motion_components_um(
                    positions[j],
                    positions[j + 1],
                    (forward_axes[j] + forward_axes[j + 1]) * 0.5,
                    model,
                    cfg.fluid.viscosity_Pa_s,
                    motion_split_bead,
                )
                for j in range(len(times) - 1)
            ]
            motion_cumulative = {
                key: np.r_[0.0, np.cumsum([step[key] for step in increments])]
                for key in increments[0]
            }
        if material_turns:
            turn_report = post_relaxation_turns(
                rotation,
                cfg.flagella.n_flagella,
                times,
                forward_um,
                dt_s=cfg.tau_s * cfg.dt_star,
            )
            body_phase, turn_report["body"] = body_material_turns(
                positions[:, model.body_indices],
                forward_axes,
                times,
                forward_um,
                turn_report.get("common_start_s"),
            )
            turn_reports[cid] = turn_report
        velocity = np.gradient(centers, times, axis=0)
        speed = np.linalg.norm(velocity, axis=1) * 1e6
        floor = max(float(speed.max()) * 1e-8, 1e-12)
        rows = []
        for j, (t, p) in enumerate(zip(times, positions)):
            body = bodies[j]
            helix = [
                estimate_flag_helix_axis(p, ids, i)
                for i, ids in enumerate(model.flagella_indices)
            ]
            alignment = helix_axis_alignment_metrics([h.axis for h in helix])
            bundle = _bundle_metrics(p, model, cfg, body.axis, body.rear_direction)
            radius = _flag_helix_bundle_radius_stats_um(p, model.flagella_indices)[0]
            root_arms = motor_root_lateral_arms_um(p, model.flagella_indices)
            finite_root_arms = root_arms[np.isfinite(root_arms)]
            angle = (
                angle_deg_between(velocity[j], body.axis)
                if speed[j] > floor
                else np.nan
            )
            row = {
                "condition_id": cid,
                "t_s": float(t),
                "bundle_radius_mean_um": radius,
                "bundle_rear_angle_deg": bundle["bundle_axis_vs_rear_angle_deg"],
                "helix_pair_angle_mean_deg": alignment.pair_angle_deg_mean,
                "helix_pair_angle_max_deg": alignment.pair_angle_deg_max,
                "speed_um_s": float(speed[j]),
                "forward_speed_um_s": float(np.dot(velocity[j], body.axis) * 1e6),
                "cumulative_forward_displacement_um": float(forward_um[j]),
                "motor_root_min_lateral_arm_um": (
                    float(finite_root_arms.min()) if finite_root_arms.size else np.nan
                ),
                "travel_body_axis_angle_deg": min(angle, 180 - angle)
                if np.isfinite(angle)
                else np.nan,
                **section_spreads(p, model.flagella_indices),
            }
            if material_turns:
                row["body_material_phase_rad"] = float(body_phase[j])
            if distal_bundle is not None:
                row.update(
                    distal_bundle_geometry(
                        p,
                        model.flagella_indices,
                        body.rear_direction,
                        distal_bundle,
                        body_indices=model.body_indices,
                    )
                )
            for i in range(cfg.flagella.n_flagella):
                row[f"flag{i}_motor_root_lateral_arm_um"] = float(root_arms[i])
                row[f"flag{i}_phase_rad"] = float(phases[j, i])
                row[f"flag{i}_omega_rad_s"] = float(angular_speed[j, i])
                row[f"flag{i}_valid"] = bool(valid[j, i])
                row[f"flag{i}_fit_rms_max_m"] = float(
                    rotation[selection[j]][f"flag{i}_fit_rms_max_m"]
                )
                if i:
                    row[f"flag{i}_minus_flag0_phase_drift_rad"] = float(
                        phases[j, i] - phases[j, 0]
                    )
            rows.append(row)
        all_rows.extend(rows)
        overlap = distal_bundle is not None and distal_bundle.min_overlap_um is not None
        if overlap:
            qualifies = np.array([r["distal_rear_bundle_within_limits"] for r in rows])
            turn_evidence = post_relaxation_turns(
                rotation,
                cfg.flagella.n_flagella,
                times,
                forward_um,
                dt_s=cfg.tau_s * cfg.dt_star,
                allow_reverse=True,
            )
            bundle_assessments[cid] = assess_post_relaxation(
                times, qualifies, turn_evidence
            )
        for lo, hi in observation_windows(float(times[-1]), additional_windows):
            if (lo, hi) in additional_windows and lo < times[0] - 1e-9:
                raise ValueError(
                    f"Window starts before the first archive time {times[0]}"
                )
            window = [r for r in rows if lo - 1e-9 <= r["t_s"] <= hi + 1e-9]
            if not window:
                raise ValueError(f"Window {lo} to {hi} s contains no archived frames")
            first, last = np.interp([lo, hi], times, forward_um)
            item = {
                "condition_id": cid,
                "start_s": lo,
                "end_s": hi,
                "forward_displacement_um": float(last - first),
                "samples": len(window),
                "rotation_valid": all(
                    r[f"flag{i}_valid"]
                    for r in window
                    for i in range(cfg.flagella.n_flagella)
                ),
            }
            if distal_bundle is not None:
                item["distal_geometry_valid_samples"] = sum(
                    r["distal_geometry_valid"] for r in window
                )
                item["distal_joint_pass_samples"] = sum(
                    r["distal_within_limits"] for r in window
                )
                item["distal_joint_pass_fraction_saved"] = item[
                    "distal_joint_pass_samples"
                ] / len(window)
            if overlap:
                item.update(overlap_window_metrics(times, qualifies, window, lo, hi))
            for key in [
                "bundle_radius_mean_um",
                "bundle_rear_angle_deg",
                "helix_pair_angle_mean_deg",
                "helix_pair_angle_max_deg",
                "travel_body_axis_angle_deg",
                "speed_um_s",
                "forward_speed_um_s",
            ]:
                data = np.array([r[key] for r in window])
                item[key + "_median"] = float(np.nanmedian(data))
                item[key + "_p95"] = float(np.nanpercentile(data, 95))
            sp = np.array([r["speed_um_s"] for r in window])
            item["speed_cv"] = float(np.std(sp) / max(np.mean(sp), 1e-30))
            item["forward_sample_fraction"] = float(
                np.mean([r["forward_speed_um_s"] > 0 for r in window])
            )
            root_arms = np.array([r["motor_root_min_lateral_arm_um"] for r in window])
            finite_root_arms = root_arms[np.isfinite(root_arms)]
            item["motor_root_min_lateral_arm_um_min"] = (
                float(finite_root_arms.min()) if finite_root_arms.size else np.nan
            )
            item["motor_root_min_lateral_arm_um_median"] = (
                float(np.median(finite_root_arms)) if finite_root_arms.size else np.nan
            )
            for i in range(cfg.flagella.n_flagella):
                first_phase, last_phase = np.interp([lo, hi], times, phases[:, i])
                omega = np.array([r[f"flag{i}_omega_rad_s"] for r in window])
                item["rotation_valid"] = bool(
                    item["rotation_valid"]
                    and np.isfinite([first_phase, last_phase]).all()
                )
                item[f"flag{i}_net_turns"] = float(
                    (last_phase - first_phase) / (2 * np.pi)
                )
                item[f"flag{i}_omega_mean_rad_s"] = float(np.mean(omega))
                item[f"flag{i}_omega_std_rad_s"] = float(np.std(omega))
                if i:
                    relative = np.array(
                        [r[f"flag{i}_minus_flag0_phase_drift_rad"] for r in window]
                    )
                    item[f"flag{i}_phase_drift_range_rad"] = float(np.ptp(relative))
            if material_turns:
                p0, p1 = np.interp([lo, hi], times, body_phase)
                item["body_net_turns"] = (
                    float((p1 - p0) / (2 * np.pi)) if lo >= times[0] - 1e-9 else np.nan
                )
            for key, accumulated in motion_cumulative.items():
                first_value, last_value = np.interp([lo, hi], times, accumulated)
                item[key] = float(last_value - first_value)
            windows.append(item)
        condition_cycles, cycle_status = completed_rotation_cycles(
            rows, cfg.flagella.n_flagella
        )
        cycles.extend(condition_cycles)
        if material_turns:
            width = None
            if distal_bundle is not None:
                add_cycle_geometry(turn_reports[cid], times, rows)
                width = np.array([r["distal_axis_spread_max_um"] for r in rows])
            for flag in turn_reports[cid].get("flags", []):
                flag["last_six_cycles"] = last_six_cycle_summary(
                    flag.get("cycles", []), times, width
                )
        provenance.append(
            {
                "condition_id": cid,
                "status": "analyzed",
                "config_overrides": record["config_overrides"],
                "state_count": len(times),
                "archive_state_count": archive_state_count,
                "roundoff_samples_coalesced": archive_state_count - len(times),
                "roundoff_time_tolerance_s": cfg.tau_s * cfg.dt_star * 1e-3,
                "rotation_time_match_error_s": offset,
                "rotation_valid_fraction": float(valid.mean()),
                "cycle_report_status": cycle_status,
                "completed_reference_turns": len(condition_cycles),
                "whole_run_net_turns": (
                    (phases[-1] - phases[0]) / (2 * np.pi)
                ).tolist(),
            }
        )
    if not all_rows:
        raise ValueError("No completed QC-pass input")
    write_csv(output_dir / "bundle_rotation_timeseries.csv", all_rows)
    if windows:
        write_csv(output_dir / "bundle_rotation_windows.csv", windows)
    if cycles:
        write_csv(output_dir / "bundle_rotation_cycles.csv", cycles)
    else:
        (output_dir / "bundle_rotation_cycles.csv").unlink(missing_ok=True)
    turn_path = output_dir / "material_turns.json"
    if material_turns:
        turn_path.write_text(json.dumps(turn_reports, indent=2, allow_nan=False) + "\n")
    else:
        turn_path.unlink(missing_ok=True)
    if distal_bundle is not None and distal_bundle.min_overlap_um is not None:
        (output_dir / "bundle_persistence.json").write_text(
            json.dumps(bundle_assessments, indent=2, allow_nan=False) + "\n"
        )
    pair_report = output_dir / "rear_pair_bundle.json"
    if pair_limits is not None:
        pair_report.write_text(
            json.dumps(pair_assessments, indent=2, allow_nan=False) + "\n"
        )
    else:
        pair_report.unlink(missing_ok=True)
    _plot(all_rows, output_dir)
    (output_dir / "manifest.json").write_text(
        json.dumps(
            {
                "analysis": "bundle_rotation",
                "analyzer_source_sha256": hashlib.sha256(
                    Path(__file__).read_bytes()
                ).hexdigest(),
                "run_manifest_sha256": manifest_sha256,
                "qc_summary_sha256": hashlib.sha256(
                    (evaluation_dir / "summary.csv").read_bytes()
                ).hexdigest(),
                "source_run": str(run_dir.resolve()),
                "qc_source": str(evaluation_dir.resolve()),
                "qc_source_manifest_sha256_by_condition": {
                    cid: row.get("source_run_manifest_sha256") or None
                    for cid, row in qc.items()
                },
                "acceptance_gate": False,
                **(
                    {
                        "rear_pair_bundle_file": pair_report.name,
                        "rear_pair_overlap_thresholds_um": list(rear_pair_overlaps_um),
                        "rear_pair_phase_definition": "Saved whole-chain phase only; the archived cadence does not certify internal-step smoothness.",
                        "rear_pair_distal_phase_definition": "Best-fit axial spin of the same distal material beads used for geometry, relative to the body between archived poses. After the whole-chain relaxation clock, each common window ends when both distal traces have reached a full turn in their respective relaxation directions. Archived cadence does not certify internal-step smoothness.",
                        "rear_pair_source_sha256": hashlib.sha256(
                            Path(__file__).with_name("rear_pair_bundle.py").read_bytes()
                        ).hexdigest(),
                    }
                    if pair_limits is not None
                    else {}
                ),
                "forward_displacement_definition": "Center increments projected onto mean endpoint forward axes; cumulative displacement interpolated at window and cycle boundaries.",
                "phase_definition": "integrated internal-step best-fit axial spin relative to body; accumulated phase drift, not fitted absolute initial phase",
                **(
                    {
                        "material_turns_file": turn_path.name,
                        "last_six_cycles_definition": "Three successive pairs of the last six completed positive turns on each flag's post-relaxation clock. Period CV uses the population standard deviation. Block width is the time average of linearly interpolated saved maximum distal widths. Missing or unresolved measurements stay null.",
                        "body_phase_definition": "Labelled rigid fit between saved poses, projected onto the previous forward axis. Body cycles start at common flag relaxation and advance by a signed full turn from the previous boundary.",
                        "body_turns_source_sha256": hashlib.sha256(
                            Path(__file__).with_name("body_turns.py").read_bytes()
                        ).hexdigest(),
                    }
                    if material_turns
                    else {}
                ),
                **(
                    {
                        "distal_bundle_limits": {
                            key: value
                            for key, value in asdict(distal_bundle).items()
                            if value is not None
                        },
                        **(
                            {
                                "bundle_persistence_file": "bundle_persistence.json",
                                "bundle_persistence_source_sha256": hashlib.sha256(
                                    Path(__file__)
                                    .with_name("bundle_persistence.py")
                                    .read_bytes()
                                ).hexdigest(),
                                "bundle_opening_definition": "Longest contiguous interval with both saved poses outside the bundle limits, and the bound obtained by also including transition intervals. Reported over the evaluation window and each resolved complete material turn.",
                                "bundle_persistence_definition": "Shared relaxation ends after two same-direction material turns per flag. Time is supported where both adjacent saved poses meet the posterior overlap and angle limits. Transition intervals are reported separately. Axial displacement is diagnostic.",
                                "shared_pair_distances_definition": "For each pair of fitted axes, Euclidean distances in the proximal and distal endpoint planes of the full common axial interval, before width and rear-plane clipping. Indices follow the recorded flag order.",
                            }
                            if distal_bundle.min_overlap_um is not None
                            else {}
                        ),
                        "distal_geometry_source_sha256": hashlib.sha256(
                            Path(__file__).with_name("distal_bundle.py").read_bytes()
                        ).hexdigest(),
                    }
                    if distal_bundle is not None
                    else {}
                ),
                **(
                    {
                        "motion_split_bead": motion_split_bead,
                        "motion_components_definition": "Axial displacement in micrometers from force/torque-free RPY response to measured shape changes, using midpoint positions and a rigid body fit. The split is the first distal bead in each filament. Per-flag proximal terms are subsets of motion_proximal_um. The unexplained term is observed displacement minus the four reconstructed components.",
                        "motion_components_source_sha256": hashlib.sha256(
                            Path(__file__)
                            .with_name("motion_components.py")
                            .read_bytes()
                        ).hexdigest(),
                    }
                    if motion_split_bead is not None
                    else {}
                ),
                "conditions": provenance,
            },
            indent=2,
        )
        + "\n"
    )


def _plot(rows, output):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ids = list(dict.fromkeys(r["condition_id"] for r in rows))
    figure, axes = plt.subplots(4, len(ids), figsize=(4 * len(ids), 12), squeeze=False)
    for col, cid in enumerate(ids):
        subset = [r for r in rows if r["condition_id"] == cid]
        t = [r["t_s"] for r in subset]
        for ax, key in zip(
            axes[:3, col],
            [
                "bundle_radius_mean_um",
                "helix_pair_angle_mean_deg",
                "bundle_rear_angle_deg",
            ],
        ):
            ax.plot(t, [r[key] for r in subset])
            ax.set_ylabel(key)
            ax.grid(alpha=0.3)
        for key in subset[0]:
            if key.startswith("flag") and key.endswith("_phase_rad"):
                axes[3, col].plot(t, [r[key] / (2 * np.pi) for r in subset], label=key)
        axes[0, col].set_title(cid)
        axes[3, col].set_ylabel("accumulated relative-body turns")
        axes[3, col].legend(fontsize=7)
        axes[3, col].set_xlabel("t [s]")
    figure.tight_layout()
    figure.savefig(output / "bundle_rotation.png", dpi=140)
    plt.close(figure)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--evaluation-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument(
        "--window-s",
        type=float,
        nargs=2,
        metavar=("START", "END"),
        action="append",
        default=[],
        help="Also report this interval in seconds (repeatable).",
    )
    parser.add_argument(
        "--material-turns",
        action="store_true",
        help="Report flag and body turns with axial displacement after all flags finish two positive turns.",
    )
    parser.add_argument(
        "--distal-bundle",
        nargs=4,
        metavar=("START_BEAD", "WIDTH_UM", "PAIR_DEG", "REAR_DEG"),
        help="Measure distal axes and the saved-frame fraction meeting all three limits.",
    )
    parser.add_argument(
        "--distal-bundle-min-overlap-um",
        type=float,
        help="Also measure posterior width-qualified overlap and time coverage after relaxation.",
    )
    parser.add_argument(
        "--rear-pair-min-overlap-um",
        type=float,
        action="append",
        default=[],
        help="Compare each fixed pair at this overlap (repeatable); requires --distal-bundle.",
    )
    parser.add_argument(
        "--motion-split-bead",
        type=int,
        metavar="FIRST_DISTAL_BEAD",
        help="First distal bead (zero-based) for a window displacement breakdown using full RPY resistance.",
    )
    args = parser.parse_args(argv)
    limits = None
    if args.distal_bundle_min_overlap_um is not None and args.distal_bundle is None:
        parser.error("--distal-bundle-min-overlap-um requires --distal-bundle")
    if args.rear_pair_min_overlap_um and args.distal_bundle is None:
        parser.error("--rear-pair-min-overlap-um requires --distal-bundle")
    if any(not np.isfinite(v) or v <= 0 for v in args.rear_pair_min_overlap_um):
        parser.error("Rear pair overlap thresholds must be finite and positive")
    if args.distal_bundle is not None:
        start, width, pair, rear = args.distal_bundle
        try:
            limits = DistalBundleLimits(
                int(start),
                float(width),
                float(pair),
                float(rear),
                args.distal_bundle_min_overlap_um,
            )
        except ValueError as error:
            parser.error(str(error))
    analyze(
        args.run_dir,
        args.evaluation_dir,
        args.output_dir,
        tuple((lo, hi) for lo, hi in args.window_s),
        material_turns=args.material_turns,
        distal_bundle=limits,
        motion_split_bead=args.motion_split_bead,
        rear_pair_overlaps_um=tuple(args.rear_pair_min_overlap_um),
    )


if __name__ == "__main__":
    main()
