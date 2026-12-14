"""Summarize archive geometry and rotations over a specified window."""

import argparse
import csv
import hashlib
import importlib.util
import json
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.spatial import ConvexHull

from sim_swim.analysis.multi_run_campaign import load_yaml
from sim_swim.model.builder import ModelBuilder
from sim_swim.sim.helix_axis import estimate_body_axis
from sim_swim.sim.params import SimulationConfig


def load_reviewed_module(directory, name):
    path = directory / f"{name}.py"
    spec = importlib.util.spec_from_file_location(f"sim_swim.analysis.{name}", path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def per_flag_motion(phases):
    increments = np.diff(phases, axis=0)
    resolved = np.all(np.isfinite(increments) & (np.abs(increments) <= 0.25), axis=0)
    return {
        "net_turns": [
            float(values.sum()) if good else None
            for good, values in zip(resolved, increments.T, strict=True)
        ],
        "reverse_turns": [
            float(-values[values < -1e-8].sum()) if good else None
            for good, values in zip(resolved, increments.T, strict=True)
        ],
    }


def body_hull_penetration(times, positions, body_indices, flagella_indices):
    """Diagnose flagellar bead centers inside the body bead-center hull."""
    deepest_um = np.zeros((len(times), len(flagella_indices)))
    for frame, pose in enumerate(positions * 1e6):
        equations = ConvexHull(pose[body_indices]).equations
        for flag, indices in enumerate(flagella_indices):
            bead_points = pose[indices]
            signed = bead_points @ equations[:, :3].T + equations[:, 3]
            deepest_um[frame, flag] = max(0.0, -float(np.min(np.max(signed, axis=1))))
    inside = deepest_um > 1e-9
    rows = []
    for flag, frame_count in enumerate(inside.sum(axis=0)):
        time_index = int(np.argmax(deepest_um[:, flag]))
        rows.append(
            {
                "flag_id": flag,
                "inside_frames": int(frame_count),
                "max_depth_um": float(deepest_um[time_index, flag])
                if frame_count
                else 0.0,
                "max_depth_t_s": float(times[time_index]) if frame_count else None,
            }
        )
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path)
    parser.add_argument("reviewed_methods", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--condition-id", action="append")
    parser.add_argument("--start-s", type=float, default=0.0)
    args = parser.parse_args()

    for name in (
        "bundle_persistence",
        "distal_bundle",
        "rear_pair_bundle",
        "baseline_compare",
    ):
        load_reviewed_module(args.reviewed_methods, name)
    distal = sys.modules["sim_swim.analysis.distal_bundle"]
    motion = sys.modules["sim_swim.analysis.rear_pair_bundle"]
    baseline_compare = sys.modules["sim_swim.analysis.baseline_compare"]
    limits = distal.DistalBundleLimits(3, baseline_compare.WIDTH_UM, 20, 15, 1.25)
    manifest = json.loads((args.campaign / "run_manifest.json").read_text())
    base = SimulationConfig.from_dict(load_yaml(Path(manifest["base_config"])))
    results = []
    for record in manifest["conditions"]:
        cid = record["condition_id"]
        if args.condition_id and cid not in args.condition_id:
            continue
        path = args.campaign / "conditions" / cid
        config = base.with_overrides(record["config_overrides"])
        model = ModelBuilder(config).build()
        flags = range(len(model.flagella_indices))
        with np.load(path / "state_archive.npz", allow_pickle=False) as archive:
            times = archive["t"]
            positions = archive["bead_positions_um"] * 1e-6
        assert np.all(np.diff(times) > 0) and np.isfinite(positions).all(), cid
        distinct = np.r_[np.diff(times) > config.dt_s / 100, True]
        times, positions = times[distinct], positions[distinct]
        window = times >= args.start_s - 1e-9
        times, positions = times[window], positions[window]
        if len(times) < 2 or np.max(np.diff(times)) >= 1.5e-4:
            raise ValueError(f"Insufficient archive coverage in {cid}")
        with (path / "rotation_diagnostics.csv").open() as handle:
            rows = list(csv.DictReader(handle))
        spin_times = np.array([float(row["t_s"]) for row in rows])
        full_phases = np.array(
            [
                [
                    float(row[f"flag{i}_phase_rad"])
                    if row[f"flag{i}_valid"] == "1"
                    else np.nan
                    for i in flags
                ]
                for row in rows
            ]
        )
        selection = baseline_compare.nearest_indexes(spin_times, times)
        assert np.max(np.abs(spin_times[selection] - times)) <= config.dt_s + 1e-9, cid
        whole_turns = full_phases[selection] / (2 * np.pi)
        distal_turns = motion.saved_distal_phase_rad(
            positions, model.body_indices, model.flagella_indices, limits.start_bead
        ) / (2 * np.pi)
        bodies = [
            estimate_body_axis(p, model.body_layer_indices, model.body_indices)
            for p in positions
        ]
        pairs = []
        for first, second in combinations(flags, 2):
            pair = (first, second)
            ids = [model.flagella_indices[i] for i in pair]
            geometry = [
                distal.distal_bundle_geometry(
                    pose,
                    ids,
                    body.rear_direction,
                    limits,
                    body_indices=model.body_indices,
                )
                for pose, body in zip(positions, bodies, strict=True)
            ]
            overlap = np.array(
                [
                    0.0
                    if row["distal_geometry_status"]
                    in {"no shared axial interval", "no shared oriented axis"}
                    else row["distal_rear_bundle_length_um"]
                    for row in geometry
                ]
            )
            eligible = np.isfinite(overlap) & (overlap >= limits.min_overlap_um)
            episodes = list(baseline_compare.intervals(eligible))
            pairs.append(
                {
                    "flags": pair,
                    "resolved_samples": int(np.isfinite(overlap).sum()),
                    "max_rear_shared_um": float(np.nanmax(overlap))
                    if np.isfinite(overlap).any()
                    else None,
                    "max_rear_shared_at_s": float(times[np.nanargmax(overlap)])
                    if np.isfinite(overlap).any()
                    else None,
                    "longest_episode_at_least_1p25um_s": max(
                        (float(times[end] - times[start]) for start, end in episodes),
                        default=0.0,
                    ),
                    "full_chain_shared_rotation": baseline_compare.first_shared_cycle(
                        times, whole_turns[:, pair], eligible
                    ),
                    "distal_shared_rotation": baseline_compare.first_shared_cycle(
                        times, distal_turns[:, pair], eligible
                    ),
                }
            )
        results.append(
            {
                "condition_id": cid,
                "n_flagella": len(flags),
                "samples": len(times),
                "time_start_s": float(times[0]),
                "time_end_s": float(times[-1]),
                "whole_chain_motion": per_flag_motion(whole_turns),
                "distal_motion": per_flag_motion(distal_turns),
                "body_hull_penetration": body_hull_penetration(
                    times, positions, model.body_indices, model.flagella_indices
                ),
                "pairs": pairs,
            }
        )
    evidence = {
        "analysis_window_start_s": args.start_s,
        "geometry": "rearward of the rearmost body bead, distal chain starting at bead index 3, pair RMS width <= 0.286543 um, no orientation angle threshold",
        "reference_overlap_um": limits.min_overlap_um,
        "body_hull": "convex hull of body bead centers, positive interior depth above 1e-9 um",
        "phase_resolution": "saved intervals, 100 us nominal; sub-sample changes unobservable",
        "previous_analysis_module_sha256": {
            name: hashlib.sha256(
                (args.reviewed_methods / name).read_bytes()
            ).hexdigest()
            for name in (
                "bundle_persistence.py",
                "distal_bundle.py",
                "rear_pair_bundle.py",
                "baseline_compare.py",
            )
        },
        "conditions": results,
    }
    args.output.write_text(json.dumps(evidence, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
