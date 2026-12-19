"""Prepare and compare length/count studies from verified simulation archives."""

from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import subprocess
from dataclasses import asdict
from pathlib import Path
from typing import Any

import numpy as np
from scipy.spatial import ConvexHull

from sim_swim.analysis.model_development_evaluation import collect_rows
from sim_swim.analysis.multi_run_campaign import (
    build_campaign_conditions,
    load_yaml,
    normalize_campaign_config,
)
from sim_swim.model.builder import ModelBuilder
from sim_swim.sim.helix_axis import (
    aligned_mean_helix_axis,
    estimate_body_axis,
    estimate_flag_helix_axis,
)
from sim_swim.sim.params import SimulationConfig


def sha256(path: Path) -> str:
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def _json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def _write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _minimum_distance(first: np.ndarray, second: np.ndarray) -> float:
    return float(np.min(np.linalg.norm(first[:, None] - second[None, :], axis=-1)))


def _geometry_row(
    condition: dict[str, Any], cfg: SimulationConfig, model, reference
) -> dict[str, Any]:
    positions = model.positions_m * 1e6
    body = positions[model.body_indices]
    flags = [positions[indices] for indices in model.flagella_indices]
    prefix_errors = []
    lengths = []
    for indices, reference_indices in zip(
        model.flagella_indices, reference.flagella_indices
    ):
        ref = reference.positions_m[reference_indices]
        prefix_errors.append(
            float(
                np.max(np.abs(model.positions_m[indices] - ref[: len(indices)])) * 1e6
            )
        )
        axis = ref[-1] - ref[0]
        axis /= np.linalg.norm(axis)
        lengths.append(
            float(
                np.dot(
                    model.positions_m[indices[-1]] - model.positions_m[indices[0]], axis
                )
                / cfg.b_m
            )
        )
    hull = ConvexHull(body)
    all_flags = np.concatenate(flags)
    inside = np.all(
        all_flags @ hull.equations[:, :3].T + hull.equations[:, 3] < -1e-10, axis=1
    )
    pair_distances = [
        _minimum_distance(a, b) for a, b in itertools.combinations(flags, 2)
    ]
    n_beads = cfg.flagella.n_beads_per_flagellum
    body_axis = estimate_body_axis(positions, model.body_layer_indices).axis
    axes = np.array(
        [
            estimate_flag_helix_axis(positions, ids, i).axis
            for i, ids in enumerate(model.flagella_indices)
        ]
    )
    mean_axis = aligned_mean_helix_axis(axes)
    mean_angle = float(np.rad2deg(np.arccos(np.clip(abs(body_axis @ mean_axis), 0, 1))))
    per_flag_angles = np.rad2deg(np.arccos(np.clip(np.abs(axes @ body_axis), 0, 1)))
    return {
        "condition_id": condition["condition_id"],
        "n_flagella": cfg.flagella.n_flagella,
        "n_beads_per_flagellum": n_beads,
        "total_beads": len(positions),
        "axis_length_target_over_b": (n_beads - 1) * 0.5,
        "axis_length_actual_over_b": float(np.mean(lengths)),
        "axis_lengths_over_b": json.dumps(lengths),
        "initial_body_mean_flagella_pca_angle_deg": mean_angle,
        "initial_body_each_flagella_pca_angle_deg": json.dumps(
            per_flag_angles.tolist()
        ),
        "contour_length_over_b": cfg.flagella.length_over_b,
        "attachment_slots": json.dumps(cfg.flagella.attachment_slots),
        "phase_seed": cfg.seed.phase_seed,
        "initial_phases_rad": json.dumps(model.flagella_initial_phases_rad.tolist()),
        "max_reference_prefix_error_um": max(prefix_errors),
        "min_body_flagellum_bead_distance_um": _minimum_distance(body, all_flags),
        "min_interflagellum_bead_distance_um": min(pair_distances)
        if pair_distances
        else None,
        "beads_inside_body_center_hull": int(np.sum(inside)),
        "dt_s": cfg.dt_s,
        "total_steps": cfg.total_steps,
        "archive_interval_s": cfg.output.archive_interval_s,
        "config_overrides": json.dumps(condition["config_overrides"], sort_keys=True),
    }


def prepare_conditions(
    *,
    reference_config: Path,
    reference_run: Path,
    reference_hashes: Path,
    campaign_config: Path,
    output: Path,
    reference_job_manifest_sha256: str | None = None,
) -> dict[str, Any]:
    """Audit the complete reference campaign, then the selected six archives.

    The reference run retains its own evaluation contract; the comparison
    manifest references the verified source rather than relabeling it.
    """
    reference_raw = load_yaml(reference_config)
    raw = load_yaml(campaign_config)
    qc_rows, provenance = collect_rows(config=reference_raw, run_dirs=[reference_run])
    if len(provenance) != 1:
        raise ValueError("Expected one complete reference campaign")
    reference_commit = provenance[0]["git"]["commit"]
    job_manifest = reference_run / "job_manifest.json"
    job_hash = sha256(job_manifest)
    if (
        reference_job_manifest_sha256 is not None
        and job_hash != reference_job_manifest_sha256
    ):
        raise ValueError(
            "Reference job manifest checksum differs from its prior verification"
        )
    job = _json(job_manifest)
    committed_job = subprocess.check_output(
        ["git", "show", f"{reference_commit}:{job['job_config']}"]
    )
    if hashlib.sha256(committed_job).hexdigest() != job["job_config_sha256"]:
        raise ValueError("Reference job config differs from its recorded fixed commit")
    for source in (reference_config, Path(reference_raw["base_config"])):
        committed = subprocess.check_output(
            ["git", "show", f"{reference_commit}:{source}"]
        )
        if committed != source.read_bytes():
            raise ValueError(
                f"Reference config has changed since {reference_commit}: {source}"
            )
    recorded_hashes = {
        row["condition_id"]: row for row in _json(reference_hashes)["conditions"]
    }
    reference_qc = {row["condition_id"]: row for row in qc_rows}
    reference_conditions = build_campaign_conditions(
        normalize_campaign_config(reference_raw)
    )
    new_conditions = build_campaign_conditions(normalize_campaign_config(raw))
    base = SimulationConfig.from_dict(load_yaml(Path(raw["base_config"])))
    references = {}
    rows = []
    reusable = []
    for condition in reference_conditions:
        condition_id = condition["condition_id"]
        if not condition_id.endswith("__ref25"):
            continue
        cfg = base.with_overrides(condition["config_overrides"])
        model = ModelBuilder(cfg).build()
        references[cfg.flagella.n_flagella] = (cfg, model)
        source = reference_run / "conditions" / condition_id
        archive = source / "state_archive.npz"
        rotation = source / "rotation_diagnostics.csv"
        archive_sha = sha256(archive)
        rotation_sha = sha256(rotation)
        expected = recorded_hashes[condition_id]
        if (
            archive_sha != expected["state_archive_sha256"]
            or rotation_sha != expected["rotation_diagnostics_sha256"]
        ):
            raise ValueError(
                f"Reference archive/rotation hash mismatch: {condition_id}"
            )
        with np.load(archive) as data:
            times = data["t"]
            positions = data["bead_positions_um"]
            if positions.shape != (len(times), len(model.positions_m), 3):
                raise ValueError(f"Unexpected archive dimensions: {condition_id}")
            if not np.isfinite(positions).all() or not np.isclose(
                times[-1], 2.0, atol=1e-9
            ):
                raise ValueError(f"Unexpected reference trajectory: {condition_id}")
            initial_error = float(
                np.max(np.abs(positions[0] - model.positions_m * 1e6))
            )
        if initial_error > 1e-9:
            raise ValueError(
                f"Reference initialization differs: {condition_id}, {initial_error:g} µm"
            )
        row = _geometry_row(condition, cfg, model, model)
        row.update(
            {
                "reuse": True,
                "source_condition_id": condition_id,
                "initial_archive_error_um": initial_error,
            }
        )
        rows.append(row)
        reusable.append(
            {
                "condition_id": condition_id,
                "archive": str(archive.resolve()),
                "archive_sha256": archive_sha,
                "rotation_sha256": rotation_sha,
                "run_summary_sha256": reference_qc[condition_id]["run_summary_sha256"],
                "reference_commit": reference_commit,
                "initial_archive_error_um": initial_error,
            }
        )

    for condition in new_conditions:
        cfg = base.with_overrides(condition["config_overrides"])
        model = ModelBuilder(cfg).build()
        reference_cfg, reference = references[cfg.flagella.n_flagella]
        # The only physical differences are the number of beads and contour length.
        comparable = asdict(cfg)
        old_comparable = asdict(reference_cfg)
        for field in (
            "initial_reference_beads",
            "n_beads_per_flagellum",
            "length_over_b",
        ):
            comparable["flagella"].pop(field)
            old_comparable["flagella"].pop(field)
        # The earlier nf=3 run recorded a prefix QC summary at 0.5 s.
        for config in (comparable, old_comparable):
            config["output"].pop("qc_prefix_steps", None)
        if comparable != old_comparable:
            raise ValueError(
                f"Unexpected effective config differences: {condition['condition_id']}"
            )
        row = _geometry_row(condition, cfg, model, reference)
        if row["max_reference_prefix_error_um"] > 1e-9:
            raise ValueError(
                f"Initial coordinate prefix mismatch: {condition['condition_id']}"
            )
        row.update({"reuse": False, "source_condition_id": None})
        rows.append(row)

    output.mkdir(parents=True, exist_ok=True)
    rows.sort(key=lambda row: (row["n_beads_per_flagellum"], row["n_flagella"]))
    _write_csv(output / "condition_table.csv", rows)
    result = {
        "reference_run_manifest": str((reference_run / "run_manifest.json").resolve()),
        "reference_run_manifest_sha256": sha256(reference_run / "run_manifest.json"),
        "reference_job_manifest_sha256": job_hash,
        "reference_job_config_sha256": job["job_config_sha256"],
        "reference_hashes": str(reference_hashes.resolve()),
        "reference_hashes_sha256": sha256(reference_hashes),
        "reference_commit": reference_commit,
        "campaign_config": str(campaign_config),
        "campaign_config_sha256": sha256(campaign_config),
        "comparison_count": len(rows),
        "new_condition_count": len(new_conditions),
        "reusable_conditions": reusable,
    }
    (output / "reuse_audit.json").write_text(
        json.dumps(result, indent=2) + "\n", encoding="utf-8"
    )
    (output / "run.log").write_text(
        f"Audited {len(rows)} comparison conditions, {len(reusable)} reusable "
        f"reference trajectories, {len(new_conditions)} new conditions.\n"
        f"Reference execution commit: {reference_commit}\n",
        encoding="utf-8",
    )
    (output / "manifest.json").write_text(
        json.dumps(
            {
                "source_commit": reference_commit,
                "sha256": {
                    name: sha256(output / name)
                    for name in ("condition_table.csv", "reuse_audit.json", "run.log")
                },
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    return result


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-config", type=Path, required=True)
    parser.add_argument("--reference-run", type=Path, required=True)
    parser.add_argument("--reference-hashes", type=Path, required=True)
    parser.add_argument("--reference-job-manifest-sha256")
    parser.add_argument("--campaign-config", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    result = prepare_conditions(**vars(args))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
