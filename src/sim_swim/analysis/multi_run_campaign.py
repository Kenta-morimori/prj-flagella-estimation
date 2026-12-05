"""Helpers for generic Phase 2 multi-run campaigns."""

from __future__ import annotations

import itertools
import re
from pathlib import Path
from typing import Any

import numpy as np
import yaml

from sim_swim.analysis.flagella_count_behavior import normalize_base_overrides
from sim_swim.dynamics.forces import compute_hook_forces
from sim_swim.model.builder import ModelBuilder
from sim_swim.sim.debug_summary import (
    _bundle_metrics,
    _flag_helix_bundle_radius_stats_um,
    _triplet_angles_rad,
)
from sim_swim.sim.helix_axis import (
    angle_deg_between,
    estimate_body_axis,
    estimate_flag_helix_axis,
    helix_axis_alignment_metrics,
)
from sim_swim.sim.params import SimulationConfig

CAMPAIGN_OVERRIDE_ROOTS = {
    "development_evaluation",
    "metadata",
    "base_config",
    "base_overrides",
    "sweep",
    "replay",
    "plot",
    "dataset",
    "output",
}

SIMULATION_OVERRIDE_ROOTS = {
    "scale",
    "body",
    "flagella",
    "fluid",
    "motor",
    "potentials",
    "hook",
    "body_equiv_load",
    "run_tumble",
    "time",
    "output_sampling",
    "brownian",
    "render",
    "hydrodynamics",
    "seed",
    "stiffness_scales",
}


def load_yaml(path: Path) -> dict[str, Any]:
    data = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    if not isinstance(data, dict):
        raise ValueError(f"Campaign config must be a mapping: {path}")
    return data


def _merge_nested(dst: dict[str, Any], src: dict[str, Any]) -> dict[str, Any]:
    merged = dict(dst)
    for key, value in src.items():
        if isinstance(value, dict) and isinstance(merged.get(key), dict):
            merged[key] = _merge_nested(merged[key], value)
        else:
            merged[key] = value
    return merged


def _coerce_cli_value(raw: str) -> Any:
    text = raw.strip()
    if text == "":
        return ""
    loaded = yaml.safe_load(text)
    if isinstance(loaded, str):
        lowered = loaded.lower()
        if lowered in {"true", "false"}:
            return lowered == "true"
        try:
            if any(ch in loaded for ch in (".", "e", "E")):
                return float(loaded)
            return int(loaded)
        except ValueError:
            return loaded
    return loaded


def _override_item_to_nested(raw: str) -> dict[str, Any]:
    if "=" not in raw:
        raise ValueError(f"Invalid override; expected KEY=VALUE: {raw}")
    key, value = raw.split("=", 1)
    node: dict[str, Any] = {}
    cursor = node
    parts = key.strip().split(".")
    if not all(parts):
        raise ValueError(f"Invalid override path: {raw}")
    for part in parts[:-1]:
        child: dict[str, Any] = {}
        cursor[part] = child
        cursor = child
    cursor[parts[-1]] = _coerce_cli_value(value)
    return node


def _normalize_axis(axis_name: str, raw_axis: dict[str, Any]) -> dict[str, Any]:
    key = str(raw_axis.get("key") or "").strip()
    raw_keys = raw_axis.get("keys")
    if key and raw_keys is not None:
        raise ValueError(f"sweep.axes.{axis_name} must use either key or keys")
    linked_keys: dict[str, str] | None = None
    if not key:
        if not isinstance(raw_keys, dict) or not raw_keys:
            raise ValueError(f"sweep.axes.{axis_name}.key or keys is required")
        linked_keys = {str(name): str(path).strip() for name, path in raw_keys.items()}
        if any(not name.strip() or not path for name, path in linked_keys.items()):
            raise ValueError(f"sweep.axes.{axis_name}.keys must map names to paths")
    values = list(raw_axis.get("values") or [])
    if not values:
        raise ValueError(f"sweep.axes.{axis_name}.values must be non-empty")

    labels = list(raw_axis.get("labels") or [])
    if labels and len(labels) != len(values):
        raise ValueError(
            f"sweep.axes.{axis_name}.labels must match values length: "
            f"{len(labels)} != {len(values)}"
        )
    ids = list(raw_axis.get("ids") or [])
    if ids and len(ids) != len(values):
        raise ValueError(
            f"sweep.axes.{axis_name}.ids must match values length: "
            f"{len(ids)} != {len(values)}"
        )

    short_name = str(raw_axis.get("short_name") or axis_name).strip() or axis_name
    if linked_keys is None:
        normalized_values = [_coerce_cli_value(str(value)) for value in values]
    else:
        normalized_values = []
        expected = set(linked_keys)
        for value in values:
            if not isinstance(value, dict) or set(value) != expected:
                raise ValueError(
                    f"sweep.axes.{axis_name}.values must map exactly: "
                    + ", ".join(sorted(expected))
                )
            normalized_values.append(
                {
                    name: (
                        [_coerce_cli_value(str(slot)) for slot in item]
                        if isinstance(item, list)
                        else _coerce_cli_value(str(item))
                    )
                    for name, item in value.items()
                }
            )
    normalized_labels = [
        str(label)
        for label in (
            labels or [format_axis_value(value) for value in normalized_values]
        )
    ]
    raw_ids = ids or [
        f"{short_name}_{format_axis_value(value)}" for value in normalized_values
    ]
    normalized_ids = (
        [str(item).strip() for item in raw_ids]
        if linked_keys is not None
        else [sanitize_token(str(item)) for item in raw_ids]
    )
    if any(not value for value in normalized_ids):
        raise ValueError(f"sweep.axes.{axis_name}.ids must be non-empty")
    if len(set(normalized_ids)) != len(normalized_ids):
        raise ValueError(f"sweep.axes.{axis_name}.ids must be unique")

    result = {
        "name": axis_name,
        "short_name": short_name,
        "values": normalized_values,
        "labels": normalized_labels,
        "ids": normalized_ids,
    }
    if linked_keys is None:
        result["key"] = key
    else:
        result["keys"] = linked_keys
    return result


def normalize_campaign_config(raw_config: dict[str, Any]) -> dict[str, Any]:
    config = dict(raw_config)
    config["base_overrides"] = normalize_base_overrides(
        config.get("base_overrides", {}) or {}
    )
    sweep = dict(config.get("sweep", {}) or {})
    include_condition_ids = [
        str(condition_id) for condition_id in (sweep.get("include_condition_ids") or [])
    ]
    if len(set(include_condition_ids)) != len(include_condition_ids):
        raise ValueError("sweep.include_condition_ids must be unique")
    sweep["include_condition_ids"] = include_condition_ids
    raw_axes = dict(sweep.get("axes", {}) or {})
    if not raw_axes:
        raise ValueError("sweep.axes is required")
    axes = [_normalize_axis(name, dict(axis)) for name, axis in raw_axes.items()]
    sweep["axes"] = axes
    config["sweep"] = sweep
    config["replay"] = dict(config.get("replay", {}) or {})
    config["plot"] = dict(config.get("plot", {}) or {})
    config["dataset"] = dict(config.get("dataset", {}) or {})
    config["output"] = dict(config.get("output", {}) or {})
    config["metadata"] = dict(config.get("metadata", {}) or {})
    return config


def apply_campaign_cli_overrides(
    campaign_config: dict[str, Any],
    cli_overrides: list[str] | None,
) -> dict[str, Any]:
    if not cli_overrides:
        return normalize_campaign_config(campaign_config)

    campaign_nested: dict[str, Any] = {}
    simulation_nested: dict[str, Any] = {}
    for raw in cli_overrides:
        if "=" not in raw:
            raise ValueError(f"Invalid override; expected KEY=VALUE: {raw}")
        key = raw.split("=", 1)[0].strip()
        root = key.split(".", 1)[0]
        if root in CAMPAIGN_OVERRIDE_ROOTS:
            campaign_nested = _merge_nested(
                campaign_nested, _override_item_to_nested(raw)
            )
        elif root in SIMULATION_OVERRIDE_ROOTS:
            simulation_nested = _merge_nested(
                simulation_nested, _override_item_to_nested(raw)
            )
        else:
            raise ValueError(f"Unknown campaign override root: {root}")

    effective = _merge_nested(dict(campaign_config), campaign_nested)
    effective["base_overrides"] = normalize_base_overrides(
        effective.get("base_overrides", {}) or {}
    )
    if simulation_nested:
        effective["base_overrides"] = _merge_nested(
            effective["base_overrides"], simulation_nested
        )
        # A launcher qualification may intentionally use the legacy
        # time.duration_s override.  Do not retain an incompatible canonical
        # duration from the campaign at the same time.
        time_override = dict(simulation_nested.get("time", {}) or {})
        if "duration_s" in time_override:
            effective["base_overrides"].setdefault("time", {}).pop("duration", None)
    return normalize_campaign_config(effective)


def dotted_override(key: str, value: Any) -> dict[str, Any]:
    node: dict[str, Any] = {}
    cursor = node
    parts = key.split(".")
    for part in parts[:-1]:
        child: dict[str, Any] = {}
        cursor[part] = child
        cursor = child
    cursor[parts[-1]] = value
    return node


def format_axis_value(value: Any) -> str:
    if isinstance(value, bool):
        return "true" if value else "false"
    if value is None:
        return "null"
    if isinstance(value, float):
        return f"{value:.6g}"
    return str(value)


def sanitize_token(raw: str) -> str:
    token = raw.strip().replace(".", "p")
    token = re.sub(r"[^A-Za-z0-9_-]+", "_", token)
    token = re.sub(r"_+", "_", token).strip("_")
    return token or "value"


def axis_value_lookup(axis: dict[str, Any]) -> dict[str, tuple[Any, str, str, int]]:
    return {
        axis["ids"][index]: (
            axis["values"][index],
            axis["labels"][index],
            axis["ids"][index],
            index,
        )
        for index in range(len(axis["values"]))
    }


def build_campaign_conditions(config: dict[str, Any]) -> list[dict[str, Any]]:
    axes = list(config["sweep"]["axes"])
    layout = dict(config.get("replay", {}) or {})
    row_axis_name = str(layout.get("row_axis") or "").strip() or None
    col_axis_name = str(layout.get("col_axis") or "").strip() or None
    axis_by_name = {axis["name"]: axis for axis in axes}
    if row_axis_name and row_axis_name not in axis_by_name:
        raise ValueError(f"Unknown render.row_axis: {row_axis_name}")
    if col_axis_name and col_axis_name not in axis_by_name:
        raise ValueError(f"Unknown render.col_axis: {col_axis_name}")

    value_maps = {axis["name"]: axis_value_lookup(axis) for axis in axes}
    # Flagella count is the stable leading identifier for every future dataset
    # that varies it; other axes preserve the campaign's declared order.
    id_axes = sorted(
        axes,
        key=lambda axis: (0 if axis["name"] == "n_flagella" else 1, axes.index(axis)),
    )
    choices = [list(value_maps[axis["name"]].values()) for axis in axes]

    conditions: list[dict[str, Any]] = []
    for condition_index, combo in enumerate(itertools.product(*choices)):
        nested_override: dict[str, Any] = {}
        axis_values: dict[str, Any] = {}
        axis_labels: dict[str, str] = {}
        axis_ids: dict[str, str] = {}
        axis_order: dict[str, int] = {}
        label_parts: list[str] = []
        id_by_axis: dict[str, str] = {}
        for axis, (value, label, value_id, order_index) in zip(axes, combo):
            if "key" in axis:
                nested_override = _merge_nested(
                    nested_override, dotted_override(axis["key"], value)
                )
                axis_values[axis["name"]] = value
            else:
                for value_name, override_key in axis["keys"].items():
                    nested_override = _merge_nested(
                        nested_override,
                        dotted_override(override_key, value[value_name]),
                    )
                    axis_values[value_name] = value[value_name]
                    axis_labels[value_name] = format_axis_value(value[value_name])
                    axis_ids[value_name] = sanitize_token(
                        f"{value_name}_{format_axis_value(value[value_name])}"
                    )
                    axis_order[value_name] = order_index
                axis_values[axis["name"]] = value_id
            axis_labels[axis["name"]] = label
            axis_ids[axis["name"]] = value_id
            axis_order[axis["name"]] = order_index
            label_parts.append(f"{axis['short_name']}={label}")
            id_by_axis[axis["name"]] = value_id
        condition = {
            "condition_index": condition_index,
            "condition_id": "__".join(id_by_axis[axis["name"]] for axis in id_axes),
            "condition_label": ", ".join(label_parts),
            "axis_values": axis_values,
            "axis_labels": axis_labels,
            "axis_ids": axis_ids,
            "axis_order": axis_order,
            "config_overrides": _merge_nested(
                config.get("base_overrides", {}) or {}, nested_override
            ),
        }
        if row_axis_name:
            condition["grid_row_axis"] = row_axis_name
            condition["grid_row_index"] = axis_order[row_axis_name]
            condition["grid_row_label"] = axis_labels[row_axis_name]
        if col_axis_name:
            condition["grid_col_axis"] = col_axis_name
            condition["grid_col_index"] = axis_order[col_axis_name]
            condition["grid_col_label"] = axis_labels[col_axis_name]
        conditions.append(condition)
    include_condition_ids = list(config["sweep"].get("include_condition_ids") or [])
    if include_condition_ids:
        condition_by_id = {
            condition["condition_id"]: condition for condition in conditions
        }
        missing = [
            condition_id
            for condition_id in include_condition_ids
            if condition_id not in condition_by_id
        ]
        if missing:
            raise ValueError(
                "sweep.include_condition_ids contains unknown condition IDs: "
                + ", ".join(missing)
            )
        conditions = [
            condition_by_id[condition_id] for condition_id in include_condition_ids
        ]
    return conditions


def geometry_preflight(
    campaign: dict[str, Any],
    conditions: list[dict[str, Any]],
) -> dict[str, dict[str, Any]]:
    """Build every selected geometry without integrating any simulation steps.

    This is intentionally shared by direct generic campaigns and parallel-job
    planning so invalid simulation settings and attachment topologies fail
    before any output root or worker is created.
    """
    base_config_path = Path(str(campaign["base_config"]))
    base_cfg = load_yaml(base_config_path)
    records: dict[str, dict[str, Any]] = {}
    geometry_contract = campaign.get("development_evaluation", {}).get("geometry", {})
    require_clearance = geometry_contract.get(
        "require_initial_segment_clearance", False
    )
    if not isinstance(require_clearance, bool):
        raise ValueError("require_initial_segment_clearance must be boolean")
    for condition in conditions:
        condition_id = str(condition["condition_id"])
        try:
            cfg = SimulationConfig.from_dict(base_cfg).with_overrides(
                condition["config_overrides"]
            )
            cfg.validate_execution_supported()
            cfg.validate_time_scaling()
            model = ModelBuilder(cfg).build()
            from sim_swim.model.segment_contacts import (
                segment_clearance_metrics,
                select_repulsion_segment_pairs,
            )

            body_mask = np.all(model.bead_is_body[model.spring_pairs], axis=1)
            active_pairs, pair_counts = select_repulsion_segment_pairs(
                model.segment_pair_indices,
                body_mask,
                cfg.potentials.spring_spring_repulsion.body_flagella_enabled,
                cfg.potentials.spring_spring_repulsion.flagella_flagella_enabled,
            )
            contact = segment_clearance_metrics(
                model.positions_m,
                model.spring_pairs,
                active_pairs,
                body_mask,
                2 * model.bead_radius_m,
            )
            contact["enforced"] = (
                require_clearance
                or cfg.flagella.initial_bundle_mode == "compact_clearance_rear"
            )
            contact["pair_counts"] = pair_counts
            if contact["enforced"] and contact["status"] != "PASS":
                raise ValueError(f"Initial active segment overlap: {contact}")
            initial_hook_qc: dict[str, Any] = {"initial_segment_clearance": contact}
            if (
                cfg.flagella.initial_hook_force_neutral
                or cfg.flagella.initial_bundle_mode
                in {"phase_aligned_rear", "axis_transition_rear"}
            ) and model.hook_triplets.size:
                if (
                    cfg.flagella.initial_helix_axis_from_rear_deg == 0.0
                    and cfg.flagella.initial_bundle_mode
                    not in {"phase_aligned_rear", "axis_transition_rear"}
                ):
                    rear = estimate_body_axis(
                        model.positions_m,
                        model.body_layer_indices,
                        model.body_indices,
                    ).rear_direction
                    rear_angles = []
                    for flag_id, indices in enumerate(model.flagella_indices):
                        helix_axis = estimate_flag_helix_axis(
                            model.positions_m, indices, flag_id
                        )
                        if helix_axis.degenerate:
                            raise ValueError(
                                "Initial flagellum helix axis is degenerate"
                            )
                        rear_angles.append(angle_deg_between(helix_axis.axis, rear))
                    rear_error_deg = float(np.max(rear_angles))
                    if not np.isfinite(rear_error_deg) or rear_error_deg > 1e-6:
                        raise ValueError(
                            "Initial flagella are not rearward aligned: "
                            f"max_angle_deg={rear_error_deg}"
                        )
                    initial_hook_qc["initial_helix_rear_angle_max_deg"] = rear_error_deg
                triplets = model.hook_triplets
                angles_deg = np.degrees(
                    _triplet_angles_rad(model.positions_m, triplets)
                )
                angle_error_deg = float(np.max(np.abs(angles_deg - 90.0)))
                hook_lengths_m = np.linalg.norm(
                    model.positions_m[triplets[:, 1]]
                    - model.positions_m[triplets[:, 0]],
                    axis=1,
                )
                length_error_m = float(
                    np.max(np.abs(hook_lengths_m - cfg.hook.length_over_b * cfg.b_m))
                )
                hook_force_norm_N = float(
                    np.linalg.norm(
                        compute_hook_forces(
                            model.positions_m,
                            triplets,
                            cfg.hook.kb_over_T * abs(cfg.motor.torque_Nm),
                            cfg.hook.threshold_deg,
                        )
                    )
                )
                body = model.positions_m[model.body_indices]
                flags = [model.positions_m[idx] for idx in model.flagella_indices]
                bead_distances_m = [
                    float(
                        np.min(
                            np.linalg.norm(
                                flag[:, None, :]
                                - np.delete(body, int(attach_idx), axis=0)[None, :, :],
                                axis=-1,
                            )
                        )
                    )
                    for flag, attach_idx in zip(
                        flags, model.flagella_attach_body_indices
                    )
                ]
                bead_distances_m.extend(
                    float(
                        np.min(
                            np.linalg.norm(
                                flags[i][:, None, :] - flags[j][None, :, :],
                                axis=-1,
                            )
                        )
                    )
                    for i in range(len(flags))
                    for j in range(i + 1, len(flags))
                )
                min_bead_distance_m = min(bead_distances_m)
                min_attachment_bead_distance_m = min(
                    float(np.min(np.linalg.norm(flag - body[int(attach_idx)], axis=1)))
                    for flag, attach_idx in zip(
                        flags, model.flagella_attach_body_indices
                    )
                )
                body_center = np.mean(body, axis=0)
                min_outward_projection_m = min(
                    float(
                        np.dot(
                            flag[0] - body[int(attach_idx)],
                            body[int(attach_idx)] - body_center,
                        )
                    )
                    for flag, attach_idx in zip(
                        flags, model.flagella_attach_body_indices
                    )
                )
                body_axis = np.mean(
                    model.positions_m[model.body_layer_indices[-1]], axis=0
                ) - np.mean(model.positions_m[model.body_layer_indices[0]], axis=0)
                body_axis /= np.linalg.norm(body_axis)
                hook_vectors = (
                    model.positions_m[triplets[:, 1]]
                    - model.positions_m[triplets[:, 0]]
                )
                hook_from_outward_deg = [
                    angle_deg_between(
                        hook_vector,
                        model.positions_m[int(attach_idx)] - body_center,
                    )
                    for hook_vector, attach_idx in zip(
                        hook_vectors, model.flagella_attach_body_indices
                    )
                ]
                axis_error_deg = float(
                    np.max(
                        np.degrees(
                            np.arcsin(
                                np.clip(
                                    np.abs(hook_vectors @ body_axis)
                                    / np.linalg.norm(hook_vectors, axis=1),
                                    0.0,
                                    1.0,
                                )
                            )
                        )
                    )
                )
                if (
                    not np.isfinite(
                        [
                            angle_error_deg,
                            length_error_m,
                            hook_force_norm_N,
                            min_bead_distance_m,
                            min_attachment_bead_distance_m,
                            min_outward_projection_m,
                            axis_error_deg,
                        ]
                    ).all()
                    or (
                        cfg.flagella.initial_bundle_mode == "none"
                        and angle_error_deg > 1e-6
                    )
                    or length_error_m > 1e-15
                    or (
                        cfg.flagella.initial_bundle_mode == "none"
                        and hook_force_norm_N > 1e-18
                    )
                    or min_bead_distance_m < 2.0 * model.bead_radius_m - 1e-15
                    or (
                        cfg.flagella.initial_hook_body_axis_perpendicular
                        and min_attachment_bead_distance_m
                        < 2.0 * model.bead_radius_m - 1e-15
                    )
                    or (
                        cfg.flagella.initial_bundle_mode == "none"
                        and min_outward_projection_m <= 0.0
                    )
                    or (
                        cfg.flagella.initial_bundle_mode
                        in {
                            "compact_rear",
                            "compact_clearance_rear",
                            "phase_aligned_rear",
                        }
                        and min_outward_projection_m < -1e-20
                    )
                    or (
                        cfg.flagella.initial_hook_body_axis_perpendicular
                        and cfg.flagella.initial_bundle_mode == "none"
                        and axis_error_deg > 1e-6
                    )
                ):
                    raise ValueError(
                        "initial hook force neutralization failed: "
                        f"angle_error_deg={angle_error_deg}, "
                        f"length_error_m={length_error_m}, "
                        f"force_norm_N={hook_force_norm_N}"
                    )
                initial_hook_qc.update(
                    {
                        "initial_hook_angle_max_abs_error_deg": angle_error_deg,
                        "initial_hook_len_max_abs_error_m": length_error_m,
                        "initial_hook_force_norm_N": hook_force_norm_N,
                        "initial_min_nonattached_bead_distance_m": min_bead_distance_m,
                        "initial_min_attachment_bead_distance_m": min_attachment_bead_distance_m,
                        "initial_min_outward_projection_m2": min_outward_projection_m,
                        "initial_hook_body_axis_error_deg": axis_error_deg,
                        "initial_hook_from_outward_deg": hook_from_outward_deg,
                    }
                )
        except Exception as exc:
            raise ValueError(
                f"geometry preflight failed for {condition_id}: {exc}"
            ) from exc
        bead_to_location = {
            int(bead_index): {"layer": layer_index, "slot": slot_index}
            for layer_index, layer in enumerate(model.body_layer_indices)
            for slot_index, bead_index in enumerate(
                layer.astype(int, copy=False).tolist()
            )
        }
        attachment = []
        for flag_id, bead_index in enumerate(
            model.flagella_attach_body_indices.astype(int, copy=False).tolist()
        ):
            location = bead_to_location[int(bead_index)]
            attachment.append(
                {
                    "flag_id": flag_id,
                    "body_bead_index": int(bead_index),
                    **location,
                }
            )
        initial_bundle_metrics: dict[str, float] = {}
        if model.initial_geometry_metadata or cfg.flagella.initial_bundle_mode in {
            "compact_rear",
            "compact_clearance_rear",
        }:
            from sim_swim.model.initial_bundle import initial_bundle_force_metrics

            initial_hook_qc.update(initial_bundle_force_metrics(cfg, model))
        if model.flagella_indices:
            body_geometry = estimate_body_axis(
                model.positions_m, model.body_layer_indices, model.body_indices
            )
            helix_axes = [
                estimate_flag_helix_axis(model.positions_m, ids, flag_id).axis
                for flag_id, ids in enumerate(model.flagella_indices)
            ]
            alignment = helix_axis_alignment_metrics(helix_axes)
            bundle = _bundle_metrics(
                model.positions_m,
                model,
                cfg,
                body_geometry.axis,
                body_geometry.rear_direction,
            )
            bundle_radius_um, _ = _flag_helix_bundle_radius_stats_um(
                model.positions_m, model.flagella_indices
            )
            initial_bundle_metrics = {
                "initial_bundle_radius_mean_um": bundle_radius_um,
                "initial_bundle_rear_angle_deg": bundle[
                    "bundle_axis_vs_rear_angle_deg"
                ],
                "initial_helix_pair_angle_mean_deg": alignment.pair_angle_deg_mean,
            }
        records[condition_id] = {
            "placement_mode": str(cfg.flagella.placement_mode),
            "initial_bundle_mode": str(cfg.flagella.initial_bundle_mode),
            "initial_phase_offsets_deg": (
                list(cfg.flagella.initial_phase_offsets_deg)
                if cfg.flagella.initial_phase_offsets_deg is not None
                else None
            ),
            "initial_hook_force_neutral": bool(cfg.flagella.initial_hook_force_neutral),
            "initial_hook_body_axis_perpendicular": bool(
                cfg.flagella.initial_hook_body_axis_perpendicular
            ),
            "attachment_slots": (
                list(cfg.flagella.attachment_slots)
                if cfg.flagella.attachment_slots is not None
                else None
            ),
            "attach_seed": cfg.seed.attach_seed,
            "phase_seed": cfg.seed.phase_seed,
            "n_flagella": int(cfg.flagella.n_flagella),
            "attachments": attachment,
            **initial_bundle_metrics,
            **initial_hook_qc,
            "initial_geometry_state": model.initial_geometry_metadata,
        }
    return records


def campaign_axes_metadata(config: dict[str, Any]) -> list[dict[str, Any]]:
    return [
        {
            "name": axis["name"],
            **({"key": axis["key"]} if "key" in axis else {"keys": axis["keys"]}),
            "short_name": axis["short_name"],
            "labels": list(axis["labels"]),
            "ids": list(axis["ids"]),
            "values": list(axis["values"]),
        }
        for axis in config["sweep"]["axes"]
    ]


def summary_axis_fields(condition: dict[str, Any]) -> dict[str, Any]:
    row = {
        "condition_index": condition["condition_index"],
        "condition_label": condition["condition_label"],
    }
    for axis_name, value in condition["axis_values"].items():
        row[f"axis_{axis_name}_value"] = value
        row[f"axis_{axis_name}_label"] = condition["axis_labels"][axis_name]
        row[f"axis_{axis_name}_id"] = condition["axis_ids"][axis_name]
        row[f"axis_{axis_name}_index"] = condition["axis_order"][axis_name]
    for field in (
        "grid_row_axis",
        "grid_row_index",
        "grid_row_label",
        "grid_col_axis",
        "grid_col_index",
        "grid_col_label",
    ):
        if field in condition:
            row[field] = condition[field]
    return row
