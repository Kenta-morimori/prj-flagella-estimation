#!/usr/bin/env python3
"""Run a generic Phase 2 multi-condition campaign."""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import signal
import threading
import uuid
from datetime import datetime
from pathlib import Path
from typing import Any
from zoneinfo import ZoneInfo

import numpy as np

from sim_swim.analysis.flagella_count_behavior import (
    save_state_archive,
    write_trajectory_csv,
)
from sim_swim.analysis.hydrodynamics import save_hydro_archive
from sim_swim.analysis.model_development_qc import (
    MOTOR_QC_LIMIT_KEYS,
    common_qc_failure,
)
from sim_swim.analysis.multi_run_campaign import (
    apply_campaign_cli_overrides,
    build_campaign_conditions,
    campaign_axes_metadata,
    geometry_preflight,
    load_yaml,
    summary_axis_fields,
)
from sim_swim.analysis.sweeps.shape_stability_grid import (
    SUMMARY_FIELDS,
    Condition,
    _axis_center_phase_summary,
    _read_step_rows,
    _summary_row,
)
from sim_swim.core.run_context import init_run
from sim_swim.sim.body_shape_gate import summarize_body_shape_diagnostics_csv
from sim_swim.sim.core import SimulationInterrupted, Simulator
from sim_swim.sim.helix_retention_gate import summarize_single_flagellum_helix_retention
from sim_swim.sim.params import SimulationConfig


def _parse_args(argv: list[str] | None = None) -> tuple[argparse.Namespace, list[str]]:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--campaign-config", type=Path, required=True)
    parser.add_argument("--sample-limit", type=int, default=None)
    parser.add_argument("--progress-interval", type=int, default=None)
    parser.add_argument("--save-state-archive", type=str, default=None)
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    args, passthrough = parser.parse_known_args(argv)
    return args, passthrough


def _parse_bool(value: Any, default: bool) -> bool:
    if value is None:
        return default
    if isinstance(value, bool):
        return value
    text = str(value).strip().lower()
    if text in {"1", "true", "yes", "y", "on"}:
        return True
    if text in {"0", "false", "no", "n", "off"}:
        return False
    raise ValueError(f"Invalid boolean value: {value}")


def _atomic_path(path: Path) -> Path:
    return path.with_name(f".{path.stem}.{uuid.uuid4().hex}.tmp{path.suffix}")


def _atomic_json(path: Path, payload: dict[str, Any]) -> None:
    temporary = _atomic_path(path)
    with temporary.open("w", encoding="utf-8") as handle:
        handle.write(json.dumps(payload, ensure_ascii=False, indent=2) + "\n")
        handle.flush()
        os.fsync(handle.fileno())
    os.replace(temporary, path)


def _atomic_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        return
    temporary = _atomic_path(path)
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with temporary.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
        handle.flush()
        os.fsync(handle.fileno())
    os.replace(temporary, path)


def _atomic_state_artifacts(condition_dir: Path, states: list[Any]) -> None:
    archive = condition_dir / "state_archive.partial.npz"
    trajectory = condition_dir / "trajectory.partial.csv"
    archive_tmp = _atomic_path(archive)
    trajectory_tmp = _atomic_path(trajectory)
    save_state_archive(archive_tmp, states)
    write_trajectory_csv(trajectory_tmp, states)
    os.replace(archive_tmp, archive)
    os.replace(trajectory_tmp, trajectory)


class _StopRequest:
    """Convert SIGTERM/SIGINT into a cooperative simulation-loop stop."""

    def __init__(self) -> None:
        self.reason: str | None = None
        self.installed = threading.current_thread() is threading.main_thread()
        if not self.installed:
            self.previous: dict[int, Any] = {}
            return
        self.previous = {
            signum: signal.getsignal(signum)
            for signum in (signal.SIGTERM, signal.SIGINT)
        }

        def request(signum: int, _frame: Any) -> None:
            if self.reason is None:
                self.reason = f"interrupted by {signal.Signals(signum).name}"

        for signum in self.previous:
            signal.signal(signum, request)

    def requested(self) -> str | None:
        return self.reason

    def restore(self) -> None:
        if not self.installed:
            return
        for signum, handler in self.previous.items():
            signal.signal(signum, handler)


def _condition_row(
    cfg: SimulationConfig,
    condition: dict[str, Any],
    condition_dir: Path,
) -> dict[str, Any]:
    step_path = condition_dir / "step_summary.csv"
    if not step_path.is_file():
        summary = json.loads(
            (condition_dir / "run_summary.json").read_text(encoding="utf-8")
        )
        execution = dict(summary.get("execution", {}) or {})
        gates = dict(summary.get("gates", {}) or {})
        metrics = dict(summary.get("all_step_metrics", {}) or {})
        nonbody = dict(gates.get("shape_nonbody", {}) or {})
        body = dict(gates.get("shape_body", {}) or {})
        result = {
            "condition_id": condition["condition_id"],
            "condition_label": condition["condition_label"],
            "output_policy": "compact",
            "completed": execution.get("status") == "completed",
            "total_steps": execution.get("expected_total_steps"),
            "final_t_s": execution.get("observed_final_t_s"),
            "final_shape_pass_nonbody": nonbody.get("final_pass"),
            "first_fail_t_s": nonbody.get("first_observed_fail_t_s"),
            "first_fail_category_nonbody": nonbody.get("first_failure_category"),
            "body_shape_pass": not bool(body.get("any_fail", False)),
            "body_fail_category": body.get("first_failure_category"),
            "body_first_fail_t_s": body.get("first_observed_fail_t_s"),
        }
        for field in SUMMARY_FIELDS:
            metric = metrics.get(field)
            if isinstance(metric, dict):
                statistic = "min" if field == "body_triangle_area_ratio_min" else "max"
                result.setdefault(field, metric.get(statistic))
        result.update(summary_axis_fields(condition))
        return result
    rows = _read_step_rows(step_path)
    axis_center_summary = _axis_center_phase_summary(
        _read_step_rows(condition_dir / "flag_helix_axis_diagnostics.csv")
    )
    helix_summary = summarize_single_flagellum_helix_retention(
        rows,
        min_steps=min(50, max(len(rows) - 1, 1)),
        min_net_abs_spin_revolutions=0.0,
    )
    if not rows:
        raise RuntimeError(f"No rows found in {condition_dir / 'step_summary.csv'}")
    shape_condition = Condition(
        condition_id=condition["condition_id"],
        mode="generic-multi-run",
        description=condition["condition_label"],
        scales={},
    )
    row = _summary_row(
        cfg,
        shape_condition,
        condition_dir,
        rows[-1],
        rows,
        helix_summary,
        axis_center_summary,
    )
    row.update(
        summarize_body_shape_diagnostics_csv(
            condition_dir / "body_constraint_diagnostics.csv"
        )
    )
    row.update(
        {
            "stiffness_body_scale": cfg.stiffness_scales.body,
            "stiffness_flag_spring_scale": cfg.stiffness_scales.flag_spring,
            "stiffness_proximal_flag_spring_scale": (
                cfg.stiffness_scales.proximal_flag_spring
            ),
            "stiffness_flag_bend_scale": cfg.stiffness_scales.flag_bend,
            "stiffness_flag_torsion_scale": cfg.stiffness_scales.flag_torsion,
        }
    )
    row.update(summary_axis_fields(condition))
    return row


def _manifest_condition_record(
    root: Path,
    condition: dict[str, Any],
    *,
    condition_dir: Path | None = None,
    time_manifest: dict[str, Any] | None = None,
    implementation_manifest: dict[str, Any] | None = None,
    hydrodynamics_enabled: bool = False,
) -> dict[str, Any]:
    output_dir = condition_dir or root / condition["condition_id"]
    record = {
        "condition_id": condition["condition_id"],
        "condition_index": condition["condition_index"],
        "condition_label": condition["condition_label"],
        "output_dir": str(output_dir),
        "run_summary_json": str(output_dir / "run_summary.json"),
        "config_overrides": condition["config_overrides"],
        "axis_values": condition["axis_values"],
        "axis_labels": condition["axis_labels"],
        "axis_ids": condition["axis_ids"],
        "axis_order": condition["axis_order"],
        "grid": {
            "row_axis": condition.get("grid_row_axis"),
            "row_index": condition.get("grid_row_index"),
            "row_label": condition.get("grid_row_label"),
            "col_axis": condition.get("grid_col_axis"),
            "col_index": condition.get("grid_col_index"),
            "col_label": condition.get("grid_col_label"),
        },
    }
    if hydrodynamics_enabled:
        record["hydro_archive_npz"] = str(output_dir / "hydro_archive.npz")
    if time_manifest is not None:
        record["time"] = time_manifest
    if implementation_manifest is not None:
        record.update(implementation_manifest)
    return record


def _summary_fieldnames(rows: list[dict[str, Any]]) -> list[str]:
    base = list(SUMMARY_FIELDS)
    extras: list[str] = []
    seen = set(base)
    for row in rows:
        for key in row:
            if key not in seen:
                extras.append(key)
                seen.add(key)
    return [*base, *extras]


def run_campaign(argv: list[str] | None = None) -> Path:
    args, passthrough = _parse_args(argv)
    raw_campaign = load_yaml(args.campaign_config)
    contract = dict(raw_campaign.get("campaign_contract", {}) or {})
    if contract.get("name") in {
        "2010_torque_linked_dt_stability",
        "2010_torque_linked_fixed_real_time_performance",
        "2010_project_tau_policy_torque_dt_fixed_real_time",
    }:
        if args.sample_limit is not None or passthrough:
            raise ValueError(
                "The torque-linked dt campaign has a fixed condition contract; "
                "sample_limit and CLI overrides are not supported."
            )
        from sim_swim.analysis.torque_dt_stability_campaign import (
            run_torque_linked_campaign,
        )

        return run_torque_linked_campaign(
            args.campaign_config,
            dry_run=args.dry_run,
        )
    campaign = apply_campaign_cli_overrides(raw_campaign, passthrough)
    development = campaign.get("development_evaluation") or {}
    short_screen = development.get("short_screen") or {}
    stop_qc = None
    if development.get("stage") == "short_screen" and _parse_bool(
        short_screen.get("stop_on_common_qc_failure"), default=False
    ):
        stop_qc = development.get("qc") or {}
        for name in MOTOR_QC_LIMIT_KEYS:
            try:
                limit = float(stop_qc[name])
            except (KeyError, TypeError, ValueError):
                limit = float("nan")
            if not math.isfinite(limit):
                raise ValueError(f"development_evaluation.qc.{name} is required")
    conditions = build_campaign_conditions(campaign)
    if args.sample_limit is not None:
        conditions = conditions[: args.sample_limit]

    geometry = geometry_preflight(campaign, conditions)

    if args.dry_run:
        print(
            json.dumps(
                {
                    "status": "geometry_validated",
                    "conditions": [
                        {
                            "condition_id": condition["condition_id"],
                            "geometry_preflight": geometry[condition["condition_id"]],
                        }
                        for condition in conditions
                    ],
                },
                ensure_ascii=False,
                indent=2,
            )
        )
        return Path()

    base_config_path = Path(str(campaign["base_config"]))
    base_cfg = load_yaml(base_config_path)
    base_simulation_cfg = SimulationConfig.from_dict(base_cfg).with_overrides(
        campaign.get("base_overrides", {})
    )
    base_simulation_cfg.validate_execution_supported()

    output_base_dir = Path(
        str(campaign.get("output", {}).get("base_dir") or "outputs/phase2_multi_run")
    )
    output_cfg = dict(campaign.get("output", {}) or {})
    timestamp_subdir = _parse_bool(
        output_cfg.get("timestamp_subdir"),
        default=True,
    )
    overwrite = args.overwrite or bool(output_cfg.get("overwrite", False))
    ctx = init_run(
        base_dir=output_base_dir,
        timestamp_subdir=timestamp_subdir,
        overwrite=overwrite,
        input_info={
            "campaign_config": str(args.campaign_config),
            "overrides": passthrough,
            "sample_limit": args.sample_limit,
        },
        source_config_path=base_config_path,
        model_profile=base_simulation_cfg.model_profile_manifest(),
    )
    logger = ctx.logger
    progress_interval = (
        args.progress_interval
        if args.progress_interval is not None
        else int(campaign.get("output", {}).get("progress_interval", 1000))
    )
    save_state_archive_enabled = _parse_bool(
        args.save_state_archive,
        default=bool(campaign.get("output", {}).get("save_state_archive", True)),
    )
    logger.info("Loaded generic multi-run config: %s", args.campaign_config)
    logger.info("Campaign conditions=%d", len(conditions))

    completion_path = ctx.out.root / "campaign_completion.json"
    completion_path.write_text(
        json.dumps(
            {
                "status": "running",
                "started_at": datetime.now(ZoneInfo("Asia/Tokyo")).isoformat(),
                "expected_condition_count": len(conditions),
            },
            ensure_ascii=False,
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )

    rows: list[dict[str, Any]] = []
    condition_time_manifests: dict[str, dict[str, Any]] = {}
    condition_implementation_manifests: dict[str, dict[str, Any]] = {}
    condition_hydrodynamics_enabled: dict[str, bool] = {}
    total = len(conditions)
    for index, condition in enumerate(conditions, start=1):
        logger.info(
            "[%d/%d] generic_multi_run %s", index, total, condition["condition_id"]
        )
        condition_dir = ctx.out.root / condition["condition_id"]
        condition_dir.mkdir(parents=True, exist_ok=False)
        stop_request: _StopRequest | None = None
        cfg = None
        terminal_checkpoint = None
        common_qc_stop = None
        try:
            cfg = SimulationConfig.from_dict(base_cfg).with_overrides(
                condition["config_overrides"]
            )
            condition_time_manifests[condition["condition_id"]] = cfg.time_manifest()
            condition_hydrodynamics_enabled[condition["condition_id"]] = (
                cfg.hydrodynamics.enabled
            )
            simulator = Simulator(cfg)
            checkpoint_rows: list[dict[str, Any]] = []

            def checkpoint(**payload: Any) -> None:
                nonlocal terminal_checkpoint, common_qc_stop
                diagnostic = dict(payload.get("diagnostic_row") or {})
                body = dict(payload.get("body_row") or {})
                completed_steps = int(payload["completed_steps"])
                if (
                    not checkpoint_rows
                    or checkpoint_rows[-1]["step"] != completed_steps
                ):
                    sample = {
                        "step": completed_steps,
                        "t_star": payload["t_star"],
                        "t_s": payload["t_s"],
                        "checkpoint_status": payload["status"],
                        "wall_time_s": payload["wall_time_s"],
                        "steps_per_s": payload["steps_per_s"],
                        **{
                            f"diagnostic_{key}": value
                            for key, value in diagnostic.items()
                        },
                        **{f"body_{key}": value for key, value in body.items()},
                    }
                    checkpoint_rows.append(sample)
                else:
                    checkpoint_rows[-1]["checkpoint_status"] = payload["status"]
                summary = payload["online_summary"].document(
                    run_dir=condition_dir,
                    completed=False,
                    reason=str(payload["reason"]),
                    time_manifest=cfg.time_manifest(),
                    policy="compact",
                )
                if (
                    stop_qc is not None
                    and stop_request is not None
                    and stop_request.reason is None
                    and payload["status"] == "running"
                    and completed_steps < payload["total_steps"]
                    and (failure := common_qc_failure(summary, qc=stop_qc)) is not None
                ):
                    common_qc_stop = {
                        **failure,
                        "detected_at_step": completed_steps,
                        "detected_at_t_s": payload["t_s"],
                    }
                    stop_request.reason = f"stopped after common QC failure: {failure.get('metric', failure['gate'])}"
                _atomic_json(
                    condition_dir / "progress.json",
                    {
                        "kind": "phase2_checkpoint_progress",
                        "status": payload["status"],
                        "updated_at": datetime.now(ZoneInfo("Asia/Tokyo")).isoformat(),
                        "execution": {
                            "completed_steps": completed_steps,
                            "total_steps": payload["total_steps"],
                            "t_star": payload["t_star"],
                            "t_s": payload["t_s"],
                            "wall_time_s": payload["wall_time_s"],
                            "steps_per_s": payload["steps_per_s"],
                            "reason": payload["reason"],
                        },
                        "online_qc": {
                            "gates": summary["gates"],
                            "all_step_metrics": summary["all_step_metrics"],
                        },
                    },
                )
                _atomic_csv(condition_dir / "diagnostic_samples.csv", checkpoint_rows)
                if save_state_archive_enabled:
                    _atomic_state_artifacts(condition_dir, list(payload["states"]))
                if payload.get("terminal_state") is not None:
                    terminal_path = condition_dir / "terminal_checkpoint.npz"
                    temporary = _atomic_path(terminal_path)
                    np.savez_compressed(temporary, **payload["terminal_state"])
                    os.replace(temporary, terminal_path)
                    terminal_checkpoint = {
                        "last_accepted_step": completed_steps,
                        "last_accepted_t_s": payload["t_s"],
                        "attempted_step": payload.get("attempted_step"),
                        "attempted_t_s": (
                            payload["t_s"] + cfg.dt_s
                            if payload.get("attempted_step") is not None
                            else None
                        ),
                        "last_archive_t_s": payload["states"][-1].t
                        if save_state_archive_enabled
                        else None,
                        "state_file": terminal_path.name,
                        "progress_file": "progress.json",
                        "partial_archive_file": "state_archive.partial.npz"
                        if save_state_archive_enabled
                        else None,
                        "work_at_last_accepted": payload.get("terminal_work"),
                    }
                logger.info(
                    "Checkpoint %s: condition=%s step=%d/%d t_s=%.9g",
                    payload["status"],
                    condition["condition_id"],
                    completed_steps,
                    payload["total_steps"],
                    payload["t_s"],
                )

            compact_checkpoint = cfg.output.policy == "compact"
            if stop_qc is not None and not compact_checkpoint:
                raise ValueError("stop_on_common_qc_failure requires compact output")
            if compact_checkpoint:
                stop_request = _StopRequest()
            states = simulator.run(
                cfg.time.duration_s,
                logger=logger,
                step_summary_dir=condition_dir,
                stop_on_shape_fail=False,
                progress_interval=(
                    min(progress_interval, cfg.output.checkpoint_interval_steps)
                    if compact_checkpoint
                    else progress_interval
                ),
                record_body_diagnostics=True,
                checkpoint_callback=checkpoint if compact_checkpoint else None,
                interrupt_requested=(
                    stop_request.requested if stop_request is not None else None
                ),
            )
            if save_state_archive_enabled:
                save_state_archive(condition_dir / "state_archive.npz", states)
                write_trajectory_csv(condition_dir / "trajectory.csv", states)
            if cfg.hydrodynamics.enabled:
                save_hydro_archive(
                    condition_dir / "hydro_archive.npz",
                    simulator.hydro_samples,
                    bead_is_body=simulator.model.bead_is_body,
                    bead_flagella_id=simulator.model.bead_flag_ids,
                    bead_radius_m=simulator.model.bead_radius_m,
                    viscosity_Pa_s=cfg.fluid.viscosity_Pa_s,
                    provenance={
                        "archive_interval_s": cfg.output.archive_interval_s,
                        "time": cfg.time_manifest(),
                        "hydrodynamics": {"model": "free_space_rpy"},
                    },
                )
            rows.append(_condition_row(cfg, condition, condition_dir))
            condition_implementation_manifests[condition["condition_id"]] = (
                simulator.implementation_manifest()
            )
        except Exception as exc:
            partial = isinstance(exc, SimulationInterrupted)
            failure = {
                "status": "partial" if partial else "failed",
                "condition_id": condition["condition_id"],
                "condition_index": index - 1,
                "error_type": type(exc).__name__,
                "error": str(exc),
                "failed_at": datetime.now(ZoneInfo("Asia/Tokyo")).isoformat(),
                "git_commit": ctx.git.commit,
                "base_config": str(base_config_path),
                "config_overrides": condition["config_overrides"],
                "time": cfg.time_manifest() if cfg is not None else None,
                "checkpoint": terminal_checkpoint,
                "work_error": getattr(exc, "work_evidence", None),
            }
            if partial and common_qc_stop is not None:
                failure["common_qc_stop"] = common_qc_stop
            _atomic_json(condition_dir / "failure_record.json", failure)
            (condition_dir / "stderr.log").write_text(
                f"{type(exc).__name__}: {exc}\n", encoding="utf-8"
            )
            completion_path.write_text(
                json.dumps(
                    {
                        **failure,
                        "completed_condition_count": len(rows),
                        "expected_condition_count": len(conditions),
                        "exit_code": 130 if partial else 1,
                    },
                    ensure_ascii=False,
                    indent=2,
                )
                + "\n",
                encoding="utf-8",
            )
            if partial:
                raise SystemExit(130) from exc
            raise
        finally:
            if stop_request is not None:
                stop_request.restore()

    summary_path = ctx.out.root / "summary.csv"
    fieldnames = _summary_fieldnames(rows)
    with summary_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    manifest = {
        "kind": "generic_multi_run",
        "created_at": datetime.now(ZoneInfo("Asia/Tokyo")).isoformat(),
        "campaign_config": str(args.campaign_config),
        "base_config": str(base_config_path),
        "source_config_path": str(base_config_path),
        "model_profile": base_simulation_cfg.model_profile_manifest(),
        "time": base_simulation_cfg.time_manifest(),
        "summary_csv": str(summary_path),
        "git": {
            "commit": ctx.git.commit,
            "commit_short": ctx.git.commit_short,
            "branch": ctx.git.branch,
            "is_clean": ctx.git.is_clean,
        },
        "output_root": str(ctx.out.root),
        "save_state_archive": save_state_archive_enabled,
        "hydrodynamics_enabled": base_simulation_cfg.hydrodynamics.enabled,
        "development_evaluation": dict(
            campaign.get("development_evaluation", {}) or {}
        ),
        "replay": dict(campaign.get("replay", {}) or {}),
        "plot": dict(campaign.get("plot", {}) or {}),
        "axes": campaign_axes_metadata(campaign),
        "condition_order": [condition["condition_id"] for condition in conditions],
        "conditions": [
            _manifest_condition_record(
                ctx.out.root,
                condition,
                time_manifest=condition_time_manifests.get(condition["condition_id"]),
                implementation_manifest=condition_implementation_manifests.get(
                    condition["condition_id"]
                ),
                hydrodynamics_enabled=condition_hydrodynamics_enabled.get(
                    condition["condition_id"], False
                ),
            )
            for condition in conditions
        ],
    }
    manifest.update(base_simulation_cfg.implementation_manifest())
    run_manifest_path = ctx.out.root / "run_manifest.json"
    run_manifest_path.write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )

    manifest_path = ctx.out.root / "manifest.json"
    if manifest_path.is_file():
        existing = json.loads(manifest_path.read_text(encoding="utf-8"))
        existing["input"]["campaign"] = {
            "base_config": str(base_config_path),
            "development_evaluation": manifest["development_evaluation"],
            "replay": manifest["replay"],
            "plot": manifest["plot"],
        }
        existing.update(base_simulation_cfg.implementation_manifest())
        existing["time"] = base_simulation_cfg.time_manifest()
        existing["outputs"]["summary_csv"] = str(summary_path)
        existing["outputs"]["run_manifest_json"] = str(run_manifest_path)
        manifest_path.write_text(
            json.dumps(existing, ensure_ascii=False, indent=2),
            encoding="utf-8",
        )
    logger.info("Wrote summary: %s", summary_path)
    logger.info("Wrote run manifest: %s", run_manifest_path)
    completion_path.write_text(
        json.dumps(
            {
                "status": "completed",
                "completed_at": datetime.now(ZoneInfo("Asia/Tokyo")).isoformat(),
                "expected_condition_count": len(conditions),
                "completed_condition_count": len(rows),
                "exit_code": 0,
                "summary_csv": str(summary_path),
                "run_manifest_json": str(run_manifest_path),
            },
            ensure_ascii=False,
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    print(summary_path)
    return summary_path


def main(argv: list[str] | None = None) -> None:
    run_campaign(argv)


if __name__ == "__main__":
    main()
