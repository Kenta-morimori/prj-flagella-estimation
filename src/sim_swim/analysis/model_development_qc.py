"""Common physical QC for live checkpoints and completed development screens."""

from __future__ import annotations

import math
from typing import Any

from sim_swim.sim.debug_summary import (
    NONBODY_FLAG_BEND_ERR_MAX_DEG_LIMIT,
    NONBODY_FLAG_BOND_REL_ERR_MAX_LIMIT,
    NONBODY_FLAG_TORSION_ERR_MAX_DEG_LIMIT,
    NONBODY_HOOK_REL_ERR_MAX_LIMIT,
)

MOTOR_QC_LIMIT_KEYS = (
    "max_motor_force_balance_residual_ratio",
    "max_motor_torque_balance_residual_ratio",
)


def metric_maximum(summary: dict[str, Any], name: str) -> float:
    try:
        return float(dict(summary.get("all_step_metrics", {}) or {})[name]["max"])
    except (KeyError, TypeError, ValueError):
        return float("nan")


def gate_failed(summary: dict[str, Any], name: str) -> bool:
    return bool(
        dict(summary.get("gates", {}).get(name, {}) or {}).get("any_fail", True)
    )


def common_qc_failure(
    summary: dict[str, Any], *, qc: dict[str, Any]
) -> dict[str, Any] | None:
    """Return the first failed common gate; hook angle is diagnostic only."""
    for gate in ("finite", "shape_body"):
        if gate_failed(summary, gate):
            return {
                "gate": gate,
                "first_failure": (summary.get("gates", {}).get(gate) or {}).get(
                    "first_failure_snapshot"
                ),
            }

    limits = (
        ("hook_length", "local_attach_first_rel_err", NONBODY_HOOK_REL_ERR_MAX_LIMIT),
        ("hook_length", "hook_len_rel_err_max", NONBODY_HOOK_REL_ERR_MAX_LIMIT),
        ("flag", "flag_bond_rel_err_max", NONBODY_FLAG_BOND_REL_ERR_MAX_LIMIT),
        ("flag", "flag_bend_err_max_deg", NONBODY_FLAG_BEND_ERR_MAX_DEG_LIMIT),
        ("flag", "flag_torsion_err_max_deg", NONBODY_FLAG_TORSION_ERR_MAX_DEG_LIMIT),
        (
            "motor",
            "motor_force_balance_residual_ratio",
            float(qc["max_motor_force_balance_residual_ratio"]),
        ),
        (
            "motor",
            "motor_torque_balance_residual_ratio",
            float(qc["max_motor_torque_balance_residual_ratio"]),
        ),
    )
    for gate, name, limit in limits:
        value = metric_maximum(summary, name)
        if not math.isfinite(value) or value > limit:
            return {
                "gate": gate,
                "metric": name,
                "maximum": value if math.isfinite(value) else None,
                "limit": limit,
                "maximum_t_s": ((summary.get("extrema") or {}).get(name) or {}).get(
                    "t_s"
                ),
            }
    return None


def screen_status(summary: dict[str, Any], *, qc: dict[str, Any]) -> str:
    return "pass" if common_qc_failure(summary, qc=qc) is None else "fail"
