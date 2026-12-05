"""Body-material revolutions measured from labelled beads in saved poses."""

from __future__ import annotations

import numpy as np
from scipy.spatial.transform import Rotation

from sim_swim.sim.rotation_diagnostics import rigid_fit


def signed_turn_boundaries(times, turns):
    """Find successive signed full revolutions of a resolved phase trace."""
    anchor = turns[0]
    crossings = []
    for i in range(1, len(turns)):
        excursion = turns[i] - anchor
        if abs(excursion) < 1.0:
            continue
        direction = 1 if excursion > 0 else -1
        anchor += direction
        fraction = (anchor - turns[i - 1]) / (turns[i] - turns[i - 1])
        crossings.append(
            (float(times[i - 1] + fraction * (times[i] - times[i - 1])), direction)
        )
    return crossings


def body_material_turns(positions, forward_axes, times, forward_um, common_start_s):
    """Integrate fitted rotation about the previous oriented body axis.

    Begin each post-relaxation cycle at the previous completed boundary. A
    positive or negative full turn is possible. The saved poses cannot reveal
    revolutions hidden between frames.
    """
    phase = np.full(len(times), np.nan)
    report = {"common_start_s": common_start_s, "whole_net_turns": None, "cycles": []}
    centered = positions - positions.mean(axis=1, keepdims=True)
    if (
        positions.shape[1] < 3
        or not np.isfinite(centered).all()
        or not np.isfinite(forward_axes).all()
        or not np.allclose(np.linalg.norm(forward_axes, axis=1), 1.0)
    ):
        report["status"] = "unavailable: undefined body geometry or axis"
        return phase, report
    singular = np.linalg.svd(centered, compute_uv=False)
    if np.any(singular[:, 1] <= singular[:, 0] * 1e-8):
        report["status"] = "unavailable: collinear body material points"
        return phase, report

    phase[0] = 0.0
    max_angle = max_residual = 0.0
    for i in range(1, len(times)):
        rotation, residual = rigid_fit(positions[i - 1], positions[i])
        vector = Rotation.from_matrix(rotation).as_rotvec()
        angle = float(np.linalg.norm(vector))
        max_angle = max(max_angle, angle)
        max_residual = max(max_residual, residual)
        if angle >= 0.25:
            report.update(
                status="unavailable: unresolved saved body rotation",
                first_unresolved_s=float(times[i]),
                max_saved_rotation_rad=max_angle,
                max_fit_residual_m=max_residual,
            )
            return phase, report
        phase[i] = phase[i - 1] + vector @ forward_axes[i - 1]

    report.update(
        whole_net_turns=float(phase[-1] / (2 * np.pi)),
        max_saved_rotation_rad=max_angle,
        max_fit_residual_m=max_residual,
    )
    if common_start_s is None:
        report["status"] = "unavailable: common flag relaxation time undefined"
        return phase, report
    if not times[0] <= common_start_s <= times[-1]:
        report["status"] = "unavailable: common relaxation time outside body coverage"
        return phase, report

    start = common_start_s
    later = times > start
    trace_times = np.r_[start, times[later]]
    trace = np.r_[np.interp(start, times, phase), phase[later]] / (2 * np.pi)
    for end, direction in signed_turn_boundaries(trace_times, trace):
        x0, x1 = np.interp([start, end], times, forward_um)
        report["cycles"].append(
            dict(
                start_s=start,
                end_s=end,
                direction=direction,
                period_s=end - start,
                forward_displacement_um=float(x1 - x0),
            )
        )
        start = end
    report["post_net_turns"] = float(trace[-1] - trace[0])
    report["status"] = (
        "available"
        if report["cycles"]
        else "insufficient coverage: no complete body turn"
    )
    return phase, report
