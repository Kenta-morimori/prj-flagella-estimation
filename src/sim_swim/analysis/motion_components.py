"""Axial displacement from relative bead motion in a force- and torque-free RPY swimmer."""

from __future__ import annotations

import numpy as np
from scipy.linalg import solve

from sim_swim.dynamics.hydro_rpy import compute_rpy_mobility
from sim_swim.model.types import SimModel


def _rigid_modes(points, origin, scale):
    """Translations and infinitesimal rotations acting on each bead at the midpoint."""
    identity = np.eye(3)
    arms = (points - origin) / scale
    rotations = np.cross(identity[None, :, :], arms[:, None, :]).swapaxes(1, 2)
    translations = np.broadcast_to(identity, rotations.shape)
    return np.concatenate((translations, rotations), axis=2)


def axial_motion_components_um(
    before: np.ndarray,
    after: np.ndarray,
    forward_axis: np.ndarray,
    model: SimModel,
    viscosity_pa_s: float,
    distal_start: int,
) -> dict[str, float]:
    """Project one archived increment onto the mean of its endpoint forward axes.

    The rigid fit uses all body beads and the origin is their centroid. Each
    distal segment has its own rigid fit in that body frame. All terms use the
    same full mobility, including interactions between different filaments.
    """
    if distal_start < 0 or any(
        distal_start >= len(ids) for ids in model.flagella_indices
    ):
        raise ValueError(
            "The split must leave at least one distal bead in each flagellum"
        )
    midpoint = (before + after) * 0.5
    increment = after - before
    body = model.body_indices
    scale = model.bead_radius_m
    modes = _rigid_modes(midpoint, midpoint[body].mean(axis=0), scale)
    rigid_body, _, rank, _ = np.linalg.lstsq(
        modes[body].reshape(-1, 6), increment[body].ravel(), rcond=None
    )
    if rank < 6:
        raise ValueError("Body bead geometry does not determine a rigid frame")
    relative = increment - modes @ rigid_body

    # For shape displacement u and rigid motion z, zero net force and torque
    # require K.T M^-1 (K z + u) = 0. Solve the adjoint once; its dot product
    # with any subset of u gives that subset's axial displacement contribution.
    k = modes.reshape(-1, 6)
    mobility = compute_rpy_mobility(midpoint, scale, viscosity_pa_s)
    resistance_modes = solve(mobility, k, assume_a="pos")
    axial_load = np.concatenate((forward_axis, np.zeros(3)))
    weights = -resistance_modes @ solve(
        k.T @ resistance_modes, axial_load, assume_a="pos"
    )
    weights_um = weights.reshape(-1, 3) * 1e6

    body_deformation = float(np.sum(weights_um[body] * relative[body]))
    proximal = distal_rigid = distal_deformation = 0.0
    result = {}
    for flag_id, ids in enumerate(model.flagella_indices):
        near, distal = ids[:distal_start], ids[distal_start:]
        points = midpoint[distal]
        basis = _rigid_modes(points, points.mean(axis=0), scale).reshape(-1, 6)
        motion, *_ = np.linalg.lstsq(basis, relative[distal].ravel(), rcond=None)
        rigid = (basis @ motion).reshape(-1, 3)
        near_um = float(np.sum(weights_um[near] * relative[near]))
        result[f"motion_flag{flag_id}_proximal_um"] = near_um
        proximal += near_um
        distal_rigid += float(np.sum(weights_um[distal] * rigid))
        distal_deformation += float(
            np.sum(weights_um[distal] * (relative[distal] - rigid))
        )

    free = body_deformation + proximal + distal_rigid + distal_deformation
    observed = float(increment[body].mean(axis=0) @ forward_axis) * 1e6
    result.update(
        motion_body_deformation_um=body_deformation,
        motion_proximal_um=proximal,
        motion_distal_rigid_um=distal_rigid,
        motion_distal_deformation_um=distal_deformation,
        motion_unexplained_um=observed - free,
    )
    return result
