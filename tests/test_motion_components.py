from types import SimpleNamespace

import numpy as np
import pytest

from sim_swim.analysis.motion_components import axial_motion_components_um
from sim_swim.dynamics.hydro_rpy import compute_rpy_mobility


def test_components_match_independent_force_and_torque_balance():
    points = 1e-6 * np.array(
        [
            [0, 0, 0],
            [1, 0, 0],
            [0, 1, 0],
            [0, 0, 1],
            [1, 2, 0],
            [2, 2, 0],
            [3, 2, 0],
            [4, 2, 1],
            [4, 3, 2],
            [5, 4, 1],
        ]
    )
    body = np.arange(4)
    flag = np.arange(4, 10)
    model = SimpleNamespace(
        body_indices=body, flagella_indices=[flag], bead_radius_m=1e-7
    )
    forward = np.array([2.0, -1.0, 1.0]) / np.sqrt(6.0)

    def modes(p):
        arms = (p - p.mean(axis=0)) / 1e-6
        translations = np.tile(np.eye(3), (len(p), 1))
        rotations = np.column_stack([np.cross(e, arms).ravel() for e in np.eye(3)])
        return np.column_stack([translations, rotations])

    def deformation(p):
        k = modes(p)
        raw = 1e-11 * np.arange(p.size) ** 2
        return (raw - k @ np.linalg.lstsq(k, raw, rcond=None)[0]).reshape(-1, 3)

    near, far = flag[:2], flag[2:]
    parts = np.zeros((4, *points.shape))
    parts[0, body] = deformation(points[body])
    parts[1, near] = [[1e-10, 0, 0], [0, 2e-10, 0]]
    parts[2, far] = (
        modes(points[far]) @ np.array([1.0, 2.0, 3.0, -1.0, 0.5, 2.0]) * 1e-10
    ).reshape(-1, 3)
    parts[3, far] = deformation(points[far])

    # For each prescribed shape change, solve directly for bead impulses and
    # the six free rigid displacements simultaneously. Use the body centroid
    # as the origin when reading axial translation.
    k = modes(points)
    arms = (points - points[body].mean(axis=0)) / 1e-6
    k[:, 3:] = np.column_stack([np.cross(e, arms).ravel() for e in np.eye(3)])
    mobility = compute_rpy_mobility(points, model.bead_radius_m, 1e-3)
    system = np.block([[mobility / mobility[0, 0], -k], [k.T, np.zeros((6, 6))]])
    rhs = np.vstack([parts.reshape(4, -1).T, np.zeros((6, 4))])
    rigid = np.linalg.solve(system, rhs)[-6:]
    displacement = (k @ rigid.sum(axis=1)).reshape(-1, 3) + parts.sum(axis=0)
    before, after = points - displacement / 2, points + displacement / 2
    result = axial_motion_components_um(before, after, forward, model, 1e-3, 2)
    keys = (
        "motion_body_deformation_um",
        "motion_proximal_um",
        "motion_distal_rigid_um",
        "motion_distal_deformation_um",
    )
    np.testing.assert_allclose(
        [result[n] for n in keys], forward @ rigid[:3] * 1e6, atol=1e-13
    )
    assert abs(result["motion_unexplained_um"]) < 1e-13
    assert result["motion_flag0_proximal_um"] == result["motion_proximal_um"]
    reverse = axial_motion_components_um(after, before, forward, model, 1e-3, 2)
    np.testing.assert_allclose(
        list(reverse.values()), -np.array(list(result.values())), atol=1e-13
    )
    with pytest.raises(ValueError, match="distal bead"):
        axial_motion_components_um(before, after, forward, model, 1e-3, len(flag))
