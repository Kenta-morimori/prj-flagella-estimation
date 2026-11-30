import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from sim_swim.analysis.body_turns import body_material_turns


def rotating_poses(turns, axis):
    points = np.array([[0, 1, 0], [-2, 0, 1], [1, -1, 0], [2, 0, -1]], dtype=float)
    rotations = Rotation.from_rotvec(2 * np.pi * turns[:, None] * axis)
    return rotations.as_matrix() @ points.T, rotations


def test_body_turns_measure_forward_displacement_with_reversal_and_fractional_start():
    times = np.arange(0, 4.01, 0.01)
    turns = np.minimum(times, 2.4) - np.maximum(times - 2.4, 0)
    axis = np.array([1.0, 0, 0])
    coords, _ = rotating_poses(turns, axis)
    lab = Rotation.from_rotvec([0.6, -0.2, 0.5])
    poses = (lab.as_matrix() @ coords).transpose(0, 2, 1) + times[:, None, None]
    axes = np.repeat(lab.apply(axis)[None], len(times), axis=0)
    phase, report = body_material_turns(poses, axes, times, 3 * times - 1, 0.125)
    np.testing.assert_allclose(phase, turns * 2 * np.pi, atol=1e-12)
    cycles = report["cycles"]
    assert report["status"] == "available"
    assert [c["direction"] for c in cycles] == [1, 1, -1]
    ends = [1.125, 2.125, 3.675]
    np.testing.assert_allclose([c["end_s"] for c in cycles], ends)
    np.testing.assert_allclose(
        [c["forward_displacement_um"] for c in cycles], 3 * np.diff([0.125, *ends])
    )


def test_pure_pitch_has_no_axial_body_turn():
    times = np.linspace(0, 1, 131)
    coords, rotations = rotating_poses(times, np.array([0, 0, 1.0]))
    axes = rotations.apply([1, 0, 0])
    phase, report = body_material_turns(
        coords.transpose(0, 2, 1), axes, times, times, 0
    )
    np.testing.assert_allclose(phase, 0, atol=1e-12)
    assert report["cycles"] == []
    assert report["status"].startswith("insufficient coverage")


def test_body_turns_expose_unresolved_interval_and_degenerate_geometry():
    times = np.array([0.0, 0.01, 0.02])
    axes = np.tile([1.0, 0, 0], (3, 1))
    coords, _ = rotating_poses(np.array([0, 0.01, 0.07]), axes[0])
    poses = coords.transpose(0, 2, 1)
    phase, report = body_material_turns(poses, axes, times, times, None)
    assert phase[1] == pytest.approx(0.02 * np.pi)
    assert np.isnan(phase[2])
    assert report["first_unresolved_s"] == times[-1]
    assert report["whole_net_turns"] is None
    collapsed = poses.copy()
    collapsed[:, :, 1:] = 0
    phase, report = body_material_turns(collapsed, axes, times, times, 0)
    assert np.isnan(phase).all()
    assert "collinear" in report["status"]
