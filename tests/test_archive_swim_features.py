from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from sim_swim.analysis.archive_length_study import _qc_diagnostic_details
from sim_swim.analysis.archive_swim_features import (
    _longest_shared,
    axial_spin_sequence,
    load_uniform_archive,
    motion_series,
    pair_shared_length,
    rigid_fit_sequence,
    sampling_adjusted_lab_spin,
    window_summaries,
)
from sim_swim.sim.helix_axis import aligned_mean_helix_axis
from sim_swim.sim.rotation_diagnostics import axial_spin_increment, rigid_fit

pytestmark = pytest.mark.light


def test_archive_grid_keeps_final_state_without_double_counting(tmp_path: Path):
    path = tmp_path / "archive.npz"
    t = np.array([0.0, 0.1, 0.2, 0.2 + 1e-11])
    pos = np.arange(36, dtype=float).reshape(4, 3, 3)
    np.savez(path, t=t, bead_positions_um=pos)
    times, points = load_uniform_archive(path, 0.1, 0.2)
    np.testing.assert_allclose(times, [0, 0.1, 0.2])
    np.testing.assert_array_equal(points, pos[[0, 1, 3]])
    np.savez(path, t=t[[0, 2, 3]], bead_positions_um=pos[[0, 2, 3]])
    with pytest.raises(ValueError, match="missing or extra"):
        load_uniform_archive(path, 0.1, 0.2)


def test_batched_rotation_matches_scalar_and_known_axis():
    # A chain whose principal axis is x, including non-collinear material beads.
    before = np.array(
        [
            [-3.0, 1.0, 0.0],
            [-2.0, -1.0, 0.0],
            [-1.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [2.0, -1.0, 0.0],
            [3.0, 1.0, 0.0],
        ]
    )
    angles = np.array([0.02, -0.06, 0.3])
    rotations = Rotation.from_rotvec(
        np.column_stack((angles, np.zeros((3, 2))))
    ).as_matrix()
    a = np.broadcast_to(before, (3, *before.shape))
    b = a @ rotations.transpose(0, 2, 1) + np.array([2.0, 1.0, -0.5])
    actual, vectors, residual, _ = rigid_fit_sequence(a, b)
    np.testing.assert_allclose(actual, rotations, atol=1e-12)
    np.testing.assert_allclose(vectors[:, 0], angles, atol=1e-12)
    np.testing.assert_allclose(residual, 0, atol=1e-12)
    spins, fit = axial_spin_sequence(a, b)
    for i in range(3):
        ref_rotation, ref_error = rigid_fit(a[i], b[i])
        reference, fit_reference = axial_spin_increment(a[i], b[i])
        np.testing.assert_allclose(actual[i], ref_rotation, atol=1e-12)
        assert residual[i] == pytest.approx(ref_error, abs=1e-12)
        assert fit[i] == pytest.approx(fit_reference, abs=1e-12)
        np.testing.assert_allclose(
            spins[i], reference / (2 * np.pi), atol=1e-12, equal_nan=True
        )
    np.testing.assert_allclose(spins[:2], angles[:2] / (2 * np.pi), atol=1e-12)
    assert np.isnan(spins[2])


def test_mean_axis_uses_all_flagella_and_sign_alignment():
    axes = np.array(
        [
            [[1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]],
            [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            [[1.0, 0.0, 0.0], [np.nan, 0.0, 0.0]],
        ]
    )
    means = aligned_mean_helix_axis(axes)
    np.testing.assert_allclose(means[0], [1, 0, 0])
    np.testing.assert_allclose(means[1], [2**-0.5, 2**-0.5, 0])
    assert np.isnan(means[2]).all()


def test_sampling_adjustment_preserves_missing_intervals():
    direct = np.array([0.1, 0.2, np.nan])
    relative = np.array([0.12, np.nan, 0.25])
    internal = np.array([0.15, 0.22, 0.28])
    np.testing.assert_allclose(
        sampling_adjusted_lab_spin(direct, relative, internal),
        [0.13, np.nan, np.nan],
        equal_nan=True,
    )


@pytest.mark.parametrize("all_steps", [True, False])
def test_qc_failure_fraction_requires_all_internal_steps(tmp_path, all_steps):
    gate = {"observed_fail_sample_count": 5, "first_observed_fail_t_s": 0.1}
    summary = {
        "execution": {"row_count": 1000},
        "sampling": {
            "episode_definition": "every internal step aggregated online"
            if all_steps
            else "saved coordinate samples"
        },
        "gates": {name: gate for name in ("finite", "shape_nonbody", "shape_body")},
        "extrema": {"flag_bond_rel_err_max": {"t_s": 0.12}},
    }
    (tmp_path / "run_summary.json").write_text(json.dumps(summary))
    details = _qc_diagnostic_details(tmp_path)
    assert details["shape_nonbody_failed_observed_samples"] == 5
    assert details["shape_nonbody_failed_step_fraction"] == (
        0.005 if all_steps else None
    )
    assert details["shape_nonbody_first_fail_s"] == 0.1
    assert details["flag_bond_rel_err_max_t_s"] == 0.12


def test_short_pair_overlap_zero_distinct_from_undefined():
    x = np.arange(6) * 0.5
    first = np.column_stack((x, np.zeros((6, 2))))
    second = first + np.array([0, 0.2, 0])
    body = np.array([[0.0, 0.0, 0.0], [-1.0, 0.0, 0.0]])
    frame = np.vstack((body, first, second))
    positions = np.stack([frame, frame.copy(), frame.copy(), frame.copy()])
    positions[1, 8:, 1] += 1  # too wide
    positions[2, 8:] += [3, 0, 0]  # no axial interval
    positions[3, 8:] = positions[3, 8]  # undefined axis
    rear = np.tile([1.0, 0.0, 0.0], (4, 1))
    values = pair_shared_length(
        positions, np.arange(2), rear, np.arange(2, 8), np.arange(8, 14)
    )
    np.testing.assert_allclose(values[:3], [2.0, 0.0, 0.0], atol=1e-12)
    assert np.isnan(values[3])
    assert _longest_shared(
        np.arange(6) * 0.1, np.array([1, 1, 1, np.nan, 1, 1])
    ) == pytest.approx(0.2)


def test_motion_series_known_translation_and_counterrotation():
    front_back = np.array(
        [[-1.0, y, z] for y in (-0.5, 0.5) for z in (-0.5, 0.5)]
        + [[1.0, y, z] for y in (-0.5, 0.5) for z in (-0.5, 0.5)]
    )
    filament = np.column_stack(
        (
            [-1.25, -1.5, -2.0, -2.5, -3.0, -3.5],
            [0.0, 0.2, -0.2, 0.0, -0.2, 0.2],
            [0.0, 0.0, 0.1, -0.2, 0.1, 0.0],
        )
    )
    model = SimpleNamespace(
        body_indices=np.arange(8),
        body_layer_indices=[np.arange(4), np.arange(4, 8)],
        flagella_indices=[np.arange(8, 14)],
    )
    times = np.arange(11) * 0.001
    positions = []
    for step in range(len(times)):
        body_rotation = Rotation.from_rotvec([0.02 * step, 0, 0]).as_matrix()
        relative_rotation = Rotation.from_rotvec([-0.03 * step, 0, 0]).as_matrix()
        translation = np.array([0.01 * step, 0, 0])
        positions.append(
            np.vstack(
                (
                    front_back @ body_rotation.T,
                    filament @ (body_rotation @ relative_rotation).T,
                )
            )
            + translation
        )
    series = motion_series(times, np.asarray(positions), model)
    np.testing.assert_allclose(series["forward_speed_um_s"], 10, atol=1e-10)
    np.testing.assert_allclose(series["path_speed_um_s"], 10, atol=1e-10)
    np.testing.assert_allclose(series["body_roll_rev"], 0.02 / (2 * np.pi), atol=1e-10)
    np.testing.assert_allclose(
        series["flag_relative_rev"], 0.03 / (2 * np.pi), atol=1e-10
    )
    np.testing.assert_allclose(series["flag_lab_rev"], 0.01 / (2 * np.pi), atol=1e-10)
    np.testing.assert_allclose(series["body_flagella_angle_deg"], 0, atol=1e-6)
    assert series["pair_shared_um"].shape == (len(times), 0)

    internal = series["flag_relative_rev"].copy()
    internal[3:] = np.nan
    cells, flags, _ = window_summaries(
        series,
        condition={"condition_id": "known_motion"},
        duration=times[-1],
        axis_length_um=2.5,
        internal=internal,
    )
    assert flags[0]["internal_relative_first_unavailable_end_s"] == pytest.approx(0.004)
    assert flags[0]["internal_common_valid_fraction"] == pytest.approx(0.3)
    assert flags[0]["archive_relative_on_common_speed_rev_s"] == pytest.approx(
        flags[0]["internal_relative_on_common_speed_rev_s"]
    )
    assert cells[0]["internal_common_valid_fraction_min"] == pytest.approx(0.3)
    assert cells[0]["internal_common_flags_full_window"] == 0
