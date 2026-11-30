import csv

import numpy as np
import pytest

from sim_swim.analysis.bundle_rotation import (
    archive_sample_indices,
    completed_rotation_cycles,
    cumulative_axial_displacement_um,
    motor_root_lateral_arms_um,
    observation_windows,
    write_csv,
)


def test_archive_roundoff_final_sample_does_not_create_velocity_spike():
    times = np.array([0.0, 0.001, 0.002, 0.002 + 5e-12])
    positions = np.zeros((4, 2, 3))
    positions[:, :, 0] = times[:, None] * 1e-6
    positions[-2, :, 0] += 1e-14
    assert abs(np.gradient(positions[:, 0, 0], times)[-1]) > 1e-3
    selected = archive_sample_indices(
        times, positions, dt_s=4e-6, position_tolerance_m=1e-12
    )
    np.testing.assert_array_equal(selected, [0, 1, 3])
    np.testing.assert_allclose(
        np.gradient(positions[selected, 0, 0], times[selected]), 1e-6
    )
    # A genuine additional internal step remains a separate sample.
    times[-1] = 0.002 + 4e-6
    assert (
        len(
            archive_sample_indices(
                times, positions, dt_s=4e-6, position_tolerance_m=1e-12
            )
        )
        == 4
    )


def test_inconsistent_coincident_archive_states_are_rejected():
    times = np.array([0.0, 0.001, 0.001 + 5e-12])
    positions = np.zeros((3, 2, 3))
    positions[-1, 0, 0] = 1e-8
    with pytest.raises(ValueError, match="Inconsistent near-duplicate"):
        archive_sample_indices(times, positions, dt_s=4e-6, position_tolerance_m=1e-12)
    times[-1] = 0.0009
    with pytest.raises(ValueError, match="backwards"):
        archive_sample_indices(times, positions, dt_s=4e-6, position_tolerance_m=1e-12)


def test_projected_center_increments_keep_sign_through_a_short_terminal_interval():
    times = np.array([0.0, 0.001, 0.002, 0.0022])
    centers_um = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [1, 0.9, 0]])
    axes = np.array([[1, 0, 0], [1, 0, 0], [0, 1, 0], [0, 1, 0]])
    displacement = cumulative_axial_displacement_um(centers_um * 1e-6, axes)
    np.testing.assert_allclose(displacement, [0, 1, 1.5, 1.4])
    projected_speed = np.sum(np.gradient(centers_um, times, axis=0) * axes, axis=1)
    assert abs(np.trapezoid(projected_speed, times) - displacement[-1]) > 0.1


def test_cycle_interpolates_signed_center_displacement_at_phase_crossings():
    r = rows()
    for record in r:
        t = record["t_s"]
        record["flag0_phase_rad"] = 2 * np.pi * t / 0.505
        record["cumulative_forward_displacement_um"] = -t * t
    cycles, _ = completed_rotation_cycles(r, 1)
    assert len(cycles) == 2
    first = -(0.50**2 + 0.51**2) / 2
    assert cycles[0]["forward_displacement_um"] == pytest.approx(first)
    assert cycles[1]["forward_displacement_um"] == pytest.approx(-(1.01**2) - first)


def test_motor_root_lateral_arm_uses_first_segment_and_flag_axis():
    x = np.arange(6, dtype=float)
    y = np.array([0.0, 0.1, -0.1, -0.1, 0.1, 0.0])
    points = np.column_stack((x, y, np.zeros(6))) * 1e-6
    arms = motor_root_lateral_arms_um(points, [np.arange(6)])
    assert arms == pytest.approx([0.1])


def rows(direction=1):
    return [
        {
            "condition_id": "synthetic",
            "t_s": float(t),
            "flag0_phase_rad": direction * 4 * np.pi * t,
            "flag0_valid": True,
            "bundle_radius_mean_um": 1.0 - 0.1 * t,
            "helix_pair_angle_mean_deg": 20.0 - t,
            "bundle_rear_angle_deg": 2.0,
            "contour_0.75_spread_um": 1.2 - 0.2 * t,
            "contour_1.00_spread_um": 1.3 - 0.3 * t,
            "speed_um_s": 0.4 + 0.1 * t,
            "forward_speed_um_s": 0.4 + 0.1 * t,
        }
        for t in np.linspace(0.0, 1.25, 126)
    ]


@pytest.mark.parametrize("direction", [1, -1])
def test_full_cycles_preserve_sign_and_measure_boundary_drift(direction):
    cycles, status = completed_rotation_cycles(rows(direction), 1)
    assert status.startswith("available") and len(cycles) == 2
    for cycle in cycles:
        assert cycle["period_s"] == pytest.approx(0.5)
        assert cycle["flag0_net_turns"] == pytest.approx(direction)
        assert cycle["bundle_radius_mean_um_boundary_change"] == pytest.approx(-0.05)
        assert cycle["contour_0.75_spread_um_boundary_change"] == pytest.approx(-0.1)
        assert cycle["contour_1.00_spread_um_boundary_change"] == pytest.approx(-0.15)
        assert cycle["speed_um_s_boundary_change"] == pytest.approx(0.05)
        assert cycle["forward_displacement_um"] == pytest.approx(
            0.2 + 0.025 * (cycle["start_s"] + cycle["end_s"])
        )
    assert cycles[-1]["end_s"] == pytest.approx(
        1.0
    )  # remaining quarter second is not a cycle


def test_missing_phase_and_reversal_are_not_completed_cycles():
    a = rows()
    a[20]["flag0_valid"] = False
    assert completed_rotation_cycles(a, 1)[0] == []
    a = rows()
    a[40]["flag0_phase_rad"] = a[39]["flag0_phase_rad"] - 0.1
    assert completed_rotation_cycles(a, 1)[0] == []
    a = rows()
    a[10]["flag0_phase_rad"] = float("nan")
    assert completed_rotation_cycles(a, 1)[0] == []


def test_near_duplicate_completed_terminal_state_preserves_cycles():
    a = rows()
    a.append({**a[-1], "t_s": a[-1]["t_s"] + 7e-11})
    cycles, status = completed_rotation_cycles(a, 1)
    assert status.startswith("available")
    assert len(cycles) == 2
    a[-1]["t_s"] += 0.01
    assert completed_rotation_cycles(a, 1)[0] == []


def test_longer_run_has_actual_terminal_windows_and_no_duplicates():
    windows = observation_windows(1.999999999998)
    assert (1.5, 2.0) in windows and (1.75, 2.0) in windows
    assert len(set(windows)) == len(windows)
    assert observation_windows(0.04) == [(0.0, 0.04)]


def test_short_diagnostic_windows_require_coverage_and_preserve_defaults():
    blocks = ((0.0, 0.04), (0.04, 0.08), (0.08, 0.12))
    assert observation_windows(0.12 + 1e-14, blocks + blocks) == [(0.0, 0.12), *blocks]
    for bad in ((0.0, 1.0), (0.1, 0.04), (0.0, np.nan)):
        with pytest.raises(ValueError, match="outside"):
            observation_windows(0.12, (bad,))


def test_accumulated_turns_do_not_imply_resolved_cycle_geometry():
    a = rows()[::50]
    assert completed_rotation_cycles(a, 1)[0] == []
    assert "sampling" in completed_rotation_cycles(a, 1)[1]


@pytest.mark.parametrize("reverse", [False, True])
def test_mixed_flagella_counts_export_without_dropping_fields(tmp_path, reverse):
    records = [
        {"condition_id": "single", "flag0_phase_rad": 1.0},
        {
            "condition_id": "triple",
            "flag0_phase_rad": 2.0,
            "flag1_phase_rad": 2.1,
            "flag2_phase_rad": 2.2,
        },
    ]
    output = tmp_path / "mixed.csv"
    write_csv(output, records[::-1] if reverse else records)
    with output.open() as stream:
        result = {row["condition_id"]: row for row in csv.DictReader(stream)}
    assert result["single"]["flag2_phase_rad"] == ""
    assert float(result["triple"]["flag2_phase_rad"]) == pytest.approx(2.2)
