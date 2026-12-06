import csv

import numpy as np
import pytest

from sim_swim.analysis.bundle_rotation import (
    archive_sample_indices,
    completed_rotation_cycles,
    cumulative_axial_displacement_um,
    interpolate_at_first_passages,
    last_six_cycle_summary,
    motor_root_lateral_arms_um,
    observation_windows,
    post_relaxation_turns,
    write_csv,
)


def test_first_passages_use_the_original_segment_after_a_retreat():
    turns = np.array([0.0, 1.0, 0.5, 0.5, 1.5, 2.0])
    points = np.array([0.0, 1.0, np.nextafter(1.0, np.inf), 1.25, 2.0])
    np.testing.assert_allclose(
        interpolate_at_first_passages(turns, points, np.arange(6.0)),
        [0.0, 1.0, 3.5, 3.75, 5.0],
    )
    with pytest.raises(ValueError, match="observed advance"):
        interpolate_at_first_passages(turns, np.array([2.1]), np.arange(6.0))


def test_last_six_turns_compare_consecutive_pairs_on_their_own_clock():
    periods = np.array([0.9, 0.6, 0.8, 0.7, 1.2, 0.3, 0.4])
    bounds = np.r_[0.1, 0.1 + np.cumsum(periods)]
    cycles = [
        {
            "start_s": start,
            "end_s": end,
            "period_s": end - start,
            "forward_displacement_um": index - 3,
            "geometry_phase_resolved": True,
        }
        for index, (start, end) in enumerate(zip(bounds[:-1], bounds[1:], strict=True))
    ]
    times = np.array([0, 0.5, 1.5, 2.1, 3.1, 3.6, 4.7, 5.5])
    width = 2 + 3 * times
    result = last_six_cycle_summary(cycles, times, width)
    assert result["period_cv"] == pytest.approx(
        np.std(periods[1:]) / periods[1:].mean()
    )
    for index, block in enumerate(result["blocks"]):
        begin, end = bounds[2 * index + 1], bounds[2 * index + 3]
        assert [block["start_s"], block["end_s"]] == pytest.approx([begin, end])
        assert block["mean_period_s"] == pytest.approx((end - begin) / 2)
        assert block["mean_forward_displacement_per_turn_um"] == 2 * index - 1.5
        assert block["time_mean_distal_width_um"] == pytest.approx(
            2 + 1.5 * (begin + end)
        )

    assert last_six_cycle_summary(cycles[:5], times, width) is None
    cycles[1].update(geometry_phase_resolved=False, forward_displacement_um=None)
    width[4] = np.nan
    partial = last_six_cycle_summary(cycles, times, width)["blocks"]
    assert partial[0]["mean_forward_displacement_per_turn_um"] is None
    assert partial[0]["time_mean_distal_width_um"] is None
    assert partial[1]["mean_forward_displacement_per_turn_um"] == 0.5
    assert partial[1]["time_mean_distal_width_um"] is None
    assert partial[2] == result["blocks"][2]
    without_width = last_six_cycle_summary(cycles, times, None)["blocks"]
    assert without_width[2]["time_mean_distal_width_um"] is None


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


def two_flag_rotation():
    times = np.arange(125) / 20
    # Flag 0 crosses one turn twice. Flag 1 completes its second turn at 4 s.
    fast = np.interp(times, [0, 1, 1.25, 1.5, 6.2], [0, 1.2, 0.8, 1.2, 5.9])
    rotation = [
        {
            "t_s": t,
            "flag0_phase_rad": a * 2 * np.pi,
            "flag0_valid": "1",
            "flag1_phase_rad": t * np.pi,
            "flag1_valid": "1",
        }
        for t, a in zip(times, fast)
    ]
    return times, rotation


def test_material_first_passages_use_common_start_and_signed_displacement():
    t, rotation = two_flag_rotation()
    report = post_relaxation_turns(rotation, 2, t, -(t**2), dt_s=4e-6)
    assert report["status"] == "available"
    assert report["common_start_s"] == pytest.approx(4)
    fast, slow = report["flags"]
    assert fast["whole_positive_turns"] == 5
    assert fast["whole_max_retreat_turns"] == pytest.approx(0.4)
    assert [c["end_s"] for c in fast["cycles"]] == pytest.approx([5, 6])
    assert [c["end_s"] for c in slow["cycles"]] == pytest.approx([6])
    assert [c["forward_displacement_um"] for c in fast["cycles"]] == pytest.approx(
        [-9, -11]
    )
    assert slow["cycles"][0]["forward_displacement_um"] == pytest.approx(-20)


def test_material_turns_keep_period_when_geometry_is_undersampled():
    t, rotation = two_flag_rotation()
    geometry = np.r_[t[t < 4.5], t[t > 5.5]]
    report = post_relaxation_turns(rotation, 2, geometry, geometry, dt_s=4e-6)
    fast = report["flags"][0]["cycles"]
    assert len(fast) == 2 and fast[0]["period_s"] == pytest.approx(1)
    assert all(c["forward_displacement_um"] is None for c in fast)


def test_material_turns_detect_reverse_motion_between_geometry_frames():
    t, rotation = two_flag_rotation()
    # Four native increments have a small combined advance but total phase
    # travel above a quarter turn. The first post-relaxation cycle spans them.
    excursion = np.interp(t, [4.5, 4.55, 4.6, 4.65, 4.7], [0, 0.15, 0, -0.1, 0])
    for r, extra in zip(rotation, excursion):
        r["flag0_phase_rad"] += 2 * np.pi * extra
    geometry = t[(t <= 4.5) | (t >= 4.7)]
    report = post_relaxation_turns(rotation, 2, geometry, geometry, dt_s=4e-6)
    first, second = report["flags"][0]["cycles"]
    assert first["forward_displacement_um"] is None
    assert second["forward_displacement_um"] == pytest.approx(1)


def test_material_turns_handle_short_invalid_and_unresolved_clocks():
    t, rotation = two_flag_rotation()
    short = post_relaxation_turns(rotation[:65], 2, t, t, dt_s=4e-6)
    assert short["common_start_s"] is None
    assert [f["whole_positive_turns"] for f in short["flags"]] == [2, 1]
    only_fast = post_relaxation_turns(rotation[:110], 2, t, t, dt_s=4e-6)
    assert only_fast["status"].startswith("insufficient coverage")
    assert [len(f["cycles"]) for f in only_fast["flags"]] == [1, 0]
    # An invalid raw sample between archived poses also invalidates the clock.
    rotation[1]["flag1_valid"] = "0"
    assert (
        "invalid"
        in post_relaxation_turns(rotation, 2, t[::2], t[::2], dt_s=4e-6)["status"]
    )
    rotation[1]["flag1_valid"] = "1"
    rotation[1]["flag1_phase_rad"] = -np.pi
    assert "unresolved" in post_relaxation_turns(rotation, 2, t, t, dt_s=4e-6)["status"]


def test_material_turns_preserve_genuine_reverse_excursion_and_reject_conflicting_duplicate():
    t, rotation = two_flag_rotation()
    # A full turn followed by a retreat is still one first passage. The signed
    # net and peak-to-current retreat expose the loss of sustained rotation.
    for row in rotation:
        u = row["t_s"]
        row["flag0_phase_rad"] = 2 * np.pi * (u if u <= 3.0 else 6 - u)
    rotation.append({**rotation[-1], "t_s": t[-1] + 1e-11})
    report = post_relaxation_turns(rotation, 2, t, t, dt_s=4e-6)
    fast = report["flags"][0]
    assert fast["whole_positive_turns"] == 3
    assert fast["whole_net_turns"] == pytest.approx(-0.2)
    assert fast["whole_max_retreat_turns"] == pytest.approx(3.2)
    assert not fast["cycles"]
    rotation[-1]["flag0_phase_rad"] += 0.1
    with pytest.raises(ValueError, match="near-duplicate"):
        post_relaxation_turns(rotation, 2, t, t, dt_s=4e-6)
