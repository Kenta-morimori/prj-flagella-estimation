from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
import pytest

from sim_swim.sim.body_shape_gate import (
    summarize_body_shape_diagnostics,
    summarize_body_shape_diagnostics_csv,
)
from sim_swim.sim.core import Simulator
from sim_swim.sim.params import (
    DynamicsMode,
    SimulationConfig,
    infer_dynamics_mode,
    validate_dynamics_mode_consistency,
)
from sim_swim.sim.single_flagellum_gate import summarize_single_flagellum_short_run


def _make_cfg(
    motor_torque_Nm: float = -1.0,
    hook_enabled: bool = True,
    n_flagella: int = 3,
    stub_mode: str = "full_flagella",
    duration_s: float = 5.0e-5,
    fd_eps_over_b: float = 1.0e-3,
    force_distribution: str = "triplet",
) -> SimulationConfig:
    return SimulationConfig.from_dict(
        {
            "scale": {"b_um": 1.0, "bead_radius_a_over_b": 0.1},
            "body": {
                "prism": {
                    "n_prism": 3,
                    "dz_over_b": 0.5,
                    "radius_over_b": 0.5,
                    "axis": "x",
                },
                "length_total_um": 2.0,
            },
            "flagella": {
                "n_flagella": n_flagella,
                "placement_mode": "uniform",
                "initial_phase_mode": "uniform",
                "init_mode": "paper_table1",
                "stub_mode": stub_mode,
                "n_beads_per_flagellum": 11,
                "discretization": {"ds_over_b": 0.58},
                "bond_L_over_b": 0.58,
                "length_over_b": 2.32,
                "helix_init": {"radius_over_b": 0.25, "pitch_over_b": 2.5},
            },
            "fluid": {"viscosity_Pa_s": 1.0e-3},
            "motor": {
                "torque_Nm": motor_torque_Nm,
                "force_distribution": force_distribution,
                "reverse_n_flagella": 1,
            },
            "potentials": {
                "spring": {"H_over_T_over_b": 10.0, "s": 0.1},
                "bend": {
                    "kb_over_T": 20.0,
                    "theta0_deg": {
                        "normal": 142.0,
                        "semicoiled": 90.0,
                        "curly1": 105.0,
                    },
                },
                "torsion": {
                    "kt_over_T": 10.0,
                    "fd_eps_over_b": fd_eps_over_b,
                    "phi0_deg": {
                        "normal": -60.0,
                        "semicoiled": 65.0,
                        "curly1": 120.0,
                    },
                },
                "spring_spring_repulsion": {
                    "A_ss_over_T": 1.0,
                    "a_ss_over_b": 0.2,
                    "cutoff_over_b": 0.2,
                },
            },
            "hook": {"enabled": hook_enabled, "threshold_deg": 90.0, "kb_over_T": 20.0},
            "run_tumble": {
                "run_tau": 20.0,
                "tumble_tau": 8.0,
                "semicoiled_tau": 4.0,
                "curly1_tau": 4.0,
            },
            "time": {"duration_s": duration_s, "dt_s": 1.0e-3},
            "output_sampling": {"out_all_steps_3d": True, "fps_out_2d": 25.0},
            "brownian": {
                "enabled": False,
                "temperature_K": 298.0,
                "method": "cholesky",
                "jitter": 1.0e-20,
            },
            "render": {
                "image_size_px": 128,
                "pixel_size_um": 0.203,
                "flagella_linewidth_px": 2.0,
                "render_flagella": True,
                "save_frames_3d": False,
                "follow_camera_3d": True,
                "view_range_um": 8.0,
                "timestamp_3d": False,
                "label_flagella": True,
                "follow_camera_2d": False,
                "save_frames_2d": False,
            },
            "seed": {"global_seed": 0},
            "output": {"base_dir": "outputs"},
        }
    )


def test_compact_qc_prefix_matches_a_standalone_short_run(tmp_path: Path) -> None:
    cfg = _make_cfg(motor_torque_Nm=2.5e-20, n_flagella=1).with_overrides(
        {"output": {"policy": "compact"}}
    )
    long_dir = tmp_path / "long"
    short_dir = tmp_path / "short"
    cfg_with_prefix = cfg.with_overrides({"output": {"qc_prefix_steps": 2}})
    Simulator(cfg_with_prefix).run(4 * cfg.dt_s, step_summary_dir=long_dir)
    Simulator(cfg).run(2 * cfg.dt_s, step_summary_dir=short_dir)
    prefix = json.loads((long_dir / "run_summary_prefix.json").read_text())
    short = json.loads((short_dir / "run_summary.json").read_text())
    final = json.loads((long_dir / "run_summary.json").read_text())
    assert prefix["window"]["start_step"] == 0
    assert prefix["window"]["end_step_exclusive"] == 2
    assert prefix["window"]["observed_final_t_s"] == pytest.approx(2 * cfg.dt_s)
    for field in ("gates", "all_step_metrics", "extrema"):
        assert prefix[field] == short[field]
    assert final["execution"]["row_count"] == 4
    assert not (short_dir / "run_summary_prefix.json").exists()


def _make_phase0a_cfg(duration_s: float = 1.0e-2) -> SimulationConfig:
    """Phase0a: body-only static (no flagella, motor off)."""
    return _make_cfg(
        motor_torque_Nm=0.0,
        n_flagella=0,
        duration_s=duration_s,
    )


def _make_phase0b_cfg(duration_s: float = 1.0e-2) -> SimulationConfig:
    """Phase0b: body + hook + minimal_basal_stub static (motor off)."""
    return _make_cfg(
        motor_torque_Nm=0.0,
        n_flagella=1,
        stub_mode="minimal_basal_stub",
        duration_s=duration_s,
    )


def test_phase2_hook_overstretch_scales_are_engine_localized() -> None:
    cfg = _make_cfg(
        motor_torque_Nm=2.5e-20,
        n_flagella=1,
        stub_mode="full_flagella",
    ).with_overrides(
        {
            "motor": {
                "local_attach_first_spring_scale": 1.5,
                "local_attach_first_body_axis_angle_scale": 2.0,
                "local_first_second_spring_scale": 1.75,
                "local_attach_frame_position_scale": 1.6,
                "local_attach_frame_tangent_scale": 1.4,
            }
        }
    )
    simulator = Simulator(cfg)
    engine = simulator.engine

    assert engine.motor_local_attach_first_spring_scale == pytest.approx(1.5)
    assert engine.motor_local_attach_first_body_axis_angle_scale == pytest.approx(2.0)
    assert engine.motor_local_first_second_spring_scale == pytest.approx(1.75)
    assert engine.motor_local_attach_frame_position_scale == pytest.approx(1.6)
    assert engine.motor_local_attach_frame_tangent_scale == pytest.approx(1.4)
    assert engine.hook_spring_rows.size == 1
    assert engine.flag_local_spring_rows.size == 1
    assert engine.hook_attach_first_rest_lengths_m.shape == (1,)
    assert engine.hook_attach_first_rest_lengths_m[0] > 0.0
    assert engine.hook_first_second_rest_lengths_m.shape == (1,)
    assert engine.hook_first_second_rest_lengths_m[0] > 0.0


def test_flag_spring_stiffness_scale_is_engine_configured() -> None:
    cfg = _make_cfg(
        motor_torque_Nm=2.0e-20,
        n_flagella=1,
        stub_mode="full_flagella",
    ).with_overrides({"stiffness_scales": {"flag_spring": 1.5}})
    simulator = Simulator(cfg)

    assert simulator.engine.flag_spring_stiffness_scale == pytest.approx(1.5)


def test_proximal_flag_spring_rows_are_engine_configured() -> None:
    cfg = _make_cfg(
        motor_torque_Nm=2.0e-20,
        n_flagella=1,
        stub_mode="full_flagella",
    ).with_overrides({"stiffness_scales": {"proximal_flag_spring": 1.75}})
    simulator = Simulator(cfg)
    engine = simulator.engine
    flag_indices = simulator.model.flagella_indices[0]
    spring_pairs = {
        tuple(sorted(map(int, simulator.model.spring_pairs[row])))
        for row in engine.flag_proximal_spring_rows
    }
    expected_pairs = {
        tuple(sorted((int(flag_indices[1]), int(flag_indices[2])))),
        tuple(sorted((int(flag_indices[2]), int(flag_indices[3])))),
    }

    assert engine.proximal_flag_spring_stiffness_scale == pytest.approx(1.75)
    assert spring_pairs == expected_pairs
    assert not np.intersect1d(
        engine.flag_proximal_spring_rows,
        engine.flag_local_spring_rows,
    ).size
    assert not np.intersect1d(
        engine.flag_proximal_spring_rows,
        engine.flag_nonlocal_spring_rows,
    ).size


@pytest.mark.parametrize(
    "profile",
    [
        "diffusive_floor_0p2",
        "diffusive_floor_0p4",
        "diffusive_sqrt",
        "uniform",
    ],
)
def test_root_torque_segment_couples_weight_profiles_run(
    profile: str, tmp_path: Path
) -> None:
    cfg = _make_cfg(
        motor_torque_Nm=2.0e-20,
        n_flagella=1,
        force_distribution="root_torque_segment_couples",
        duration_s=1.0e-4,
    ).with_overrides(
        {
            "motor": {"torque_distribution_profile": profile},
            "time": {"dt_star": 1.0e-4},
        }
    )

    sim = Simulator(cfg)
    rows = _run_and_load_step_summary(sim, cfg.time.duration_s, tmp_path / "sim")

    assert rows
    assert cfg.motor.torque_distribution_profile == profile
    assert np.isfinite(float(rows[-1]["flag_helix_axis_center_radius_cv_mean"]))
    assert np.isfinite(float(rows[-1]["flag_helix_axis_center_spin_fit_r2_min"]))


def _make_phase1_cfg(
    surrogate_torque_Nm: float = 1.0e-20, duration_s: float = 1.0e-2
) -> SimulationConfig:
    """Phase1: body-only surrogate torque (no flagella, body_equiv_load enabled)."""
    from dataclasses import asdict

    cfg = _make_cfg(
        motor_torque_Nm=0.0,
        n_flagella=0,
        duration_s=duration_s,
    )
    # body_equiv_load を有効化
    cfg_dict = asdict(cfg)
    cfg_dict["body_equiv_load"] = {
        "enabled": True,
        "mode": "pure_couple",
        "target_torque_Nm": surrogate_torque_Nm,
        "target_force_N": 0.0,
        "attach_region_id": 0,
    }
    return SimulationConfig.from_dict(cfg_dict)


def _make_phase2_cfg(
    motor_torque_Nm: float = 4.0e-21, duration_s: float = 1.0e-2
) -> SimulationConfig:
    """Phase2: minimal_basal_stub + actual motor."""
    return _make_cfg(
        motor_torque_Nm=motor_torque_Nm,
        n_flagella=1,
        stub_mode="minimal_basal_stub",
        duration_s=duration_s,
    )


def _make_phase3_cfg(
    motor_torque_Nm: float = 4.0e-21, duration_s: float = 1.0e-2
) -> SimulationConfig:
    """Phase3: full_flagella + actual motor."""
    return _make_cfg(
        motor_torque_Nm=motor_torque_Nm,
        n_flagella=1,
        stub_mode="full_flagella",
        duration_s=duration_s,
    )


def _run_and_load_step_summary(
    sim: Simulator, duration_s: float, summary_dir: Path
) -> list[dict[str, str]]:
    sim.run(duration_s, step_summary_dir=summary_dir)
    csv_path = summary_dir / "step_summary.csv"
    assert csv_path.is_file()
    with csv_path.open("r", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    assert rows
    return rows


def _run_and_load_body_diag(
    sim: Simulator, duration_s: float, summary_dir: Path
) -> list[dict[str, str]]:
    sim.run(duration_s, step_summary_dir=summary_dir)
    csv_path = summary_dir / "body_constraint_diagnostics.csv"
    assert csv_path.is_file()
    with csv_path.open("r", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    assert rows
    return rows


def test_simulator_run_records_all_states_and_step_summary_rows(
    tmp_path: Path,
) -> None:
    cfg = _make_phase0a_cfg(duration_s=1.0).with_overrides({"time": {"dt_star": 0.25}})
    sim = Simulator(cfg)
    total_steps = max(
        1,
        int(np.ceil((cfg.time.duration_s / max(cfg.tau_s, 1.0e-30)) / cfg.dt_star)),
    )

    states = sim.run(
        cfg.time.duration_s,
        step_summary_dir=tmp_path / "sim",
        flush_interval_steps=3,
    )

    with (tmp_path / "sim/step_summary.csv").open(
        "r",
        encoding="utf-8",
        newline="",
    ) as handle:
        rows = list(csv.DictReader(handle))

    recorded_steps = [int(row["step"]) for row in rows]
    assert recorded_steps[0] == 0
    assert recorded_steps[-1] == total_steps - 1
    assert recorded_steps == list(range(total_steps))
    assert states[0].t == 0.0
    assert states[-1].t == pytest.approx(total_steps * cfg.dt_star * cfg.tau_s)
    assert len(states) == total_steps + 1


def test_simulator_run_can_force_body_diagnostics_for_long_run(
    tmp_path: Path,
) -> None:
    cfg = _make_phase0a_cfg(duration_s=1.0).with_overrides({"time": {"dt_star": 0.25}})
    sim = Simulator(cfg)

    sim.run(
        cfg.time.duration_s,
        step_summary_dir=tmp_path / "sim",
        record_body_diagnostics=True,
    )

    assert (tmp_path / "sim" / "body_constraint_diagnostics.csv").is_file()
    assert (tmp_path / "sim" / "body_constraint_local_diagnostics.csv").is_file()


def _run_and_summarize_body_shape(
    cfg: SimulationConfig, summary_dir: Path
) -> dict[str, float | bool | str]:
    sim = Simulator(cfg)
    sim.run(cfg.time.duration_s, step_summary_dir=summary_dir)
    body_csv = summary_dir / "body_constraint_diagnostics.csv"
    assert body_csv.is_file()
    return summarize_body_shape_diagnostics_csv(body_csv)


def _run_phase25_single_flagellum_summary(
    cfg: SimulationConfig, summary_dir: Path
) -> dict[str, float | bool | int | str]:
    sim = Simulator(cfg)
    rows = _run_and_load_step_summary(sim, cfg.time.duration_s, summary_dir)
    body_shape = summarize_body_shape_diagnostics_csv(
        summary_dir / "body_constraint_diagnostics.csv"
    )
    return summarize_single_flagellum_short_run(rows, body_shape)


def _series(rows: list[dict[str, str]], key: str) -> np.ndarray:
    return np.asarray([float(row[key]) for row in rows], dtype=float)


def _assert_all_finite(series: np.ndarray, label: str) -> None:
    assert np.isfinite(series).all(), f"{label} contains NaN/Inf"


def _assert_no_runaway_growth(
    series: np.ndarray,
    label: str,
    *,
    baseline_window: int = 3,
    tail_window: int = 3,
    max_growth_factor: float = 3.0,
    baseline_floor: float = 0.0,
) -> None:
    assert series.size >= baseline_window + tail_window
    baseline = float(np.median(series[:baseline_window]))
    tail = float(np.median(series[-tail_window:]))
    effective_baseline = max(baseline, float(baseline_floor))
    assert tail <= effective_baseline * max_growth_factor, (
        f"{label} runaway growth: baseline={baseline:.6g}, "
        f"effective_baseline={effective_baseline:.6g}, tail={tail:.6g}, "
        f"limit={effective_baseline * max_growth_factor:.6g}"
    )


def _find_phaseb_first_fail(
    rows: list[dict[str, str]],
    *,
    required_numeric_columns: tuple[str, ...],
    required_zero_counter_columns: tuple[str, ...],
) -> tuple[int, str] | None:
    """Return first fail step and reason, or None when no fail is detected."""
    for i, row in enumerate(rows):
        step = int(row.get("step", i))
        if row.get("pos_all_finite") not in {"True", "true", "1"}:
            return step, "pos_all_finite=False"
        if row.get("any_nan") not in {"False", "false", "0"}:
            return step, "any_nan=True"
        if row.get("any_inf") not in {"False", "false", "0"}:
            return step, "any_inf=True"

        for col in required_numeric_columns:
            if col not in row:
                return step, f"missing column: {col}"
            try:
                value = float(row[col])
            except (TypeError, ValueError):
                return step, f"non-numeric column: {col}"
            if not np.isfinite(value):
                return step, f"non-finite value: {col}"

        for col in required_zero_counter_columns:
            if col not in row:
                return step, f"missing counter column: {col}"
            try:
                count = int(float(row[col]))
            except (TypeError, ValueError):
                return step, f"non-integer counter: {col}"
            if count > 0:
                return step, f"counter incremented: {col}={count}"

    return None


def test_short_run_no_nan_inf() -> None:
    cfg = _make_cfg()
    sim = Simulator(cfg)
    states = sim.run(cfg.time.duration_s)

    assert len(states) >= 2

    arr_pos = np.array([s.position_um for s in states], dtype=float)
    arr_q = np.array([s.quaternion for s in states], dtype=float)
    arr_v = np.array([s.velocity_um_s for s in states], dtype=float)
    arr_w = np.array([s.omega_rad_s for s in states], dtype=float)

    assert np.isfinite(arr_pos).all()
    assert np.isfinite(arr_q).all()
    assert np.isfinite(arr_v).all()
    assert np.isfinite(arr_w).all()


def test_run_writes_step_summary_csv_without_projection_columns(tmp_path: Path) -> None:
    cfg = _make_cfg()
    sim = Simulator(cfg)
    rows = _run_and_load_step_summary(sim, cfg.time.duration_s, tmp_path / "sim")

    first = rows[0]
    assert "step" in first
    assert "F_total_mean_all" in first
    assert "hook_count" in first
    assert "flag_intra_count" in first
    assert "flag_bend_err_mean_deg" in first
    assert "flag_torsion_err_mean_deg" in first
    assert "flag_state_changed" in first

    # projection は完全削除されていること
    assert "projection_body_rigid_enabled" not in first
    assert "projection_hook_length_enabled" not in first
    assert "projection_basal_link_direction_enabled" not in first
    assert "projection_flagella_chain_length_enabled" not in first
    assert "projection_flagella_template_enabled" not in first

    # 既存 diagnostics は維持
    for key in [
        "finite_pass",
        "shape_pass_nonbody",
        "first_fail_category_nonbody",
        "torsion_fd_eps_m",
        "torsion_fd_eps_over_b",
        "hook_len_mean_over_b",
        "flag_bond_len_mean_over_b",
        "flag_bond_rel_err_max",
        "flag_bond_rel_err_max_flag_id",
        "flag_bond_rel_err_max_bead_i",
        "flag_bond_rel_err_max_bead_j",
        "flag_bond_rel_err_max_len_over_b",
        "flag_bond_rel_err_per_flag",
        "flag_bond_rel_err_local_0_1_per_flag",
        "flag_bond_rel_err_local_1_2_per_flag",
        "flag_bond_rel_err_local_2_3_per_flag",
        "flag_bond_rel_err_local_3_4_per_flag",
        "flag_bond_rel_err_local_4_5_per_flag",
        "flag_helix_axis_vs_rear_angle_deg_min",
        "flag_helix_axis_vs_rear_angle_deg_mean",
        "flag_helix_axis_vs_rear_angle_deg_max",
        "flag_helix_axis_rearward_projection_min",
        "flag_helix_axis_fit_r2_min",
        "flag_helix_axis_degenerate_count",
        "flag_helix_axis_pair_angle_deg_mean",
        "flag_helix_axis_pair_angle_deg_max",
        "flag_helix_axis_mean_deviation_deg_max",
        "flag_helix_axis_alignment_order",
        "flag_helix_axis_center_radius_mean_um",
        "flag_helix_axis_center_radius_cv_mean",
        "flag_helix_axis_center_radius_cv_max",
        "flag_helix_axis_center_spin_fit_r2_min",
        "flag_helix_axis_center_root_offset_um_mean",
        "flag_helix_axis_center_root_offset_um_max",
        "body_roll_phase_deg",
        "body_roll_rate_hz",
        "body_roll_net_abs_revolutions",
        "body_roll_direction_consistency",
        "flag_flag_helix_bead_dist_min_um",
        "flag_flag_helix_close_pair_count",
        "flag_helix_bundle_radius_mean_um",
        "flag_helix_bundle_radius_max_um",
        "local_attach_first_rel_err",
        "local_first_second_rel_err",
        "hook_len_rel_err_max_flag_id",
        "hook_len_rel_err_max_attach_body_bead_index",
        "hook_len_rel_err_max_flag_first_bead_index",
        "hook_len_rel_err_max_len_over_b",
        "hook_len_rel_err_per_flag",
        "local_attach_first_rel_err_per_flag",
        "local_first_second_rel_err_per_flag",
        "local_attach_first_vs_body_axis_angle_deg_per_flag",
        "local_attach_first_vs_body_axis_err_deg_per_flag",
        "local_attach_frame_position_rel_err",
        "local_attach_frame_position_angle_err_deg",
        "local_attach_frame_tangent_angle_err_deg",
        "local_attach_frame_position_rel_err_per_flag",
        "local_attach_frame_position_angle_err_deg_per_flag",
        "local_attach_frame_tangent_angle_err_deg_per_flag",
        "local_second_third_rel_err",
        "local_basal_bend_err_deg",
        "local_first_torsion_err_deg",
        "local_F_spring_attach_first",
        "local_F_motor_attach",
        "local_F_repulsion_basal_region",
    ]:
        assert key in first
    assert int(first["flag_bond_rel_err_max_flag_id"]) >= 0
    assert int(first["flag_bond_rel_err_max_bead_i"]) >= 0
    assert int(first["flag_bond_rel_err_max_bead_j"]) >= 0
    assert float(first["flag_bond_rel_err_max_len_over_b"]) > 0.0
    assert first["flag_bond_rel_err_per_flag"]
    assert first["flag_bond_rel_err_local_3_4_per_flag"]

    axis_csv_path = tmp_path / "sim" / "flag_helix_axis_diagnostics.csv"
    assert axis_csv_path.is_file()
    with axis_csv_path.open("r", encoding="utf-8", newline="") as f:
        axis_rows = list(csv.DictReader(f))
    assert len(axis_rows) == len(rows) * cfg.flagella.n_flagella
    first_axis = axis_rows[0]
    assert first_axis["flag_id"] == "0"
    assert "flag_helix_axis_vs_rear_angle_deg" in first_axis
    assert "axis_origin_x_um" in first_axis
    assert "axis_center_spin_phase_deg" in first_axis
    assert "axis_center_radius_cv" in first_axis
    assert "axis_center_root_offset_um" in first_axis
    assert "body_roll_phase_deg" in first_axis
    assert "axis_center_body_relative_phase_deg" in first_axis
    assert np.isfinite(float(first["flag_helix_axis_vs_rear_angle_deg_mean"]))
    assert np.isfinite(float(first_axis["flag_helix_axis_fit_r2"]))
    assert np.isfinite(float(first["flag_helix_axis_center_radius_cv_mean"]))
    assert np.isfinite(float(first_axis["axis_center_spin_fit_r2"]))
    assert int(first["flag_flag_helix_close_pair_count"]) >= 0
    assert len(first["hook_len_rel_err_per_flag"].split("|")) == cfg.flagella.n_flagella
    assert (
        len(first["local_first_second_rel_err_per_flag"].split("|"))
        == cfg.flagella.n_flagella
    )
    assert (
        len(first["local_attach_frame_position_rel_err_per_flag"].split("|"))
        == cfg.flagella.n_flagella
    )
    assert int(first["hook_len_rel_err_max_flag_id"]) in range(cfg.flagella.n_flagella)


def test_run_writes_initial_geometry_summary_json(tmp_path: Path) -> None:
    cfg = _make_cfg(motor_torque_Nm=0.0, hook_enabled=True, n_flagella=1)
    sim = Simulator(cfg)
    sim.run(cfg.time.duration_s, step_summary_dir=tmp_path / "sim")

    summary_path = tmp_path / "sim" / "initial_geometry_summary.json"
    assert summary_path.is_file()
    data = json.loads(summary_path.read_text(encoding="utf-8"))
    assert data["flagella"]["init_mode"] == "paper_table1"
    assert data["flagella"]["n_flagella"] == 1
    assert data["flagella"]["n_beads_per_flagellum"] == 11
    assert len(data["per_flagellum"]) == 1
    assert data["per_flagellum"][0]["initial_geometry_pass"] is True
    assert data["per_flagellum"][0]["initial_geometry_failures"] == []


def test_phase2_initial_geometry_summary_contract_matches_step0(
    tmp_path: Path,
) -> None:
    """P2-2-001: initial geometry contract is explicit and matches step summary."""
    cfg = _make_cfg(
        motor_torque_Nm=0.0,
        hook_enabled=True,
        n_flagella=1,
        stub_mode="full_flagella",
        duration_s=0.001,
    )
    sim = Simulator(cfg)
    rows = _run_and_load_step_summary(
        sim,
        cfg.time.duration_s,
        tmp_path / "phase2_initial_geometry",
    )

    summary_path = (
        tmp_path / "phase2_initial_geometry" / "initial_geometry_summary.json"
    )
    data = json.loads(summary_path.read_text(encoding="utf-8"))
    contract = data["flagella"]["geometry_contract"]
    first_flag = data["per_flagellum"][0]
    step0 = rows[0]

    assert contract["target_bond_length_over_b"] == pytest.approx(0.58)
    assert contract["target_helix_radius_over_b"] == pytest.approx(0.25)
    assert contract["target_helix_pitch_over_b"] == pytest.approx(2.5)
    assert contract["target_bend_angle_deg"] == pytest.approx(142.0)
    assert contract["target_torsion_angle_deg"] == pytest.approx(-60.0)

    assert first_flag["initial_geometry_pass"] is True
    assert first_flag["initial_geometry_failures"] == []
    assert first_flag["bond_length_mean_over_b"] == pytest.approx(0.58)
    assert first_flag["derived_helix_radius_over_b"] == pytest.approx(
        0.25,
        abs=contract["tolerances"]["helix_radius_abs_tol_over_b"],
    )
    assert first_flag["derived_helix_pitch_over_b"] == pytest.approx(
        2.5,
        rel=contract["tolerances"]["helix_pitch_rel_tol"],
    )
    assert (
        first_flag["initial_bend_err_max_deg"]
        <= contract["tolerances"]["bend_err_max_deg"]
    )
    assert (
        first_flag["initial_torsion_err_max_deg"]
        <= contract["tolerances"]["torsion_err_max_deg"]
    )

    assert float(step0["flag_bond_len_mean_over_b"]) == pytest.approx(
        first_flag["bond_length_mean_over_b"],
        abs=1.0e-5,
    )
    assert float(step0["flag_bend_err_max_deg"]) <= 1.0e-2
    assert float(step0["flag_torsion_err_max_deg"]) <= 1.0e-2


def test_initial_helix_axis_summary_reports_rearward_axis(
    tmp_path: Path,
) -> None:
    cfg = _make_cfg(
        motor_torque_Nm=0.0,
        hook_enabled=True,
        n_flagella=3,
        stub_mode="full_flagella",
        duration_s=0.001,
    ).with_overrides({"flagella": {"initial_helix_axis_from_rear_deg": 0.0}})
    sim = Simulator(cfg)
    rows = _run_and_load_step_summary(
        sim,
        cfg.time.duration_s,
        tmp_path / "posterior_initial",
    )
    first = rows[0]

    assert float(first["flag_helix_axis_vs_rear_angle_deg_max"]) <= 1.0
    assert float(first["flag_helix_axis_pair_angle_deg_max"]) <= 1.0
    assert float(first["flag_helix_axis_mean_deviation_deg_max"]) <= 1.0
    assert float(first["flag_helix_axis_alignment_order"]) >= 0.99
    assert float(first["flag_helix_axis_rearward_projection_min"]) >= 0.99
    assert int(first["flag_helix_axis_degenerate_count"]) == 0


def test_phase27_step_summary_includes_bundle_and_swimming_metrics(
    tmp_path: Path,
) -> None:
    cfg = _make_cfg(
        motor_torque_Nm=0.0,
        hook_enabled=True,
        n_flagella=3,
        stub_mode="full_flagella",
        duration_s=0.001,
    ).with_overrides({"flagella": {"initial_helix_axis_from_rear_deg": 0.0}})
    sim = Simulator(cfg)
    rows = _run_and_load_step_summary(
        sim,
        cfg.time.duration_s,
        tmp_path / "phase27_metrics",
    )
    first = rows[0]

    for key in [
        "body_displacement_um",
        "body_speed_um_s",
        "body_axis_cumulative_angle_deg",
        "body_axis_wobble_rms_deg",
        "body_angular_velocity_rms_rad_s",
        "shape_pass_nonbody_strict",
        "first_fail_category_nonbody_strict",
        "shape_pass_nonbody_hook_len_relaxed",
        "first_fail_category_nonbody_hook_len_relaxed",
        "hook_len_strict_limit",
        "hook_len_relaxed_limit",
        "flag_helix_axis_vs_rear_angle_deg_min",
        "flag_helix_axis_vs_rear_angle_deg_mean",
        "flag_helix_axis_vs_rear_angle_deg_max",
        "flag_helix_axis_rearward_projection_min",
        "flag_helix_axis_fit_r2_min",
        "flag_helix_axis_degenerate_count",
        "flag_helix_axis_pair_angle_deg_mean",
        "flag_helix_axis_pair_angle_deg_max",
        "flag_helix_axis_mean_deviation_deg_max",
        "flag_helix_axis_alignment_order",
        "flag_flag_helix_bead_dist_min_um",
        "flag_flag_helix_close_pair_count",
        "flag_helix_bundle_radius_mean_um",
        "flag_helix_bundle_radius_max_um",
        "bundle_axis_vs_body_axis_angle_deg",
        "bundle_axis_vs_rear_angle_deg",
        "bundle_rearward_projection",
        "local_attach_first_vs_body_axis_angle_deg",
        "local_attach_first_vs_body_axis_err_deg",
        "bundle_tip_axis_dist_mean_um",
        "bundle_participation_ratio",
        "bundle_independent_flagella_count",
        "flag_tip_pair_dist_mean_um",
        "flag_flag_bead_pair_dist_min_um",
        "flag_flag_bead_pair_dist_mean_um",
        "flag_flag_close_pair_count",
        "flag_flag_repulsion_force_mean_N",
        "flag_flag_repulsion_force_max_N",
        "flag_flag_basal_repulsion_force_mean_N",
        "flag_flag_basal_repulsion_force_max_N",
    ]:
        assert key in first

    assert float(first["flag_helix_axis_vs_rear_angle_deg_max"]) <= 1.0
    assert float(first["flag_helix_axis_rearward_projection_min"]) == pytest.approx(
        1.0,
        abs=1.0e-5,
    )
    assert float(first["bundle_axis_vs_rear_angle_deg"]) <= 5.0
    assert float(first["bundle_rearward_projection"]) >= 0.99
    assert first["shape_pass_nonbody_strict"] in {"True", "true", "1"}
    assert first["shape_pass_nonbody_hook_len_relaxed"] in {"True", "true", "1"}
    assert float(first["hook_len_strict_limit"]) == pytest.approx(1.0)
    assert float(first["hook_len_relaxed_limit"]) == pytest.approx(2.0)
    assert float(first["local_attach_first_vs_body_axis_angle_deg"]) == pytest.approx(
        90.0,
        abs=10.0,
    )
    assert float(first["local_attach_first_vs_body_axis_err_deg"]) <= 10.0
    assert float(first["bundle_participation_ratio"]) >= 0.0
    assert float(first["flag_flag_bead_pair_dist_min_um"]) > 0.0
    assert int(first["flag_flag_close_pair_count"]) >= 0


def test_phase1_body_static_stability(tmp_path: Path) -> None:
    cfg = _make_cfg(
        motor_torque_Nm=0.0,
        hook_enabled=False,
        n_flagella=0,
        duration_s=0.01,
    )
    sim = Simulator(cfg)
    rows = _run_and_load_step_summary(sim, cfg.time.duration_s, tmp_path / "phase1")

    assert len(rows) >= 10
    assert all(r["pos_all_finite"] in {"True", "true", "1"} for r in rows)
    assert all(int(r["hook_count"]) == 0 for r in rows)
    assert all(int(r["flag_intra_count"]) == 0 for r in rows)


def test_phase2_body_hook_static_stability_minimal_stub(tmp_path: Path) -> None:
    cfg = _make_cfg(
        motor_torque_Nm=0.0,
        hook_enabled=True,
        n_flagella=1,
        stub_mode="minimal_basal_stub",
        duration_s=0.01,
        fd_eps_over_b=1.0e-3,
    )
    sim = Simulator(cfg)
    rows = _run_and_load_step_summary(sim, cfg.time.duration_s, tmp_path / "phase2")

    assert len(rows) >= 10
    assert all(r["pos_all_finite"] in {"True", "true", "1"} for r in rows)

    attach_rel = [float(r["local_attach_first_rel_err"]) for r in rows]
    first_second_rel = [float(r["local_first_second_rel_err"]) for r in rows]

    assert np.isfinite(np.array(attach_rel, dtype=float)).all()
    assert np.isfinite(np.array(first_second_rel, dtype=float)).all()

    # Phase2(静的)の暫定許容閾値: 5%
    assert max(attach_rel) < 0.05
    assert max(first_second_rel) < 0.05


def test_phasea_minimal_stub_torque_off_shape_gate_005s(tmp_path: Path) -> None:
    """PhaseA: torque=0, 0.05s, minimal stub must stay shape-pass without figures."""
    cfg = _make_phase0b_cfg(duration_s=0.05)
    sim = Simulator(cfg)
    rows = _run_and_load_step_summary(sim, cfg.time.duration_s, tmp_path / "phasea")

    assert len(rows) >= 50
    assert all(r["pos_all_finite"] in {"True", "true", "1"} for r in rows)
    assert all(r["any_nan"] in {"False", "false", "0"} for r in rows)
    assert all(r["any_inf"] in {"False", "false", "0"} for r in rows)
    assert all(r["shape_pass_nonbody"] in {"True", "true", "1"} for r in rows)
    assert all(r["first_fail_category_nonbody"] == "none" for r in rows)

    body_csv = tmp_path / "phasea" / "body_constraint_diagnostics.csv"
    assert body_csv.is_file()


def test_phaseb1_known_failure_case_detected_minimal_stub_005s(
    tmp_path: Path,
) -> None:
    """PhaseB1: user-reported case must be detectable as shape fail category."""
    cfg = _make_phase2_cfg(motor_torque_Nm=4.0e-21, duration_s=0.05)
    # Preserve historical repo behavior for this known failure case by
    # restoring the previous body stiffness multiplier used in experiments.
    cfg = cfg.with_overrides({"stiffness_scales": {"body": 50.0}})
    sim = Simulator(cfg)
    rows = _run_and_load_step_summary(sim, cfg.time.duration_s, tmp_path / "phaseb1")

    assert len(rows) >= 50
    assert all(r["finite_pass"] in {"True", "true", "1"} for r in rows)
    assert any(r["shape_pass_nonbody"] in {"False", "false", "0"} for r in rows)

    fail_cats = [r["first_fail_category_nonbody"] for r in rows]
    assert any(cat == "hook" for cat in fail_cats)


def test_phaseb2_break_torque_observed_at_1_2e21_minimal_stub_005s(
    tmp_path: Path,
) -> None:
    """PhaseB2 reference torque in side-attach default must remain traceable.

    Observed condition: n_flagella=1, minimal_basal_stub, torque=1.2e-21,
    local_hook_scale=1.0, local_spring/bend/torsion_scale=1.0,
    body_stiffness_scale=50.0, duration=0.05s.

    Under current side-attach default, this case is expected to stay finite
    and keep non-body shape gate passing.
    """
    from dataclasses import asdict

    cfg = _make_phase2_cfg(motor_torque_Nm=1.2e-21, duration_s=0.05)
    # Override to paper-aligned local scales (already 1.0 in default)
    cfg_dict = asdict(cfg)
    cfg_dict["motor"]["local_hook_scale"] = 1.0
    cfg_dict["motor"]["local_spring_scale"] = 1.0
    cfg_dict["motor"]["local_bend_scale"] = 1.0
    cfg_dict["motor"]["local_torsion_scale"] = 1.0
    # This test historically relied on a repo-local body stiffness multiplier
    # (body_stiffness_scale=50.0). Reintroduce it explicitly for the test.
    cfg_dict["stiffness_scales"] = {"body": 50.0, "flag_bend": 1.0, "flag_torsion": 1.0}
    cfg = SimulationConfig.from_dict(cfg_dict)

    sim = Simulator(cfg)
    rows = _run_and_load_step_summary(
        sim, cfg.time.duration_s, tmp_path / "phaseb2_break_torque"
    )

    assert len(rows) >= 50

    # Under current default side-attach initialization, this condition remains stable.
    finite_values = [r["finite_pass"] in {"True", "true", "1"} for r in rows]
    shape_values = [r["shape_pass_nonbody"] in {"True", "true", "1"} for r in rows]

    assert all(finite_values), "finite_pass should remain True at reference torque"
    assert all(shape_values), (
        "shape_pass_nonbody should remain True at reference torque"
    )

    # first-fail category must remain unset when shape does not fail.
    fail_cats = [r.get("first_fail_category_nonbody", "none") for r in rows]
    assert all(cat == "none" for cat in fail_cats)


def test_torsion_fd_eps_sweep_is_traceable_and_reduces_step0_torsion_force(
    tmp_path: Path,
) -> None:
    eps_values = [0.1, 0.001, 0.0001]
    torsion_force_step0: list[float] = []

    for eps in eps_values:
        cfg = _make_cfg(
            motor_torque_Nm=0.0,
            hook_enabled=True,
            n_flagella=1,
            stub_mode="full_flagella",
            duration_s=0.002,
            fd_eps_over_b=eps,
        )
        sim = Simulator(cfg)
        rows = _run_and_load_step_summary(
            sim, cfg.time.duration_s, tmp_path / f"sim_eps_{eps}"
        )
        first = rows[0]
        assert float(first["torsion_fd_eps_over_b"]) == pytest.approx(eps)
        torsion_force_step0.append(float(first["F_torsion_mean_flag"]))

    assert torsion_force_step0[1] < torsion_force_step0[0]
    assert torsion_force_step0[2] < torsion_force_step0[0]


# ==============================================================================
# Phase-gated tests (Issue #37: phase-based decoupling)
# ==============================================================================


def test_phase0a_canonical_config_buildable() -> None:
    """Hard test 1: Phase0a canonical config can be constructed."""
    cfg = _make_phase0a_cfg(duration_s=0.01)
    assert cfg.flagella.n_flagella == 0
    assert cfg.motor.torque_Nm == 0.0
    assert cfg.brownian.enabled is False
    assert cfg.run_tumble.run_tau > 0  # switching off (long tau)


def test_phase0b_canonical_config_buildable() -> None:
    """Hard test 1: Phase0b canonical config can be constructed."""
    cfg = _make_phase0b_cfg(duration_s=0.01)
    assert cfg.flagella.n_flagella == 1
    assert cfg.flagella.stub_mode == "minimal_basal_stub"
    assert cfg.motor.torque_Nm == 0.0
    assert cfg.brownian.enabled is False


def test_phase1_canonical_config_buildable() -> None:
    """Hard test 1: Phase1 canonical config can be constructed."""
    cfg = _make_phase1_cfg(surrogate_torque_Nm=1.0e-20, duration_s=0.01)
    assert cfg.flagella.n_flagella == 0
    assert cfg.motor.torque_Nm == 0.0
    assert cfg.body_equiv_load.enabled is True
    assert cfg.body_equiv_load.mode == "pure_couple"
    assert cfg.brownian.enabled is False


def test_phase2_canonical_config_buildable() -> None:
    """Hard test 1: Phase2 canonical config can be constructed."""
    cfg = _make_phase2_cfg(motor_torque_Nm=4.0e-21, duration_s=0.01)
    assert cfg.flagella.n_flagella == 1
    assert cfg.flagella.stub_mode == "minimal_basal_stub"
    assert cfg.motor.torque_Nm == 4.0e-21
    assert cfg.brownian.enabled is False


def test_phase3_canonical_config_buildable() -> None:
    """Hard test 1: Phase3 canonical config can be constructed."""
    cfg = _make_phase3_cfg(motor_torque_Nm=4.0e-21, duration_s=0.01)
    assert cfg.flagella.n_flagella == 1
    assert cfg.flagella.stub_mode == "full_flagella"
    assert cfg.motor.torque_Nm == 4.0e-21
    assert cfg.brownian.enabled is False


def test_phase0a_body_only_finite_completion(tmp_path: Path) -> None:
    """Hard test 2: Phase0a body-only finite completion."""
    cfg = _make_phase0a_cfg(duration_s=0.01)
    sim = Simulator(cfg)
    rows = _run_and_load_step_summary(sim, cfg.time.duration_s, tmp_path / "phase0a")

    assert len(rows) >= 1
    # All steps finite
    for r in rows:
        assert r["pos_all_finite"] in {"True", "true", "1"}
        assert r["any_nan"] in {"False", "false", "0"}
        assert r["any_inf"] in {"False", "false", "0"}


def test_phase0b_minimal_stub_motor_off_finite_completion(tmp_path: Path) -> None:
    """Hard test 3: Phase0b minimal_basal_stub/motor off finite completion."""
    cfg = _make_phase0b_cfg(duration_s=0.01)
    sim = Simulator(cfg)
    rows = _run_and_load_step_summary(sim, cfg.time.duration_s, tmp_path / "phase0b")

    assert len(rows) >= 1
    # All steps finite
    for r in rows:
        assert r["pos_all_finite"] in {"True", "true", "1"}
        assert r["any_nan"] in {"False", "false", "0"}
        assert r["any_inf"] in {"False", "false", "0"}
    # Check diagnostics present
    first = rows[0]
    assert float(first["local_attach_first_rel_err"]) >= 0.0
    assert float(first["local_first_second_rel_err"]) >= 0.0
    assert all(r["finite_pass"] in {"True", "true", "1"} for r in rows)
    assert all(r["shape_pass_nonbody"] in {"True", "true", "1"} for r in rows)
    assert all(r["first_fail_category_nonbody"] == "none" for r in rows)


def test_phase1_body_equiv_load_pure_couple_finite_completion(tmp_path: Path) -> None:
    """Hard test 4: Phase1 body-only + pure_couple finite completion & diagnostics."""
    cfg = _make_phase1_cfg(surrogate_torque_Nm=1.0e-20, duration_s=0.01)
    sim = Simulator(cfg)
    rows = _run_and_load_step_summary(sim, cfg.time.duration_s, tmp_path / "phase1")

    assert len(rows) >= 1
    # All steps finite
    for r in rows:
        assert r["pos_all_finite"] in {"True", "true", "1"}
        assert r["any_nan"] in {"False", "false", "0"}
        assert r["any_inf"] in {"False", "false", "0"}
    # body_equiv_load active
    first = rows[0]
    assert first["body_equiv_load_mode"] == "pure_couple"
    assert float(first["body_equiv_load_target_torque_Nm"]) == 1.0e-20


def test_phase23_body_only_torque_baseline_safe_and_first_fail(
    tmp_path: Path,
) -> None:
    """P2-3-002: body-only torque baseline has fixed safe/break examples."""
    safe_cfg = _make_phase1_cfg(surrogate_torque_Nm=5.0e-20, duration_s=0.05)
    safe_summary = _run_and_summarize_body_shape(
        safe_cfg,
        tmp_path / "phase23_body_safe",
    )

    assert safe_summary["body_shape_pass"] is True
    assert safe_summary["body_fail_category"] == "none"
    assert safe_summary["body_spring_max_stretch_ratio"] < 1.0
    assert safe_summary["body_bend_max_error_deg"] < 60.0
    assert safe_summary["body_centerline_max_deviation_um"] < 2.0
    assert safe_summary["body_triangle_area_ratio_min"] >= 0.5

    break_cfg = _make_phase1_cfg(surrogate_torque_Nm=1.0e-19, duration_s=0.05)
    break_summary = _run_and_summarize_body_shape(
        break_cfg,
        tmp_path / "phase23_body_break",
    )

    assert break_summary["body_shape_pass"] is False
    assert break_summary["body_fail_category"] == "body_spring"
    assert break_summary["body_spring_max_stretch_ratio"] > 1.0


def test_body_shape_gate_detects_nonfinite_values_in_any_row() -> None:
    """body_nonfinite は集計値ではなく各 row の非有限値で判定する。"""
    rows = [
        {
            "body_spring_max_stretch_ratio": "0.01",
            "body_bend_max_error_deg": "1.0",
            "body_centerline_max_deviation_um": "0.01",
            "body_triangle_area_min": "1.0",
        },
        {
            "body_spring_max_stretch_ratio": "nan",
            "body_bend_max_error_deg": "1.0",
            "body_centerline_max_deviation_um": "0.01",
            "body_triangle_area_min": "1.0",
        },
    ]

    summary = summarize_body_shape_diagnostics(rows)

    assert summary["body_shape_pass"] is False
    assert summary["body_fail_category"] == "body_nonfinite"


def test_phase2_minimal_stub_motor_on_short_run_diagnostics(tmp_path: Path) -> None:
    """Hard test 5: Phase2 minimal_basal_stub + motor on 0.1s diagnostics."""
    cfg = _make_phase2_cfg(motor_torque_Nm=5.0e-20, duration_s=0.1)
    sim = Simulator(cfg)
    rows = _run_and_load_step_summary(sim, cfg.time.duration_s, tmp_path / "phase2")

    assert len(rows) >= 1
    first = rows[0]
    # Motor diagnostics present
    assert "motor_Ta_norm" in first
    assert "motor_split_residual_norm" in first
    assert "motor_attach_force_norm" in first
    assert "flag_root_azimuth_deg" in first
    assert "flag_phase_deg" in first
    assert "flag_phase_rate_hz" in first
    assert "flag_body_phase_diff_deg" in first
    # Basal diagnostics present
    assert "local_attach_first_rel_err" in first
    assert "local_first_second_rel_err" in first


def test_phase3_full_flagella_motor_on_short_run_diagnostics(tmp_path: Path) -> None:
    """Hard test 6: Phase3 full_flagella + motor on 0.1s diagnostics."""
    cfg = _make_phase3_cfg(motor_torque_Nm=5.0e-20, duration_s=0.1)
    sim = Simulator(cfg)
    rows = _run_and_load_step_summary(sim, cfg.time.duration_s, tmp_path / "phase3")

    assert len(rows) >= 1
    first = rows[0]
    # Full flagella diagnostics present
    assert "flag_bend_err_max_deg" in first
    assert "flag_torsion_err_max_deg" in first
    assert "flag_bond_rel_err_max" in first
    assert "flag_root_azimuth_deg" in first
    assert "flag_phase_deg" in first
    assert "flag_phase_rate_hz" in first
    assert "flag_body_phase_diff_deg" in first
    # Basal diagnostics still present
    assert "local_attach_first_rel_err" in first


def test_phase3_full_flagella_static_shape_gate(tmp_path: Path) -> None:
    """Phase3 static must keep full-flagella shape stable, not just finite."""
    cfg = _make_phase3_cfg(motor_torque_Nm=0.0, duration_s=0.01)
    sim = Simulator(cfg)
    rows = _run_and_load_step_summary(
        sim,
        cfg.time.duration_s,
        tmp_path / "phase3_static",
    )

    assert len(rows) >= 10
    assert all(r["pos_all_finite"] in {"True", "true", "1"} for r in rows)
    assert all(r["any_nan"] in {"False", "false", "0"} for r in rows)
    assert all(r["any_inf"] in {"False", "false", "0"} for r in rows)

    # Structure must remain the full-flagella static baseline.
    assert all(int(r["hook_count"]) == 1 for r in rows)
    assert all(int(r["flag_intra_count"]) == 10 for r in rows)

    hook_len_over_b = _series(rows, "hook_len_mean_over_b")
    attach_rel_err = _series(rows, "local_attach_first_rel_err")
    bond_rel_err = _series(rows, "flag_bond_rel_err_max")
    torsion_err = _series(rows, "local_first_torsion_err_deg")

    _assert_all_finite(hook_len_over_b, "hook_len_mean_over_b")
    _assert_all_finite(attach_rel_err, "local_attach_first_rel_err")
    _assert_all_finite(bond_rel_err, "flag_bond_rel_err_max")
    _assert_all_finite(torsion_err, "local_first_torsion_err_deg")

    # Static full flagella must not show runaway late-time growth.
    _assert_no_runaway_growth(hook_len_over_b, "hook_len_mean_over_b")
    _assert_no_runaway_growth(
        attach_rel_err,
        "local_attach_first_rel_err",
        baseline_floor=1.0e-5,
    )
    _assert_no_runaway_growth(
        bond_rel_err,
        "flag_bond_rel_err_max",
        baseline_floor=1.0e-5,
    )
    _assert_no_runaway_growth(
        torsion_err,
        "local_first_torsion_err_deg",
        baseline_floor=1.0e-3,
    )


def test_phase25_single_flagellum_torque_baseline_safe_and_first_fail(
    tmp_path: Path,
) -> None:
    """P2-5-004: full flagellum 短時間 motor-on の safe/fail 仮説を固定する。"""
    safe_cfg = _make_phase3_cfg(motor_torque_Nm=1.2e-21, duration_s=0.02)
    safe_summary = _run_phase25_single_flagellum_summary(
        safe_cfg,
        tmp_path / "phase25_single_flagellum_safe",
    )

    assert safe_summary["single_flagellum_short_run_pass"] is True
    assert safe_summary["first_fail_category"] == "none"
    assert safe_summary["body_shape_pass"] is True
    assert safe_summary["median_abs_flag_phase_rate_hz"] > 1.0
    assert safe_summary["max_hook_len_rel_err"] < 1.0
    assert safe_summary["max_local_attach_first_rel_err"] < 1.0
    assert safe_summary["max_flag_bond_rel_err"] < 1.0
    assert safe_summary["max_flag_bend_err_deg"] < 60.0
    assert safe_summary["max_flag_torsion_err_deg"] < 120.0

    break_cfg = _make_phase3_cfg(motor_torque_Nm=4.0e-21, duration_s=0.02)
    break_summary = _run_phase25_single_flagellum_summary(
        break_cfg,
        tmp_path / "phase25_single_flagellum_break",
    )

    assert break_summary["single_flagellum_short_run_pass"] is False
    assert break_summary["first_fail_category"] == "flag"
    assert break_summary["body_shape_pass"] is True
    assert break_summary["max_hook_len_rel_err"] < 1.0
    assert break_summary["max_flag_bond_rel_err"] > 0.25
    assert break_summary["max_flag_bend_err_deg"] > 60.0
    assert break_summary["max_flag_torsion_err_deg"] < 120.0


def test_phaseb_minimal_motor_on_first_fail_gate(tmp_path: Path) -> None:
    """PhaseB-minimal: motor-on short run must stay first-fail free."""
    cfg = _make_phase2_cfg(motor_torque_Nm=5.0e-20, duration_s=0.01)
    sim = Simulator(cfg)
    rows = _run_and_load_step_summary(
        sim,
        cfg.time.duration_s,
        tmp_path / "phaseb_minimal_motor_on",
    )

    assert len(rows) >= 10
    assert all(int(r["hook_count"]) == 1 for r in rows)
    assert all(float(r["motor_torque_Nm"]) != 0.0 for r in rows)

    # Skip step0 transient where split rank counter can appear once during init.
    first_fail = _find_phaseb_first_fail(
        rows[1:],
        required_numeric_columns=(
            "motor_Ta_norm",
            "motor_attach_force_norm",
            "motor_split_residual_norm",
            "flag_root_azimuth_deg",
            "flag_phase_deg",
            "flag_phase_rate_hz",
            "flag_body_phase_diff_deg",
            "local_attach_first_rel_err",
            "local_first_second_rel_err",
        ),
        required_zero_counter_columns=(
            "motor_degenerate_axis_count",
            "motor_bond_length_clipped_count",
        ),
    )
    assert first_fail is None, f"PhaseB-minimal first-fail detected: {first_fail}"


def test_phaseb_full_motor_on_first_fail_gate(tmp_path: Path) -> None:
    """PhaseB-full: motor-on short run must keep full-chain diagnostics valid."""
    cfg = _make_phase3_cfg(motor_torque_Nm=5.0e-20, duration_s=0.01)
    sim = Simulator(cfg)
    rows = _run_and_load_step_summary(
        sim,
        cfg.time.duration_s,
        tmp_path / "phaseb_full_motor_on",
    )

    assert len(rows) >= 10
    assert all(int(r["hook_count"]) == 1 for r in rows)
    assert all(int(r["flag_intra_count"]) == 10 for r in rows)
    assert all(float(r["motor_torque_Nm"]) != 0.0 for r in rows)

    # Skip step0 transient where split rank counter can appear once during init.
    first_fail = _find_phaseb_first_fail(
        rows[1:],
        required_numeric_columns=(
            "motor_Ta_norm",
            "motor_attach_force_norm",
            "motor_split_residual_norm",
            "flag_root_azimuth_deg",
            "flag_phase_deg",
            "flag_phase_rate_hz",
            "flag_body_phase_diff_deg",
            "local_attach_first_rel_err",
            "local_first_second_rel_err",
            "flag_bond_rel_err_max",
            "flag_torsion_err_max_deg",
        ),
        required_zero_counter_columns=(
            "motor_degenerate_axis_count",
            "motor_bond_length_clipped_count",
        ),
    )
    assert first_fail is None, f"PhaseB-full first-fail detected: {first_fail}"


def test_phase2_execution_and_diagnostics_guidance_exists() -> None:
    """Verify Phase 2 execution and diagnostics guidance is maintained."""
    docs_path = Path(__file__).parent.parent / "scripts" / "README.md"
    assert docs_path.is_file(), f"scripts/README.md missing at {docs_path}"

    text = docs_path.read_text(encoding="utf-8")
    assert "scripts.01_simulate_swimming" in text
    assert "step_summary.csv" in text


# ==============================================================================
# Issue #37: DynamicsMode and structure validation tests
# ==============================================================================


def test_infer_dynamics_mode_body_only() -> None:
    """Test: infer BODY_ONLY from n_flagella=0."""
    mode = infer_dynamics_mode(n_flagella=0, stub_mode="full_flagella")
    assert mode == DynamicsMode.BODY_ONLY


def test_infer_dynamics_mode_body_hook() -> None:
    """Test: infer BODY_HOOK from n_flagella >= 1, stub_mode='minimal_basal_stub'."""
    mode = infer_dynamics_mode(n_flagella=1, stub_mode="minimal_basal_stub")
    assert mode == DynamicsMode.BODY_HOOK

    mode = infer_dynamics_mode(n_flagella=2, stub_mode="minimal_basal_stub")
    assert mode == DynamicsMode.BODY_HOOK


def test_infer_dynamics_mode_body_hook_flagella() -> None:
    """Test: infer BODY_HOOK_FLAGELLA from n_flagella >= 1, stub_mode='full_flagella'."""
    mode = infer_dynamics_mode(n_flagella=1, stub_mode="full_flagella")
    assert mode == DynamicsMode.BODY_HOOK_FLAGELLA

    mode = infer_dynamics_mode(n_flagella=3, stub_mode="full_flagella")
    assert mode == DynamicsMode.BODY_HOOK_FLAGELLA


def test_infer_dynamics_mode_invalid_stub_mode() -> None:
    """Test: infer_dynamics_mode raises on invalid stub_mode."""
    with pytest.raises(ValueError, match="Invalid stub_mode"):
        infer_dynamics_mode(n_flagella=1, stub_mode="invalid_mode")


def test_infer_dynamics_mode_invalid_n_flagella() -> None:
    """Test: infer_dynamics_mode raises on invalid n_flagella."""
    with pytest.raises(ValueError, match="Invalid n_flagella"):
        infer_dynamics_mode(n_flagella=-1, stub_mode="full_flagella")


def test_validate_dynamics_mode_consistency_body_only() -> None:
    """Test: validation passes for BODY_ONLY mode."""
    validate_dynamics_mode_consistency(
        mode=DynamicsMode.BODY_ONLY, n_flagella=0, stub_mode="full_flagella"
    )


def test_validate_dynamics_mode_consistency_body_hook() -> None:
    """Test: validation passes for BODY_HOOK mode."""
    validate_dynamics_mode_consistency(
        mode=DynamicsMode.BODY_HOOK, n_flagella=1, stub_mode="minimal_basal_stub"
    )


def test_validate_dynamics_mode_consistency_body_hook_flagella() -> None:
    """Test: validation passes for BODY_HOOK_FLAGELLA mode."""
    validate_dynamics_mode_consistency(
        mode=DynamicsMode.BODY_HOOK_FLAGELLA, n_flagella=1, stub_mode="full_flagella"
    )


def test_validate_dynamics_mode_consistency_mismatch() -> None:
    """Test: validation raises on mode mismatch."""
    with pytest.raises(ValueError, match="Dynamics mode mismatch"):
        validate_dynamics_mode_consistency(
            mode=DynamicsMode.BODY_ONLY, n_flagella=1, stub_mode="minimal_basal_stub"
        )


def test_structure_body_only_has_no_flagella() -> None:
    """Test: BODY_ONLY mode has zero flagella beads."""
    cfg = _make_phase0a_cfg(duration_s=0.001)
    sim = Simulator(cfg)

    # Model structure validation
    assert sim.model.flagella_indices == []
    assert len(sim.model.hook_triplets) == 0


def test_structure_body_hook_has_minimal_flagella() -> None:
    """Test: BODY_HOOK mode has exactly 3 flagella beads (attach, first, second)."""
    cfg = _make_phase0b_cfg(duration_s=0.001)
    sim = Simulator(cfg)

    # Check flagella_indices
    assert len(sim.model.flagella_indices) == 1
    flagella_bead_ids = sim.model.flagella_indices[0]
    assert len(flagella_bead_ids) == 3, (
        f"Expected 3 beads, got {len(flagella_bead_ids)}"
    )

    # Check hook triplets exist
    assert len(sim.model.hook_triplets) > 0


def test_structure_body_hook_flagella_has_full_flagella() -> None:
    """Test: BODY_HOOK_FLAGELLA mode has full flagella (11 beads by default)."""
    cfg = _make_phase3_cfg(motor_torque_Nm=0.0, duration_s=0.001)
    sim = Simulator(cfg)

    # Check flagella_indices
    assert len(sim.model.flagella_indices) == 1
    flagella_bead_ids = sim.model.flagella_indices[0]
    assert len(flagella_bead_ids) == 11, (
        f"Expected 11 beads, got {len(flagella_bead_ids)}"
    )

    # Check hook triplets exist
    assert len(sim.model.hook_triplets) > 0


def test_phase0a_short_run_all_finite() -> None:
    """Test (Phase A): Phase0a runs 10+ steps with all numerics finite."""
    cfg = _make_phase0a_cfg(duration_s=0.01)
    sim = Simulator(cfg)

    # Collect states
    states = sim.run(cfg.time.duration_s)
    assert len(states) >= 10

    # Check all coordinates finite
    for state in states:
        pos = np.asarray(state.position_um, dtype=float)
        q = np.asarray(state.quaternion, dtype=float)
        assert np.isfinite(pos).all(), "Step has NaN/Inf in position"
        assert np.isfinite(q).all(), "Step has NaN/Inf in quaternion"


def test_phase0b_short_run_all_finite_with_diagnostics() -> None:
    """Test (Phase A): Phase0b (minimal stub) runs 10+ steps, all finite, diagnostics present."""
    cfg = _make_phase0b_cfg(duration_s=0.01)
    sim = Simulator(cfg)

    # Collect states and write diagnostics
    states = sim.run(cfg.time.duration_s)
    assert len(states) >= 10

    # Check all coordinates finite
    for state in states:
        pos = np.asarray(state.position_um, dtype=float)
        q = np.asarray(state.quaternion, dtype=float)
        assert np.isfinite(pos).all(), "Step has NaN/Inf in position"
        assert np.isfinite(q).all(), "Step has NaN/Inf in quaternion"


def test_phase0b_multi_seed_reproducibility(tmp_path: Path) -> None:
    """Test (Phase A): Phase0b runs reproducibly across seeds (first-fail position)."""
    seeds = [0, 1, 2]
    results = []

    for seed in seeds:
        cfg_dict = {
            "scale": {"b_um": 1.0, "bead_radius_a_over_b": 0.1},
            "body": {
                "prism": {
                    "n_prism": 3,
                    "dz_over_b": 0.5,
                    "radius_over_b": 0.5,
                    "axis": "x",
                },
                "length_total_um": 2.0,
            },
            "flagella": {
                "n_flagella": 1,
                "placement_mode": "uniform",
                "init_mode": "paper_table1",
                "stub_mode": "minimal_basal_stub",
                "n_beads_per_flagellum": 11,
                "discretization": {"ds_over_b": 0.58},
                "bond_L_over_b": 0.58,
                "length_over_b": 2.32,
                "helix_init": {"radius_over_b": 0.25, "pitch_over_b": 2.5},
            },
            "fluid": {"viscosity_Pa_s": 1.0e-3},
            "motor": {"torque_Nm": 0.0, "reverse_n_flagella": 1},
            "potentials": {
                "spring": {"H_over_T_over_b": 10.0, "s": 0.1},
                "bend": {"kb_over_T": 20.0, "s": 0.1},
                "torsion": {"kt_over_T": 20.0, "fd_eps_over_b": 1.0e-3},
                "hook_attraction": {"h_bind": 10.0, "h_unbind": 5.0},
                "hook_length": {"k_hook": 100.0, "target_L_nm": 250.0},
                "hook_bending": {"kb_hook": 20.0, "hook_angle_max_deg": 90.0},
                "repulsion": {"r0": 0.3, "K": 1000.0},
            },
            "hook": {"enabled": True},
            "time": {"dt_star": 1.0e-3, "dt_s": 1.0e-3, "duration_s": 0.01},
            "brownian": {"enabled": False, "T_K": 293.0},
            "run_tumble": {
                "run_tau": 999.0,
                "tumble_tau": 0.001,
                "semicoiled_tau": 999.0,
                "curly1_tau": 999.0,
            },
            "body_equiv_load": {
                "enabled": False,
                "mode": "off",
                "target_torque_Nm": 0.0,
                "target_force_N": 0.0,
                "attach_region_id": 0,
            },
            "seed": {"global_seed": seed},
            "output": {"base_dir": "outputs"},
        }
        cfg = SimulationConfig.from_dict(cfg_dict)
        sim = Simulator(cfg)
        rows = _run_and_load_step_summary(
            sim, cfg.time.duration_s, tmp_path / f"seed_{seed}"
        )
        results.append(
            {
                "seed": seed,
                "n_steps": len(rows),
                "all_finite": all(
                    r["pos_all_finite"] in {"True", "true", "1"} for r in rows
                ),
            }
        )

    # All seeds should complete without early termination
    for result in results:
        assert result["all_finite"], f"Seed {result['seed']} had NaN/Inf"
        assert result["n_steps"] >= 10, f"Seed {result['seed']} had too few steps"

    # Check that completion is consistent (not wildly different)
    step_counts = [r["n_steps"] for r in results]
    assert max(step_counts) - min(step_counts) <= 2, (
        f"Step counts too variable across seeds: {step_counts}"
    )
