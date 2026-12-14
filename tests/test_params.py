from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from sim_swim.sim.params import SimulationConfig

pytestmark = pytest.mark.light


def _base_cfg() -> dict:
    return {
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
        "fluid": {"viscosity_Pa_s": 1.0e-3},
        "motor": {"torque_Nm": -1.0, "reverse_n_flagella": 1},
    }


def _model_profile(*, status: str = "supported") -> dict:
    return {
        "year": 2010,
        "variant": "project",
        "resolution": "legacy_project",
        "implementation_status": status,
        "body_beads": 15,
        "flagellum_beads_per_filament": 11,
        "nominal_flagella_count": 3,
        "nominal_total_beads": 48,
    }


def _paper_model_profile(*, year: int = 2010, status: str = "supported") -> dict:
    if year == 2010:
        return {
            "year": 2010,
            "variant": "paper",
            "resolution": "coarse",
            "implementation_status": status,
            "body_beads": 15,
            "flagellum_beads_per_filament": 15,
            "nominal_flagella_count": 3,
            "nominal_total_beads": 60,
        }
    return {
        "year": 2015,
        "variant": "paper",
        "resolution": "refined",
        "implementation_status": status,
        "body_beads": 30,
        "flagellum_beads_per_filament": 30,
        "nominal_flagella_count": 3,
        "nominal_total_beads": 120,
    }


def test_model_profile_is_optional_for_legacy_configs() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}

    assert SimulationConfig.from_dict(cfg).model_profile is None


def test_model_profile_round_trips_to_manifest() -> None:
    cfg = _base_cfg()
    cfg["model_profile"] = _model_profile()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}

    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.model_profile_manifest() == _model_profile()


@pytest.mark.parametrize(
    ("key", "value"),
    [
        ("year", 2012),
        ("variant", "custom"),
        ("resolution", "fine_120_bead"),
        ("implementation_status", "experimental"),
    ],
)
def test_model_profile_rejects_unknown_enum_values(key: str, value: object) -> None:
    cfg = _base_cfg()
    cfg["model_profile"] = _model_profile()
    cfg["model_profile"][key] = value
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}

    with pytest.raises(ValueError, match=rf"model_profile\.{key}"):
        SimulationConfig.from_dict(cfg)


@pytest.mark.parametrize(
    ("key", "value"),
    [
        ("year", 2010.5),
        ("year", "2010"),
        ("body_beads", 15.9),
        ("flagellum_beads_per_filament", "11"),
        ("nominal_flagella_count", True),
        ("nominal_total_beads", 48.9),
    ],
)
def test_model_profile_rejects_non_integer_fields(key: str, value: object) -> None:
    cfg = _base_cfg()
    cfg["model_profile"] = _model_profile()
    cfg["model_profile"][key] = value

    with pytest.raises(ValueError, match=rf"model_profile\.{key} must be an integer"):
        SimulationConfig.from_dict(cfg)


def test_model_profile_rejects_inconsistent_nominal_total() -> None:
    cfg = _base_cfg()
    cfg["model_profile"] = _model_profile()
    cfg["model_profile"]["nominal_total_beads"] = 60
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}

    with pytest.raises(ValueError, match="nominal_total_beads is inconsistent"):
        SimulationConfig.from_dict(cfg)


def test_pending_model_profile_rejects_execution() -> None:
    cfg = _base_cfg()
    cfg["model_profile"] = _model_profile(status="pending")
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    with pytest.raises(ValueError, match="pending model profile"):
        sim_cfg.validate_execution_supported()


def test_model_profile_cannot_be_overridden() -> None:
    cfg = _base_cfg()
    cfg["model_profile"] = _model_profile()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    with pytest.raises(ValueError, match="cannot be overridden"):
        sim_cfg.with_overrides({"model_profile": {"year": 2015}})


def test_dt_over_tau_input_is_rejected() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_over_tau": 0.001}

    with pytest.raises(ValueError, match="time.dt_over_tau"):
        SimulationConfig.from_dict(cfg)


def test_canonical_time_schema_resolves_tau_duration_from_reference_torque() -> None:
    cfg = _base_cfg()
    cfg["model_profile"] = _paper_model_profile(year=2015, status="pending")
    cfg["motor"] = {"torque_Nm": 1.2e-18, "reference_torque_Nm": 1.2e-18}
    cfg["time"] = {
        "duration": {"value": 1.0, "unit": "tau"},
        "dt_s": 1.0e-3,
        "integration": {"dt_star": 1.0e-5},
    }

    sim_cfg = SimulationConfig.from_dict(cfg)

    expected_tau_s = sim_cfg.viscosity_Pa_s * (sim_cfg.b_m**3) / 1.2e-18
    assert sim_cfg.tau_s == pytest.approx(expected_tau_s)
    assert sim_cfg.time.duration_s == pytest.approx(expected_tau_s)
    assert sim_cfg.dt_s == pytest.approx(1.0e-5 * expected_tau_s)
    assert sim_cfg.time_manifest()["time_schema_source"] == "canonical"


def test_explicit_legacy_policy_keeps_tau_s_fixed_at_one() -> None:
    cfg = _base_cfg()
    cfg["model_profile"] = _model_profile()
    cfg["motor"]["torque_Nm"] = 2.0e-20
    cfg["motor"]["reference_torque_Nm"] = 1.2e-18
    cfg["motor"]["allow_reference_torque_mismatch"] = True
    cfg["time"] = {
        "duration": {"value": 0.2, "unit": "tau"},
        "dt_s": 1.0e-3,
        "integration": {"dt_star": 1.0e-4},
        "scale_policy": "legacy_fixed_tau_s_1",
    }

    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.tau_s == pytest.approx(1.0)
    assert sim_cfg.time.duration_s == pytest.approx(0.2)
    assert sim_cfg.time_scale_policy == "legacy_fixed_tau_s_1"


def test_partial_time_override_preserves_canonical_duration_unit() -> None:
    cfg = _base_cfg()
    cfg["model_profile"] = _paper_model_profile(year=2010)
    cfg["motor"] = {"torque_Nm": 2.0e-20, "reference_torque_Nm": 2.0e-20}
    cfg["time"] = {
        "duration": {"value": 0.1, "unit": "tau"},
        "dt_s": 1.0e-3,
        "integration": {"dt_star": 1.0e-4},
    }
    base = SimulationConfig.from_dict(cfg)

    overridden = base.with_overrides({"time": {"integration": {"dt_star": 2.0e-4}}})

    assert overridden.time.duration_unit == "tau"
    assert overridden.tau_s == pytest.approx(base.tau_s)
    assert overridden.time.duration_s == pytest.approx(0.1 * base.tau_s)
    assert overridden.dt_star == pytest.approx(2.0e-4)


def test_equivalent_new_and_legacy_time_keys_are_accepted() -> None:
    cfg = _base_cfg()
    cfg["time"] = {
        "duration": {"value": 0.1, "unit": "s"},
        "duration_s": 0.1,
        "dt_s": 1.0e-3,
        "integration": {"dt_star": 1.0e-4},
        "dt_star": 1.0e-4,
    }

    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.time.schema_source == "mixed_equivalent"
    assert set(sim_cfg.time_manifest()["legacy_time_keys_used"]) == {
        "time.duration_s",
        "time.dt_s",
        "time.dt_star",
    }


def test_conflicting_new_and_legacy_duration_is_rejected() -> None:
    cfg = _base_cfg()
    cfg["time"] = {
        "duration": {"value": 0.2, "unit": "s"},
        "duration_s": 0.1,
        "dt_s": 1.0e-3,
    }

    with pytest.raises(ValueError, match="Conflicting time duration"):
        SimulationConfig.from_dict(cfg)


def test_conflicting_new_and_legacy_dt_star_is_rejected() -> None:
    cfg = _base_cfg()
    cfg["time"] = {
        "duration_s": 0.1,
        "dt_s": 1.0e-3,
        "integration": {"dt_star": 1.0e-4},
        "dt_star": 2.0e-4,
    }

    with pytest.raises(ValueError, match="Conflicting time integration"):
        SimulationConfig.from_dict(cfg)


def test_invalid_time_duration_unit_is_rejected() -> None:
    cfg = _base_cfg()
    cfg["time"] = {
        "duration": {"value": 0.1, "unit": "frame"},
        "dt_s": 1.0e-3,
    }

    with pytest.raises(ValueError, match="Unsupported time.duration.unit"):
        SimulationConfig.from_dict(cfg)


def test_default_motor_force_distribution_is_root_torque_segment_couples() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.motor.force_distribution == "root_torque_segment_couples"


def test_hook_coupled_body_reaction_force_distribution_is_accepted() -> None:
    cfg = _base_cfg()
    cfg["motor"]["force_distribution"] = "hook_coupled_body_reaction"
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}

    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.motor.force_distribution == "hook_coupled_body_reaction"
    assert (
        sim_cfg.implementation_manifest()["dynamics"]["provenance"]
        == "paper_inspired_approximation"
    )


def test_output_timestamp_subdir_defaults_to_true() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.output.timestamp_subdir is True


def test_output_timestamp_subdir_accepts_false() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    cfg["output"] = {"base_dir": "outputs/fixed", "timestamp_subdir": False}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.output.base_dir == "outputs/fixed"
    assert sim_cfg.output.timestamp_subdir is False


def test_default_motor_torque_distribution_profile_is_diffusive() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.motor.torque_distribution_profile == "diffusive"


def test_default_attach_frame_tangent_mode_is_vector() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.motor.local_attach_frame_tangent_mode == "vector"


def test_attach_frame_tangent_mode_accepts_basal_bearing() -> None:
    cfg = _base_cfg()
    cfg["motor"]["local_attach_frame_tangent_mode"] = "basal_bearing"
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.motor.local_attach_frame_tangent_mode == "basal_bearing"


def test_attach_frame_tangent_mode_rejects_unknown_value() -> None:
    cfg = _base_cfg()
    cfg["motor"]["local_attach_frame_tangent_mode"] = "hinge"
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}

    with pytest.raises(
        ValueError,
        match="Unsupported motor.local_attach_frame_tangent_mode",
    ):
        SimulationConfig.from_dict(cfg)


@pytest.mark.parametrize(
    "profile",
    [
        "diffusive_floor_0p2",
        "diffusive_floor_0p4",
        "diffusive_sqrt",
        "uniform",
    ],
)
def test_motor_torque_distribution_profile_accepts_profiles(profile: str) -> None:
    cfg = _base_cfg()
    cfg["motor"]["torque_distribution_profile"] = profile
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.motor.torque_distribution_profile == profile


def test_motor_torque_distribution_profile_rejects_unknown_value() -> None:
    cfg = _base_cfg()
    cfg["motor"]["torque_distribution_profile"] = "root_only"
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}

    with pytest.raises(
        ValueError,
        match="Unsupported motor.torque_distribution_profile",
    ):
        SimulationConfig.from_dict(cfg)


def test_deprecated_torque_segment_weight_profile_alias_is_normalized() -> None:
    cfg = _base_cfg()
    cfg["motor"]["torque_segment_weight_profile"] = "activity_sqrt"
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}

    with pytest.warns(FutureWarning, match="deprecated"):
        sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.motor.torque_distribution_profile == "diffusive_sqrt"


@pytest.mark.parametrize(
    ("alias", "expected"),
    [
        ("material_twist_local_couple", "root_torque_segment_couples"),
        ("distributed_flagellum", "root_torque_axis_projection"),
    ],
)
def test_deprecated_motor_force_distribution_aliases_are_normalized(
    alias: str, expected: str
) -> None:
    cfg = _base_cfg()
    cfg["motor"]["force_distribution"] = alias
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}

    with pytest.warns(FutureWarning, match="deprecated"):
        sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.motor.force_distribution == expected


@pytest.mark.parametrize(
    "probe_mode",
    ["axial_torque_flux_probe", "local_twist_transmission_probe"],
)
def test_probe_motor_force_distribution_modes_are_rejected(probe_mode: str) -> None:
    cfg = _base_cfg()
    cfg["motor"]["force_distribution"] = probe_mode
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}

    with pytest.raises(ValueError, match="Unsupported motor.force_distribution"):
        SimulationConfig.from_dict(cfg)


def test_missing_motor_torque_defaults_to_phase2_representative_value() -> None:
    cfg = _base_cfg()
    cfg["motor"].pop("torque_Nm")
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.motor.torque_Nm == pytest.approx(2.5e-20)
    assert sim_cfg.motor_torque_Nm == pytest.approx(2.5e-20)


def test_default_motor_local_scales_are_unity_in_parser_defaults() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.motor.local_hook_scale == pytest.approx(1.0)
    assert sim_cfg.motor.local_spring_scale == pytest.approx(1.0)
    assert sim_cfg.motor.local_attach_first_spring_scale == pytest.approx(1.0)
    assert sim_cfg.motor.local_attach_first_body_axis_angle_scale == pytest.approx(1.0)
    assert sim_cfg.motor.local_first_second_spring_scale == pytest.approx(1.0)
    assert sim_cfg.motor.local_attach_frame_position_scale == pytest.approx(1.0)
    assert sim_cfg.motor.local_attach_frame_tangent_scale == pytest.approx(1.0)
    assert sim_cfg.motor.local_bend_scale == pytest.approx(1.0)
    assert sim_cfg.motor.local_torsion_scale == pytest.approx(1.0)
    assert sim_cfg.motor_local_scale_deviations() == {}
    assert sim_cfg.stiffness_scales.flag_spring == pytest.approx(1.0)
    assert sim_cfg.stiffness_scales.proximal_flag_spring == pytest.approx(1.0)
    assert sim_cfg.stiffness_scales.flag_bend == pytest.approx(1.0)
    assert sim_cfg.stiffness_scales.flag_torsion == pytest.approx(1.0)


def test_default_config_sets_phase2_dt_star() -> None:
    cfg_path = Path(__file__).resolve().parents[1] / "conf" / "sim_swim_2010.yaml"
    raw_cfg = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
    sim_cfg = SimulationConfig.from_dict(raw_cfg)

    assert sim_cfg.time.dt_s == pytest.approx(1.0e-3)
    assert sim_cfg.time.dt_star == pytest.approx(1.0e-4)


@pytest.mark.parametrize("reference_torque_pN_nm", [0.25, 2.5, 25, 250, 2500])
def test_tau_duration_keeps_fixed_step_count_across_reference_torques(
    reference_torque_pN_nm: float,
) -> None:
    cfg_path = Path(__file__).resolve().parents[1] / "conf" / "sim_swim_2010_hex.yaml"
    cfg = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
    cfg["time"].update(
        duration={"value": 12.5, "unit": "tau"},
        scale_policy="reference_torque",
        integration={"dt_star": 1.0e-4},
    )
    cfg["motor"].update(
        torque_Nm=2.0e-19,
        reference_torque_Nm=reference_torque_pN_nm * 1.0e-21,
        allow_reference_torque_mismatch=True,
    )
    sim_cfg = SimulationConfig.from_dict(cfg)
    assert sim_cfg.total_steps == 125_000
    assert sim_cfg.total_steps * sim_cfg.dt_s == pytest.approx(12.5 * sim_cfg.tau_s)


def test_default_config_sets_phase2_local_scales() -> None:
    cfg_path = Path(__file__).resolve().parents[1] / "conf" / "sim_swim_2010.yaml"
    raw_cfg = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
    sim_cfg = SimulationConfig.from_dict(raw_cfg)

    assert sim_cfg.motor.local_first_second_spring_scale == pytest.approx(1.0)
    assert sim_cfg.motor.local_attach_frame_position_scale == pytest.approx(1.25)
    assert sim_cfg.motor.local_attach_frame_tangent_scale == pytest.approx(1.0)
    assert sim_cfg.tau_s == pytest.approx(0.04)
    assert sim_cfg.dt_s == pytest.approx(4.0e-6)
    assert sim_cfg.dt_star == pytest.approx(1.0e-4)
    assert sim_cfg.output_dt_s == pytest.approx(1.0e-3)
    assert sim_cfg.output_sampling.out_all_steps_3d is False


def test_null_dt_star_uses_output_dt_s_as_internal_dt() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-7}
    sim_cfg = SimulationConfig.from_dict(cfg)

    sim_cfg.validate_time_scaling()
    assert sim_cfg.tau_s == pytest.approx(1.0)
    assert sim_cfg.dt_s == pytest.approx(1.0e-3)
    assert sim_cfg.dt_star == pytest.approx(1.0e-3)
    assert sim_cfg.output_dt_s == pytest.approx(1.0e-7)


def test_time_dt_star_override_changes_internal_dt_only() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-7, "dt_star": 5.0e-4}
    sim_cfg = SimulationConfig.from_dict(cfg)

    sim_cfg.validate_time_scaling()
    assert sim_cfg.tau_s == pytest.approx(1.0)
    assert sim_cfg.dt_s == pytest.approx(5.0e-4)
    assert sim_cfg.dt_star == pytest.approx(5.0e-4)
    assert sim_cfg.output_dt_s == pytest.approx(1.0e-7)


def test_validate_time_scaling_for_motor_off_is_always_fixed() -> None:
    cfg = _base_cfg()
    cfg["motor"]["torque_Nm"] = 0.0
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-7}
    sim_cfg = SimulationConfig.from_dict(cfg)

    sim_cfg.validate_time_scaling()
    assert sim_cfg.tau_s == pytest.approx(1.0)
    assert sim_cfg.dt_s == pytest.approx(1.0e-3)
    assert sim_cfg.dt_star == pytest.approx(1.0e-3)


def test_validate_time_scaling_for_explicit_torque_is_always_fixed() -> None:
    cfg = _base_cfg()
    cfg["motor"]["torque_Nm"] = 1.0e-18
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-7}
    sim_cfg = SimulationConfig.from_dict(cfg)

    sim_cfg.validate_time_scaling()
    assert sim_cfg.tau_s == pytest.approx(1.0e-3)
    assert sim_cfg.dt_s == pytest.approx(1.0e-3)
    assert sim_cfg.dt_star == pytest.approx(1.0)


def test_torque_minus_one_uses_eta_b3_and_tau_is_one() -> None:
    cfg = _base_cfg()
    cfg["fluid"]["viscosity_Pa_s"] = 2.0e-3
    cfg["motor"]["torque_Nm"] = -1.0
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.use_eta_b3_torque
    assert not sim_cfg.is_motor_off_torque
    assert sim_cfg.input_torque_Nm == pytest.approx(-1.0)
    assert sim_cfg.torque_scale_Nm == pytest.approx(
        sim_cfg.viscosity_Pa_s * (sim_cfg.b_m**3)
    )
    assert sim_cfg.torque_for_forces_Nm == pytest.approx(
        sim_cfg.viscosity_Pa_s * (sim_cfg.b_m**3)
    )
    assert sim_cfg.motor_torque_Nm == pytest.approx(
        sim_cfg.viscosity_Pa_s * (sim_cfg.b_m**3)
    )
    assert sim_cfg.torque_Nm == pytest.approx(sim_cfg.motor_torque_Nm)
    assert sim_cfg.tau_s == pytest.approx(1.0)


def test_torque_minus_one_is_allowed_for_2010_paper_profile() -> None:
    cfg = _base_cfg()
    cfg["model_profile"] = _paper_model_profile(year=2010)
    cfg["fluid"]["viscosity_Pa_s"] = 2.0e-3
    cfg["motor"]["torque_Nm"] = -1.0
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    sim_cfg.validate_time_scaling()
    assert sim_cfg.use_eta_b3_torque
    assert sim_cfg.reference_torque_Nm == pytest.approx(sim_cfg.torque_eta_b3_Nm)
    assert sim_cfg.motor_torque_Nm == pytest.approx(sim_cfg.torque_eta_b3_Nm)


def test_motor_disabled_overrides_2010_paper_minus_one_sentinel_drive() -> None:
    cfg = _base_cfg()
    cfg["model_profile"] = _paper_model_profile(year=2010)
    cfg["motor"]["enabled"] = False
    cfg["motor"]["torque_Nm"] = -1.0
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    sim_cfg.validate_time_scaling()
    assert sim_cfg.use_eta_b3_torque
    assert sim_cfg.reference_torque_Nm == pytest.approx(sim_cfg.torque_eta_b3_Nm)
    assert sim_cfg.motor_enabled is False
    assert sim_cfg.motor_torque_Nm == pytest.approx(0.0)


def test_torque_minus_one_is_rejected_for_2010_project_profile() -> None:
    cfg = _base_cfg()
    cfg["model_profile"] = _model_profile()
    cfg["motor"]["torque_Nm"] = -1.0
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    with pytest.raises(ValueError, match="deprecated 2010 paper profile sentinel"):
        sim_cfg.validate_time_scaling()


def test_negative_signed_torque_other_than_minus_one_is_allowed() -> None:
    cfg = _base_cfg()
    cfg["model_profile"] = _model_profile()
    cfg["motor"]["torque_Nm"] = -2.5e-20
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    sim_cfg.validate_time_scaling()
    assert sim_cfg.motor_torque_Nm == pytest.approx(-2.5e-20)
    assert sim_cfg.reference_torque_Nm == pytest.approx(2.5e-20)


def test_zero_reference_torque_is_rejected() -> None:
    cfg = _base_cfg()
    cfg["model_profile"] = _paper_model_profile(year=2015, status="pending")
    cfg["motor"] = {
        "torque_Nm": 1.2e-18,
        "reference_torque_Nm": 0.0,
    }
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    with pytest.raises(ValueError, match="reference_torque_Nm"):
        sim_cfg.validate_time_scaling()


def test_non_positive_dt_star_is_rejected() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3, "dt_star": 0.0}
    sim_cfg = SimulationConfig.from_dict(cfg)

    with pytest.raises(ValueError, match="内部時間刻み"):
        sim_cfg.validate_time_scaling()


def test_torque_non_minus_one_uses_input_value() -> None:
    cfg = _base_cfg()
    cfg["motor"]["torque_Nm"] = 9.9e-18
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert not sim_cfg.use_eta_b3_torque
    assert not sim_cfg.is_motor_off_torque
    assert sim_cfg.input_torque_Nm == pytest.approx(9.9e-18)
    assert sim_cfg.torque_scale_Nm == pytest.approx(abs(9.9e-18))
    assert sim_cfg.torque_for_forces_Nm == pytest.approx(abs(9.9e-18))
    assert sim_cfg.motor_torque_Nm == pytest.approx(9.9e-18)
    assert sim_cfg.torque_Nm == pytest.approx(9.9e-18)
    assert sim_cfg.tau_s == pytest.approx(1.0 / 9.9e3)


def test_torque_for_forces_override_decouples_from_motor_torque() -> None:
    cfg = _base_cfg()
    cfg["motor"]["torque_Nm"] = 4.0e-21
    cfg["motor"]["torque_for_forces_override_Nm"] = 1.0e-21
    cfg["motor"]["allow_reference_torque_mismatch"] = True
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.motor_torque_Nm == pytest.approx(4.0e-21)
    assert sim_cfg.torque_for_forces_Nm == pytest.approx(1.0e-21)


def test_standard_torque_reference_mismatch_is_rejected() -> None:
    cfg = _base_cfg()
    cfg["motor"] = {"torque_Nm": 2.0e-20, "reference_torque_Nm": 1.0e-20}
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}

    with pytest.raises(ValueError, match="must match"):
        SimulationConfig.from_dict(cfg).validate_time_scaling()


def test_project_profile_default_is_reference_torque_linked() -> None:
    cfg = _base_cfg()
    cfg["model_profile"] = _model_profile()
    cfg["motor"] = {"torque_Nm": 2.0e-20}
    cfg["time"] = {
        "duration": {"value": 1.0, "unit": "tau"},
        "dt_s": 1.0e-3,
        "integration": {"dt_star": 1.0e-4},
    }

    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.time_scale_policy == "reference_torque"
    assert sim_cfg.reference_torque_Nm == pytest.approx(2.0e-20)


def test_torque_for_forces_override_non_positive_uses_default_coupling() -> None:
    cfg = _base_cfg()
    cfg["motor"]["torque_Nm"] = 4.0e-21
    cfg["motor"]["torque_for_forces_override_Nm"] = 0.0
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.motor_torque_Nm == pytest.approx(4.0e-21)
    assert sim_cfg.torque_for_forces_Nm == pytest.approx(4.0e-21)


def test_torque_zero_sets_motor_off_but_keeps_tau_unity_scale() -> None:
    cfg = _base_cfg()
    cfg["motor"]["torque_Nm"] = 0.0
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert not sim_cfg.use_eta_b3_torque
    assert sim_cfg.is_motor_off_torque
    assert sim_cfg.motor_torque_Nm == pytest.approx(0.0)
    assert sim_cfg.torque_scale_Nm == pytest.approx(
        sim_cfg.viscosity_Pa_s * (sim_cfg.b_m**3)
    )
    assert sim_cfg.torque_for_forces_Nm == pytest.approx(
        sim_cfg.viscosity_Pa_s * (sim_cfg.b_m**3)
    )
    assert sim_cfg.tau_s == pytest.approx(1.0)
    assert sim_cfg.dt_s == pytest.approx(1.0e-3)
    assert sim_cfg.dt_star == pytest.approx(1.0e-3)


def test_motor_enable_switching_defaults_to_false() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.motor.enable_switching is False


def test_motor_enable_switching_can_be_enabled() -> None:
    cfg = _base_cfg()
    cfg["motor"]["enable_switching"] = True
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.motor.enable_switching is True


def test_motor_torque_ramp_defaults_to_disabled() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.motor.torque_ramp_enabled is False
    assert sim_cfg.motor.torque_ramp_duration_s == pytest.approx(0.0)


def test_motor_torque_ramp_can_be_configured() -> None:
    cfg = _base_cfg()
    cfg["motor"]["torque_ramp_enabled"] = True
    cfg["motor"]["torque_ramp_duration_s"] = 0.05
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.motor.torque_ramp_enabled is True
    assert sim_cfg.motor.torque_ramp_duration_s == pytest.approx(0.05)


def test_motor_local_scales_can_be_configured() -> None:
    cfg = _base_cfg()
    cfg["motor"]["local_hook_scale"] = 1.5
    cfg["motor"]["local_spring_scale"] = 1.25
    cfg["motor"]["local_attach_first_spring_scale"] = 1.4
    cfg["motor"]["local_attach_first_body_axis_angle_scale"] = 2.0
    cfg["motor"]["local_first_second_spring_scale"] = 1.75
    cfg["motor"]["local_attach_frame_position_scale"] = 1.6
    cfg["motor"]["local_attach_frame_tangent_scale"] = 1.3
    cfg["motor"]["local_bend_scale"] = 0.75
    cfg["motor"]["local_torsion_scale"] = 0.5
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.motor.local_hook_scale == pytest.approx(1.5)
    assert sim_cfg.motor.local_spring_scale == pytest.approx(1.25)
    assert sim_cfg.motor.local_attach_first_spring_scale == pytest.approx(1.4)
    assert sim_cfg.motor.local_attach_first_body_axis_angle_scale == pytest.approx(2.0)
    assert sim_cfg.motor.local_first_second_spring_scale == pytest.approx(1.75)
    assert sim_cfg.motor.local_attach_frame_position_scale == pytest.approx(1.6)
    assert sim_cfg.motor.local_attach_frame_tangent_scale == pytest.approx(1.3)
    assert sim_cfg.motor.local_bend_scale == pytest.approx(0.75)
    assert sim_cfg.motor.local_torsion_scale == pytest.approx(0.5)
    deviations = sim_cfg.motor_local_scale_deviations()
    assert set(deviations) == {
        "local_hook_scale",
        "local_spring_scale",
        "local_attach_first_spring_scale",
        "local_attach_first_body_axis_angle_scale",
        "local_first_second_spring_scale",
        "local_attach_frame_position_scale",
        "local_attach_frame_tangent_scale",
        "local_bend_scale",
        "local_torsion_scale",
    }
    assert deviations["local_hook_scale"] == pytest.approx(1.5)
    assert deviations["local_spring_scale"] == pytest.approx(1.25)
    assert deviations["local_attach_first_spring_scale"] == pytest.approx(1.4)
    assert deviations["local_attach_first_body_axis_angle_scale"] == pytest.approx(2.0)
    assert deviations["local_first_second_spring_scale"] == pytest.approx(1.75)
    assert deviations["local_attach_frame_position_scale"] == pytest.approx(1.6)
    assert deviations["local_attach_frame_tangent_scale"] == pytest.approx(1.3)
    assert deviations["local_bend_scale"] == pytest.approx(0.75)
    assert deviations["local_torsion_scale"] == pytest.approx(0.5)


def test_stiffness_scales_can_configure_flag_spring() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    cfg["stiffness_scales"] = {
        "body": 2.0,
        "flag_spring": 1.5,
        "proximal_flag_spring": 1.75,
        "flag_bend": 1.25,
        "flag_torsion": 2.25,
    }
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.stiffness_scales.body == pytest.approx(2.0)
    assert sim_cfg.stiffness_scales.flag_spring == pytest.approx(1.5)
    assert sim_cfg.stiffness_scales.proximal_flag_spring == pytest.approx(1.75)
    assert sim_cfg.stiffness_scales.flag_bend == pytest.approx(1.25)
    assert sim_cfg.stiffness_scales.flag_torsion == pytest.approx(2.25)


def test_output_sampling_fps_out_3d_can_be_configured() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    cfg["output_sampling"] = {
        "out_all_steps_3d": False,
        "fps_out_3d": 12.5,
        "fps_out_2d": 25.0,
    }

    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.output_sampling.out_all_steps_3d is False
    assert sim_cfg.output_sampling.fps_out_3d == pytest.approx(12.5)
    assert sim_cfg.output_sampling.fps_out_2d == pytest.approx(25.0)


def test_output_sampling_defaults_to_3d_fps_sampling() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}

    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.output_sampling.out_all_steps_3d is False
    assert sim_cfg.output_sampling.fps_out_3d == pytest.approx(25.0)


def test_output_sampling_accepts_fps_3d_out_alias() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    cfg["output_sampling"] = {
        "out_all_steps_3d": False,
        "fps_3d_out": 10.0,
    }

    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.output_sampling.fps_out_3d == pytest.approx(10.0)


def test_projection_config_is_ignored_after_removal() -> None:
    cfg = _base_cfg()
    cfg["projection"] = {
        "enable_body_rigid_projection": True,
        "enable_hook_length_projection": True,
        "enable_basal_link_direction_projection": True,
        "enable_flagella_chain_length_projection": True,
        "enable_flagella_template_projection": True,
    }
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert not hasattr(sim_cfg, "projection")


def test_body_equiv_load_defaults_to_disabled() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.body_equiv_load.enabled is False
    assert sim_cfg.body_equiv_load.mode == "none"
    assert sim_cfg.body_equiv_load.target_torque_Nm == pytest.approx(0.0)
    assert sim_cfg.body_equiv_load.target_force_N == pytest.approx(0.0)
    assert sim_cfg.body_equiv_load.attach_region_id == 0


def test_body_equiv_load_can_be_overridden() -> None:
    cfg = _base_cfg()
    cfg["body_equiv_load"] = {
        "enabled": True,
        "mode": "pure_couple",
        "target_torque_Nm": 5.0e-20,
        "target_force_N": 2.0e-13,
        "attach_region_id": 2,
    }
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.body_equiv_load.enabled is True
    assert sim_cfg.body_equiv_load.mode == "pure_couple"
    assert sim_cfg.body_equiv_load.target_torque_Nm == pytest.approx(5.0e-20)
    assert sim_cfg.body_equiv_load.target_force_N == pytest.approx(2.0e-13)
    assert sim_cfg.body_equiv_load.attach_region_id == 2


def test_body_n_layers_is_derived_from_length_and_spacing() -> None:
    cfg = _base_cfg()
    cfg["body"]["length_total_um"] = 2.5
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)
    assert sim_cfg.compute_body_n_layers() == 6


def test_flagella_init_mode_defaults_and_bead_count_is_derived() -> None:
    cfg = _base_cfg()
    cfg["flagella"] = {"bond_L_over_b": 0.58, "length_over_b": 5.8}
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.flagella.init_mode == "legacy_radius_pitch"
    assert sim_cfg.flagella.n_beads_per_flagellum == 11


def test_flagella_init_mode_can_be_set_to_paper_table1() -> None:
    cfg = _base_cfg()
    cfg["flagella"] = {
        "init_mode": "paper_table1",
        "n_beads_per_flagellum": 15,
        "bond_L_over_b": 0.58,
        "length_over_b": 5.8,
    }
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.flagella.init_mode == "paper_table1"
    assert sim_cfg.flagella.n_beads_per_flagellum == 15


def test_flagella_stub_mode_can_be_set_to_minimal_basal_stub() -> None:
    cfg = _base_cfg()
    cfg["flagella"] = {
        "stub_mode": "minimal_basal_stub",
        "bond_L_over_b": 0.58,
        "length_over_b": 5.8,
    }
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.flagella.stub_mode == "minimal_basal_stub"


def test_flagella_stub_mode_can_be_set_to_extended_basal_stub_5() -> None:
    cfg = _base_cfg()
    cfg["flagella"] = {
        "stub_mode": "extended_basal_stub_5",
        "bond_L_over_b": 0.58,
        "length_over_b": 5.8,
    }
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.flagella.stub_mode == "extended_basal_stub_5"


def test_torsion_fd_eps_over_b_defaults_to_point_one() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.potentials.torsion.fd_eps_over_b == pytest.approx(0.1)


def test_torsion_fd_eps_over_b_can_be_overridden() -> None:
    cfg = _base_cfg()
    cfg["potentials"] = {"torsion": {"fd_eps_over_b": 0.001}}
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.potentials.torsion.fd_eps_over_b == pytest.approx(0.001)


def test_render2d_flagella_default_is_off() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.render.render_flagella_2d is False


def test_render_center_body_in_2d_defaults_to_true() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.render.center_body_in_2d is True
    assert sim_cfg.render.projection_mode_2d == "bead_projection"


def test_render_center_body_in_2d_can_be_disabled() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    cfg["render"] = {"center_body_in_2d": False}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.render.center_body_in_2d is False


def test_render_projection_mode_2d_rejects_unknown_value() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    cfg["render"] = {"projection_mode_2d": "unknown"}

    with pytest.raises(ValueError, match="render.projection_mode_2d"):
        SimulationConfig.from_dict(cfg)


def test_render_flagella_helix_axis_3d_default_is_off() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.render.show_flagella_helix_axis_3d is False


def test_render_frame_png_defaults_are_off() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.render.save_frames_3d is False
    assert sim_cfg.render.save_frames_2d is False


def test_render_flagella_helix_axis_3d_can_be_enabled() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    cfg["render"] = {"show_flagella_helix_axis_3d": True}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.render.show_flagella_helix_axis_3d is True


def test_initial_helix_axis_from_rear_deg_defaults_to_none() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.flagella.initial_helix_axis_from_rear_deg is None


def test_seeded_initial_condition_modes_are_defaults() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.flagella.placement_mode == "seeded_surface"
    assert sim_cfg.flagella.initial_phase_mode == "seeded"


def test_split_initial_condition_seeds_can_be_set() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    cfg["seed"] = {"global_seed": 10, "attach_seed": 20, "phase_seed": 30}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.seed.global_seed == 10
    assert sim_cfg.seed.attach_seed == 20
    assert sim_cfg.seed.phase_seed == 30


def test_initial_helix_axis_from_rear_deg_can_be_set() -> None:
    cfg = _base_cfg()
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    cfg["flagella"] = {"initial_helix_axis_from_rear_deg": 0.0}
    sim_cfg = SimulationConfig.from_dict(cfg)

    assert sim_cfg.flagella.initial_helix_axis_from_rear_deg == pytest.approx(0.0)


def test_body_n_layers_requires_integer_multiple() -> None:
    cfg = _base_cfg()
    cfg["body"]["length_total_um"] = 2.3
    cfg["time"] = {"duration_s": 0.1, "dt_s": 1.0e-3}
    sim_cfg = SimulationConfig.from_dict(cfg)

    with pytest.raises(ValueError, match="整数倍"):
        sim_cfg.compute_body_n_layers()
