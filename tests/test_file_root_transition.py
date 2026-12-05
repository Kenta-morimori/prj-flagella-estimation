"""Pinned initial coordinates and optional proximal torsion in the standard Phase 2 builder."""

import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

from sim_swim.analysis.multi_run_campaign import (
    build_campaign_conditions,
    load_yaml,
    normalize_campaign_config,
)
from sim_swim.dynamics.engine import DynamicsEngine
from sim_swim.model.builder import ModelBuilder
from sim_swim.sim.params import SimulationConfig

CAMPAIGN = Path(
    "conf/phase2_multi_run/2010_hex_nf3_g1_proximal_pivot_012s_issue263.yaml"
)
PERTURBATIONS = Path(
    "conf/phase2_initial/2010_hex_nf3_g1_proximal_pivot_phase_perturbations.json"
)


def conditions(path=CAMPAIGN):
    campaign = normalize_campaign_config(load_yaml(path))
    base = SimulationConfig.from_dict(load_yaml(Path(campaign["base_config"])))
    return [
        base.with_overrides(row["config_overrides"])
        for row in build_campaign_conditions(campaign)
    ]


def test_fixed_root_references_and_relaxed_rows_reach_the_native_engine():
    control, relaxed, _ = conditions()
    original, model = (ModelBuilder(cfg).build() for cfg in (control, relaxed))
    np.testing.assert_array_equal(original.positions_m, model.positions_m)
    np.testing.assert_array_equal(
        original.spring_rest_lengths_m, model.spring_rest_lengths_m
    )
    assert len(model.root_bending_rest_rad) == len(original.root_torsion_rest_rad) == 9
    assert not model.root_torsion_rest_rad
    distal_rows = np.delete(
        original.torsion_quads, list(original.root_torsion_rest_rad), axis=0
    )
    engine = DynamicsEngine(model, relaxed)
    np.testing.assert_array_equal(model.torsion_quads, distal_rows)
    np.testing.assert_array_equal(engine.integration_torsion_quads, distal_rows)
    step = engine.step(0.0)
    assert np.linalg.norm(
        step.total_forces - step.motor_forces
    ) < 1e-10 * np.linalg.norm(step.motor_forces)
    assert np.isfinite(
        engine.step(relaxed.dt_s / relaxed.tau_s).positions_after_m
    ).all()


def test_file_transition_requires_three_proximal_reference_rows(tmp_path):
    cfg = conditions()[0]
    state = json.loads(Path(cfg.flagella.initial_bundle_state_path).read_text())
    state["conditions"][0]["distal_start_bead"] = 4
    path = tmp_path / "input.json"
    path.write_text(json.dumps(state))
    cfg = cfg.with_overrides(
        {
            "flagella": {
                "initial_bundle_state_path": str(path),
                "initial_bundle_state_sha256": hashlib.sha256(
                    path.read_bytes()
                ).hexdigest(),
            }
        }
    )
    with pytest.raises(ValueError, match="distal_start_bead=3"):
        ModelBuilder(cfg).build()


def test_reject_omitting_root_torsions_without_transition_geometry():
    cfg = conditions()[1]
    with pytest.raises(ValueError, match="omit_positional requires"):
        cfg.with_overrides({"flagella": {"initial_bundle_mode": "phase_aligned_rear"}})


def test_file_coaxial_phase_preserves_shape_and_changes_only_the_selected_chain():
    path = CAMPAIGN.with_name("2010_hex_nf3_g1_coaxial_slot2_012s_issue263.yaml")
    reference, minus, plus = [ModelBuilder(cfg).build() for cfg in conditions(path)]
    flag = reference.flagella_indices[1]
    anchor = reference.positions_m[reference.flagella_attach_body_indices[1]]
    axis = np.asarray(reference.initial_geometry_metadata["distal_axis_unit"])
    arm = reference.positions_m[flag] - anchor
    axial = np.outer(arm @ axis, axis)
    radial = arm - axial
    for deg, model in ((-5, minus), (5, plus)):
        angle = np.deg2rad(deg)
        expected = (
            anchor
            + axial
            + np.cos(angle) * radial
            + np.sin(angle) * np.cross(axis, radial)
        )
        np.testing.assert_allclose(
            model.positions_m[flag], expected, atol=1e-20, rtol=0
        )
        np.testing.assert_array_equal(
            np.delete(model.positions_m, flag, axis=0),
            np.delete(reference.positions_m, flag, axis=0),
        )
        np.testing.assert_allclose(
            model.flagella_initial_phases_rad - reference.flagella_initial_phases_rad,
            [0, angle, 0],
            atol=1e-15,
        )
        np.testing.assert_allclose(
            list(model.root_bending_rest_rad.values()),
            list(reference.root_bending_rest_rad.values()),
            atol=1e-13,
            rtol=0,
        )
        assert model.initial_geometry_metadata["applied_screw_phase_offsets_deg"] == [
            0,
            deg,
            0,
        ]
        assert "common_phase_deg" not in model.initial_geometry_metadata
        np.testing.assert_allclose(
            model.initial_geometry_metadata["filament_phases_deg"],
            np.rad2deg(model.flagella_initial_phases_rad),
        )


def test_file_coaxial_phase_rechecks_clearance_after_rotation():
    path = CAMPAIGN.with_name("2010_hex_nf3_g1_coaxial_slot2_012s_issue263.yaml")
    cfg = conditions(path)[0].with_overrides(
        {"flagella": {"initial_phase_offsets_deg": [0, 90, 0]}}
    )
    with pytest.raises(ValueError, match="overlapping nonbonded"):
        ModelBuilder(cfg).build()


def test_file_phase_rejects_rotation_around_an_off_axis_attachment():
    cfg = conditions()[2].with_overrides(
        {"flagella": {"initial_phase_offsets_deg": [0, 5, 0]}}
    )
    with pytest.raises(ValueError, match="coaxial attachment"):
        ModelBuilder(cfg).build()


def _archived_phase(cfg, path, angle):
    return cfg.with_overrides(
        {
            "flagella": {
                "initial_bundle_state_path": str(path),
                "initial_bundle_state_sha256": hashlib.sha256(
                    path.read_bytes()
                ).hexdigest(),
                "initial_phase_offsets_deg": [0, angle, 0],
            }
        }
    )


@pytest.mark.parametrize("angle", [-5, 5])
def test_archived_noncoaxial_phase_preserves_the_unperturbed_rest_state(angle):
    # Use the retained-torsion condition so both kinds of rest angle are covered.
    cfg = conditions()[0]
    reference = ModelBuilder(cfg).build()
    model = ModelBuilder(_archived_phase(cfg, PERTURBATIONS, angle)).build()
    indices = model.flagella_indices[1]
    other = np.setdiff1d(np.arange(len(model.positions_m)), indices)
    np.testing.assert_array_equal(
        model.positions_m[other], reference.positions_m[other]
    )
    np.testing.assert_array_equal(
        model.positions_m[indices[0]], reference.positions_m[indices[0]]
    )
    assert not np.array_equal(
        model.positions_m[indices[3:]], reference.positions_m[indices[3:]]
    )
    np.testing.assert_array_equal(
        model.spring_rest_lengths_m, reference.spring_rest_lengths_m
    )
    assert model.root_bending_rest_rad == reference.root_bending_rest_rad
    assert model.root_torsion_rest_rad == reference.root_torsion_rest_rad
    np.testing.assert_allclose(
        model.flagella_initial_phases_rad - reference.flagella_initial_phases_rad,
        np.deg2rad([0, angle, 0]),
        rtol=0,
        atol=1e-15,
    )
    assert (
        model.initial_geometry_metadata["phase_perturbation_source"]
        == "archived_coordinates"
    )
    assert model.initial_geometry_metadata["min_body_segment_distance_um"] >= 0.2


def test_archived_noncoaxial_phase_checks_that_coordinates_match_the_claim(tmp_path):
    data = json.loads(PERTURBATIONS.read_text())
    record = data["conditions"][0]["phase_perturbations"][0]
    record["flagella_positions_over_b"][1][3][1] += 0.001
    bad = tmp_path / "changed.json"
    bad.write_text(json.dumps(data))
    cfg = _archived_phase(conditions()[0], bad, -5)
    with pytest.raises(ValueError, match="specified screw rotation"):
        ModelBuilder(cfg).build()
