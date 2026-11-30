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


def conditions():
    campaign = normalize_campaign_config(load_yaml(CAMPAIGN))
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
