from pathlib import Path

import numpy as np
import pytest

from sim_swim.analysis.multi_run_campaign import (
    build_campaign_conditions,
    load_yaml,
    normalize_campaign_config,
)
from sim_swim.model.builder import ModelBuilder
from sim_swim.sim.params import SimulationConfig

pytestmark = pytest.mark.light

ROOT = Path(__file__).resolve().parents[1]
CAMPAIGNS = ROOT / "conf/phase2_multi_run"


def _conditions(filename):
    campaign = normalize_campaign_config(load_yaml(CAMPAIGNS / filename))
    base = SimulationConfig.from_dict(load_yaml(ROOT / campaign["base_config"]))
    return [
        (condition, base.with_overrides(condition["config_overrides"]))
        for condition in build_campaign_conditions(campaign)
    ]


def test_length_count_campaign_preserves_reference_placement_and_topology():
    references = {
        cfg.flagella.n_flagella: ModelBuilder(cfg).build()
        for condition, cfg in _conditions(
            "2010_hex_long_flagella_validation_issue289.yaml"
        )
        if condition["condition_id"].endswith("__ref25")
    }
    cases = _conditions("2010_hex_length_count_validation_issue290.yaml")
    assert len(cases) == 12
    for condition, cfg in cases:
        nf = cfg.flagella.n_flagella
        n_beads = cfg.flagella.n_beads_per_flagellum
        model = ModelBuilder(cfg).build()
        reference = references[nf]
        assert cfg.flagella.initial_reference_beads == 16
        assert cfg.total_steps == 500_000
        assert cfg.dt_s == pytest.approx(4e-6)
        assert model.positions_m.shape == (30 + nf * n_beads, 3)
        np.testing.assert_array_equal(
            model.flagella_attach_body_indices, reference.flagella_attach_body_indices
        )
        np.testing.assert_array_equal(
            model.flagella_initial_phases_rad, reference.flagella_initial_phases_rad
        )
        np.testing.assert_array_equal(
            model.positions_m[model.body_indices],
            reference.positions_m[reference.body_indices],
        )
        for indices, reference_indices in zip(
            model.flagella_indices, reference.flagella_indices
        ):
            assert len(indices) == n_beads
            np.testing.assert_array_equal(
                model.positions_m[indices],
                reference.positions_m[reference_indices[:n_beads]],
            )
            axis = (
                reference.positions_m[reference_indices[-1]]
                - reference.positions_m[reference_indices[0]]
            )
            axis /= np.linalg.norm(axis)
            projection = np.dot(
                model.positions_m[indices[-1]] - model.positions_m[indices[0]], axis
            )
            assert projection / cfg.b_m == pytest.approx((n_beads - 1) * 0.5, abs=3e-4)
        assert len(reference.spring_pairs) - len(model.spring_pairs) == nf * (
            16 - n_beads
        )
        assert len(reference.bending_triplets) - len(model.bending_triplets) == nf * (
            16 - n_beads
        )
        assert len(reference.torsion_quads) - len(model.torsion_quads) == nf * (
            16 - n_beads
        )
        for indices in (
            model.spring_pairs,
            model.bending_triplets,
            model.torsion_quads,
            model.motor_triplets,
        ):
            assert np.all(indices < len(model.positions_m))


def test_reference_length_is_opt_in_and_validated():
    _, cfg = _conditions("2010_hex_long_flagella_validation_issue289.yaml")[0]
    model = ModelBuilder(cfg).build()
    explicit = cfg.with_overrides({"flagella": {"initial_reference_beads": 16}})
    np.testing.assert_array_equal(
        ModelBuilder(explicit).build().positions_m, model.positions_m
    )
    assert cfg.flagella.initial_reference_beads is None
    for invalid in (15, 0, 16.5, True):
        with pytest.raises(ValueError, match="initial_reference_beads"):
            cfg.with_overrides({"flagella": {"initial_reference_beads": invalid}})
    with pytest.raises(ValueError, match="full_flagella"):
        explicit.with_overrides({"flagella": {"stub_mode": "minimal_basal_stub"}})
