"""Exercise discrete-contact stepping through the simulator and failed-step retries."""

import csv
from pathlib import Path

import numpy as np
import pytest

from sim_swim.analysis.multi_run_campaign import load_yaml
from sim_swim.dynamics import contact_events, contact_integration
from sim_swim.dynamics.time_integration import verify_frozen_dihedral_increment
from sim_swim.sim.core import Simulator
from sim_swim.sim.params import SimulationConfig

ROOT = Path(__file__).resolve().parents[1]
METHOD = "torsion_exponential_discrete_contact"


def simulation_config(method=METHOD):
    raw = load_yaml(ROOT / "conf/sim_swim_2010_hex.yaml")
    return SimulationConfig.from_dict(raw).with_overrides(
        {
            "time": {"integration": {"method": method}},
            "output": {
                "rotation_diagnostics": True,
                "segment_contact_diagnostics": True,
            },
        }
    )


def test_nearly_straight_torsion_plane_cannot_reverse_unobserved():
    before = 1e-6 * np.array([[-1, 1e-6, 0], [0, 0, 0], [1, 0, 0], [2, 1, 0.1]])
    after = before.copy()
    after[0, 1] *= -1
    quads = np.array([[0, 1, 2, 3]])
    with pytest.raises(RuntimeError, match="Unresolved frozen torsion update"):
        verify_frozen_dihedral_increment(before, after, quads)

    # Crossing the angular reporting cut by a small increment is resolved.
    before[3] = [2e-6, -1e-6, 1e-11]
    after = before.copy()
    after[3, 2] *= -1
    verify_frozen_dihedral_increment(before, after, quads)


@pytest.mark.parametrize(
    "method,module,kernel",
    [
        (METHOD, contact_integration, "discrete_contact_step"),
        ("torsion_event_contact", contact_events, "event_contact_step"),
    ],
)
def test_discrete_contact_rejected_step_can_be_retried(
    monkeypatch, method, module, kernel
):
    config = simulation_config(method)
    candidate = Simulator(config).engine
    reference = Simulator(config).engine
    before = candidate.model.positions_m.copy()
    orientations = [values.copy() for values in candidate.local_twist_orientations]
    flags = candidate.model.flag_states.copy()
    torque = candidate.model.torque_signs.copy()

    def reject(*args, **kwargs):
        raise RuntimeError("unresolved contact")

    with monkeypatch.context() as patch:
        patch.setattr(module, kernel, reject)
        with pytest.raises(RuntimeError, match="unresolved contact"):
            candidate.step(config.dt_star)
    assert candidate.t_star == candidate.segment_contact_tracker.steps == 0
    assert not candidate.motor_reaction_support_bead_counts_observed
    np.testing.assert_array_equal(candidate.model.positions_m, before)
    np.testing.assert_array_equal(candidate.model.flag_states, flags)
    np.testing.assert_array_equal(candidate.model.torque_signs, torque)
    for original, current in zip(
        orientations, candidate.local_twist_orientations, strict=True
    ):
        np.testing.assert_array_equal(original, current)
    actual, control = candidate.step(config.dt_star), reference.step(config.dt_star)
    np.testing.assert_array_equal(actual.positions_after_m, control.positions_after_m)


@pytest.mark.parametrize("method", [METHOD, "torsion_event_contact"])
def test_discrete_contact_work_is_recorded_separately(tmp_path, method):
    config = simulation_config(method)
    sim = Simulator(config)
    initial = sim.engine.step(0)
    assert initial.frozen_discrete_contact_dissipation_J == 0
    sim.run(
        2 * config.dt_s,
        step_summary_dir=tmp_path,
        output_policy="compact",
        archive_interval_s=config.dt_s,
    )
    with (tmp_path / "rotation_diagnostics.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    assert "frozen_torsion_dissipation_J" not in rows[-1]
    assert float(rows[-1]["frozen_discrete_contact_dissipation_J"]) > 0
    signed_work = np.array([float(row["motor_work_J"]) for row in rows])
    assert float(rows[-1]["motor_work_abs_J"]) == pytest.approx(
        abs(np.diff(signed_work)).sum(), rel=1e-12, abs=0
    )
    assert "total_force_work_J" in rows[-1]
    with pytest.raises(ValueError, match="exponential_cutoff"):
        config.with_overrides(
            {
                "potentials": {
                    "spring_spring_repulsion": {"force_curve": "continuous_cutoff"}
                }
            }
        )
    with pytest.raises(ValueError, match="Brownian"):
        config.with_overrides({"brownian": {"enabled": True}})
