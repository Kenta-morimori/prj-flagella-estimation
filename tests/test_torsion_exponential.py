"""Fixed-timestep torsion relaxation and integration-entry-point regressions."""

import csv
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from sim_swim.analysis.multi_run_campaign import load_yaml
from sim_swim.dynamics.forces import dihedral_angles_and_gradients
from sim_swim.dynamics.time_integration import torsion_exponential_step
from sim_swim.sim.core import Simulator
from sim_swim.sim.params import SimulationConfig, TimeParams

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("k", [1e-12, 1.0])
def test_frozen_step_matches_dense_exponential_and_dissipation(k):
    p = np.array([[0, 1, 0], [0, 0, 0], [1, 0, 0], [1, 1, 1], [2, 1, 1.2]])
    quads = np.array([[0, 1, 2, 3], [1, 2, 3, 4]])
    stiffness = k * np.array([3.0, 7.0])
    rng = np.random.default_rng(832)
    A = rng.normal(size=(p.size, p.size))
    M = A @ A.T + np.eye(p.size)
    F0 = rng.normal(size=p.size)
    v0 = M @ F0
    dt = 0.13
    delta, elastic_work = torsion_exponential_step(p, quads, stiffness, M, v0, dt)

    _, gradient = dihedral_angles_and_gradients(p[quads])
    K = np.zeros_like(M)
    for quad, kt, g in zip(quads, stiffness, gradient, strict=True):
        coords = (quad[:, None] * 3 + np.arange(3)).ravel()
        K[np.ix_(coords, coords)] += kt * np.outer(g, g)
    # Dense augmented matrix supplies the constant affine force without using
    # the candidate's reduced-coordinate diagonalization.
    generator = np.zeros((p.size + 1, p.size + 1))
    generator[:-1, :-1] = -M @ K
    generator[:-1, -1] = v0
    reference = expm(dt * generator)[:-1, -1]
    np.testing.assert_allclose(delta.ravel(), reference, rtol=2e-12, atol=1e-13)

    nodes, weights = np.polynomial.legendre.leggauss(32)
    dissipation = 0.0
    for s, w in zip(nodes, weights):
        dq = expm((1 + s) * dt * 0.5 * generator)[:-1, -1]
        f = F0 - K @ dq
        dissipation += w * dt / 2 * (f @ M @ f)
    assert F0 @ reference - elastic_work == pytest.approx(dissipation, rel=1e-12)

    rotation = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
    transform = np.kron(np.eye(len(p)), rotation)
    moved, moved_work = torsion_exponential_step(
        p @ rotation.T + np.array([2.0, 5.0, -1.0]),
        quads,
        stiffness,
        transform @ M @ transform.T,
        transform @ v0,
        dt,
    )
    np.testing.assert_allclose(moved, delta @ rotation.T, rtol=2e-12, atol=1e-13)
    assert moved_work == pytest.approx(elastic_work, rel=1e-12)


def test_simulator_opt_in_step_and_compatible_overrides(tmp_path):
    base = SimulationConfig.from_dict(load_yaml(ROOT / "conf/sim_swim_2010_hex.yaml"))
    assert base.time.integration_method == "euler"
    assert "integration_method" not in base.time_manifest()
    with pytest.raises(ValueError, match="integration.method"):
        TimeParams(integration_method="unknown")
    cfg = base.with_overrides(
        {"time": {"integration": {"method": "torsion_exponential"}}}
    )
    cfg = cfg.with_overrides({"output": {"rotation_diagnostics": True}})
    assert cfg.dt_s == base.dt_s
    assert cfg.time_manifest()["integration_method"] == "torsion_exponential"
    for time_override in [{"dt_star": 2e-4}, {"integration": {"dt_star": 2e-4}}]:
        other = cfg.with_overrides({"time": time_override})
        assert other.time.integration_method == "torsion_exponential"
        assert other.dt_star == pytest.approx(2e-4)
    legacy_step = base.with_overrides(
        {"time": {"dt_star": 2e-4, "integration": {"method": "torsion_exponential"}}}
    )
    assert legacy_step.dt_star == pytest.approx(2e-4)
    assert legacy_step.time.integration_method == "torsion_exponential"
    with pytest.raises(ValueError, match="Conflicting time integration settings"):
        base.with_overrides(
            {"time": {"dt_star": 2e-4, "integration": {"dt_star": 1e-4}}}
        )

    candidate, control = Simulator(cfg), Simulator(base)
    Dc = candidate.engine.step(0.0)
    De = control.engine.step(0.0)
    np.testing.assert_array_equal(Dc.total_forces, De.total_forces)
    np.testing.assert_array_equal(Dc.positions_before_m, Dc.positions_after_m)
    candidate.run(
        2 * cfg.dt_s,
        step_summary_dir=tmp_path,
        output_policy="compact",
        archive_interval_s=cfg.dt_s,
    )
    with (tmp_path / "rotation_diagnostics.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert rows[0]["frozen_torsion_dissipation_J"] == "0.0"
    assert (
        0
        < float(rows[-1]["frozen_torsion_dissipation_J"])
        <= float(rows[-1]["total_force_work_J"])
    )
    with pytest.raises(ValueError, match="Brownian"):
        cfg.with_overrides({"brownian": {"enabled": True}})
    with pytest.raises(ValueError, match="torsion stiffness"):
        Simulator(cfg.with_overrides({"potentials": {"torsion": {"kt_over_T": -1.0}}}))
    with pytest.raises(ValueError, match="integration.method"):
        cfg.with_overrides({"time": {"integration": {"method": "unknown"}}})
