"""Fixed-clock finite-segment contact events and the whole-interval checks."""

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.optimize import brentq

from sim_swim.analysis.multi_run_campaign import (
    build_campaign_conditions,
    load_yaml,
    normalize_campaign_config,
)
from sim_swim.dynamics import contact_events
from sim_swim.dynamics.contact_event_bounds import (
    _gradient_bounds,
    _projected_reactions,
    _verify_separation,
)
from sim_swim.dynamics.contact_events import _FrozenContacts, _partition_frozen_step
from sim_swim.dynamics.contact_integration import (
    ContactEventRequired,
    _distance_gradient,
    _instantaneous_distance_gradient,
)
from sim_swim.dynamics.engine import DynamicsEngine
from sim_swim.dynamics.time_integration import (
    torsion_exponential_step,
    weighted_spring_tangents,
)
from sim_swim.model.builder import ModelBuilder
from sim_swim.sim.params import SimulationConfig

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("fallback", [False, True])
def test_axial_spring_tangent_relaxes_drift_over_the_full_contact_step(
    monkeypatch, fallback
):
    positions = np.array([[0.0, 0.0, 0.0], [1.45, 0.0, 0.0]])
    pairs = np.array([[0, 1]])
    forces = np.array([[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]])
    dt = 0.1
    basis = weighted_spring_tangents(
        positions, pairs, np.array([1.0]), np.array([2.0]), 0.5, 0.8, clamp_eps=1e-3
    )
    if fallback:

        def require_event_solve(*args, **kwargs):
            raise ContactEventRequired

        monkeypatch.setattr(
            contact_events, "discrete_contact_step", require_event_solve
        )
    delta, dissipated = contact_events.event_contact_step(
        positions,
        np.empty((0, 4), dtype=int),
        np.empty(0),
        np.eye(6),
        forces,
        np.zeros_like(forces),
        pairs,
        np.empty((0, 2), dtype=int),
        0.0,
        1.0,
        1.0,
        dt,
        spring_tangent_basis=basis,
    )
    tangent = 2.0 * (1.0 + 0.9**2) / (1.0 - 0.9**2) ** 2
    step = -np.expm1(-2.0 * tangent * dt) / (2.0 * tangent)
    np.testing.assert_allclose(delta, forces * step, atol=1e-15)
    assert dissipated == pytest.approx(2.0 * step - 2.0 * tangent * step**2)


def test_axial_spring_tangent_in_smooth_frozen_update():
    positions = np.zeros((2, 3))
    drift = np.array([[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]])
    basis = (2.0 * drift).reshape(1, -1)
    dt = 0.1
    delta, energy = torsion_exponential_step(
        positions,
        np.empty((0, 4), dtype=int),
        np.empty(0),
        np.eye(6),
        drift,
        dt,
        spring_tangent_basis=basis,
    )
    step = -np.expm1(-8.0 * dt) / 8.0
    np.testing.assert_allclose(delta, drift * step, atol=1e-15)
    assert energy == pytest.approx(8.0 * step**2)


def test_almost_dependent_contact_reactions_keep_the_small_normal_direction():
    weighted = np.array(
        [[[1.0, 0.0, 0.0], [1.0, 1.0, 0.0]], [[1.0, 0.0, 0.0], [1.0, 4e-11, 0.0]]]
    )
    singular = np.linalg.svd(weighted, compute_uv=False)
    assert np.linalg.det(weighted[1] @ weighted[1].T) == 0
    expected = np.array([[0.2, 0.4], [0.3, 0.6]])
    scale = 2.0
    force = -scale * np.einsum("bij,bi->bj", weighted, expected)
    np.testing.assert_allclose(
        _projected_reactions(weighted, singular, force, scale), expected, atol=1e-14
    )


@pytest.mark.parametrize("required_partition", [2, 8])
def test_partition_keeps_outer_stiffness_and_disallows_an_out_of_reach_endpoint(
    monkeypatch, required_partition
):
    positions = np.array([[0, 0, 0], [1, 0, 0], [0, 2, 0], [1, 2, 0]], dtype=float)
    pairs = np.arange(4).reshape(1, 4)
    system = _FrozenContacts(
        positions,
        np.eye(12),
        2 * np.eye(12)[:1],
        np.eye(12)[0],
        0.1,
        0.1,
        1.0,
        0.2,
        pairs,
        np.full(4, 0.2),
        1e-14,
    )
    springs = pairs.reshape(2, 2)
    segments = np.array([[0, 1]])
    repulsion = np.zeros_like(positions)
    solve = contact_events.discrete_contact_step
    subdivisions = []

    def solve_short_substep(*args, **kwargs):
        count = round(system.dt / args[-1])
        subdivisions.append(count)
        if count < required_partition:
            raise RuntimeError("Sweep requires a shorter partition")
        return solve(*args, **kwargs)

    monkeypatch.setattr(contact_events, "discrete_contact_step", solve_short_substep)
    delta, loss = _partition_frozen_step(
        system, 0.0, repulsion, springs, segments, 0.1 * np.e
    )
    expected = -np.expm1(-0.8) / 4
    np.testing.assert_allclose(delta.ravel(), expected * np.eye(12)[0], atol=1e-14)
    assert loss == pytest.approx(expected - 2 * expected**2, rel=1e-12)
    rejected = [count for count in (2, 4) if count < required_partition]
    assert subdivisions == rejected + [required_partition] * required_partition

    initial = positions.copy()
    system.travel[:] = 1e-4
    assert (
        _partition_frozen_step(system, 0.0, repulsion, springs, segments, 0.1 * np.e)
        is None
    )
    np.testing.assert_array_equal(system.positions, initial)


@pytest.mark.parametrize("partition_succeeds", [True, False])
@pytest.mark.parametrize(
    ("failure", "message"),
    [
        ("cycle", "Unresolved sequence of contact events"),
        ("release", "Contact release exceeds the geometric tolerance"),
    ],
)
def test_unresolved_contact_event_tries_the_verified_partition(
    monkeypatch, partition_succeeds, failure, message
):
    positions = np.array([[0, 0, 0], [1, 0, 0], [0, 2, 0], [1, 2, 0]], dtype=float)
    system = _FrozenContacts(
        positions,
        np.eye(12),
        np.empty((0, 12)),
        np.zeros(12),
        0.1,
        0.1,
        1.0,
        0.2,
        np.arange(4).reshape(1, 4),
        np.full(4, 0.2),
        1e-14,
    )

    def zero_time_arc(start, state, modes, _max_step, _release_gap, *, check_effort):
        next_mode = 0 if modes[0] == 1 else 1
        return SimpleNamespace(t=[start], y=state[:, None]), (0, next_mode)

    def release_arc(start, state, _modes, _max_step, _release_gap, *, check_effort):
        endpoint = state.copy()
        endpoint[0] = 1.0
        return SimpleNamespace(t=[start + 0.25], y=endpoint[:, None]), (0, 1)

    if failure == "cycle":
        monkeypatch.setattr(system, "gap", lambda *_: system.eps / 2)
        monkeypatch.setattr(system, "integrate_arc", zero_time_arc)
    else:
        monkeypatch.setattr(
            system, "gap", lambda displacement, _: 2 * system.eps * np.any(displacement)
        )
        monkeypatch.setattr(system, "integrate_arc", release_arc)

    verified = (np.zeros_like(positions), 0.0)
    attempts = []

    def try_partition():
        attempts.append(True)
        return verified if partition_succeeds else None

    if partition_succeeds:
        assert system.solve(0.0, 0.25, try_partition=try_partition) is verified
    else:
        with pytest.raises(RuntimeError, match=message):
            system.solve(0.0, 0.25, try_partition=try_partition)
    assert attempts == [True]


def test_batched_contact_rows_match_individual_pairs():
    positions = np.array(
        [
            [0, 0, 0],
            [2, 0, 0],
            [1, -1, 1],
            [1, 1, 1],
            [0, 1, 0],
            [2, 1, 0],
            [3, 2, 1],
            [4, 2, 2],
        ],
        dtype=float,
    )
    # Interior crossing, parallel tie, endpoint projection, and point segments.
    pairs = np.array(
        [
            [0, 1, 2, 3],
            [0, 1, 4, 5],
            [0, 1, 6, 7],
            [1, 1, 2, 3],
            [6, 7, 1, 1],
            [0, 0, 7, 7],
        ]
    )
    n = positions.size
    system = _FrozenContacts(
        positions,
        np.eye(n),
        np.empty((0, n)),
        np.zeros(n),
        0.5,
        0.1,
        1,
        1,
        pairs,
        np.ones(len(positions)),
        1e-12,
    )
    indices = np.array([5, 1, 0, 4, 3, 2, 1])
    expected = np.zeros((len(indices), *positions.shape))
    for row, pair in zip(expected, pairs[indices], strict=True):
        np.add.at(row, pair, _instantaneous_distance_gradient(positions[pair]))
    np.testing.assert_array_equal(
        system.gradients(positions, indices), expected.reshape(len(indices), -1)
    )
    positions[7] = positions[0]
    with pytest.raises(RuntimeError, match="no resolved midpoint normal"):
        system.gradients(positions, indices)


def test_contact_and_release_with_separated_endpoints(monkeypatch):
    cutoff, decay, fc, mobility, dt = 1e-7, 5e-8, 1e-12, 1e9, 4e-4
    q = cutoff * np.array([[-2, 0, 0], [2, 0, 0], [0, -2, 1.04], [0, 2, 1.04]])
    normal = np.array([-0.5, -0.5, 0.5, 0.5])[:, None] * np.array([0, 0, 1])
    tangent = np.tile([0.5, 0.0, 0.0], (4, 1))
    a, b, stiffness = -0.4, -1.0, 4.0
    force = fc * (a * normal + b * tangent)
    system = _FrozenContacts(
        q,
        mobility * np.eye(q.size),
        (normal + tangent).reshape(1, -1) * np.sqrt(stiffness / (mobility * dt)),
        force.ravel(),
        cutoff,
        decay,
        fc,
        dt,
        np.array([[0, 1, 2, 3]]),
        np.full(4, 1e-6),
        64 * np.finfo(float).eps * abs(q).max(),
    )
    displacement, loss = system.solve(0.0, max_step=0.25)
    partition_trials = []

    def decline_partition():
        partition_trials.append(True)
        return None

    with monkeypatch.context() as patch:
        patch.setattr(
            "sim_swim.dynamics.contact_event_bounds._PARTITION_TRIAL_INTERVALS", 1
        )
        resumed_displacement, resumed_loss = system.solve(
            0.0, max_step=0.25, try_partition=decline_partition
        )
    assert partition_trials == [True]
    np.testing.assert_array_equal(resumed_displacement, displacement)
    assert resumed_loss == loss

    partition_trials.clear()
    verified = displacement, loss
    with monkeypatch.context() as patch:
        patch.setattr(
            "sim_swim.dynamics.contact_events._PARTITION_TRIAL_RHS_EVALUATIONS", 1
        )
        resumed_displacement, resumed_loss = system.solve(
            0.0, max_step=0.25, try_partition=decline_partition
        )
        assert (
            system.solve(0.0, max_step=0.25, try_partition=lambda: verified) is verified
        )
    assert partition_trials == [True]
    np.testing.assert_array_equal(resumed_displacement, displacement)
    assert resumed_loss == loss

    # In units of dt and M*Fc*dt, before contact the sum of the two modal
    # displacements obeys S'=a+b-2*k*S; their difference obeys D'=a-b.
    scale = mobility * fc * dt
    gap = 0.04 * cutoff / scale

    def free_gap(t):
        return (
            gap
            + (a - b) * t / 2
            + (a + b) * (-np.expm1(-2 * stiffness * t)) / (4 * stiffness)
        )

    closest = np.log(-(a + b) / (a - b)) / (2 * stiffness)
    enter = brentq(free_gap, 0, closest, xtol=1e-15)
    at_entry = (a + b) / (2 * stiffness) * (-np.expm1(-2 * stiffness * enter))
    # On the sliding face S'=b-k*S, until the required reaction k*S-a reaches zero.
    leave = enter - np.log((a - b) / (stiffness * at_entry - b)) / stiffness
    end_sum = (a + b) / (2 * stiffness) + (
        a / stiffness - (a + b) / (2 * stiffness)
    ) * np.exp(-2 * stiffness * (1 - leave))
    end_diff = -2 * gap - a / stiffness + (a - b) * (1 - leave)
    expected = (
        scale * ((end_sum + end_diff) * normal + (end_sum - end_diff) * tangent) / 2
    )
    np.testing.assert_allclose(displacement, expected, rtol=1e-8, atol=1e-17)
    assert loss == pytest.approx(
        np.sum(force * expected)
        - 0.5 * np.linalg.norm(system.basis @ expected.ravel()) ** 2,
        rel=1e-8,
        abs=0,
    )

    # A polynomial with the same outside/outside classification can enter the potential.
    path = np.repeat(q[None], 3, axis=0)
    path[1, 2:, 2] -= 0.3 * cutoff
    with pytest.raises(RuntimeError, match="cutoff"):
        _verify_separation(path[None], np.array([1]), cutoff, system.eps)


@pytest.mark.parametrize(
    "pose, time_s, legacy_reference",
    [
        (
            "docs/codex-runs/20261201_065741_phase2_issue263_phase_contact_replay/minus5_21468.csv",
            0.021468,
            True,
        ),
        ("tests/fixtures/g1_contact_release_m.csv", 0.010404, False),
    ],
    ids=["three-coupled-contacts", "one-contact-releases-as-another-enters"],
)
def test_g1_event_step_matches_refined_reference(pose, time_s, legacy_reference):
    campaign = normalize_campaign_config(
        load_yaml(
            ROOT
            / "conf/phase2_multi_run/2010_hex_nf3_g1_coaxial_event_contact_012s_issue263.yaml"
        )
    )
    condition = next(
        c
        for c in build_campaign_conditions(campaign)
        if c["condition_id"].endswith("minus5")
    )
    cfg = SimulationConfig.from_dict(
        load_yaml(ROOT / campaign["base_config"])
    ).with_overrides(condition["config_overrides"])
    assert cfg.time.integration_method == "torsion_event_contact"
    start = np.loadtxt(ROOT / pose, delimiter=",", skiprows=1)

    def integrate(config, substeps):
        model = ModelBuilder(config).build()
        engine = DynamicsEngine(model, config)
        model.positions_m = start.copy()
        engine.t_star = time_s / config.tau_s
        work = loss = 0.0
        for _ in range(substeps):
            step = engine.step(config.dt_star / substeps)
            work += float(
                np.sum(
                    step.motor_forces
                    * (step.positions_after_m - step.positions_before_m)
                )
            )
            loss += step.frozen_discrete_contact_dissipation_J
        return model.positions_m - start, work, loss

    coarse, work, loss = integrate(cfg, 1)
    if legacy_reference:
        fine_cfg = cfg.with_overrides(
            {
                "time": {
                    "integration": {"method": "torsion_exponential_discrete_contact"}
                }
            }
        )
        with pytest.raises(RuntimeError, match="re-entered"):
            integrate(fine_cfg, 1)
        fine, fine_work, fine_loss = integrate(fine_cfg, 64)
    else:
        fine, fine_work, fine_loss = integrate(cfg, 4)
    assert np.linalg.norm(coarse - fine) < 1e-4 * np.linalg.norm(fine)
    assert work > 0 and loss > 0
    assert work == pytest.approx(fine_work, rel=1e-4, abs=0)
    assert loss == pytest.approx(fine_loss, rel=1e-4, abs=0)


def test_zero_external_load_relaxes_an_inside_pair_to_the_cutoff():
    from sim_swim.dynamics.contact_events import _resolve_event_step

    cutoff, decay, scale, mobility, dt = 1e-7, 5e-8, 1e-12, 1e9, 4e-4
    gap = -0.25 * cutoff
    q = cutoff * np.array([[-2.0, 0, 0], [2.0, 0, 0], [0, -2, 0.75], [0, 2, 0.75]])
    normal = np.array([-0.5, -0.5, 0.5, 0.5])[:, None] * np.array([0, 0, 1])
    repulsion = scale * np.exp(-gap / decay) * normal
    dx, loss = _resolve_event_step(
        q,
        np.empty((0, 4), int),
        np.empty(0),
        mobility * np.eye(q.size),
        repulsion,
        repulsion,
        np.array([[0, 1], [2, 3]]),
        np.array([[0, 1]]),
        scale * decay * np.exp(cutoff / decay),
        decay,
        cutoff,
        dt,
    )
    np.testing.assert_allclose(dx, -gap * normal, rtol=1e-8, atol=1e-17)
    assert loss == pytest.approx(
        scale * decay * np.expm1(-gap / decay), rel=1e-8, abs=0
    )


def test_bernstein_curve_matches_scipy_dense_output_between_ode_nodes():
    from math import comb

    from scipy.integrate import solve_ivp

    from sim_swim.dynamics.contact_event_bounds import _control_points

    initial = np.linspace(-0.3, 0.4, 13)
    solved = solve_ivp(
        lambda t, y: np.cos(t + np.arange(len(y))) * y + np.sin(3 * t),
        (0, 1),
        initial,
        method="DOP853",
        dense_output=True,
        rtol=1e-10,
        atol=1e-13,
    )
    for arc in solved.sol.interpolants:
        controls = _control_points(arc, (4, 3), 2e-9)
        n = len(controls) - 1
        for fraction in np.linspace(0, 1, 11):
            expected = arc(arc.t_old + arc.h * fraction)[:-1].reshape(4, 3) * 2e-9
            obtained = sum(
                p * comb(n, j) * fraction**j * (1 - fraction) ** (n - j)
                for j, p in enumerate(controls)
            )
            np.testing.assert_allclose(obtained, expected, atol=5e-24, rtol=1e-12)


@pytest.mark.parametrize("pair", [[0, 1, 2, 3], [3, 2, 1, 0]])
def test_gradient_enclosure_when_a_closest_endpoint_slides_or_changes(pair):
    # One almost-parallel segment projects into the interior of the second.
    positions = np.array([[0.5, 1, 0], [1.5, 1.01, 0.1], [0, 0, 0], [2, 0, 0]])
    curves = np.zeros((2, 3, 4, 3))
    curves[0, 1, :2, 0] = 0.0005
    curves[0, 2, :2, 0] = 0.001
    # The same endpoint is closest at both ends of the second curve. The
    # closest point moves along the first segment halfway through the interval.
    curves[1, 1, 1, 1] = -0.04
    ids = np.array(pair)
    _, gradients, bounds = _gradient_bounds(curves, positions, ids[None])
    assert np.sqrt(2) * 0.0005 <= bounds[0, 0] < 0.01
    assert bounds[1, 0] > 1
    for curve, initial, enclosure in zip(curves, gradients, bounds, strict=True):
        for time in np.linspace(0, 1, 17):
            weights = [(1 - time) ** 2, 2 * time * (1 - time), time**2]
            q = (positions + np.einsum("t,tij->ij", weights, curve))[ids]
            gradient = _distance_gradient(q, q, 0)
            delta = gradient - initial.reshape(4, 3)[ids]
            assert np.linalg.norm(delta) <= enclosure[0] + 1e-14
