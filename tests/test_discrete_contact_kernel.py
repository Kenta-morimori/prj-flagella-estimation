"""Frozen torsion/contact-step invariants and swept broad-phase regressions."""

import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from sim_swim.dynamics.contact_integration import (
    ContactEventRequired,
    _distance,
    _distance_gradient,
    _prox_gap,
    _relative_secant,
    discrete_contact_step,
)
from sim_swim.dynamics.time_integration import torsion_exponential_step

CUTOFF = 2e-7
DECAY = 1e-7
AMPLITUDE = 2e-20
DT = 4e-6
SPRINGS = np.array([[0, 1], [2, 3]])
PAIRS = np.array([[0, 1]])
NO_QUADS = np.empty((0, 4), int)


def pair(gap):
    q = (
        np.array([[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 1.0, 0.0]])
        * 1e-7
    )
    q[2:, 2] = CUTOFF + gap
    return q


def update(q, force, repulsion=None, pairs=PAIRS):
    return discrete_contact_step(
        q,
        NO_QUADS,
        np.zeros(0),
        1e9 * np.eye(q.size),
        force,
        np.zeros_like(q) if repulsion is None else repulsion,
        SPRINGS,
        pairs,
        AMPLITUDE,
        DECAY,
        CUTOFF,
        DT,
    )


def potential(gap):
    if gap >= 0.0:
        return 0.0
    return AMPLITUDE * np.exp(-CUTOFF / DECAY) * np.expm1(-gap / DECAY)


@pytest.mark.parametrize(
    "start_nm,end_nm", [(-0.1, 0.3), (0.3, -0.1), (-0.3, -0.1), (0.2, 0.3)]
)
def test_pair_work_and_rigid_motion(start_nm, end_nm):
    q0 = pair(start_nm * 1e-9)
    q1 = pair(end_nm * 1e-9)
    q1[0] += np.array([0.02, 0.01, 0.001]) * 1e-9
    g0 = _distance(q0) - CUTOFF
    g1 = _distance(q1) - CUTOFF
    direction = _distance_gradient(q0, q1, g1 - g0)
    Fc = AMPLITUDE / DECAY * np.exp(-CUTOFF / DECAY)
    f = Fc * _relative_secant(g0, g1, DECAY) * direction
    assert abs(potential(g1) - potential(g0) + np.sum(f * (q1 - q0))) < 1e-32
    np.testing.assert_allclose(f.sum(0), 0.0, atol=1e-26)
    np.testing.assert_allclose(np.cross((q0 + q1) / 2, f).sum(0), 0.0, atol=1e-32)
    R = Rotation.from_rotvec([0.3, -0.2, 0.7]).as_matrix()
    translation = np.array([1.2, 3.8, -0.2]) * 1e-6
    a = q0 @ R.T + translation
    b = q1 @ R.T + translation
    np.testing.assert_allclose(
        _distance_gradient(a, b, _distance(b) - _distance(a)),
        direction @ R.T,
        atol=5e-11,
    )
    rigid = q0 @ R.T + translation
    rigid_direction = _distance_gradient(q0, rigid, _distance(rigid) - _distance(q0))
    assert abs(np.sum(rigid_direction * (rigid - q0))) < 1e-18


def test_stationary_cutoff_can_support_interior_impulse():
    q = pair(0)
    g = _distance_gradient(q, q, 0.0)
    Fc = AMPLITUDE / DECAY * np.exp(-CUTOFF / DECAY)
    delta, diss = update(q, -0.3 * Fc * g)
    np.testing.assert_allclose(delta, 0.0, atol=1e-20)
    assert abs(diss) < 1e-35


@pytest.mark.parametrize("reverse", [False, True])
def test_resolves_crossing_as_closest_segment_normal_rotates(reverse):
    from sim_swim.dynamics.contact_integration import _Path, _Response, _verify_sweep

    # At step fraction z the exact distance is (d0 + rise*z)/sqrt(1+(tilt*z)^2).
    # Both closest points are interior. The derivative is strictly positive
    # because rise > d0*tilt**2, including away from the cutoff crossing.
    rise, tilt = 4e-16, 2e-5
    start = pair(-0.5 * rise)
    delta = np.zeros_like(start)
    delta[:2, 2] = tilt * start[:2, 0]
    delta[2:, 2] = rise
    if reverse:
        start, delta = start + delta, -delta
    assert (_distance(start) - CUTOFF) * (_distance(start + delta) - CUTOFF) < 0
    response = _Response.build(start, NO_QUADS, np.empty(0), np.eye(start.size))
    path = _Path(response, start, delta.ravel() / DT, DT, delta)
    _verify_sweep(path, np.arange(4), CUTOFF, 64 * np.finfo(float).eps * CUTOFF)


def test_crossing_centerlines_inside_cutoff_is_rejected():
    from sim_swim.dynamics.contact_integration import _Path, _Response, _verify_sweep

    start = pair(-0.75 * CUTOFF)
    delta = np.zeros_like(start)
    delta[2:, 2] = -0.5 * CUTOFF
    response = _Response.build(start, NO_QUADS, np.empty(0), np.eye(start.size))
    path = _Path(response, start, delta.ravel() / DT, DT, delta)
    with pytest.raises(RuntimeError, match="overlapping centerlines"):
        _verify_sweep(path, np.arange(4), CUTOFF, 64 * np.finfo(float).eps * CUTOFF)


def test_same_side_reentry_is_detected_with_all_endpoint_forces_off():
    q = pair(0.0)
    # The two short, parallel transverse segments start and end well outside
    # cutoff, but at the middle of the straight step their separation is cutoff/2.
    q[:2] = np.array([[-2.0, -0.1, 0.5], [-2.0, 0.1, 0.5]]) * CUTOFF
    q[2:] = np.array([[0.0, -0.1, 0.0], [0.0, 0.1, 0.0]]) * CUTOFF
    force = np.zeros_like(q)
    force[:2, 0] = 4 * CUTOFF / (1e9 * DT)
    initial = q.copy()
    with pytest.raises(RuntimeError, match="re-entered"):
        update(q, force)
    np.testing.assert_array_equal(q, initial)


def test_noncontact_and_empty_pairs_preserve_torsion_result():
    q = pair(3 * CUTOFF)
    force = np.zeros_like(q)
    force[0, 1] = 1e-15
    for pairs in [PAIRS, np.empty((0, 2), int)]:
        delta, diss = update(q, force, pairs=pairs)
        want, energy = torsion_exponential_step(
            q, NO_QUADS, np.zeros(0), np.eye(q.size) * 1e9, (1e9 * force).ravel(), DT
        )
        np.testing.assert_array_equal(delta, want)
        assert diss == float(force.ravel() @ delta.ravel()) - energy


def test_two_simultaneous_faces_and_release():
    first = pair(0.0)
    second = pair(0.0) + np.array([2e-6, 0.0, 0.0])
    positions = np.vstack([first, second])
    springs = np.vstack([SPRINGS, SPRINGS + 4])
    faces = np.array([[0, 1], [2, 3]])
    normals = np.vstack(
        [_distance_gradient(first, first, 0.0), _distance_gradient(second, second, 0.0)]
    )
    cutoff_force = AMPLITUDE / DECAY * np.exp(-CUTOFF / DECAY)
    force = -cutoff_force * normals * np.repeat([0.25, 0.8], 4)[:, None]

    def run(forces):
        return discrete_contact_step(
            positions,
            NO_QUADS,
            np.zeros(0),
            np.eye(positions.size) * 1e9,
            forces,
            np.zeros_like(positions),
            springs,
            faces,
            AMPLITUDE,
            DECAY,
            CUTOFF,
            DT,
        )

    held, _ = run(force)
    np.testing.assert_allclose(held, 0.0, atol=1e-20)
    force[:4] = 0.2 * cutoff_force * normals[:4]
    released, _ = run(force)
    assert _distance((positions + released)[:4]) > CUTOFF
    np.testing.assert_allclose(released[4:], 0.0, atol=1e-20)


def test_invalid_relaxation_spectrum_is_rejected():
    from sim_swim.dynamics.contact_integration import _Response

    positions = pair(1e-9)
    with pytest.raises(RuntimeError, match="Negative torsion relaxation"):
        _Response.build(
            positions,
            np.array([[0, 1, 2, 3]]),
            np.array([1.0]),
            -np.eye(positions.size),
        )


def test_stiff_noncontact_transient_is_certified_before_contact_solve(monkeypatch):
    from sim_swim.dynamics import contact_integration as contact
    from sim_swim.dynamics.time_integration import weighted_dihedral_gradients

    q = pair(5e-9)
    quads = np.array([[0, 1, 2, 3]])
    stiffness = np.array([1e-11])
    normal = weighted_dihedral_gradients(q, quads, stiffness)[0]
    force = 1e-9 * normal / np.linalg.norm(normal)
    mobility = 1e9 * np.eye(q.size)
    # The initial global travel bound spans the gap by a factor of 800.
    # Torsion damps the aligned force within a very small fraction of the step.
    assert DT * np.sqrt(mobility[0, 0] * (force @ mobility @ force)) > 100 * 5e-9
    response = contact._Response.build(q, quads, stiffness, mobility)
    expected = (response.operator(DT) @ force).reshape(q.shape)
    assert np.linalg.norm(expected, axis=1).max() < 1e-11
    monkeypatch.setattr(
        contact, "_solve", lambda *args: pytest.fail("Distant pair reached solver")
    )
    delta, diss = discrete_contact_step(
        q,
        quads,
        stiffness,
        mobility,
        force.reshape(q.shape),
        np.zeros_like(q),
        SPRINGS,
        PAIRS,
        AMPLITUDE,
        DECAY,
        CUTOFF,
        DT,
    )
    np.testing.assert_array_equal(delta, expected)
    assert diss == float(force @ expected.ravel()) - 0.5 * float(
        np.sum((response.basis @ expected.ravel()) ** 2)
    )


def test_coupled_reaction_brings_second_pair_into_range(monkeypatch):
    from sim_swim.dynamics import contact_integration as contact

    first = pair(0.0)
    second = first + np.array([3e-6, 0.0, 0.0])
    normal = _distance_gradient(first, first, 0.0).ravel()
    normals = np.vstack([np.r_[normal, np.zeros(12)], np.r_[np.zeros(12), normal]])
    coupling = np.outer(normals[0], normals[1]) + np.outer(normals[1], normals[0])
    mobility = 1e9 * (np.eye(24) - 0.65 * coupling / (normal @ normal))
    cutoff_force = AMPLITUDE / DECAY * np.exp(-CUTOFF / DECAY)
    compliance = cutoff_force * DT * (normals[0] @ mobility @ normals[0])
    second[2:, 2] += 0.2 * compliance
    q = np.vstack([first, second])
    free_delta = -0.85 * compliance * normals[0] / (normal @ normal)
    force = np.linalg.solve(mobility, free_delta / DT).reshape(q.shape)
    springs = np.arange(8).reshape(-1, 2)
    pairs = np.array([[0, 1], [2, 3]])
    impulses = []
    original_solve = contact._solve

    def capture(positions, beads, *args):
        impulses.append(len(beads))
        return original_solve(positions, beads, *args)

    monkeypatch.setattr(contact, "_solve", capture)
    delta, _ = discrete_contact_step(
        q,
        NO_QUADS,
        np.zeros(0),
        mobility,
        force,
        np.zeros_like(q),
        springs,
        pairs,
        AMPLITUDE,
        DECAY,
        CUTOFF,
        DT,
    )
    assert impulses == [1, 2]
    assert _distance(q[4:]) > CUTOFF and _distance((q + delta)[4:]) < CUTOFF
    # Compare the selected solution to one solving the two impulses from the start.
    eps = 64 * np.finfo(float).eps * max(CUTOFF, abs(q).max())
    both, _ = original_solve(
        q,
        springs[pairs].reshape(-1, 4),
        CUTOFF,
        DECAY,
        cutoff_force,
        force.ravel(),
        free_delta.reshape(q.shape),
        DT * mobility,
        eps,
    )
    np.testing.assert_allclose(delta, both, rtol=2e-12, atol=1e-20)


def test_travel_bound_covers_reversal_with_zero_endpoint_motion():
    from sim_swim.dynamics.contact_integration import _Path, _Response
    from sim_swim.dynamics.time_integration import phi2_negative

    # A symmetric rank-one relaxing mode couples two bead velocities. The
    # first bead's terminal displacement cancels its initial forward motion.
    q = np.zeros((2, 3))
    rate = 20 / DT
    mode = np.array([1.0, 0.0, 0.0, 1.0, 0.0, 0.0]) * np.sqrt(rate / 2)
    response = _Response(np.eye(q.size), mode[None, :], np.array([rate]), mode[:, None])
    x = DT * rate
    force = np.array(
        [1.0, 0.0, 0.0, 2 / (x * phi2_negative(np.array([x]))[0]) - 1, 0.0, 0.0]
    )
    delta = (response.operator(DT) @ force).reshape(q.shape)
    path = _Path(response, q, force, DT, delta)
    observed = np.array(
        [np.linalg.norm(path.at(t) - q, axis=1) for t in np.linspace(0, DT, 101)]
    )
    assert np.linalg.norm(delta[0]) < 1e-19 and observed[:, 0].max() > 1e-8
    assert np.all(observed <= path.travel)


def test_subpicometer_cutoff_crossing_matches_scalar_force_balance():
    # The segments remain horizontal and their closest points stay at the midpoints.
    # The normal gap therefore depends affinely on the mean contact force.
    from scipy.optimize import brentq

    q = pair(1e-13)
    cutoff_force = AMPLITUDE / DECAY * np.exp(-CUTOFF / DECAY)
    mobility = 1e9
    scale = DT * mobility * cutoff_force
    external = np.zeros_like(q)
    external[2:, 2] = -0.015 * cutoff_force
    gap = q[2, 2] - CUTOFF
    magnitude = brentq(
        lambda f: f - _relative_secant(gap, gap + scale * (f - 0.015), DECAY),
        0.0,
        1.0,
        xtol=1e-15,
    )
    expected = external.copy()
    expected[:2, 2] -= magnitude * cutoff_force / 2
    expected[2:, 2] += magnitude * cutoff_force / 2

    displacement, loss = update(q, external)
    np.testing.assert_allclose(
        displacement, DT * mobility * expected, rtol=2e-10, atol=1e-24
    )
    np.testing.assert_allclose(loss, np.sum(expected * displacement), rtol=2e-10)


@pytest.mark.parametrize(
    ("initial_gap", "free_gap", "end_sign"),
    [(-4.3e-15, 4.85e-11, 1), (-8e-15, -7e-12, 1), (8e-15, -6e-11, -1)],
)
def test_shallow_cutoff_crossing_matches_general_bracket(
    monkeypatch, initial_gap, free_gap, end_sign
):
    from sim_swim.dynamics import contact_integration

    compliance = 2.37e-11
    eps = 7.2e-20
    with monkeypatch.context() as reference:
        reference.setattr(contact_integration, "_crossing_prox_gap", lambda *_: None)
        expected = _prox_gap(initial_gap, free_gap, compliance, DECAY, eps)

    def unexpected_bracket(*_args, **_kwargs):
        pytest.fail("Shallow cutoff crossing fell back to Brent iteration")

    monkeypatch.setattr(contact_integration, "brentq", unexpected_bracket)
    actual = _prox_gap(initial_gap, free_gap, compliance, DECAY, eps)
    assert end_sign * (free_gap + compliance * actual) > 0
    assert actual == pytest.approx(expected, rel=1e-10, abs=2e-13)


def test_two_coupled_shared_vertex_contacts_agree_with_refined_step():
    from pathlib import Path

    from sim_swim.analysis.multi_run_campaign import (
        build_campaign_conditions,
        load_yaml,
        normalize_campaign_config,
    )
    from sim_swim.dynamics.engine import DynamicsEngine
    from sim_swim.model.builder import ModelBuilder
    from sim_swim.sim.params import SimulationConfig

    # 20.152 ms, baseline phase of the archived G1 run. Five spring pairs
    # meet at each of two body vertices. The ten pair impulses are coupled.
    tests = Path(__file__).resolve().parent
    campaign = normalize_campaign_config(
        load_yaml(
            tests.parent
            / "conf/phase2_multi_run/2010_hex_nf3_g1_coaxial_slot2_012s_issue263.yaml"
        )
    )
    condition = next(
        c
        for c in build_campaign_conditions(campaign)
        if c["condition_id"] == "nf03__slots024__D_coaxial_zero"
    )
    cfg = SimulationConfig.from_dict(
        load_yaml(tests.parent / campaign["base_config"])
    ).with_overrides(condition["config_overrides"])
    start = np.loadtxt(
        tests / "fixtures/g1_two_site_contact_m.csv", delimiter=",", skiprows=1
    )

    def integrate(substeps):
        model = ModelBuilder(cfg).build()
        engine = DynamicsEngine(model, cfg)
        model.positions_m = start.copy()
        engine.t_star = 0.020152 / cfg.tau_s
        loss = work = 0.0
        for _ in range(substeps):
            step = engine.step(cfg.dt_star / substeps)
            loss += step.frozen_discrete_contact_dissipation_J
            work += np.sum(
                step.motor_forces * (step.positions_after_m - step.positions_before_m)
            )
        return model.positions_m - start, loss, work

    coarse, loss, work = integrate(1)
    fine, fine_loss, fine_work = integrate(8)
    assert np.linalg.norm(fine) > 0
    assert np.linalg.norm(coarse - fine) < 1e-4 * np.linalg.norm(fine)
    assert loss > 0 and work > 0
    assert loss == pytest.approx(fine_loss, rel=1e-4, abs=0)
    assert work == pytest.approx(fine_work, rel=1e-4, abs=0)


def test_unresolved_impulse_residual_is_rejected_after_both_methods(monkeypatch):
    from types import SimpleNamespace

    from sim_swim.dynamics import contact_integration as contact

    calls = []

    def stalled(fun, guess, *, method, options):
        calls.append(method)
        return SimpleNamespace(success=True, x=np.zeros_like(guess))

    monkeypatch.setattr(contact, "root", stalled)
    q = pair(0.0)
    normal = _distance_gradient(q, q, 0.0)
    force = -0.37 * AMPLITUDE / DECAY * np.exp(-CUTOFF / DECAY) * normal
    with pytest.raises(RuntimeError, match="impulse did not converge"):
        update(q, force)
    assert calls == ["hybr", "lm"]


def test_unrepresentable_trial_gap_requests_contact_resolution():
    # Finite measured gap and mobility from a shared-vertex trial. The
    # nonlinear solver's provisional gap lies thousands of decay lengths away.
    with np.errstate(over="raise", invalid="raise"):
        with pytest.raises(ContactEventRequired, match="exponential range"):
            _prox_gap(-5.3e-23, -7.45e-4, 4.3e-11, 2e-7, 7.2e-20)
