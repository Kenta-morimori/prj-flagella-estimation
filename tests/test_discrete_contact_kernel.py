"""Frozen torsion/contact-step invariants and swept broad-phase regressions."""

import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from sim_swim.dynamics.contact_integration import (
    _distance,
    _distance_gradient,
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
