"""Deterministic fixed-step integration kernels for configuration-space drift."""

from __future__ import annotations

import numpy as np

from sim_swim.dynamics.forces import dihedral_angles_and_gradients


def weighted_dihedral_gradients(
    positions_m: np.ndarray, quads: np.ndarray, stiffness_J: np.ndarray
) -> np.ndarray:
    """Assemble B = sqrt(k) G from the Cartesian gradients of active dihedrals."""
    if len(quads) == 0:
        return np.empty((0, positions_m.size))
    _, gradients = dihedral_angles_and_gradients(positions_m[quads])
    basis = np.zeros((len(quads), positions_m.size))
    coordinates = (3 * quads[:, :, None] + np.arange(3)).reshape(len(quads), -1)
    basis[np.arange(len(quads))[:, None], coordinates] = np.sqrt(stiffness_J)[
        :, None
    ] * gradients.reshape(len(quads), -1)
    return basis


def weighted_spring_tangents(
    positions_m: np.ndarray,
    pairs: np.ndarray,
    rest_lengths_m: np.ndarray,
    force_scales_N: np.ndarray,
    strain_limit: float,
    activation_fraction: float,
    *,
    clamp_eps: float,
) -> np.ndarray:
    """Return the axial FENE-Fraenkel stiffness basis for near-limit springs."""
    direction = positions_m[pairs[:, 1]] - positions_m[pairs[:, 0]]
    lengths = np.maximum(np.linalg.norm(direction, axis=1), 1e-18)
    rests = np.maximum(rest_lengths_m, 1e-30)
    fraction = (lengths / rests - 1.0) / max(strain_limit, 1e-15)
    magnitude = np.abs(fraction)
    active = np.flatnonzero(
        (magnitude >= activation_fraction)
        & (magnitude < 1.0 - clamp_eps)
        & (force_scales_N > 0.0)
    )
    squared = fraction[active] ** 2
    tangent = (
        force_scales_N[active] / rests[active] * (1.0 + squared) / (1.0 - squared) ** 2
    )
    vectors = direction[active] / lengths[active, None] * np.sqrt(tangent)[:, None]
    basis = np.zeros((len(active), positions_m.size))
    coordinates = 3 * pairs[active, :, None] + np.arange(3)
    rows = np.arange(len(active))[:, None]
    basis[rows, coordinates[:, 0, :]] = -vectors
    basis[rows, coordinates[:, 1, :]] = vectors
    return basis


def phi2_negative(rates_dt: np.ndarray) -> np.ndarray:
    """Evaluate phi_2(-x), including the removable singularity at zero."""
    # phi_2(-x) = (exp(-x) - 1 + x) / x^2; use its series near zero.
    small = np.abs(rates_dt) < 1e-4
    phi2 = np.empty_like(rates_dt)
    phi2[small] = 0.5 - rates_dt[small] / 6.0 + rates_dt[small] ** 2 / 24.0
    x = rates_dt[~small]
    phi2[~small] = (np.expm1(-x) + x) / x**2
    return phi2


def verify_frozen_dihedral_increment(
    before_m: np.ndarray, after_m: np.ndarray, quads: np.ndarray
) -> None:
    """Reject a grossly unresolved torsion update before publishing the new state.

    A nearly straight triplet can reverse its bending plane during a tiny bead
    displacement. Its endpoint dihedral can then point into the opposite
    half-plane from the frozen tangent prediction. This check diagnoses that
    loss of resolution; it does not choose a continuation at zero curvature.
    """
    if not len(quads):
        return
    initial = before_m[quads]
    final = after_m[quads]
    phi0, gradient = dihedral_angles_and_gradients(initial)
    phi1, _ = dihedral_angles_and_gradients(final)
    actual = np.arctan2(np.sin(phi1 - phi0), np.cos(phi1 - phi0))
    predicted = np.sum(gradient * (final - initial), axis=(1, 2))
    mismatch = np.abs(actual - predicted)
    if not np.isfinite(mismatch).all():
        raise RuntimeError("Nonfinite dihedral increment in frozen torsion update")
    index = int(np.argmax(mismatch))
    if mismatch[index] >= np.pi / 2:
        raise RuntimeError(
            f"Unresolved frozen torsion update at beads {quads[index].tolist()}: "
            f"endpoint increment {actual[index]:.6g} rad, "
            f"linearized increment {predicted[index]:.6g} rad"
        )


def torsion_exponential_step(
    positions_m: np.ndarray,
    quads: np.ndarray,
    stiffness_J: np.ndarray,
    mobility: np.ndarray,
    drift_m_s: np.ndarray,
    dt_s: float,
    *,
    spring_tangent_basis: np.ndarray | None = None,
) -> tuple[np.ndarray, float]:
    """Advance the full drift with a frozen Gauss–Newton torsion Jacobian.

    For the active filament dihedral gradients G and B = sqrt(k) G,
    the local velocity model is
    v(x + d) = v(x) - M B.T B d. Its exact displacement requires only the
    small symmetric matrix dt B M B.T. Both the force at x and M are unmodified.
    The second result is the frozen quadratic stiffness energy, so the
    frozen trajectory dissipates F(x)·d - 0.5 |B d|².
    """
    drift = drift_m_s.reshape(-1)
    if dt_s == 0:
        return (dt_s * drift).reshape(positions_m.shape), 0.0
    basis = weighted_dihedral_gradients(positions_m, quads, stiffness_J)
    if spring_tangent_basis is not None and len(spring_tangent_basis):
        basis = np.vstack((basis, spring_tangent_basis))
    if not len(basis):
        return (dt_s * drift).reshape(positions_m.shape), 0.0
    response = mobility @ basis.T
    rates, modes = np.linalg.eigh(dt_s * (basis @ response))
    phi2 = phi2_negative(rates)
    correction = modes @ (phi2 * (modes.T @ (basis @ drift)))
    delta = dt_s * drift - dt_s**2 * (response @ correction)
    strain_increment = basis @ delta
    return delta.reshape(positions_m.shape), 0.5 * float(
        strain_increment @ strain_increment
    )
