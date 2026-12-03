"""Fixed-step torsion response with discrete gradients of finite-segment contact energy.

The cutoff potential is continuous with two possible limiting slopes at its
corner. At a step lying on this face its subgradient is determined by the
coupled position update. All distances and impulses are in SI units.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from decimal import Decimal, localcontext

import numpy as np
from scipy.optimize import brentq, root

from sim_swim.dynamics.forces import (
    _closest_points_on_segments,
    _segment_distance_bounds,
)
from sim_swim.dynamics.time_integration import (
    phi2_negative,
    torsion_exponential_step,
    weighted_dihedral_gradients,
)


def _distance(points: np.ndarray) -> float:
    return _closest_points_on_segments(*points)[-1]


class ContactEventRequired(RuntimeError):
    """An endpoint contact solve could not resolve the trial at the given timestep."""


class _EndpointImpulseError(ContactEventRequired):
    """The force secant is inconsistent with the measured endpoint."""


def _unrounded_gap(points, displacement, cutoff):
    """Distance from the cutoff at the exact sum of binary64 coordinates and increments.

    Only used on a rejected contact. Subtraction of two nearly equal absolute
    distances can lose the digits that determine what fraction of a step was
    inside the repulsive cutoff. Use the finite segments including their ends.
    """
    with localcontext() as context:
        context.prec = 54
        q = [
            [
                Decimal.from_float(float(x)) + Decimal.from_float(float(dx))
                for x, dx in zip(point, change, strict=True)
            ]
            for point, change in zip(points, displacement, strict=True)
        ]

        def subtract(a, b):
            return [x - y for x, y in zip(a, b, strict=True)]

        def dot(a, b):
            return sum(x * y for x, y in zip(a, b, strict=True))

        def cross(a, b):
            return [
                a[1] * b[2] - a[2] * b[1],
                a[2] * b[0] - a[0] * b[2],
                a[0] * b[1] - a[1] * b[0],
            ]

        def clamp(x):
            return max(0, min(1, x))

        u, v, w = subtract(q[1], q[0]), subtract(q[3], q[2]), subtract(q[0], q[2])
        a, b, c = dot(u, u), dot(u, v), dot(v, v)
        d, e = dot(u, w), dot(v, w)
        candidates = [(0, 0)]
        if c:
            candidates.extend([(0, clamp(e / c)), (1, clamp((b + e) / c))])
        if a:
            candidates.extend([(clamp(-d / a), 0), (clamp((b - d) / a), 1)])
        normal = cross(u, v)
        determinant = dot(normal, normal)
        if determinant:
            along_u = dot(cross(v, w), normal) / determinant
            along_v = dot(cross(u, w), normal) / determinant
            if 0 <= along_u <= 1 and 0 <= along_v <= 1:
                candidates.append((along_u, along_v))
        distance_squared = min(
            sum((x + t * y - s * z) ** 2 for x, y, z in zip(w, u, v, strict=True))
            for t, s in candidates
        )
        return float(distance_squared.sqrt() - Decimal.from_float(float(cutoff)))


def _impulse_matches(g0, g1, magnitude, decay, displacement_scale, eps):
    if max(abs(g0), abs(g1)) <= 4 * eps:
        return -1e-7 <= magnitude <= 1 + 1e-7
    discrepancy = abs(magnitude - _relative_secant(g0, g1, decay))
    return discrepancy * displacement_scale <= max(1e-20, 4 * eps)


def _instantaneous_distance_gradient(points: np.ndarray) -> np.ndarray:
    pa, pb, s, t, distance = _closest_points_on_segments(*points)
    if distance <= 1e-18:
        raise RuntimeError("Discrete contact has no resolved midpoint normal")
    return np.outer([1 - s, s, t - 1, -t], (pa - pb) / distance)


def _distance_gradient(start: np.ndarray, end: np.ndarray, change: float):
    """Symmetric distance secant, perpendicular to rigid midpoint velocities."""
    mid = 0.5 * (start + end)
    gradient = _instantaneous_distance_gradient(mid)
    dx = end - start
    secant_error = change - np.sum(gradient * dx)
    # Distances are measured on stored coordinates. A sub-ulp residual does
    # not justify changing the finite exact normal at a stationary sliding face.
    length_roundoff = 8 * np.spacing(max(np.max(np.abs(start)), np.max(np.abs(end))))
    if abs(secant_error) <= length_roundoff:
        return gradient
    centered = mid - mid.mean(axis=0)
    shape = dx - dx.mean(axis=0)
    rotations = np.stack([np.cross(e, centered).ravel() for e in np.eye(3)], axis=1)
    axes, sv, _ = np.linalg.svd(rotations, full_matrices=False)
    axes = axes[:, sv > np.finfo(float).eps * 16 * sv[0]]
    # Reorthogonalize so near-rigid moves cannot introduce a net force or torque.
    for _ in range(2):
        shape = (shape.ravel() - axes @ (axes.T @ shape.ravel())).reshape(4, 3)
        shape -= shape.mean(axis=0)
    size = np.linalg.norm(shape)
    if size > 1e-9 * np.linalg.norm(dx):
        gradient += shape * (secant_error / size**2)
    return gradient


def _relative_secant(g0: float, g1: float, decay: float) -> float:
    """Repulsive energy secant in units of the interior force at the cutoff."""
    lo, hi = min(g0, g1), max(g0, g1)
    if lo >= 0:
        return 0.0
    if hi == lo:
        return float(np.exp(-lo / decay))
    active_span = min(hi, 0.0) - lo
    return float(
        decay * np.exp(-lo / decay) * (-np.expm1(-active_span / decay)) / (hi - lo)
    )


@dataclass
class _Response:
    mobility: np.ndarray
    basis: np.ndarray
    rates: np.ndarray
    modes: np.ndarray

    @classmethod
    def build(cls, q, quads, stiffness, mobility):
        return cls.from_basis(
            weighted_dihedral_gradients(q, quads, stiffness), mobility
        )

    @classmethod
    def from_basis(cls, basis, mobility):
        response = mobility @ basis.T
        projected = basis @ response
        if not np.isfinite(projected).all():
            raise RuntimeError("Nonfinite torsion/contact mobility")
        rates, vec = np.linalg.eigh(projected)
        spectral_roundoff = (
            64
            * np.finfo(float).eps
            * max(1, len(rates))
            * np.max(np.abs(rates), initial=0.0)
        )
        if np.min(rates, initial=0.0) < -spectral_roundoff:
            raise RuntimeError("Negative torsion relaxation rate outside roundoff")

        return cls(mobility, basis, np.maximum(rates, 0.0), response @ vec)

    def operator(self, dt):
        phi2 = phi2_negative(dt * self.rates)
        return dt * self.mobility - dt**2 * ((self.modes * phi2) @ self.modes.T)

    def free_motion(self, force, dt):
        delta = self.operator(dt) @ force
        stiffness_work = 0.5 * np.linalg.norm(self.basis @ delta) ** 2
        return delta, float(force @ delta) - stiffness_work


class _Path:
    """The interpolated frozen step, including conservative bounds on its motion."""

    def __init__(self, response, q, force, dt, endpoint_delta):
        self.response = response
        self.start = q
        self.dt = dt
        self.v0 = (response.mobility @ force).reshape(q.shape)
        self.accel_modes = (response.modes * (response.modes.T @ force)).reshape(
            len(q), 3, len(response.rates)
        )
        self.cache = {0.0: q}
        # Each mode has acceleration -a exp(-lambda t). Its deviation from
        # the endpoint chord is bounded by |a| dt²/8 (bounded acceleration)
        # and by |a|/lambda² (the exponential is between zero and one).
        # This remains conservative when a stiff transient reverses direction.
        rates = response.rates
        weights = np.full_like(rates, dt**2 / 8)
        fast = rates * dt > np.sqrt(8)
        weights[fast] = (1 / rates[fast]) ** 2
        deviation = np.abs(self.accel_modes) @ weights
        # Account for cancellation in the evaluated chord, including its
        # independently accumulated operator endpoint. Each coordinate is in m.
        drift_scale = dt * (np.abs(response.mobility) @ np.abs(force))
        mode_scale = np.abs(response.modes) @ (
            phi2_negative(dt * rates) * (np.abs(response.modes).T @ np.abs(force))
        )
        arithmetic_scale = np.abs(q) + (drift_scale + dt**2 * mode_scale).reshape(
            q.shape
        )
        pad = 64 * np.finfo(float).eps * (q.size + len(rates)) * arithmetic_scale
        chord = np.maximum(
            np.linalg.norm(self.at(dt) - q, axis=1),
            np.linalg.norm(endpoint_delta, axis=1),
        )
        self.travel = chord + np.linalg.norm(deviation + pad, axis=1)
        if not np.isfinite(self.travel).all():
            raise RuntimeError("Unresolved discrete contact travel bound")

    def at(self, t):
        if t not in self.cache:
            phi = phi2_negative(t * self.response.rates)
            self.cache[t] = self.start + t * self.v0 - t * t * (self.accel_modes @ phi)
        return self.cache[t]


def _candidate_indices(q, ends, bead_travel, cutoff, eps, *, first_only=False):
    """Lower bound on each eligible pair's distance over the entire trial path."""
    geom = q[ends].reshape(-1, 2, 2, 3)
    low = np.minimum(geom[:, :, 0], geom[:, :, 1])
    high = np.maximum(geom[:, :, 0], geom[:, :, 1])
    sep = np.maximum(0.0, np.maximum(low[:, 0] - high[:, 1], low[:, 1] - high[:, 0]))
    travel = bead_travel[ends].reshape(-1, 2, 2).max(axis=2).sum(axis=1)
    radius = cutoff + travel + eps
    nearby = np.flatnonzero(np.linalg.norm(sep, axis=1) <= radius)
    if nearby.size:
        lower, _ = _segment_distance_bounds(geom[nearby].reshape(-1, 4, 3))
        nearby = nearby[~(lower > radius[nearby])]
    selected = []
    for i in nearby:
        if _distance(q[ends[i]]) <= cutoff + travel[i] + eps:
            selected.append(int(i))
            if first_only:
                break
    return selected


def _sweep_endpoint(points):
    a, b, s, t, distance = _closest_points_on_segments(*points)
    if distance <= 1e-18:
        raise RuntimeError("Discrete contact encountered overlapping centerlines")
    corners = points[:2, None] - points[None, 2:]
    weights = np.array([1 - s, s, t - 1, -t])
    return points - points[0], corners, (a - b) / distance, weights, distance


def _verify_sweep(path, ids, cutoff, eps):
    """Bound segment separation along the entire accepted interpolation.

    Interpolate the two endpoint separating normals and, separately, the two
    pairs of closest material parameters. On a linear chord each projected
    corner distance and each feasible witness vector is quadratic in time.
    Their Bernstein coefficients bound them on the entire interval, including
    a rotation of the separating plane. Bound exponential curvature separately.
    """
    modes = path.accel_modes[ids]
    relative_modes = np.abs(modes[:2, None] - modes[None, 2:])
    examined = 0

    def classify(lo, hi, left, right, depth):
        nonlocal examined
        examined += 1
        if examined > 4096 or depth > 54:
            raise ContactEventRequired(
                f"Discrete contact could not resolve a swept cutoff at beads "
                f"{ids.tolist()} ({depth=}, {examined=}, "
                f"glo={left[-1] - cutoff:.4g}, ghi={right[-1] - cutoff:.4g})"
            )
        q0, corners0, n0, w0, d0 = left
        q1, corners1, n1, w1, d1 = right
        # The interpolated normal has norm at most one. Every material pair
        # is a convex combination of the four endpoint differences.
        projections = np.stack(
            (corners0 @ n0, 0.5 * (corners0 @ n1 + corners1 @ n0), corners1 @ n1)
        )
        # Interpolated material coordinates stay on their segments. Their
        # separation bounds the minimum from above, including changes of feature.
        witnesses = np.stack((w0 @ q0, 0.5 * (w1 @ q0 + w0 @ q1), w1 @ q1))
        decay = np.exp(-path.response.rates * lo)
        curvature = (hi - lo) ** 2 / 8 * np.linalg.norm(relative_modes @ decay, axis=2)
        scale = max(cutoff, np.max(np.abs(corners0)), np.max(np.abs(corners1)))
        pad = 16 * np.finfo(float).eps * scale
        separation_bound = np.min(projections - curvature) - pad
        lower = separation_bound - cutoff
        upper = (
            np.max(np.linalg.norm(witnesses, axis=1)) + np.max(curvature) - cutoff + pad
        )
        if lower > eps:
            return [1]
        if upper < -eps and separation_bound > 1e-18:
            return [-1]
        if lower >= -2 * eps and upper <= 2 * eps and separation_bound > 1e-18:
            return [0]
        midtime = (lo + hi) / 2
        middle = _sweep_endpoint(path.at(midtime)[ids])
        g0, gm, g1 = d0 - cutoff, middle[-1] - cutoff, d1 - cutoff
        if (min(g0, g1) > eps and gm < -eps) or (max(g0, g1) < -eps and gm > eps):
            raise ContactEventRequired(
                "Discrete contact swept path re-entered the cutoff"
            )
        return classify(lo, midtime, left, middle, depth + 1) + classify(
            midtime, hi, middle, right, depth + 1
        )

    left = _sweep_endpoint(path.start[ids])
    right = _sweep_endpoint(path.at(path.dt)[ids])
    g0, g1 = left[-1] - cutoff, right[-1] - cutoff
    states = classify(0.0, path.dt, left, right, 0)
    start = 0 if abs(g0) <= eps else int(np.sign(g0))
    end = 0 if abs(g1) <= eps else int(np.sign(g1))
    sequence = [x for x in (start, *states, end) if x]
    transitions = sum(a != b for a, b in zip(sequence, sequence[1:]))
    # An interval leaving a boundary and coming back to it can have zero
    # endpoint energy difference even though it has a resolved interior force.
    observed = set(sequence)
    if (observed - {start, end}) or transitions > int(start * end < 0):
        raise ContactEventRequired("Discrete contact swept path re-entered the cutoff")


_MAX_EXPONENT = np.log(np.finfo(float).max)


def _positive_quadratic_root(linear: float, constant: float) -> float:
    """Positive root of x² + linear*x - constant = 0 without cancellation."""
    discriminant = math.hypot(linear, 2 * math.sqrt(constant))
    if linear < 0:
        return (discriminant - linear) / 2
    denominator = discriminant + linear
    return 2 * constant / denominator if denominator else 0.0


def _crossing_prox_gap(g0, y, compliance, decay, eps) -> float | None:
    """Try the shallow cutoff-crossing solution before the general bracket."""
    g0, y, compliance, decay = map(float, (g0, y, compliance, decay))
    if g0 < -eps and -g0 < 0.05 * decay:
        span = decay * math.expm1(-g0 / decay)
        # The secant is span / (x - g0) on the exterior side.
        if y + compliance * span / (-g0) > eps:
            shift = _positive_quadratic_root(y - g0, compliance * span)
            endpoint = y + shift
            if endpoint > eps:
                magnitude = (endpoint - y) / compliance
                secant = span / (endpoint - g0)
                if abs(magnitude - secant) <= 2e-13 * max(1.0, secant):
                    return magnitude
    elif g0 > eps and -0.05 * decay < y < 0:
        inward = -y
        # A locally linear potential gives an initial upper bound on depth.
        depth = _positive_quadratic_root(g0 + compliance - inward, g0 * inward)
        for _ in range(4):
            if not 0 < depth < inward:
                break
            secant = decay * math.expm1(depth / decay) / (g0 + depth)
            magnitude = (inward - depth) / compliance
            if abs(magnitude - secant) <= 2e-13 * max(1.0, secant):
                return magnitude
            derivative = (math.exp(depth / decay) - secant) / (g0 + depth)
            depth -= (depth + compliance * secant - inward) / (
                1 + compliance * derivative
            )
    return None


def _prox_gap(g0, y, compliance, decay, eps):
    """Magnitude for x = y + compliance * force(x); gaps use SI throughout."""
    if abs(g0) <= eps and -compliance <= y <= 0:
        return -y / compliance
    if min(g0, y) >= 0:
        return 0.0

    def equation(x):
        return x - y - compliance * _relative_secant(g0, x, decay)

    # The coupled root finder can propose an unphysical gap far beyond the
    # actual segment separation. Its scalar bracket must be representable.
    if y < min(g0, -decay * _MAX_EXPONENT):
        raise ContactEventRequired("Trial contact gap exceeds the exponential range")
    crossing = _crossing_prox_gap(g0, y, compliance, decay, eps)
    if crossing is not None:
        return crossing
    upper = y + compliance * max(1.0, np.exp(-min(g0, y, 0.0) / decay)) * 1.1
    if equation(y) >= 0:
        return 0.0
    try:
        x = brentq(equation, y, upper, xtol=1e-27, rtol=1e-14)
    except RuntimeError as exc:
        raise ContactEventRequired(
            "Discrete contact scalar impulse did not converge"
        ) from exc
    return (x - y) / compliance


def _solve(
    positions,
    pair_beads,
    cutoff,
    decay,
    cutoff_force,
    other_forces,
    initial,
    response,
    length_roundoff,
    *,
    precise=False,
):
    zero = np.zeros((4, 3))

    def endpoint_gap(ids, change):
        if precise:
            return _unrounded_gap(positions[ids], change, cutoff)
        return _distance(positions[ids] + change) - cutoff

    gaps = np.array([endpoint_gap(ids, zero) for ids in pair_beads])
    alpha = np.array([_relative_secant(gap, gap, decay) for gap in gaps])
    delta = initial
    # Freeze directions in the outer loop. The inner solve handles all
    # coupled pair magnitudes at once, including an interior sliding impulse.
    for _ in range(12):
        gradients = np.zeros((len(pair_beads), positions.size))
        trial_gaps = np.empty_like(gaps)
        for i, ids in enumerate(pair_beads):
            trial_gaps[i] = endpoint_gap(ids, delta[ids])
            direction = _distance_gradient(
                positions[ids],
                positions[ids] + delta[ids],
                trial_gaps[i] - gaps[i],
            )
            cols = (3 * ids[:, None] + np.arange(3)).ravel()
            np.add.at(gradients[i], cols, direction.ravel())
        compliance = cutoff_force * (gradients @ response @ gradients.T)
        self_compliance = np.diag(compliance)
        if np.any(self_compliance <= 0):
            raise RuntimeError("Invalid discrete contact normal mobility")
        free_delta = response @ other_forces
        if precise:
            # Anchor the affine constraint at this trial's measured gap. A
            # sub-ulp gap error can be amplified by the secant at a crossing.
            free_gaps = trial_gaps + gradients @ (free_delta - delta.ravel())
        else:
            free_gaps = gaps + gradients @ free_delta

        def residual(magnitudes):
            uncoupled_gaps = (
                free_gaps + compliance @ magnitudes - self_compliance * magnitudes
            )
            contact = np.array(
                [
                    _prox_gap(gap, free_gap, normal_compliance, decay, length_roundoff)
                    for gap, free_gap, normal_compliance in zip(
                        gaps, uncoupled_gaps, self_compliance, strict=True
                    )
                ]
            )
            return magnitudes - contact

        # Different segment pairs can touch the same body vertex. Keep every
        # pair's work and, if the hybrid iteration stalls, solve the same
        # residual by damped least squares from the original impulse estimate.
        for method, options in (
            ("hybr", {"xtol": 1e-10}),
            ("lm", {"xtol": 1e-10, "ftol": 1e-10}),
        ):
            trial = root(residual, alpha, method=method, options=options).x
            if np.isfinite(trial).all() and np.max(np.abs(residual(trial))) <= 2e-7:
                alpha = trial
                break
        else:
            raise ContactEventRequired("Discrete contact impulse did not converge")
        average_force = other_forces + cutoff_force * (gradients.T @ alpha)
        proposed = (response @ average_force).reshape(positions.shape)
        if np.max(np.abs(proposed - delta)) <= length_roundoff:
            if not precise or all(
                _impulse_matches(
                    g0,
                    endpoint_gap(ids, proposed[ids]),
                    magnitude,
                    decay,
                    np.linalg.norm(response @ (cutoff_force * gradient), np.inf),
                    length_roundoff,
                )
                for ids, g0, magnitude, gradient in zip(
                    pair_beads, gaps, alpha, gradients, strict=True
                )
            ):
                break
        delta = proposed
    else:
        raise ContactEventRequired("Discrete contact geometry did not converge")
    # Validate against actual endpoint distances independently of the linearized
    # constraints. Preserve the solved interior impulse on a stationary face.
    for ids, g0, magnitude, gradient_row in zip(
        pair_beads, gaps, alpha, gradients, strict=True
    ):
        q1 = positions[ids] + proposed[ids]
        g1 = endpoint_gap(ids, proposed[ids])
        midpoint = positions[ids] + 0.5 * proposed[ids]
        local_gradient = gradient_row.reshape(positions.shape)[ids]
        sec = _relative_secant(g0, g1, decay)
        displacement_scale = np.linalg.norm(
            response @ (cutoff_force * gradient_row), np.inf
        )
        if not _impulse_matches(
            g0, g1, magnitude, decay, displacement_scale, length_roundoff
        ):
            if max(abs(g0), abs(g1)) <= 4 * length_roundoff:
                raise RuntimeError("Discrete contact impulse outside its face")
            raise _EndpointImpulseError(
                "Discrete contact actual endpoint impulse residual"
            )
        if precise:
            # The integrator stores fl(q + dx). TwoSum gives the rounding
            # residual of that addition for each endpoint. Segment distance
            # changes by at most the sum of the two segment Hausdorff bounds.
            dx = proposed[ids]
            from_start = q1 - positions[ids]
            rounding = (positions[ids] - (q1 - from_start)) + (dx - from_start)
            segment_offsets = np.linalg.norm(rounding, axis=1).reshape(2, 2).max(axis=1)
            stored_gap = _unrounded_gap(q1, zero, cutoff)
            gap_roundoff = abs(np.spacing(g1)) + abs(np.spacing(stored_gap))
            if abs(stored_gap - g1) > np.nextafter(
                segment_offsets.sum() + gap_roundoff, np.inf
            ):
                raise RuntimeError(
                    "Discrete contact stored endpoint exceeds its rounding bound"
                )
            # Check work against the actual stored potential difference too.
            sec = _relative_secant(g0, stored_gap, decay)
            g1 = stored_gap
        # Absolute length-equivalent work error (times cutoff_force); graph check above
        # controls the force even if the normal displacement is almost zero.
        if abs(
            magnitude * np.sum(local_gradient * proposed[ids]) - sec * (g1 - g0)
        ) > 8 * length_roundoff * max(1, abs(magnitude)):
            raise _EndpointImpulseError("Discrete contact failed the energy secant")
        if (
            np.linalg.norm(np.cross(midpoint - midpoint.mean(0), local_gradient).sum(0))
            > 8 * length_roundoff
        ):
            raise RuntimeError("Discrete contact failed midpoint torque balance")
    return proposed, average_force


def discrete_contact_step(
    positions_m: np.ndarray,
    quads: np.ndarray,
    stiffness_J: np.ndarray,
    mobility: np.ndarray,
    total_forces: np.ndarray,
    initial_repulsion: np.ndarray,
    spring_pairs: np.ndarray,
    segment_pairs: np.ndarray,
    amplitude_J: float,
    decay_m: float,
    cutoff_m: float,
    dt_s: float,
    *,
    frozen_response: _Response | None = None,
) -> tuple[np.ndarray, float]:
    """Return displacement in m and dissipated J for the frozen average-force model.

    Assumes deterministic drift, a symmetric positive RPY mobility, and the
    shifted exponential cutoff potential. The supplied total and repulsive
    forces must be from the same prestep configuration and eligible pair list.
    A supplied frozen response retains the outer step's mobility and torsion
    basis when this kernel verifies an internal substep.

    Coverage refers to the computed interpolating trajectory. The physical
    nonlinear trajectory needs an independent convergence comparison.
    """
    positions = positions_m
    force = total_forces.ravel()
    if dt_s == 0:
        return np.zeros_like(positions), 0.0
    if dt_s < 0 or not np.isfinite(dt_s):
        raise ValueError("Expected a finite nonnegative timestep")
    if not (np.isfinite(force).all() and np.isfinite(mobility).all()):
        raise ValueError("Nonfinite force or mobility in discrete contact")
    drift = mobility @ force

    def free_motion():
        if frozen_response is None:
            delta, stiffness_work = torsion_exponential_step(
                positions, quads, stiffness_J, mobility, drift, dt_s
            )
            return delta, float(force @ delta.ravel()) - stiffness_work
        delta, dissipation = frozen_response.free_motion(force, dt_s)
        return delta.reshape(positions.shape), dissipation

    if len(segment_pairs) == 0 or amplitude_J == 0 or cutoff_m <= 0:
        return free_motion()
    if decay_m <= 0 or amplitude_J < 0:
        raise ValueError(
            "Discrete contact requires positive decay and nonnegative amplitude"
        )
    # The force evaluator uses the same lower bound on the decay length.
    decay_m = max(1e-12, decay_m)
    pair_beads = spring_pairs[segment_pairs].reshape(-1, 4)
    # Geometric roundoff at the magnitude of the stored coordinates.
    length_roundoff = (
        64 * np.finfo(float).eps * max(cutoff_m, float(np.max(np.abs(positions))))
    )
    cutoff_force = amplitude_J / decay_m * np.exp(-cutoff_m / decay_m)
    if not cutoff_force > 0:
        raise ValueError("Unresolved discrete contact cutoff force")
    # In mobility coordinates the frozen response is a contraction. Thus
    # |v_b(t)| <= sqrt(lambda_max(M_bb)) sqrt(F.T M F) for each bead. The
    # Gershgorin bound on the diagonal 3x3 block also covers non-isotropic blocks.
    bead_index = np.arange(len(positions))
    self_blocks = mobility.reshape(len(positions), 3, len(positions), 3)[
        bead_index, :, bead_index, :
    ]
    block_bounds = np.max(np.sum(np.abs(self_blocks), axis=2), axis=1)
    power = float(force @ drift)
    if not power >= 0:
        raise RuntimeError(
            "Discrete contact requires nonnegative instantaneous dissipation"
        )
    travel_bound = dt_s * np.sqrt(block_bounds * power)
    if not _candidate_indices(
        positions, pair_beads, travel_bound, cutoff_m, length_roundoff, first_only=True
    ):
        if np.any(initial_repulsion):
            raise RuntimeError("Initial force disagrees with discrete contact coverage")
        return free_motion()
    response = frozen_response or _Response.build(
        positions, quads, stiffness_J, mobility
    )
    step_operator = response.operator(dt_s)
    delta = (step_operator @ force).reshape(positions.shape)
    other_forces = force - initial_repulsion.ravel()
    selected: set[int] = set()
    while True:
        # The scalar SPD bound above only proves the inexpensive empty case.
        # For the actual trial force, certify all eligible pairs using their
        # bead-specific path envelopes. Recheck after every contact solve,
        # since one active reaction can bring an initially remote pair closer.
        path = _Path(response, positions, force, dt_s, delta)
        reachable = set(
            _candidate_indices(
                positions, pair_beads, path.travel, cutoff_m, length_roundoff
            )
        )
        if reachable <= selected:
            if not selected and np.any(initial_repulsion):
                raise RuntimeError(
                    "Initial force disagrees with discrete contact coverage"
                )
            break
        selected.update(reachable)
        solve_args = (
            positions,
            pair_beads[sorted(selected)],
            cutoff_m,
            decay_m,
            cutoff_force,
            other_forces,
            delta,
            step_operator,
            length_roundoff,
        )
        try:
            delta, force = _solve(*solve_args)
        except _EndpointImpulseError:
            delta, force = _solve(*solve_args, precise=True)
    for index in sorted(selected):
        _verify_sweep(path, pair_beads[index], cutoff_m, length_roundoff)
    dissipation = float(force @ delta.ravel()) - 0.5 * float(
        np.sum((response.basis @ delta.ravel()) ** 2)
    )
    if not np.isfinite(dissipation) or dissipation < 0 or not np.isfinite(delta).all():
        raise RuntimeError("Discrete contact has invalid frozen dissipation")
    return delta, dissipation
