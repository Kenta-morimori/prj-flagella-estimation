"""Whole-path distance and sliding-reaction checks for frozen contact events."""

from __future__ import annotations

from collections import defaultdict
from functools import lru_cache
from math import comb

import numpy as np

# Work threshold for trying the alternative path. A declined partition
# leaves the ordinary subdivision budget available.
_PARTITION_TRIAL_INTERVALS = 1024


class UnresolvedEventPath(RuntimeError):
    """The dense position curve could not be enclosed in its assigned cutoff region."""


class UncertifiedSlidingReactions(RuntimeError):
    """The sliding reactions could not be certified over the dense path."""


@lru_cache(maxsize=4)
def _power_to_bernstein(degree):
    return np.array(
        [
            [comb(j, k) / comb(degree, k) if k <= j else 0 for k in range(degree + 1)]
            for j in range(degree + 1)
        ],
        dtype=np.longdouble,
    )


def _control_points(interpolant, shape, unit):
    """Convert the DOP853 dense displacement polynomial to its Bézier control polygon."""
    size = int(np.prod(shape))
    coefficients = np.zeros((1, size), dtype=np.longdouble)
    for i, value in enumerate(reversed(interpolant.F)):
        coefficients[0] += value[:size]
        expanded = np.zeros((len(coefficients) + 1, size), dtype=np.longdouble)
        if i % 2:
            expanded[:-1] += coefficients
            expanded[1:] -= coefficients
        else:
            expanded[1:] = coefficients
        coefficients = expanded
    coefficients[0] += interpolant.y_old[:size]
    points = _power_to_bernstein(len(coefficients) - 1) @ coefficients
    return (points * unit).reshape(-1, *shape)


def _split(points, fraction=0.5):
    """de Casteljau subdivision, with polynomial degree on the leading axis."""
    levels = [points]
    while len(levels[-1]) > 1:
        current = levels[-1]
        levels.append((1 - fraction) * current[:-1] + fraction * current[1:])
    return np.stack([level[0] for level in levels]), np.stack(
        [level[-1] for level in reversed(levels)]
    )


def _dot(a, b):
    return np.sum(a * b, axis=-1)


def _ratio(numerator, denominator):
    return np.divide(
        numerator, denominator, out=np.zeros_like(numerator), where=denominator > 0
    )


def segment_witnesses(points, *, force_law=False):
    """Closest witnesses using the reduction order of the enclosure or scalar force law."""
    a0, a1, b0, b1 = np.moveaxis(points, 1, 0)
    u, v, w = a1 - a0, b1 - b0, a0 - b0
    dot = np.vecdot if force_law else _dot
    scale = np.sqrt(np.maximum(dot(u, u), dot(v, v)))
    scale = np.where(scale > 0, scale, 1.0)
    u, v, w = (x / scale[:, None] for x in (u, v, w))
    # Expand the scalar triple products across the batch. Contact events
    # repeatedly query small sets of pairs during each Runge–Kutta step.
    ux, uy, uz = u.T
    vx, vy, vz = v.T
    wx, wy, wz = w.T
    cx, cy, cz = uy * vz - uz * vy, uz * vx - ux * vz, ux * vy - uy * vx
    denominator = cx * cx + cy * cy + cz * cz
    uu, uv, vv, uw, vw = (
        dot(u, u),
        dot(u, v),
        dot(v, v),
        dot(u, w),
        dot(v, w),
    )
    interior_s = _ratio(
        (vy * wz - vz * wy) * cx + (vz * wx - vx * wz) * cy + (vx * wy - vy * wx) * cz,
        denominator,
    )
    interior_t = _ratio(
        (uy * wz - uz * wy) * cx + (uz * wx - ux * wz) * cy + (ux * wy - uy * wx) * cz,
        denominator,
    )
    interior = (
        (denominator > 0)
        & (interior_s >= 0)
        & (interior_s <= 1)
        & (interior_t >= 0)
        & (interior_t <= 1)
    )
    s = np.stack(
        [
            np.zeros_like(uu),
            np.ones_like(uu),
            _ratio(-uw, uu),
            _ratio(uv - uw, uu),
        ],
        axis=1,
    ).clip(0, 1)
    t = np.stack(
        [
            _ratio(vw, vv),
            _ratio(vw + uv, vv),
            np.zeros_like(uu),
            np.ones_like(uu),
        ],
        axis=1,
    ).clip(0, 1)
    offsets = w[:, None] + s[:, :, None] * u[:, None] - t[:, :, None] * v[:, None]
    edge_squared = _dot(offsets, offsets)
    if force_law:
        # Match the scalar force law: take an admissible stationary point,
        # otherwise the first closest projection onto a nondegenerate edge.
        edge_squared[vv == 0, :2] = np.inf
        edge_squared[uu == 0, 2:] = np.inf
    else:
        # Enclosures use the shortest measured feasible witness. Keep an edge
        # on an exact tie, including at a shared endpoint.
        candidate = (
            w + interior_s[:, None].clip(0, 1) * u - interior_t[:, None].clip(0, 1) * v
        )
        interior &= _dot(candidate, candidate) < edge_squared.min(axis=1)
    row = np.arange(len(points))
    best = np.argmin(edge_squared, axis=1)
    s = np.where(interior, interior_s, s[row, best])
    t = np.where(interior, interior_t, t[row, best])
    delta = w + s[:, None] * u - t[:, None] * v
    squared = _dot(delta, delta)
    if force_law:
        squared = np.where(
            interior | ((uu == 0) & (vv == 0)), np.vecdot(delta, delta), squared
        )
    distance = np.sqrt(squared)
    if np.any(distance * scale <= 1e-18):
        if force_law:
            raise RuntimeError("Discrete contact has no resolved midpoint normal")
        raise RuntimeError("Unresolved swept centerline separation")
    weights = np.stack([1 - s, s, t - 1, -t], axis=1)
    return delta / distance[:, None], weights, distance * scale


def _linear_product(at_end, at_start):
    """Bernstein coefficients for a polynomial times a linearly interpolated factor."""
    n = at_end.shape[1]
    weights = (np.arange(1, n) / n)[None, :, None]
    inner = weights * at_end[:, :-1] + (1 - weights) * at_start[:, 1:]
    return np.concatenate([at_start[:, :1], inner, at_end[:, -1:]], axis=1)


def _bisect_batch(points):
    left, right = _split(np.swapaxes(points, 0, 1))
    return np.swapaxes(np.concatenate((left, right), axis=1), 0, 1)


def _verify_separation(points, modes, cutoff, eps):
    # Translate each pair by a constant to limit roundoff. A separating normal
    # bounds every corner below; any feasible witness vector bounds distance above.
    points = points - (points[:, 0].min(1) + points[:, 0].max(1))[:, None, None, :] / 2
    n = points.shape[1]
    examined = 0
    for _ in range(25):
        examined += len(points)
        if examined > 300000:
            break
        normal0, weight0, _ = segment_witnesses(points[:, 0])
        normal1, weight1, _ = segment_witnesses(points[:, -1])
        corners = (points[:, :, :2, None] - points[:, :, None, 2:]).reshape(
            len(points), n, 4, 3
        )
        lower = _linear_product(
            np.einsum("bncj,bj->bnc", corners, normal1),
            np.einsum("bncj,bj->bnc", corners, normal0),
        ).min(axis=(1, 2))
        witness = _linear_product(
            np.einsum("bncj,bc->bnj", points, weight1),
            np.einsum("bncj,bc->bnj", points, weight0),
        )
        upper = np.sqrt(_dot(witness, witness)).max(1)
        pad = (
            32
            * np.finfo(float).eps
            * np.maximum(cutoff, np.max(abs(points), axis=(1, 2, 3)))
        )
        accepted = (
            (lower - pad > 1e-18)
            & ((modes < 0) | (lower - pad >= cutoff - eps))
            & ((modes > 0) | (upper + pad <= cutoff + eps))
        )
        if np.all(accepted):
            return
        points = _bisect_batch(points[~accepted])
        modes = np.tile(modes[~accepted], 2)
    raise UnresolvedEventPath("Unresolved event path across the contact cutoff")


def _gradient_bounds(controls, positions, pairs):
    """Bound changes in closest-point parameters and normals on each polynomial interval."""
    batch, degree = controls.shape[:2]
    pair_count = len(pairs)
    start = np.asarray(
        controls[:, 0][:, pairs] + positions[pairs][None], dtype=float
    ).reshape(-1, 4, 3)
    shifts = np.moveaxis(controls[:, :, pairs] - controls[:, :1, pairs], 2, 1).reshape(
        -1, degree, 4, 3
    )
    u, v = start[:, 1] - start[:, 0], start[:, 3] - start[:, 2]
    normals, weights, _ = segment_witnesses(start)
    s, t = weights[:, 1], -weights[:, 3]
    separation = np.einsum("bi,bij->bj", weights, start)
    distance = np.linalg.norm(separation, axis=1)
    singular = np.linalg.svd(np.stack((u, -v), axis=-1), compute_uv=False)
    du = np.linalg.norm(shifts[:, :, 1] - shifts[:, :, 0], axis=2).max(1)
    dv = np.linalg.norm(shifts[:, :, 3] - shifts[:, :, 2], axis=2).max(1)
    matrix_change = np.hypot(du, dv)
    witness_change = np.linalg.norm(
        np.einsum("bi,btij->btj", weights, shifts), axis=2
    ).max(1)
    lower = singular[:, -1] - matrix_change
    # Closest parameters minimize |w + [u,-v] x|² over [0,1]². The perturbed
    # objective has strong monotonicity at least sigma_min([u,-v])².
    parameter_change = np.divide(
        matrix_change * distance + (singular[:, 0] + matrix_change) * witness_change,
        lower**2,
        out=np.full_like(lower, np.inf),
        where=lower > 0,
    )
    relative_motion = (
        witness_change + (singular[:, 0] + matrix_change) * parameter_change
    )
    # Parallel disjoint segments can have a unique vertex/vertex witness.
    # At fixed endpoints, strict optimality in both box coordinates proves
    # the parameters stay there, even when the two-column matrix loses rank.
    fixed = np.ones(len(start), dtype=bool)
    for edge, change, coordinate in ((u, du, s), (-v, dv, t)):
        slope = _dot(edge, separation)
        slope_error = (
            change * distance + (np.linalg.norm(edge, axis=1) + change) * witness_change
        )
        fixed &= ((coordinate == 0) & (slope > slope_error)) | (
            (coordinate == 1) & (slope < -slope_error)
        )
    parameter_change[fixed] = 0
    relative_motion[fixed] = witness_change[fixed]
    # Restrict the closest-point problem to one endpoint and minimize over
    # the other segment. The squared minimum free-edge length bounds the
    # curvature of its one-parameter least-squares objective from below.
    # When the omitted coordinate keeps its strict one-sided optimality sign,
    # the restricted solution also minimizes over the full parameter box.
    for edge, change, coordinate, free_edge, free_change in (
        (u, du, s, v, dv),
        (-v, dv, t, u, du),
    ):
        free_length = np.linalg.norm(free_edge, axis=1)
        free_length_lower = free_length - free_change
        free_parameter_change = np.divide(
            free_change * distance + (free_length + free_change) * witness_change,
            free_length_lower**2,
            out=np.full_like(free_length_lower, np.inf),
            where=free_length_lower > 0,
        )
        # A box coordinate and its perturbation are both in [0, 1].
        free_parameter_change = np.minimum(free_parameter_change, 1.0)
        motion = witness_change + (free_length + free_change) * free_parameter_change
        slope = _dot(edge, separation)
        edge_length = np.linalg.norm(edge, axis=1) + change
        slope_error = change * distance + edge_length * motion
        slope_error += 64 * np.finfo(float).eps * edge_length * (distance + motion)
        pinned = (free_length_lower > 0) & (
            ((coordinate == 0) & (slope > slope_error))
            | ((coordinate == 1) & (slope < -slope_error))
        )
        parameter_change[pinned] = np.minimum(
            parameter_change[pinned], free_parameter_change[pinned]
        )
        relative_motion[pinned] = np.minimum(relative_motion[pinned], motion[pinned])
    if not np.isfinite(relative_motion).all():
        raise RuntimeError(
            "Cannot bound the closest material parameters of sliding segments"
        )
    indices = np.tile(pairs, (batch, 1))
    features = []
    for edge, change, parameter, ends in (
        (u, du, s, indices[:, :2]),
        (-v, dv, t, indices[:, 2:]),
    ):
        # If the box constraint stays strictly active the contact feature is the
        # corresponding vertex. Otherwise keep the identity of the whole edge.
        margin = (
            abs(_dot(edge, separation))
            - change * distance
            - (np.linalg.norm(edge, axis=1) + change) * relative_motion
        )
        pinned = (margin > 0) & ((parameter == 0) | (parameter == 1))
        vertex = np.where(parameter == 0, ends[:, 0], ends[:, 1])
        features.append(
            np.where(pinned, -1 - vertex, ends.min(1) * len(positions) + ends.max(1))
        )
    keys = np.sort(np.stack(features, axis=1), axis=1).reshape(batch, pair_count, 2)
    gradients = np.zeros((batch * pair_count, len(positions), 3))
    gradients[np.arange(batch * pair_count)[:, None], indices] = (
        weights[:, :, None] * normals[:, None]
    )
    gradient_change = np.sqrt(2) * (parameter_change + 2 * relative_motion / distance)
    return (
        keys,
        gradients.reshape(batch, pair_count, -1),
        gradient_change.reshape(batch, pair_count),
    )


def _projected_reactions(weighted, singular, force, scale):
    """Solve for the reaction without forming normal equations near rank loss."""
    reaction = np.empty(weighted.shape[:2])
    # Forming W W.T squares the condition number of W. Use the orthogonal
    # basis of W.T before that product loses its smallest singular direction.
    gram_roundoff = weighted.shape[-1] * np.finfo(weighted.dtype).eps
    near_dependent = singular[:, -1] <= np.sqrt(gram_roundoff) * singular[:, 0]
    use_qr = np.any(near_dependent)
    ordinary_rows = ~near_dependent if use_qr else slice(None)
    ordinary = weighted[ordinary_rows]
    if len(ordinary):
        gram = ordinary @ ordinary.transpose(0, 2, 1)
        rhs = -np.einsum("bij,bj->bi", ordinary, force[ordinary_rows]) / scale
        reaction[ordinary_rows] = np.linalg.solve(gram, rhs[..., None])[..., 0]
    if use_qr:
        basis, upper = np.linalg.qr(weighted[near_dependent].transpose(0, 2, 1))
        rhs = -np.einsum("bji,bj->bi", basis, force[near_dependent]) / scale
        reaction[near_dependent] = np.linalg.solve(upper, rhs[..., None])[..., 0]
    return reaction


def _reaction_intervals(system, controls, faces, inside, mobility_norm):
    pairs = system.pairs[np.r_[faces, inside]]
    keys, gradients, change = _gradient_bounds(controls, system.positions, pairs)
    relative = (controls - controls[:, :1]).reshape(
        len(controls), controls.shape[1], -1
    )
    basis = system.basis
    force_change = np.linalg.norm((relative @ basis.T) @ basis, axis=2).max(1)
    initial = np.asarray(controls[:, 0], dtype=float).reshape(len(controls), -1)
    force = system.force - (initial @ basis.T) @ basis
    reaction_scale = system.cutoff_force
    for j, index in enumerate(inside, start=len(faces)):
        pair = system.pairs[index]
        gaps = np.array([system.gap(p[0], pair) for p in controls])
        magnitude = np.exp(-gaps / system.decay)
        shifts = np.linalg.norm(
            controls[:, :, pair] - controls[:, :1, pair], axis=3
        ).max(1)
        distance_change = shifts[:, :2].max(1) + shifts[:, 2:].max(1)
        force += reaction_scale * magnitude[:, None] * gradients[:, j]
        force_change += (
            reaction_scale
            * magnitude
            * (np.sqrt(2) * np.expm1(distance_change / system.decay) + change[:, j])
        )

    verified = np.zeros(len(controls), dtype=bool)
    signatures, labels = np.unique(
        keys[:, : len(faces)].reshape(len(controls), -1), axis=0, return_inverse=True
    )
    for label, signature in enumerate(signatures):
        selected = np.flatnonzero(labels == label)
        # Sum the reactions at an identical feature for the interval proof;
        # each original pair gets an equal share in the minimum-norm solution.
        _, representatives, counts = np.unique(
            signature.reshape(-1, 2), axis=0, return_index=True, return_counts=True
        )
        normals = gradients[selected][:, representatives]
        normal_change = change[selected][:, representatives]
        weighted = normals @ system.mobility_factor
        singular = np.linalg.svd(weighted, compute_uv=False)
        variation = np.linalg.norm(normal_change, axis=1) * mobility_norm
        rank_tolerance = 1e-12 * np.sqrt(counts.max()) * (singular[:, 0] + variation)
        independent = singular[:, -1] - variation > np.maximum(
            rank_tolerance, 1e-6 * variation
        )
        if not np.any(independent):
            continue
        rows = selected[independent]
        normals, normal_change, weighted, singular, variation = (
            x[independent]
            for x in (normals, normal_change, weighted, singular, variation)
        )
        reaction = _projected_reactions(
            weighted, singular, force[rows] @ system.mobility_factor, reaction_scale
        )
        velocity = (
            force[rows] + reaction_scale * np.einsum("bij,bi->bj", normals, reaction)
        ) @ system.mobility
        # Bound the normal velocity residual of this fixed reaction over the arc,
        # then divide by a lower bound on the perturbed normal mobility.
        minimum = (singular[:, -1] - variation) ** 2
        error = (
            np.linalg.norm(normal_change, axis=1)
            * np.linalg.norm(velocity, axis=1)
            / reaction_scale
            + (singular[:, 0] + variation)
            * mobility_norm
            * (force_change[rows] / reaction_scale + _dot(normal_change, abs(reaction)))
        ) / minimum
        error += np.linalg.norm(np.einsum("bij,bj->bi", normals, velocity), axis=1) / (
            reaction_scale * minimum
        )
        error = error * (1 + 1e-9) + 1e-12
        low = (reaction - error[:, None]) / counts
        high = (reaction + error[:, None]) / counts
        verified[rows] = (low.min(1) >= -2e-7) & (high.max(1) <= 1 + 2e-7)
    return verified


def verify_event_path(system, arcs, *, try_partition=None):
    """Certify the dense path, or return a separately certified partition."""
    regions = defaultdict(list)
    for solution, modes in arcs:
        for dense, right in zip(
            solution.sol.interpolants, solution.sol.ts[1:], strict=True
        ):
            points = _control_points(dense, system.positions.shape, system.length_unit)
            if right < dense.t:
                points, _ = _split(points, (right - dense.t_old) / dense.h)
            travel = np.max(np.sqrt(np.sum(points**2, axis=2)), axis=0)
            if np.any(travel > system.travel + system.eps):
                raise RuntimeError("Event path exceeds its energy-based reach")
            regions[tuple(modes)].append(points)
    mobility_norm = np.linalg.norm(system.mobility_factor, 2)
    for region, polynomials in regions.items():
        modes = np.array(region)
        controls = np.stack(polynomials)
        # Check all candidate pairs. Pairs outside the reach bound cannot approach the cutoff.
        paths = (controls + system.positions[None, None])[:, :, system.pairs]
        paths = np.moveaxis(paths, 2, 1).reshape(-1, *paths.shape[1:2], 4, 3)
        _verify_separation(
            paths, np.tile(modes, len(controls)), system.cutoff, system.eps
        )
        faces, inside = np.flatnonzero(modes == 0), np.flatnonzero(modes < 0)
        if not len(faces):
            continue
        if any(len(set(row)) != 4 for row in system.pairs[np.r_[faces, inside]]):
            raise RuntimeError("Shared bead in a nonbonded contact pair")
        examined = 0
        for _ in range(31):
            examined += len(controls)
            if try_partition is not None and examined > _PARTITION_TRIAL_INTERVALS:
                partition = try_partition()
                try_partition = None
                if partition is not None:
                    return partition
            if examined > 150000:
                break
            accepted = _reaction_intervals(
                system, controls, faces, inside, mobility_norm
            )
            if np.all(accepted):
                break
            controls = _bisect_batch(controls[~accepted])
        else:
            raise UncertifiedSlidingReactions(
                "Cannot bound the sliding contact reactions"
            )
        if examined > 150000:
            raise UncertifiedSlidingReactions(
                "Sliding contact reaction subdivision limit"
            )
