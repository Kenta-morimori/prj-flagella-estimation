"""ポテンシャル力とモータ力の計算。"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

ROOT_MOTOR_SUPPORT_COUNTS = {
    "root_three": 3,
    "root_five": 5,
    "root_six": 6,
    "root_seven": 7,
}


@dataclass(frozen=True)
class MotorForceDiagnostics:
    """モータ力分配の診断情報。"""

    degenerate_axis_count: int = 0
    split_rank_deficient_count: int = 0
    bond_length_clipped_count: int = 0
    ra_len_mean_m: float = float("nan")
    rb_len_mean_m: float = float("nan")
    Ta_norm_mean: float = float("nan")
    Tb_norm_mean: float = float("nan")
    Fa_norm_mean: float = float("nan")
    Fb_norm_mean: float = float("nan")
    attach_force_norm_mean: float = float("nan")
    first_force_norm_mean: float = float("nan")
    second_force_norm_mean: float = float("nan")
    split_residual_norm_mean: float = float("nan")
    ta_dot_ra_abs_mean: float = float("nan")
    tb_dot_rb_abs_mean: float = float("nan")
    reaction_support_bead_counts: tuple[int, ...] = ()
    reaction_fallback_used: bool = False
    drive_metrics: tuple[tuple[str, float], ...] = ()


def _safe_norm(v: np.ndarray, eps: float = 1e-18) -> float:
    return max(float(np.linalg.norm(v)), eps)


def _wrap_angle(rad: float) -> float:
    return (rad + math.pi) % (2.0 * math.pi) - math.pi


def _principal_axis_or_none(points: np.ndarray) -> np.ndarray | None:
    if points.shape[0] < 2 or not np.isfinite(points).all():
        return None
    centered = points - np.mean(points, axis=0)
    try:
        _, _, vh = np.linalg.svd(centered, full_matrices=False)
    except np.linalg.LinAlgError:
        return None
    axis = vh[0]
    axis_norm = float(np.linalg.norm(axis))
    if axis_norm <= 1e-18 or not np.isfinite(axis_norm):
        return None
    return axis / axis_norm


def compute_spring_forces(
    positions_m: np.ndarray,
    spring_pairs: np.ndarray,
    spring_rest_lengths_m: np.ndarray,
    h_const: float,
    s: float,
    b_m: float,
    formulation: str = "legacy",
    clamp_eps: float = 1e-6,
) -> np.ndarray:
    """Compute legacy or Watari-Larson FENE-Fraenkel spring forces."""

    forces = np.zeros_like(positions_m)
    if spring_pairs.size == 0:
        return forces

    s_value = max(float(s), 1e-15)
    h = float(h_const)

    for idx, (i, j) in enumerate(spring_pairs):
        ri = positions_m[int(i)]
        rj = positions_m[int(j)]
        dvec = ri - rj
        d = _safe_norm(dvec)
        rest = max(float(spring_rest_lengths_m[idx]), 1e-30)
        x = d - rest
        if formulation == "legacy":
            limit_m = max(s_value * float(b_m), 1e-15)
            x = float(
                np.clip(
                    x,
                    -(1.0 - clamp_eps) * limit_m,
                    (1.0 - clamp_eps) * limit_m,
                )
            )
            denom = 1.0 - (x * x) / (limit_m * limit_m)
            force_magnitude = h * x / (denom * denom)
        elif formulation == "fene_fraenkel":
            relative_extension = x / rest
            relative_extension = float(
                np.clip(
                    relative_extension,
                    -(1.0 - clamp_eps) * s_value,
                    (1.0 - clamp_eps) * s_value,
                )
            )
            denom = 1.0 - (relative_extension * relative_extension) / (
                s_value * s_value
            )
            force_magnitude = h * relative_extension / denom
        else:
            raise ValueError(f"Unsupported spring formulation: {formulation!r}")
        fij = -force_magnitude * (dvec / d)
        forces[int(i)] += fij
        forces[int(j)] -= fij

    return forces


def _bending_for_triplet(
    r_i: np.ndarray,
    r_j: np.ndarray,
    r_k: np.ndarray,
    kb: float,
    theta0_rad: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    u = r_i - r_j
    v = r_k - r_j
    nu = _safe_norm(u)
    nv = _safe_norm(v)

    c = float(np.dot(u, v) / (nu * nv))
    c = float(np.clip(c, -1.0, 1.0))
    c0 = math.cos(theta0_rad)
    dU_dc = kb * (c - c0)

    dc_du = (v / (nu * nv)) - (c * u / (nu * nu))
    dc_dv = (u / (nu * nv)) - (c * v / (nv * nv))

    f_i = -dU_dc * dc_du
    f_k = -dU_dc * dc_dv
    f_j = -(f_i + f_k)
    return f_i, f_j, f_k


def compute_bending_forces(
    positions_m: np.ndarray,
    triplets: np.ndarray,
    theta0_rad: np.ndarray,
    kb: float | np.ndarray,
    *,
    near_straight_gains: np.ndarray | None = None,
) -> np.ndarray:
    """bending（三つ組）力を計算する。"""

    forces = np.zeros_like(positions_m)
    coefficients = np.asarray(kb, dtype=float)
    if coefficients.ndim > 1 or (
        coefficients.ndim == 1 and coefficients.shape != (len(triplets),)
    ):
        raise ValueError(
            "Bend stiffness must be a scalar or one coefficient per triplet"
        )
    for t_idx, (i, j, k) in enumerate(triplets):
        f_i, f_j, f_k = _bending_for_triplet(
            positions_m[int(i)],
            positions_m[int(j)],
            positions_m[int(k)],
            kb=float(coefficients if coefficients.ndim == 0 else coefficients[t_idx]),
            theta0_rad=float(theta0_rad[t_idx]),
        )
        forces[int(i)] += f_i
        forces[int(j)] += f_j
        forces[int(k)] += f_k
    if near_straight_gains is not None:
        if near_straight_gains.shape != (len(triplets),):
            raise ValueError("Near-straight gains must match the bending triplets")
        rows = np.flatnonzero(near_straight_gains > 0.0)
        if len(rows):
            selected = triplets[rows]
            extra = _near_straight_bending_forces(
                positions_m[selected],
                theta0_rad[rows],
                np.broadcast_to(coefficients, (len(triplets),))[rows]
                * near_straight_gains[rows],
            )
            np.add.at(forces, selected, extra)
    return forces


def _near_straight_bending_forces(
    points: np.ndarray, rest_rad: np.ndarray, stiffness: np.ndarray
) -> np.ndarray:
    """Restore curvature using a cubic energy above the activation angle."""
    first, middle, last = points.transpose(1, 0, 2)
    left, right = first - middle, last - middle
    left_length = np.linalg.norm(left, axis=1)
    right_length = np.linalg.norm(right, axis=1)
    if np.any(np.minimum(left_length, right_length) <= 1e-15):
        raise RuntimeError("Undefined bond in near-straight filament bend")
    u = left / left_length[:, None]
    v = right / right_length[:, None]
    normal = np.cross(u, v)
    sine = np.linalg.norm(normal, axis=1)
    angle = np.arctan2(sine, np.einsum("ij,ij->i", u, v))
    knee = rest_rad + 0.60 * (np.pi - rest_rad)
    active = angle > knee
    if not np.any(active):
        return np.zeros_like(points)
    if np.any(sine[active] < 1e-10):
        raise RuntimeError("Undefined plane in near-straight filament bend")
    scale = np.zeros_like(angle)
    scale[active] = (
        stiffness[active]
        * ((angle[active] - knee[active]) / (np.pi - knee[active])) ** 2
    )
    unit_normal = np.divide(
        normal, sine[:, None], out=np.zeros_like(normal), where=sine[:, None] > 0
    )
    a = scale[:, None] * np.cross(unit_normal, u) / left_length[:, None]
    c = -scale[:, None] * np.cross(unit_normal, v) / right_length[:, None]
    return np.stack((a, -a - c, c), axis=1)


def _dihedral_angle(
    a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray
) -> float:
    b0 = a - b
    b1 = c - b
    b2 = d - c

    b1n = b1 / _safe_norm(b1)
    v = b0 - np.dot(b0, b1n) * b1n
    w = b2 - np.dot(b2, b1n) * b1n

    x = float(np.dot(v, w))
    y = float(np.dot(np.cross(b1n, v), w))
    return math.atan2(y, x)


def _torsion_energy_quad(points: np.ndarray, phi0: float, kt: float) -> float:
    phi = _dihedral_angle(points[0], points[1], points[2], points[3])
    dphi = _wrap_angle(phi - phi0)
    return 0.5 * kt * dphi * dphi


def compute_torsion_forces(
    positions_m: np.ndarray,
    quads: np.ndarray,
    phi0_rad: np.ndarray,
    kt: float,
    fd_eps_m: float,
    method: str = "finite_difference",
) -> np.ndarray:
    """Evaluate the same wrapped quadratic energy with an explicit force method."""

    if method == "analytic":
        return compute_torsion_forces_analytic(positions_m, quads, phi0_rad, kt)
    if method != "finite_difference":
        raise ValueError(f"Unknown torsion force method: {method}")

    forces = np.zeros_like(positions_m)
    eps = max(fd_eps_m, 1e-12)

    for q_idx, (i, j, k, ell) in enumerate(quads):
        ids = [int(i), int(j), int(k), int(ell)]
        base = positions_m[ids].copy()

        for local in range(4):
            for axis in range(3):
                plus = base.copy()
                minus = base.copy()
                plus[local, axis] += eps
                minus[local, axis] -= eps

                up = _torsion_energy_quad(plus, float(phi0_rad[q_idx]), kt)
                um = _torsion_energy_quad(minus, float(phi0_rad[q_idx]), kt)
                grad = (up - um) / (2.0 * eps)
                forces[ids[local], axis] += -grad

    return forces


def compute_torsion_forces_analytic(
    positions_m: np.ndarray,
    quads: np.ndarray,
    phi0_rad: np.ndarray,
    kt: float,
) -> np.ndarray:
    """Exact position derivative of _torsion_energy_quad, away from its cusp.

    Reverse differentiation through the projected dihedral definition preserves
    the energy and its angle convention. Undefined collinear geometry and the
    wrapped-energy cusp fail explicitly; no force projection or fallback.
    """
    forces = np.zeros_like(positions_m)
    if len(quads) == 0 or kt == 0:
        return forces
    phi, gradient = dihedral_angles_and_gradients(positions_m[quads])
    dphi = (phi - phi0_rad + np.pi) % (2 * np.pi) - np.pi
    if np.any(np.abs(np.abs(dphi) - np.pi) < 1e-12):
        raise RuntimeError("torsion wrapped-energy cusp")
    local = -kt * dphi[:, None, None] * gradient
    np.add.at(forces, quads.ravel(), local.reshape(-1, 3))
    return forces


def dihedral_angles_and_gradients(points: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return the signed angle and its Cartesian gradient for each quadruple."""
    b0 = points[:, 0] - points[:, 1]
    b1 = points[:, 2] - points[:, 1]
    b2 = points[:, 3] - points[:, 2]
    length = np.linalg.norm(b1, axis=1)
    if np.any(length <= 1e-15):
        raise RuntimeError("degenerate torsion central bond")
    n = b1 / length[:, None]
    u = np.sum(b0 * n, axis=1)
    z = np.sum(b2 * n, axis=1)
    v = b0 - u[:, None] * n
    w = b2 - z[:, None] * n
    if np.any(
        np.linalg.norm(v, axis=1) <= 1e-10 * np.linalg.norm(b0, axis=1)
    ) or np.any(np.linalg.norm(w, axis=1) <= 1e-10 * np.linalg.norm(b2, axis=1)):
        raise RuntimeError("degenerate torsion plane")
    x = np.sum(v * w, axis=1)
    y = np.sum(np.cross(n, v) * w, axis=1)
    denom = x * x + y * y
    gx = (-y / denom)[:, None]
    gy = (x / denom)[:, None]
    av = gx * w + gy * np.cross(w, n)
    aw = gx * v + gy * np.cross(n, v)
    an = gy * np.cross(v, w)
    avn = np.sum(av * n, axis=1)[:, None]
    awn = np.sum(aw * n, axis=1)[:, None]
    ab0 = av - avn * n
    ab2 = aw - awn * n
    an -= u[:, None] * av + avn * b0 + z[:, None] * aw + awn * b2
    ab1 = (an - np.sum(an * n, axis=1)[:, None] * n) / length[:, None]
    gradient = np.stack([ab0, -ab0 - ab1, ab1 - ab2, ab2], axis=1)
    return np.arctan2(y, x), gradient


def compute_hook_forces(
    positions_m: np.ndarray,
    hook_triplets: np.ndarray,
    kb_hook: float,
    threshold_deg: float,
) -> np.ndarray:
    """hook曲げ条件（閾値以下のみ有効）を計算する。"""

    forces = np.zeros_like(positions_m)
    threshold_rad = math.radians(threshold_deg)

    for i, j, k in hook_triplets:
        ri = positions_m[int(i)]
        rj = positions_m[int(j)]
        rk = positions_m[int(k)]

        u = ri - rj
        v = rk - rj
        nu = _safe_norm(u)
        nv = _safe_norm(v)
        c = float(np.clip(np.dot(u, v) / (nu * nv), -1.0, 1.0))
        theta = math.acos(c)

        if theta > threshold_rad:
            continue

        f_i, f_j, f_k = _bending_for_triplet(
            ri, rj, rk, kb=kb_hook, theta0_rad=math.pi / 2
        )
        forces[int(i)] += f_i
        forces[int(j)] += f_j
        forces[int(k)] += f_k

    return forces


def compute_attach_first_body_axis_angle_forces(
    positions_m: np.ndarray,
    hook_triplets: np.ndarray,
    attach_first_rest_lengths_m: np.ndarray,
    body_axis_unit: np.ndarray,
    k_angle: float,
) -> np.ndarray:
    """Keep attach->first approximately perpendicular to the body long axis."""

    forces = np.zeros_like(positions_m)
    if hook_triplets.size == 0 or k_angle <= 0.0:
        return forces

    axis_norm = float(np.linalg.norm(body_axis_unit))
    if axis_norm <= 1e-18:
        return forces
    axis = body_axis_unit / axis_norm

    for row, (attach_raw, first_raw, _second_raw) in enumerate(hook_triplets):
        attach = int(attach_raw)
        first = int(first_raw)
        rest_len = (
            float(attach_first_rest_lengths_m[row])
            if row < attach_first_rest_lengths_m.shape[0]
            else 0.0
        )
        rest_len = max(rest_len, 1e-18)
        attach_first = positions_m[first] - positions_m[attach]
        axial_offset = float(np.dot(attach_first, axis))
        force = -(k_angle / (rest_len * rest_len)) * axial_offset * axis
        forces[first] += force
        forces[attach] -= force

    return forces


def compute_attach_frame_target_forces(
    positions_m: np.ndarray,
    hook_triplets: np.ndarray,
    attach_first_target_vectors_m: np.ndarray,
    first_second_target_vectors_m: np.ndarray,
    attach_first_rest_lengths_m: np.ndarray,
    first_second_rest_lengths_m: np.ndarray,
    k_position: float,
    k_tangent: float,
) -> np.ndarray:
    """Keep basal vectors close to targets expressed in the body attach frame."""

    forces = np.zeros_like(positions_m)
    if hook_triplets.size == 0 or (k_position <= 0.0 and k_tangent <= 0.0):
        return forces

    for row, (attach_raw, first_raw, second_raw) in enumerate(
        hook_triplets.astype(int, copy=False)
    ):
        attach = int(attach_raw)
        first = int(first_raw)
        second = int(second_raw)

        if k_position > 0.0 and row < int(attach_first_target_vectors_m.shape[0]):
            rest = (
                float(attach_first_rest_lengths_m[row])
                if row < int(attach_first_rest_lengths_m.shape[0])
                else 0.0
            )
            rest = max(rest, 1e-18)
            target = np.asarray(attach_first_target_vectors_m[row], dtype=float)
            if np.isfinite(target).all():
                delta = (positions_m[first] - positions_m[attach]) - target
                force = -(float(k_position) / (rest * rest)) * delta
                forces[first] += force
                forces[attach] -= force

        if k_tangent > 0.0 and row < int(first_second_target_vectors_m.shape[0]):
            rest = (
                float(first_second_rest_lengths_m[row])
                if row < int(first_second_rest_lengths_m.shape[0])
                else 0.0
            )
            rest = max(rest, 1e-18)
            target = np.asarray(first_second_target_vectors_m[row], dtype=float)
            if np.isfinite(target).all():
                delta = (positions_m[second] - positions_m[first]) - target
                force = -(float(k_tangent) / (rest * rest)) * delta
                forces[second] += force
                forces[first] -= force

    return forces


def compute_attach_frame_basal_bearing_forces(
    positions_m: np.ndarray,
    hook_triplets: np.ndarray,
    first_second_target_vectors_m: np.ndarray,
    first_second_rest_lengths_m: np.ndarray,
    k_tangent: float,
) -> np.ndarray:
    """Keep basal tangent tilt/radius while leaving axial spin unconstrained."""

    forces = np.zeros_like(positions_m)
    if hook_triplets.size == 0 or k_tangent <= 0.0:
        return forces

    for row, (attach_raw, first_raw, second_raw) in enumerate(
        hook_triplets.astype(int, copy=False)
    ):
        if row >= int(first_second_target_vectors_m.shape[0]):
            continue
        attach = int(attach_raw)
        first = int(first_raw)
        second = int(second_raw)
        rest = (
            float(first_second_rest_lengths_m[row])
            if row < int(first_second_rest_lengths_m.shape[0])
            else 0.0
        )
        rest = max(rest, 1e-18)
        target = np.asarray(first_second_target_vectors_m[row], dtype=float)
        if not np.isfinite(target).all():
            continue

        bearing_axis = positions_m[first] - positions_m[attach]
        axis_norm = float(np.linalg.norm(bearing_axis))
        if axis_norm <= 1e-18:
            continue
        axis = bearing_axis / axis_norm

        current = positions_m[second] - positions_m[first]
        current_axial = float(np.dot(current, axis))
        target_axial = float(np.dot(target, axis))
        current_radial = current - current_axial * axis
        target_radial = target - target_axial * axis
        current_radius = float(np.linalg.norm(current_radial))
        target_radius = float(np.linalg.norm(target_radial))

        force = -(float(k_tangent) / (rest * rest)) * (
            (current_axial - target_axial) * axis
        )
        if current_radius > 1e-18:
            radial_unit = current_radial / current_radius
            force += -(float(k_tangent) / (rest * rest)) * (
                (current_radius - target_radius) * radial_unit
            )

        forces[second] += force
        forces[first] -= force

    return forces


def _closest_points_on_segments(
    p1: np.ndarray,
    q1: np.ndarray,
    p2: np.ndarray,
    q2: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, float, float, float]:
    """Closest points of closed segments, independently of the length unit.

    Normalize lengths before solving the interior stationary point. If that
    point is outside the parameter box, minimize on its four edges. Cross
    products avoid cancellation in ``a*c-b*b`` for nearly parallel segments;
    no dimensionful parallel or zero-length tolerance is used.
    """
    u_m = q1 - p1
    v_m = q2 - p2
    scale = max(float(np.linalg.norm(u_m)), float(np.linalg.norm(v_m)))
    if scale == 0.0:
        return p1.copy(), p2.copy(), 0.0, 0.0, float(np.linalg.norm(p1 - p2))
    u, v, w = u_m / scale, v_m / scale, (p1 - p2) / scale
    a = float(np.dot(u, u))
    b = float(np.dot(u, v))
    c = float(np.dot(v, v))
    d = float(np.dot(u, w))
    e = float(np.dot(v, w))
    # Scalar triple products avoid repeated tiny np.cross allocations in the
    # all-segment-pairs loop, while retaining the near-parallel cross formula.
    ux, uy, uz = u
    vx, vy, vz = v
    wx, wy, wz = w
    cx, cy, cz = uy * vz - uz * vy, uz * vx - ux * vz, ux * vy - uy * vx
    denom = float(cx * cx + cy * cy + cz * cz)
    if denom > 0.0:
        s = float(
            (
                (vy * wz - vz * wy) * cx
                + (vz * wx - vx * wz) * cy
                + (vx * wy - vy * wx) * cz
            )
            / denom
        )
        t = float(
            (
                (uy * wz - uz * wy) * cx
                + (uz * wx - ux * wz) * cy
                + (ux * wy - uy * wx) * cz
            )
            / denom
        )
        if 0.0 <= s <= 1.0 and 0.0 <= t <= 1.0:
            distance = float(np.linalg.norm(w + s * u - t * v) * scale)
            return p1 + s * u_m, p2 + t * v_m, s, t, distance

    candidates: list[tuple[float, float]] = []
    if c > 0.0:
        candidates.extend(
            [
                (0.0, min(max(e / c, 0.0), 1.0)),
                (1.0, min(max((e + b) / c, 0.0), 1.0)),
            ]
        )
    if a > 0.0:
        candidates.extend(
            [
                (min(max(-d / a, 0.0), 1.0), 0.0),
                (min(max((b - d) / a, 0.0), 1.0), 1.0),
            ]
        )
    parameters = np.asarray(candidates)
    delta = w + parameters[:, :1] * u - parameters[:, 1:] * v
    distances_squared = np.sum(delta * delta, axis=1)
    best = int(np.argmin(distances_squared))
    s, t = candidates[best]
    distance = float(np.sqrt(distances_squared[best]) * scale)
    return p1 + s * u_m, p2 + t * v_m, s, t, distance


def _segment_distance_bounds(points: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Conservative lower and upper distances for batches of finite segment pairs."""
    # Work at unit scale so projections also work for very short or long segments.
    # The guard covers rounding in the feasible points, the unit normal and its projections.
    dtype = points.dtype if np.issubdtype(points.dtype, np.floating) else np.float64
    points = np.asarray(points, dtype=np.float64)
    scale = np.max(np.abs(points), axis=(1, 2))
    normalized = points / np.where(scale > 0.0, scale, 1.0)[:, None, None]
    a0, a1, b0, b1 = normalized.transpose(1, 0, 2)
    u, v, w = a1 - a0, b1 - b0, a0 - b0

    def project(offset, direction, squared_length):
        numerator = np.vecdot(offset, direction)
        t = np.divide(
            numerator,
            squared_length,
            out=np.zeros_like(numerator),
            where=squared_length > 0,
        )
        return np.clip(t, 0.0, 1.0)[:, None]

    uu = np.vecdot(u, u)
    vv = np.vecdot(v, v)
    s = project(0.5 * v - w, u, uu)
    t = project(w + s * u, v, vv)
    s = project(t * v - w, u, uu)
    separation = w + s * u - t * v
    # Any two feasible points bound the minimum from above. Any unit direction
    # separating the endpoint projection intervals bounds it from below, even
    # when the alternating projections have not found the closest points.
    upper = np.linalg.norm(separation, axis=1)
    normal = np.divide(
        separation,
        upper[:, None],
        out=np.zeros_like(separation),
        where=upper[:, None] > 0,
    )
    center_gap = np.vecdot(w + 0.5 * (u - v), normal)
    reach_a = np.abs(np.vecdot(u, normal))
    reach_b = np.abs(np.vecdot(v, normal))
    lower = center_gap - 0.5 * (reach_a + reach_b)
    padding = 128 * np.finfo(dtype).eps
    return (lower - padding) * scale, (upper + padding) * scale


def _possible_contact_indices(positions, springs, pairs, cutoff, observer):
    """Keep every potential contact and every potential closest-pair witness."""
    if observer is not None:
        if not hasattr(observer, "distance_search_radii"):
            # Arbitrary observers may consume the individual distances of all pairs.
            return range(len(pairs))
        ends = springs[pairs].reshape(-1, 4)
        lower, upper = _segment_distance_bounds(positions[ends])
        radius = np.maximum(cutoff, observer.distance_search_radii(upper))
        return np.flatnonzero(~(lower > radius))
    starts = positions[springs[:, 0]]
    ends = positions[springs[:, 1]]
    lower = np.minimum(starts, ends)
    upper = np.maximum(starts, ends)
    a, b = pairs.T
    gap = np.maximum(lower[a] - upper[b], lower[b] - upper[a]).max(axis=1)
    scale = float(np.max(np.abs(positions)))
    dtype = positions.dtype if np.issubdtype(positions.dtype, np.inexact) else float
    padding = 64 * np.finfo(dtype).eps * scale
    return np.flatnonzero(~(gap > cutoff + padding))


@dataclass(frozen=True)
class NearContactRepulsion:
    """Additional short-range force for selected segment pairs."""

    pair_mask: np.ndarray
    radius_m: float
    scale_over_base: float


def compute_segment_repulsion_forces(
    positions_m: np.ndarray,
    spring_pairs: np.ndarray,
    segment_pair_indices: np.ndarray,
    a_ss: float,
    cutoff: float,
    a_length: float,
    force_curve: str = "exponential_cutoff",
    contact_diagnostics=None,
    near_contact: NearContactRepulsion | None = None,
    near_contact_tangents: list[np.ndarray] | None = None,
) -> np.ndarray:
    """spring-spring 反発力を近似計算する。"""

    forces = np.zeros_like(positions_m)
    if force_curve not in {"exponential_cutoff", "continuous_cutoff"}:
        raise ValueError("Unknown segment repulsion force curve")
    if force_curve == "continuous_cutoff" and (cutoff <= 0 or a_length <= 0):
        raise ValueError("Continuous repulsion requires positive cutoff and decay")
    if segment_pair_indices.size == 0:
        return forces

    cutoff_eff = max(cutoff, 0.0)
    a_eff = max(a_length, 1e-12)

    for pair_index in _possible_contact_indices(
        positions_m, spring_pairs, segment_pair_indices, cutoff_eff, contact_diagnostics
    ):
        seg_a, seg_b = segment_pair_indices[pair_index]
        i, j = spring_pairs[int(seg_a)]
        k, ell = spring_pairs[int(seg_b)]

        p1 = positions_m[int(i)]
        q1 = positions_m[int(j)]
        p2 = positions_m[int(k)]
        q2 = positions_m[int(ell)]

        pa, pb, s, t, dist = _closest_points_on_segments(p1, q1, p2, q2)
        if contact_diagnostics is not None:
            contact_diagnostics.distance(pair_index, seg_a, seg_b, s, t, dist)
        if dist >= cutoff_eff:
            continue

        dir_vec = (pa - pb) / _safe_norm(pa - pb)
        mag = (a_ss / a_eff) * math.exp(-dist / a_eff)
        if force_curve == "continuous_cutoff":
            mag *= -math.expm1(-(cutoff_eff - dist) / a_eff) / (
                -math.expm1(-cutoff_eff / a_eff)
            )
        if (
            near_contact is not None
            and near_contact.pair_mask[pair_index]
            and dist < near_contact.radius_m
        ):
            if dist <= 1e-15:
                raise RuntimeError(
                    "Cannot resolve the normal of a near-contact segment pair "
                    f"({seg_a}, {seg_b})"
                )
            # The force and its first derivative vanish at the activation radius.
            ratio = (near_contact.radius_m - dist) / dist
            amplitude = (a_ss / a_eff) * near_contact.scale_over_base
            mag += amplitude * ratio**2
            if near_contact_tangents is not None:
                # Include only the positive normal curvature of the added potential.
                stiffness = 2.0 * amplitude * ratio * near_contact.radius_m / dist**2
                gradient = np.zeros_like(positions_m)
                weights = np.array([1.0 - s, s, t - 1.0, -t])
                np.add.at(
                    gradient, [i, j, k, ell], weights[:, None] * ((pa - pb) / dist)
                )
                near_contact_tangents.append(np.sqrt(stiffness) * gradient.ravel())
        f = mag * dir_vec

        forces[int(i)] += (1.0 - s) * f
        forces[int(j)] += s * f
        forces[int(k)] -= (1.0 - t) * f
        forces[int(ell)] -= t * f
        if contact_diagnostics is not None:
            contact_diagnostics.applied_force(
                pair_index, (int(i), int(j), int(k), int(ell)), s, t, f
            )

    return forces


def continuous_segment_repulsion_potential(
    distance: float, amplitude: float, decay_length: float, cutoff: float
) -> float:
    """Shifted potential with F(0+) preserved and both U/F zero at cutoff."""
    if decay_length <= 0 or cutoff <= 0 or distance < 0:
        raise ValueError(
            "Repulsion potential requires nonnegative distance and positive lengths"
        )
    if distance >= cutoff:
        return 0.0
    x = (cutoff - distance) / decay_length
    # This form avoids exp(+x) overflow for a large cutoff / decay ratio.
    numerator = (
        math.exp(-cutoff / decay_length) * (math.expm1(x) - x)
        if x < 1.0
        else math.exp(-distance / decay_length)
        - (1.0 + x) * math.exp(-cutoff / decay_length)
    )
    return amplitude * numerator / (-math.expm1(-cutoff / decay_length))


def compute_motor_forces(
    positions_m: np.ndarray,
    motor_triplets: np.ndarray,
    torque_per_flag: np.ndarray,
    body_axis_unit: np.ndarray | None = None,
) -> tuple[np.ndarray, MotorForceDiagnostics]:
    """Fig.2準拠でモータトルクを2本ボンドの力カップルへ分配する。"""

    forces = np.zeros_like(positions_m)
    diag = MotorForceDiagnostics()
    if motor_triplets.size == 0:
        return forces, diag

    degenerate_axis_count = 0
    split_rank_deficient_count = 0
    bond_length_clipped_count = 0
    valid_count = 0
    ra_len_sum = 0.0
    rb_len_sum = 0.0
    ta_norm_sum = 0.0
    tb_norm_sum = 0.0
    fa_norm_sum = 0.0
    fb_norm_sum = 0.0
    attach_force_norm_sum = 0.0
    first_force_norm_sum = 0.0
    second_force_norm_sum = 0.0
    split_residual_norm_sum = 0.0
    ta_dot_ra_abs_sum = 0.0
    tb_dot_rb_abs_sum = 0.0
    r2_eps = 1e-30
    for idx, (ib, jf, kf) in enumerate(motor_triplets):
        i0, i1, i2 = int(ib), int(jf), int(kf)
        x0 = positions_m[i0]
        x1 = positions_m[i1]
        x2 = positions_m[i2]

        r_a = x1 - x0
        r_b = x2 - x1

        tau = float(torque_per_flag[idx])
        if abs(tau) <= 0.0:
            continue

        axis_norm = float(np.linalg.norm(r_b))
        if axis_norm <= 1e-18:
            degenerate_axis_count += 1
            continue
        t_hat = r_b / axis_norm
        t_tot = tau * t_hat

        # Ta + Tb = Ttot, Ta·ra = 0, Tb·rb = 0 を満たしつつ、
        # 力カップル起因の局所過大力を抑えるよう重み付き最小ノルムで解く。
        a = np.zeros((5, 6), dtype=float)
        b = np.zeros((5,), dtype=float)
        a[0:3, 0:3] = np.eye(3)
        a[0:3, 3:6] = np.eye(3)
        b[0:3] = t_tot
        a[3, 0:3] = r_a
        a[4, 3:6] = r_b

        rank = int(np.linalg.matrix_rank(a))
        if rank < 5:
            split_rank_deficient_count += 1

        r_a2 = float(np.dot(r_a, r_a))
        r_b2 = float(np.dot(r_b, r_b))
        # |F| ~= |T|/|r| より、短いリンクほど同じトルクで過大力になりやすい。
        # min ||Ta||^2/r_a^2 + ||Tb||^2/r_b^2 を使い、短リンク側の過大力を抑える。
        w_a = 1.0 / max(r_a2, r2_eps)
        w_b = 1.0 / max(r_b2, r2_eps)
        q_inv = np.zeros((6, 6), dtype=float)
        q_inv[0:3, 0:3] = np.eye(3) / max(w_a, 1e-30)
        q_inv[3:6, 3:6] = np.eye(3) / max(w_b, 1e-30)
        aqat = a @ q_inv @ a.T
        split = q_inv @ a.T @ (np.linalg.pinv(aqat) @ b)
        t_a = split[0:3]
        t_b = split[3:6]
        split_residual_norm_sum += float(np.linalg.norm((t_a + t_b) - t_tot))
        ta_dot_ra_abs_sum += abs(float(np.dot(t_a, r_a)))
        tb_dot_rb_abs_sum += abs(float(np.dot(t_b, r_b)))

        # Step C: Tc = rc × Fc, Fc = (Tc × rc) / ||rc||^2
        if r_a2 < r2_eps:
            bond_length_clipped_count += 1
        f_a = np.cross(t_a, r_a) / max(r_a2, r2_eps)
        motor_attach = -f_a
        motor_first = f_a

        if r_b2 < r2_eps:
            bond_length_clipped_count += 1
        f_b = np.cross(t_b, r_b) / max(r_b2, r2_eps)
        motor_first -= f_b
        motor_second = f_b

        ra_len = max(float(np.linalg.norm(r_a)), 1e-18)
        rb_len = max(float(np.linalg.norm(r_b)), 1e-18)

        forces[i0] += motor_attach
        forces[i1] += motor_first
        forces[i2] += motor_second

        valid_count += 1
        ra_len_sum += ra_len
        rb_len_sum += rb_len
        ta_norm_sum += float(np.linalg.norm(t_a))
        tb_norm_sum += float(np.linalg.norm(t_b))
        fa_norm_sum += float(np.linalg.norm(f_a))
        fb_norm_sum += float(np.linalg.norm(f_b))
        attach_force_norm_sum += float(np.linalg.norm(motor_attach))
        first_force_norm_sum += float(np.linalg.norm(motor_first))
        second_force_norm_sum += float(np.linalg.norm(motor_second))

    inv = 1.0 / max(valid_count, 1)
    return forces, MotorForceDiagnostics(
        degenerate_axis_count=degenerate_axis_count,
        split_rank_deficient_count=split_rank_deficient_count,
        bond_length_clipped_count=bond_length_clipped_count,
        ra_len_mean_m=(ra_len_sum * inv if valid_count > 0 else float("nan")),
        rb_len_mean_m=(rb_len_sum * inv if valid_count > 0 else float("nan")),
        Ta_norm_mean=(ta_norm_sum * inv if valid_count > 0 else float("nan")),
        Tb_norm_mean=(tb_norm_sum * inv if valid_count > 0 else float("nan")),
        Fa_norm_mean=(fa_norm_sum * inv if valid_count > 0 else float("nan")),
        Fb_norm_mean=(fb_norm_sum * inv if valid_count > 0 else float("nan")),
        attach_force_norm_mean=(
            attach_force_norm_sum * inv if valid_count > 0 else float("nan")
        ),
        first_force_norm_mean=(
            first_force_norm_sum * inv if valid_count > 0 else float("nan")
        ),
        second_force_norm_mean=(
            second_force_norm_sum * inv if valid_count > 0 else float("nan")
        ),
        split_residual_norm_mean=(
            split_residual_norm_sum * inv if valid_count > 0 else float("nan")
        ),
        ta_dot_ra_abs_mean=(
            ta_dot_ra_abs_sum * inv if valid_count > 0 else float("nan")
        ),
        tb_dot_rb_abs_mean=(
            tb_dot_rb_abs_sum * inv if valid_count > 0 else float("nan")
        ),
    )


def _zero_net_force_torque_drive(
    *,
    positions_m: np.ndarray,
    indices: np.ndarray,
    origin: np.ndarray,
    axis: np.ndarray,
    target_torque_Nm: float,
    weights: np.ndarray | None = None,
) -> tuple[np.ndarray, int, float, float]:
    idx = indices.astype(int, copy=False)
    if idx.size < 2 or abs(float(target_torque_Nm)) <= 0.0:
        return np.zeros_like(positions_m), 0, 0.0, 0.0

    rel = positions_m[idx] - origin
    if not np.isfinite(rel).all() or not np.isfinite(axis).all():
        return np.zeros_like(positions_m), 1, 0.0, 0.0
    radial = rel - np.outer(rel @ axis, axis)
    drive = np.cross(axis, radial)
    if weights is not None:
        w = np.asarray(weights, dtype=float).reshape((-1,))
        if w.shape[0] != idx.size:
            w = np.resize(w, (idx.size,))
        w = np.maximum(w, 0.0)
        if float(np.sum(w)) <= 1e-18:
            w = np.ones((idx.size,), dtype=float)
        drive = drive * w[:, None]
        active = w > 0.0
        drive[active] -= np.mean(drive[active], axis=0, keepdims=True)
    else:
        drive -= np.mean(drive, axis=0, keepdims=True)
    torque_unit = float(np.sum(np.cross(radial, drive) @ axis))
    if abs(torque_unit) <= 1e-30:
        return np.zeros_like(positions_m), 1, 0.0, 0.0

    coeff = float(target_torque_Nm) / torque_unit
    local_forces = coeff * drive
    forces = np.zeros_like(positions_m)
    forces[idx] += local_forces
    torque_norm = abs(float(np.sum(np.cross(radial, local_forces) @ axis)))
    force_norm = float(np.mean(np.linalg.norm(local_forces, axis=1)))
    return forces, 0, torque_norm, force_norm


def _cross_matrix(vector: np.ndarray) -> np.ndarray:
    x, y, z = (float(value) for value in vector)
    return np.array(
        [[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]],
        dtype=float,
    )


def _zero_net_force_vector_torque_drive(
    *,
    positions_m: np.ndarray,
    indices: np.ndarray,
    origin: np.ndarray,
    target_torque_Nm: np.ndarray,
) -> tuple[np.ndarray, int, np.ndarray, float]:
    idx = indices.astype(int, copy=False)
    target = np.asarray(target_torque_Nm, dtype=float).reshape((3,))
    if idx.size < 2 or float(np.linalg.norm(target)) <= 0.0:
        return np.zeros_like(positions_m), 0, np.zeros(3, dtype=float), 0.0

    rel = positions_m[idx] - origin
    if not np.isfinite(rel).all() or not np.isfinite(target).all():
        return np.zeros_like(positions_m), 1, np.zeros(3, dtype=float), 0.0

    length_scale = max(float(np.max(np.linalg.norm(rel, axis=1))), 1e-18)
    operator = np.zeros((6, 3 * idx.size), dtype=float)
    for local_index, arm in enumerate(rel):
        block = slice(3 * local_index, 3 * (local_index + 1))
        operator[:3, block] = np.eye(3)
        operator[3:, block] = _cross_matrix(arm) / length_scale
    rhs = np.concatenate([np.zeros(3, dtype=float), target / length_scale])

    local_forces = np.linalg.pinv(operator) @ rhs
    local_forces = local_forces.reshape((-1, 3))
    net_force = np.sum(local_forces, axis=0)
    applied_torque = np.sum(np.cross(rel, local_forces), axis=0)
    force_scale = max(float(np.linalg.norm(target)) / length_scale, 1e-30)
    force_residual = float(np.linalg.norm(net_force))
    torque_residual = float(np.linalg.norm(applied_torque - target))
    if force_residual > 1e-10 * force_scale or torque_residual > 1e-10 * max(
        float(np.linalg.norm(target)), 1e-30
    ):
        return np.zeros_like(positions_m), 1, np.zeros(3, dtype=float), 0.0

    forces = np.zeros_like(positions_m)
    forces[idx] += local_forces
    force_norm = float(np.mean(np.linalg.norm(local_forces, axis=1)))
    return forces, 0, applied_torque, force_norm


def _attach_body_support(
    *,
    attach_index: int,
    body_ring_edges: np.ndarray,
    body_vertical_edges: np.ndarray,
) -> np.ndarray:
    support = {int(attach_index)}
    for edges in (body_ring_edges, body_vertical_edges):
        for left_raw, right_raw in edges:
            left = int(left_raw)
            right = int(right_raw)
            if left == attach_index:
                support.add(right)
            elif right == attach_index:
                support.add(left)
    return np.asarray(sorted(support), dtype=int)


def compute_hook_coupled_body_reaction_forces(
    *,
    positions_m: np.ndarray,
    flagella_indices: list[np.ndarray],
    flagella_attach_body_indices: np.ndarray,
    body_indices: np.ndarray,
    body_ring_edges: np.ndarray,
    body_vertical_edges: np.ndarray,
    torque_per_flag: np.ndarray,
) -> tuple[np.ndarray, MotorForceDiagnostics]:
    """Apply a hook-local motor torque and an opposite local body reaction."""

    forces = np.zeros_like(positions_m)
    body_idx = body_indices.astype(int, copy=False)
    degenerate_count = 0
    valid_count = 0
    flag_torque_sum = 0.0
    body_torque_sum = 0.0
    flag_force_sum = 0.0
    body_force_sum = 0.0
    support_counts: list[int] = []
    fallback_used = False

    for f_id, flag_idx_raw in enumerate(flagella_indices):
        if (
            f_id >= torque_per_flag.shape[0]
            or f_id >= flagella_attach_body_indices.shape[0]
        ):
            break
        tau = float(torque_per_flag[f_id])
        if abs(tau) <= 0.0:
            continue

        flag_idx = flag_idx_raw.astype(int, copy=False)
        if flag_idx.size < 3 or body_idx.size < 3:
            degenerate_count += 1
            continue

        attach = int(flagella_attach_body_indices[f_id])
        origin = positions_m[attach]
        axis = positions_m[int(flag_idx[1])] - positions_m[int(flag_idx[0])]
        axis_norm = float(np.linalg.norm(axis))
        if axis_norm <= 1e-18 or not np.isfinite(axis_norm):
            degenerate_count += 1
            continue
        axis = axis / axis_norm

        flag_support = flag_idx[:3]
        flag_forces, flag_degenerate, flag_torque, flag_force = (
            _zero_net_force_vector_torque_drive(
                positions_m=positions_m,
                indices=flag_support,
                origin=origin,
                target_torque_Nm=tau * axis,
            )
        )
        if flag_degenerate:
            degenerate_count += flag_degenerate
            continue

        body_support = _attach_body_support(
            attach_index=attach,
            body_ring_edges=body_ring_edges,
            body_vertical_edges=body_vertical_edges,
        )
        body_forces, body_degenerate, body_torque, body_force = (
            _zero_net_force_vector_torque_drive(
                positions_m=positions_m,
                indices=body_support,
                origin=origin,
                target_torque_Nm=-flag_torque,
            )
        )
        if body_degenerate:
            fallback_used = True
            body_support = body_idx
            body_forces, body_degenerate, body_torque, body_force = (
                _zero_net_force_vector_torque_drive(
                    positions_m=positions_m,
                    indices=body_support,
                    origin=origin,
                    target_torque_Nm=-flag_torque,
                )
            )
        support_counts.append(int(body_support.size))
        if body_degenerate:
            degenerate_count += body_degenerate
            continue

        forces += flag_forces + body_forces
        valid_count += 1
        flag_torque_sum += float(np.linalg.norm(flag_torque))
        body_torque_sum += float(np.linalg.norm(body_torque))
        flag_force_sum += flag_force
        body_force_sum += body_force

    inv = 1.0 / max(valid_count, 1)
    return forces, MotorForceDiagnostics(
        degenerate_axis_count=degenerate_count,
        Ta_norm_mean=(flag_torque_sum * inv if valid_count else float("nan")),
        Tb_norm_mean=(body_torque_sum * inv if valid_count else float("nan")),
        Fa_norm_mean=(flag_force_sum * inv if valid_count else float("nan")),
        Fb_norm_mean=(body_force_sum * inv if valid_count else float("nan")),
        reaction_support_bead_counts=tuple(support_counts),
        reaction_fallback_used=fallback_used,
    )


def compute_effective_vector_torque_forces(
    *,
    positions_m: np.ndarray,
    flagella_indices: list[np.ndarray],
    flagella_attach_body_indices: np.ndarray,
    body_ring_edges: np.ndarray,
    body_vertical_edges: np.ndarray,
    torque_per_flag: np.ndarray,
) -> tuple[np.ndarray, MotorForceDiagnostics]:
    """Pure output torque on each filament, with a local opposite body torque.

    Starting from zero removes the force/torque-null component of a preexisting
    drive. The minimum-norm wrench is dual to labelled rigid-fit angular
    velocity; it performs no Euclidean work on the rigid-fit residual velocity.
    This is an effective filament drive, not an elastic twist transport model.
    """
    forces = np.zeros_like(positions_m)
    support_counts = []
    flag_torques, body_torques, flag_norms, body_norms = [], [], [], []
    errors, transverse, force_norms, projections = [], [], [], []
    if len(flagella_attach_body_indices) != len(flagella_indices):
        raise RuntimeError("Effective vector torque requires every attachment")
    for f_id, ids in enumerate(flagella_indices):
        tau = float(torque_per_flag[f_id])
        if tau == 0.0:
            continue
        pts = positions_m[ids]
        axis = _principal_axis_or_none(pts)
        if axis is None or len(ids) < 3:
            raise RuntimeError("Effective vector torque: degenerate filament")
        if float(axis @ (pts[-1] - pts[0])) < 0:
            axis = -axis
        target = tau * axis
        origin = pts.mean(axis=0)
        ff, fail, applied, fn = _zero_net_force_vector_torque_drive(
            positions_m=positions_m,
            indices=ids,
            origin=origin,
            target_torque_Nm=target,
        )
        support = _attach_body_support(
            attach_index=int(flagella_attach_body_indices[f_id]),
            body_ring_edges=body_ring_edges,
            body_vertical_edges=body_vertical_edges,
        )
        if len(support) < 3 or fail:
            raise RuntimeError("Effective vector torque: degenerate drive/support")
        fb, fail, reacted, bn = _zero_net_force_vector_torque_drive(
            positions_m=positions_m,
            indices=support,
            origin=origin,
            target_torque_Nm=-target,
        )
        if fail:
            raise RuntimeError("Effective vector torque: degenerate body support")
        forces += ff + fb
        errors.append(float(np.linalg.norm(applied - target) / abs(tau)))
        projections.append(float(abs(applied @ axis - tau) / abs(tau)))
        transverse.append(
            float(np.linalg.norm(applied - (applied @ axis) * axis) / abs(tau))
        )
        force_norms.append(float(np.linalg.norm(ff[ids])))
        support_counts.append(len(support))
        flag_torques.append(float(np.linalg.norm(applied)))
        body_torques.append(float(np.linalg.norm(reacted)))
        flag_norms.append(fn)
        body_norms.append(bn)

    def mean(values):
        return float(np.mean(values)) if values else float("nan")

    return forces, MotorForceDiagnostics(
        Ta_norm_mean=mean(flag_torques),
        Tb_norm_mean=mean(body_torques),
        Fa_norm_mean=mean(flag_norms),
        Fb_norm_mean=mean(body_norms),
        reaction_support_bead_counts=tuple(support_counts),
        reaction_fallback_used=False,
        drive_metrics=(
            ("motor_drive_contract_version", 1.0),
            ("motor_drive_target_vector_error_ratio_max", max(errors, default=0.0)),
            (
                "motor_drive_output_projection_error_ratio_max",
                max(projections, default=0.0),
            ),
            ("motor_drive_axial_error_ratio_max", max(errors, default=0.0)),
            ("motor_drive_transverse_ratio_max", max(transverse, default=0.0)),
            ("motor_drive_force_norm_max_N", max(force_norms, default=0.0)),
        ),
    )


def compute_root_torque_axis_projection_forces(
    positions_m: np.ndarray,
    flagella_indices: list[np.ndarray],
    body_indices: np.ndarray,
    torque_per_flag: np.ndarray,
    bead_weights: list[np.ndarray] | None = None,
) -> tuple[np.ndarray, MotorForceDiagnostics]:
    """root torque を flagellum 軸まわりの接線力場として分配する。

    flagellum 点群の主軸回りにゼロ合力の接線力を分布させ、同じ軸回りの
    反作用トルクを body 側へ与える。
    """

    forces = np.zeros_like(positions_m)
    if len(flagella_indices) == 0:
        return forces, MotorForceDiagnostics()

    degenerate_count = 0
    valid_count = 0
    flag_torque_sum = 0.0
    body_torque_sum = 0.0
    flag_force_sum = 0.0
    body_force_sum = 0.0
    body_idx = body_indices.astype(int, copy=False)

    for f_id, flag_idx_raw in enumerate(flagella_indices):
        if f_id >= torque_per_flag.shape[0]:
            break
        tau = float(torque_per_flag[f_id])
        if abs(tau) <= 0.0:
            continue

        flag_idx = flag_idx_raw.astype(int, copy=False)
        if flag_idx.size < 5 or body_idx.size < 3:
            degenerate_count += 1
            continue

        flag_pts = positions_m[flag_idx]
        origin = np.mean(flag_pts, axis=0)
        axis = _principal_axis_or_none(flag_pts)
        if axis is None or not np.isfinite(origin).all():
            degenerate_count += 1
            continue
        if float(np.dot(axis, flag_pts[-1] - flag_pts[0])) < 0.0:
            axis = -axis

        flag_forces, flag_degenerate, flag_torque, flag_force = (
            _zero_net_force_torque_drive(
                positions_m=positions_m,
                indices=flag_idx,
                origin=origin,
                axis=axis,
                target_torque_Nm=tau,
                weights=(
                    bead_weights[f_id]
                    if bead_weights is not None and f_id < len(bead_weights)
                    else None
                ),
            )
        )
        body_forces, body_degenerate, body_torque, body_force = (
            _zero_net_force_torque_drive(
                positions_m=positions_m,
                indices=body_idx,
                origin=origin,
                axis=axis,
                target_torque_Nm=-tau,
            )
        )
        if flag_degenerate or body_degenerate:
            degenerate_count += flag_degenerate + body_degenerate
            continue

        forces += flag_forces + body_forces
        valid_count += 1
        flag_torque_sum += flag_torque
        body_torque_sum += body_torque
        flag_force_sum += flag_force
        body_force_sum += body_force

    inv = 1.0 / max(valid_count, 1)
    return forces, MotorForceDiagnostics(
        degenerate_axis_count=degenerate_count,
        Ta_norm_mean=(flag_torque_sum * inv if valid_count > 0 else float("nan")),
        Tb_norm_mean=(body_torque_sum * inv if valid_count > 0 else float("nan")),
        Fa_norm_mean=(flag_force_sum * inv if valid_count > 0 else float("nan")),
        Fb_norm_mean=(body_force_sum * inv if valid_count > 0 else float("nan")),
    )


def compute_root_torque_segment_couples_forces(
    positions_m: np.ndarray,
    flagella_indices: list[np.ndarray],
    body_indices: np.ndarray,
    torque_per_flag: np.ndarray,
    segment_weights: list[np.ndarray],
    full_vector_body_reaction: bool = False,
    body_reaction_support: str = "all_body",
    flagella_attach_body_indices: np.ndarray | None = None,
    body_ring_edges: np.ndarray | None = None,
    body_vertical_edges: np.ndarray | None = None,
    segment_torque_correction: str = "none",
    segment_torque_distribution: str = "fixed_weights",
    segment_force_placement: str = "distributed",
    segment_torque_lever_guard_m: float = 0.0,
    root_three_distributed_fraction: float = 0.0,
    root_three_proximal_five_fraction: float = 0.0,
) -> tuple[np.ndarray, MotorForceDiagnostics]:
    """root torque を segment ごとの local force couple として分配する。"""

    forces = np.zeros_like(positions_m)
    guard_m = segment_torque_lever_guard_m
    if not math.isfinite(guard_m) or guard_m < 0.0:
        raise ValueError("Segment torque lever guard must be finite and nonnegative")
    if guard_m and segment_torque_distribution != "fixed_weights":
        raise ValueError("Segment torque lever guard requires fixed weights")
    if (
        segment_force_placement != "distributed"
        and segment_force_placement not in ROOT_MOTOR_SUPPORT_COUNTS
    ):
        raise ValueError("Unknown segment force placement")
    distributed_fraction = root_three_distributed_fraction
    if not 0.0 <= distributed_fraction <= 1.0 or (
        distributed_fraction and segment_force_placement != "root_three"
    ):
        raise ValueError("Distributed fraction must be in [0, 1] and use root_three")
    five_fraction = root_three_proximal_five_fraction
    if not 0.0 <= five_fraction <= 1.0 or (
        five_fraction
        and (segment_force_placement != "root_three" or distributed_fraction)
    ):
        raise ValueError(
            "Proximal five fraction must be in [0, 1] and use root_three "
            "without distributed blending"
        )
    root_support_count = ROOT_MOTOR_SUPPORT_COUNTS.get(segment_force_placement)
    if five_fraction == 1.0:
        root_support_count = 5
    localize = root_support_count is not None and distributed_fraction < 1.0
    if root_support_count is not None and (
        not full_vector_body_reaction or segment_torque_correction != "none"
    ):
        raise ValueError(
            "Root localization requires uncorrected segment couples and full reaction"
        )
    if len(flagella_indices) == 0:
        return forces, MotorForceDiagnostics()
    required_flag_beads = max(5, root_support_count or 0)

    degenerate_count = 0
    valid_count = 0
    flag_torque_sum = 0.0
    body_torque_sum = 0.0
    flag_force_sum = 0.0
    body_force_sum = 0.0
    body_idx = body_indices.astype(int, copy=False)
    local_reaction = body_reaction_support == "attach_one_ring"
    if local_reaction and (
        not full_vector_body_reaction
        or flagella_attach_body_indices is None
        or body_ring_edges is None
        or body_vertical_edges is None
        or len(flagella_attach_body_indices) < len(flagella_indices)
    ):
        raise ValueError(
            "Local full-vector reaction requires attachment and body edges"
        )
    support_counts: list[int] = []
    drive_metrics: dict[str, float] = {}

    for f_id, flag_idx_raw in enumerate(flagella_indices):
        if f_id >= torque_per_flag.shape[0]:
            break
        tau = float(torque_per_flag[f_id])
        if abs(tau) <= 0.0:
            continue

        flag_idx = flag_idx_raw.astype(int, copy=False)
        if flag_idx.size < required_flag_beads or body_idx.size < 3:
            if segment_torque_correction != "none" or localize:
                raise RuntimeError("Segment torque correction: insufficient beads")
            degenerate_count += 1
            continue

        flag_pts = positions_m[flag_idx]
        origin = flag_pts[0]
        axis = _principal_axis_or_none(flag_pts)
        if axis is None or not np.isfinite(origin).all():
            if segment_torque_correction != "none" or localize:
                raise RuntimeError("Segment torque correction: degenerate axis")
            degenerate_count += 1
            continue
        if float(np.dot(axis, flag_pts[-1] - flag_pts[0])) < 0.0:
            axis = -axis

        seg_count = flag_idx.size - 1
        if f_id < len(segment_weights):
            seg_w = np.asarray(segment_weights[f_id], dtype=float)
        else:
            seg_w = np.ones((seg_count,), dtype=float)
        if seg_w.shape[0] != seg_count:
            seg_w = np.resize(seg_w, (seg_count,))
        seg_w = np.maximum(seg_w, 0.0)
        if float(np.sum(seg_w)) <= 1e-12:
            seg_w = np.ones((seg_count,), dtype=float)
        seg_w = seg_w / max(float(np.sum(seg_w)), 1e-12)

        if guard_m:
            lever = flag_pts[:-1] - flag_pts[1:]
            perpendicular = lever - (lever @ axis)[:, None] * axis
            lever2 = np.einsum("ij,ij->i", perpendicular, perpendicular)
            usable = lever2 > 1e-30
            # A common factor cancels in the normalization. Factoring it out
            # for large guard lengths keeps their squares from overflowing.
            denominator = (
                1.0 + lever2 / guard_m / guard_m
                if guard_m > 1.0
                else lever2 + guard_m**2
            )
            weighted = np.divide(
                seg_w * lever2, denominator, out=np.zeros_like(seg_w), where=usable
            )
            total = float(weighted.sum())
            if total <= 0.0:
                raise RuntimeError(
                    f"Guarded segment torque has no usable arm for flagellum {f_id}"
                )
            seg_w = weighted / total

        if segment_torque_distribution == "arm_weighted_minimum_norm":
            arm_perp2_by_segment = np.empty(seg_count, dtype=float)
            for seg_id in range(seg_count):
                arm = flag_pts[seg_id] - flag_pts[seg_id + 1]
                arm_perp = arm - float(np.dot(arm, axis)) * axis
                arm_perp2_by_segment[seg_id] = float(np.dot(arm_perp, arm_perp))
            weighted_arm2 = float(np.dot(seg_w, arm_perp2_by_segment))
            if weighted_arm2 <= 1e-30:
                raise RuntimeError(
                    f"Arm-weighted segment torque has no usable arm for flagellum {f_id}"
                )
            effective_seg_w = seg_w * arm_perp2_by_segment / weighted_arm2
        elif segment_torque_distribution == "fixed_weights":
            effective_seg_w = seg_w
        else:
            raise ValueError("Unknown segment torque distribution")

        flag_forces = np.zeros_like(positions_m)
        flag_force_norms: list[float] = []
        local_degenerate = 0
        for seg_id in range(seg_count):
            target_tau = tau * float(effective_seg_w[seg_id])
            if abs(target_tau) <= 0.0:
                continue

            i = int(flag_idx[seg_id])
            j = int(flag_idx[seg_id + 1])
            arm = positions_m[i] - positions_m[j]
            arm_perp = arm - float(np.dot(arm, axis)) * axis
            arm_perp2 = float(np.dot(arm_perp, arm_perp))
            if arm_perp2 <= 1e-30:
                local_degenerate += 1
                continue

            force_dir = np.cross(axis, arm)
            force_dir_norm = float(np.linalg.norm(force_dir))
            if force_dir_norm <= 1e-30:
                local_degenerate += 1
                continue
            force_dir = force_dir / force_dir_norm
            force_mag = target_tau / arm_perp2 * force_dir_norm
            force = force_dir * force_mag
            flag_forces[i] += force
            flag_forces[j] -= force
            flag_force_norms.append(float(np.linalg.norm(force)))

        if local_degenerate >= seg_count:
            if segment_torque_correction != "none" or localize:
                raise RuntimeError("Segment torque correction: degenerate segments")
            degenerate_count += local_degenerate
            continue

        applied_flag_torque = np.sum(
            np.cross(positions_m[flag_idx] - origin, flag_forces[flag_idx]),
            axis=0,
        )
        raw_torque = applied_flag_torque.copy()
        raw_norm = float(np.linalg.norm(flag_forces[flag_idx]))
        correction_norm = 0.0
        if segment_torque_correction == "minimum_norm":
            correction, failed, _, _ = _zero_net_force_vector_torque_drive(
                positions_m=positions_m,
                indices=flag_idx,
                origin=origin,
                target_torque_Nm=tau * axis - applied_flag_torque,
            )
            if failed:
                raise RuntimeError(
                    f"Segment torque correction solver failed for flagellum {f_id}"
                )
            flag_forces += correction
            correction_norm = float(np.linalg.norm(correction[flag_idx]))
            applied_flag_torque = np.sum(
                np.cross(positions_m[flag_idx] - origin, flag_forces[flag_idx]), axis=0
            )
            flag_force_norms = list(np.linalg.norm(flag_forces[flag_idx], axis=1))
        elif segment_torque_correction != "none":
            raise ValueError("Unknown segment torque correction")
        if localize:
            root_indices = flag_idx[:root_support_count]
            localized, failed, localized_torque, _ = (
                _zero_net_force_vector_torque_drive(
                    positions_m=positions_m,
                    indices=root_indices,
                    origin=origin,
                    target_torque_Nm=applied_flag_torque,
                )
            )
            if failed:
                raise RuntimeError(
                    f"Root motor localization failed for flagellum {f_id}"
                )
            if 0.0 < five_fraction < 1.0:
                root_indices = flag_idx[:5]
                broader, failed, broader_torque, _ = (
                    _zero_net_force_vector_torque_drive(
                        positions_m=positions_m,
                        indices=root_indices,
                        origin=origin,
                        target_torque_Nm=applied_flag_torque,
                    )
                )
                if failed:
                    raise RuntimeError(
                        f"Proximal five motor localization failed for flagellum {f_id}"
                    )
                localized = (1.0 - five_fraction) * localized + five_fraction * broader
                localized_torque = (
                    1.0 - five_fraction
                ) * localized_torque + five_fraction * broader_torque
            drive_metrics["motor_root_localization_torque_error_ratio_max"] = max(
                drive_metrics.get(
                    "motor_root_localization_torque_error_ratio_max", 0.0
                ),
                float(np.linalg.norm(localized_torque - applied_flag_torque))
                / abs(tau),
            )
            # Both placements apply the same full torque and share its body reaction.
            if distributed_fraction:
                flag_forces = (
                    1.0 - distributed_fraction
                ) * localized + distributed_fraction * flag_forces
                flag_force_norms = list(np.linalg.norm(flag_forces[flag_idx], axis=1))
            else:
                flag_forces = localized
                flag_force_norms = list(np.linalg.norm(localized[root_indices], axis=1))
        for name, value in {
            "motor_drive_raw_transverse_ratio_max": np.linalg.norm(
                raw_torque - np.dot(raw_torque, axis) * axis
            )
            / abs(tau),
            "motor_drive_transverse_ratio_max": np.linalg.norm(
                applied_flag_torque - np.dot(applied_flag_torque, axis) * axis
            )
            / abs(tau),
            "motor_drive_axial_error_ratio_max": abs(
                np.dot(applied_flag_torque, axis) - tau
            )
            / abs(tau),
            "motor_drive_correction_force_norm_max_N": correction_norm,
            "motor_drive_correction_relative_norm_max": correction_norm
            / max(raw_norm, 1e-30),
            "motor_drive_force_norm_max_N": float(
                np.linalg.norm(flag_forces[flag_idx])
            ),
        }.items():
            drive_metrics[name] = max(drive_metrics.get(name, 0.0), float(value))
        if float(np.linalg.norm(applied_flag_torque)) <= 1e-30:
            degenerate_count += local_degenerate + 1
            continue

        if full_vector_body_reaction:
            reaction_idx = body_idx
            if local_reaction:
                reaction_idx = _attach_body_support(
                    attach_index=int(flagella_attach_body_indices[f_id]),
                    body_ring_edges=body_ring_edges,
                    body_vertical_edges=body_vertical_edges,
                )
                if reaction_idx.size < 3:
                    raise RuntimeError(
                        f"Local body reaction solver failed for flagellum {f_id} "
                        f"with {reaction_idx.size} support beads"
                    )
            body_forces, body_degenerate, body_torque, body_force = (
                _zero_net_force_vector_torque_drive(
                    positions_m=positions_m,
                    indices=reaction_idx,
                    origin=origin,
                    target_torque_Nm=-applied_flag_torque,
                )
            )
            if local_reaction and body_degenerate:
                raise RuntimeError(
                    f"Local body reaction solver failed for flagellum {f_id} "
                    f"with {reaction_idx.size} support beads"
                )
            if local_reaction:
                support_counts.append(int(reaction_idx.size))
        else:
            applied_axis_torque = float(np.dot(applied_flag_torque, axis))
            body_forces, body_degenerate, body_torque, body_force = (
                _zero_net_force_torque_drive(
                    positions_m=positions_m,
                    indices=body_idx,
                    origin=origin,
                    axis=axis,
                    target_torque_Nm=-applied_axis_torque,
                )
            )
        if body_degenerate:
            degenerate_count += body_degenerate
            continue

        forces += flag_forces + body_forces
        valid_count += 1
        degenerate_count += local_degenerate
        flag_torque_sum += float(np.linalg.norm(applied_flag_torque))
        body_torque_sum += float(np.linalg.norm(body_torque))
        flag_force_sum += (
            float(np.mean(flag_force_norms)) if flag_force_norms else float("nan")
        )
        body_force_sum += body_force

    inv = 1.0 / max(valid_count, 1)
    return forces, MotorForceDiagnostics(
        degenerate_axis_count=degenerate_count,
        Ta_norm_mean=(flag_torque_sum * inv if valid_count > 0 else float("nan")),
        Tb_norm_mean=(body_torque_sum * inv if valid_count > 0 else float("nan")),
        Fa_norm_mean=(flag_force_sum * inv if valid_count > 0 else float("nan")),
        Fb_norm_mean=(body_force_sum * inv if valid_count > 0 else float("nan")),
        reaction_support_bead_counts=tuple(support_counts),
        drive_metrics=tuple(drive_metrics.items()),
    )
