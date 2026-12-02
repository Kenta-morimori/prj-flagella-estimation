"""Measure a bundle using tip-oriented axes of the same distal material beads."""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations

import numpy as np

from sim_swim.sim.helix_axis import angle_deg_between


@dataclass(frozen=True)
class DistalBundleLimits:
    start_bead: int
    width_um: float
    pair_angle_deg: float
    rear_angle_deg: float
    min_overlap_um: float | None = None

    def __post_init__(self):
        if not isinstance(self.start_bead, int) or self.start_bead < 0:
            raise ValueError("Distal start bead must be a nonnegative integer")
        if not np.isfinite(self.width_um) or self.width_um < 0:
            raise ValueError("Distal width limit must be finite and nonnegative")
        if not all(
            0 <= limit <= 180 for limit in (self.pair_angle_deg, self.rear_angle_deg)
        ):
            raise ValueError("Distal angle limits must be in [0, 180] degrees")

        if self.min_overlap_um is not None and (
            not np.isfinite(self.min_overlap_um) or self.min_overlap_um <= 0
        ):
            raise ValueError("Minimum qualifying overlap must be finite and positive")


def _width_interval(points_um, width_limit_um):
    """Find the subinterval by bracketing the two roots of RMS width squared."""
    centered = points_um - points_um.mean(axis=1, keepdims=True)
    first = centered[0]
    change = centered[1] - first
    curvature = float(np.mean(np.sum(change**2, axis=-1)))
    limit = width_limit_um**2

    def inside(fraction):
        offsets = first + fraction * change
        return np.mean(np.sum(offsets**2, axis=-1)) <= limit

    if inside(0.0) and inside(1.0):
        return 0.0, 1.0
    if curvature == 0:
        return None
    minimum = float(
        np.clip(-np.mean(np.sum(first * change, axis=-1)) / curvature, 0, 1)
    )
    if not inside(minimum):
        return None

    def boundary(outside, within):
        if inside(outside):
            return outside
        for _ in range(50):
            middle = (outside + within) / 2
            if inside(middle):
                within = middle
            else:
                outside = middle
        return within

    return boundary(0.0, minimum), boundary(1.0, minimum)


def _overlap_metrics(points, shared_um, rear, body_end, pair_angle, rear_angle, limits):
    # Offset coordinates avoid dependence on the choice of origin in the distance tests.
    offsets_um = (points @ rear - body_end) * 1e6
    delta_um = (points[1] - points[0]) * 1e6
    width_section = _width_interval(
        (points - points[0].mean(axis=0)) * 1e6, limits.width_um
    )
    result = {
        "distal_width_qualified_length_um": 0.0,
        "distal_width_qualified_rear_start_um": np.nan,
        "distal_width_qualified_rear_end_um": np.nan,
        "distal_rear_bundle_length_um": 0.0,
        "distal_rear_bundle_start_um": np.nan,
        "distal_rear_bundle_end_um": np.nan,
        "distal_rear_bundle_within_limits": False,
    }
    rear_section = None
    if width_section is not None:
        lo, hi = width_section
        rear_shift = offsets_um[1] - offsets_um[0]
        result.update(
            distal_width_qualified_length_um=(hi - lo) * shared_um,
            distal_width_qualified_rear_start_um=float(
                np.mean(offsets_um[0] + lo * rear_shift)
            ),
            distal_width_qualified_rear_end_um=float(
                np.mean(offsets_um[0] + hi * rear_shift)
            ),
        )
        for start, end in offsets_um.T:
            if max(start, end) < 0:
                break
            if start < 0:
                lo = max(lo, -start / (end - start))
            elif end < 0:
                hi = min(hi, start / (start - end))
        else:
            if lo <= hi:
                rear_section = (lo, hi)
                length = (hi - lo) * shared_um
                result.update(
                    distal_rear_bundle_length_um=length,
                    distal_rear_bundle_start_um=float(
                        np.mean(offsets_um[0] + lo * rear_shift)
                    ),
                    distal_rear_bundle_end_um=float(
                        np.mean(offsets_um[0] + hi * rear_shift)
                    ),
                    distal_rear_bundle_within_limits=bool(
                        len(points[0]) == 3
                        and length >= limits.min_overlap_um
                        and pair_angle <= limits.pair_angle_deg
                        and rear_angle <= limits.rear_angle_deg
                    ),
                )
    for i, j in combinations(range(len(points[0])), 2):
        first = (points[0, i] - points[0, j]) * 1e6
        shift = delta_um[i] - delta_um[j]
        proximal = float(np.linalg.norm(first))
        distal = float(np.linalg.norm(first + shift))
        result[f"distal_pair_{i}_{j}_shared_proximal_um"] = proximal
        result[f"distal_pair_{i}_{j}_shared_distal_um"] = distal
        result[f"distal_pair_{i}_{j}_shared_max_um"] = max(proximal, distal)
        result[f"distal_pair_{i}_{j}_rear_bundle_max_um"] = (
            float(max(np.linalg.norm(first + u * shift) for u in rear_section))
            if rear_section is not None
            else np.nan
        )
    return result


def distal_bundle_geometry(positions, indices, rear_direction, limits, *, body_indices):
    """Measure intersections of all fitted axes on their shared axial interval."""
    chains = [positions[ids[limits.start_bead :]] for ids in indices]
    result = {
        "distal_rear_offset_min_um": np.nan,
        "distal_beyond_rear_fraction": np.nan,
        "distal_geometry_valid": False,
        "distal_geometry_status": "insufficient distal beads or flags",
        "distal_within_limits": False,
        "distal_shared_length_um": np.nan,
        "distal_width_proximal_um": np.nan,
        "distal_width_tip_um": np.nan,
        "distal_axis_spread_max_um": np.nan,
        "distal_pair_angle_max_deg": np.nan,
        "distal_bundle_rear_angle_deg": np.nan,
    }
    if limits.min_overlap_um is not None:
        result.update(
            distal_width_qualified_length_um=np.nan,
            distal_width_qualified_rear_start_um=np.nan,
            distal_width_qualified_rear_end_um=np.nan,
            distal_rear_bundle_length_um=np.nan,
            distal_rear_bundle_start_um=np.nan,
            distal_rear_bundle_end_um=np.nan,
            distal_rear_bundle_within_limits=False,
        )
        for i, j in combinations(range(len(chains)), 2):
            result[f"distal_pair_{i}_{j}_shared_proximal_um"] = np.nan
            result[f"distal_pair_{i}_{j}_shared_distal_um"] = np.nan
            result[f"distal_pair_{i}_{j}_shared_max_um"] = np.nan
            result[f"distal_pair_{i}_{j}_rear_bundle_max_um"] = np.nan
    if len(chains) < 2 or any(len(chain) < 2 for chain in chains):
        return result
    # Signed axial position relative to the plane through the rearmost body
    # bead center. Axis orientation alone does not specify bundle location.
    rear_norm = np.linalg.norm(rear_direction)
    if not np.isfinite(rear_norm) or rear_norm <= 1e-18:
        result["distal_geometry_status"] = "undefined rear axis"
        return result
    rear_unit = np.asarray(rear_direction) / rear_norm
    body_end = np.max(positions[body_indices] @ rear_unit)
    offsets = np.concatenate([chain @ rear_unit - body_end for chain in chains])
    result["distal_rear_offset_min_um"] = float(offsets.min() * 1e6)
    result["distal_beyond_rear_fraction"] = float(np.mean(offsets > 0))
    centers = np.array([chain.mean(axis=0) for chain in chains])
    directions = []
    for chain, center in zip(chains, centers):
        _, s, vh = np.linalg.svd(chain - center, full_matrices=False)
        tip_projection = vh[0] @ (chain[-1] - chain[0])
        if (
            s[0] == 0
            or 1 - (s[1] / s[0]) ** 2 < 1e-8
            or abs(tip_projection) <= 64 * np.finfo(float).eps * s[0]
        ):
            result["distal_geometry_status"] = "undefined distal axis"
            return result
        directions.append(vh[0] * np.sign(tip_projection))
    axes = np.array(directions)
    mean = axes.sum(axis=0)
    norm = np.linalg.norm(mean)
    if norm <= 1e-8 or np.min(axes @ (mean / norm)) <= 1e-8:
        result["distal_geometry_status"] = "no shared oriented axis"
        return result
    mean /= norm
    low = max((chain @ mean).min() for chain in chains)
    high = min((chain @ mean).max() for chain in chains)
    if high <= low:
        result["distal_geometry_status"] = "no shared axial interval"
        return result

    # Each intersection varies affinely with plane height. The sum of
    # squared distances from their centroid is convex, so its maximum on
    # the closed interval occurs at one of these two endpoints.
    height = np.array([low, high])[:, None]
    distance = (height - centers @ mean) / (axes @ mean)
    points = centers[None] + distance[..., None] * axes
    radii_squared = np.sum((points - points.mean(axis=1, keepdims=True)) ** 2, axis=-1)
    width = 1e6 * np.sqrt(radii_squared.mean(axis=1))
    pair = max(angle_deg_between(a, b) for i, a in enumerate(axes) for b in axes[:i])
    rear = angle_deg_between(mean, rear_direction)
    result.update(
        distal_geometry_valid=True,
        distal_geometry_status="available",
        distal_shared_length_um=float((high - low) * 1e6),
        distal_width_proximal_um=float(width[0]),
        distal_width_tip_um=float(width[1]),
        distal_axis_spread_max_um=float(max(width)),
        distal_pair_angle_max_deg=pair,
        distal_bundle_rear_angle_deg=rear,
        distal_within_limits=bool(
            max(width) <= limits.width_um
            and pair <= limits.pair_angle_deg
            and rear <= limits.rear_angle_deg
        ),
    )
    if limits.min_overlap_um is not None:
        result.update(
            _overlap_metrics(
                points,
                result["distal_shared_length_um"],
                rear_unit,
                body_end,
                pair,
                rear,
                limits,
            )
        )
    return result


def add_cycle_geometry(turn_report, times, rows):
    """Interpolate measured bundle dimensions at each flag's phase boundaries."""
    metrics = {
        key: np.array([r[key] for r in rows])
        for key in (
            "distal_width_proximal_um",
            "distal_width_tip_um",
            "distal_pair_angle_max_deg",
            "distal_bundle_rear_angle_deg",
        )
    }
    for flag in turn_report.get("flags", []):
        for cycle in flag.get("cycles", []):
            if not cycle["geometry_phase_resolved"]:
                continue
            for endpoint in ("start", "end"):
                t = cycle[endpoint + "_s"]
                values = {
                    key: float(np.interp(t, times, series))
                    for key, series in metrics.items()
                }
                cycle["distal_" + endpoint] = (
                    values if np.isfinite(list(values.values())).all() else None
                )
