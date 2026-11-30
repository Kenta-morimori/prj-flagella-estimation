"""Measure a bundle using tip-oriented axes of the same distal material beads."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from sim_swim.sim.helix_axis import angle_deg_between


@dataclass(frozen=True)
class DistalBundleLimits:
    start_bead: int
    width_um: float
    pair_angle_deg: float
    rear_angle_deg: float

    def __post_init__(self):
        if not isinstance(self.start_bead, int) or self.start_bead < 0:
            raise ValueError("Distal start bead must be a nonnegative integer")
        if not np.isfinite(self.width_um) or self.width_um < 0:
            raise ValueError("Distal width limit must be finite and nonnegative")
        if not all(
            0 <= limit <= 180 for limit in (self.pair_angle_deg, self.rear_angle_deg)
        ):
            raise ValueError("Distal angle limits must be in [0, 180] degrees")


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
