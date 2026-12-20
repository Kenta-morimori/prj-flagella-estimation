"""Motion and pair geometry from labelled 3D archive bead coordinates."""

from __future__ import annotations

from itertools import combinations
from pathlib import Path
from typing import Any

import numpy as np
from scipy.ndimage import uniform_filter1d
from scipy.spatial import ConvexHull, QhullError

from sim_swim.sim.helix_axis import aligned_mean_helix_axis

# Width of the rear shared section used in the #275/#287 pair comparison.
PAIR_WIDTH_UM = 0.286543
WOBBLE_WINDOW_S = 0.5
MAX_FIT_ROTATION_RAD = 0.25


def load_uniform_archive(path: Path, interval_s: float, duration_s: float):
    """Use the common saved time grid, keeping the final state at a duplicate tick."""
    with np.load(path, allow_pickle=False) as archive:
        times = archive["t"]
        positions = archive["bead_positions_um"]
    if not np.isfinite(positions).all() or np.any(np.diff(times) <= 0):
        raise ValueError(f"Invalid trajectory: {path}")
    ticks = np.rint(times / interval_s).astype(int)
    if np.max(np.abs(times - ticks * interval_s)) > max(1e-9, interval_s * 1e-4):
        raise ValueError(f"Archive timestamps do not match the common grid: {path}")
    keep = np.r_[np.diff(ticks) > 0, True]
    expected = np.arange(round(duration_s / interval_s) + 1)
    if not np.array_equal(ticks[keep], expected):
        raise ValueError(f"Archive has missing or extra sampling ticks: {path}")
    return expected * interval_s, positions[keep]


def _unit(vectors: np.ndarray) -> np.ndarray:
    norm = np.linalg.norm(vectors, axis=-1, keepdims=True)
    return np.divide(
        vectors, norm, out=np.full_like(vectors, np.nan), where=norm > 1e-12
    )


def _pca_direction(points: np.ndarray):
    """Previous-chain PCA direction, with tip-oriented sign, in batch form."""
    centered = points - points.mean(axis=-2, keepdims=True)
    _, singular, vt = np.linalg.svd(centered, full_matrices=False)
    axis = vt[:, 0, :]
    projection = np.sum(axis * (points[:, -1] - points[:, 0]), axis=-1)
    axis = np.where(projection[:, None] < 0, -axis, axis)
    axis = np.where((np.sum(singular**2, axis=-1) > 1e-30)[:, None], axis, np.nan)
    return axis, singular, projection


def rigid_fit_sequence(before: np.ndarray, after: np.ndarray):
    """Batched proper rigid fit equivalent to rotation_diagnostics.rigid_fit."""
    a = before - before.mean(axis=1, keepdims=True)
    b = after - after.mean(axis=1, keepdims=True)
    u, _, vt = np.linalg.svd(a.transpose(0, 2, 1) @ b)
    v = vt.transpose(0, 2, 1)
    correction = np.ones((len(a), 3))
    correction[:, -1] = np.linalg.det(v @ u.transpose(0, 2, 1))
    rotation = (v * correction[:, None, :]) @ u.transpose(0, 2, 1)
    residual = np.sqrt(
        np.mean(np.sum((a @ rotation.transpose(0, 2, 1) - b) ** 2, axis=-1), axis=1)
    )
    cosine = np.clip((np.trace(rotation, axis1=1, axis2=2) - 1) / 2, -1, 1)
    skew = (
        np.column_stack(
            (
                rotation[:, 2, 1] - rotation[:, 1, 2],
                rotation[:, 0, 2] - rotation[:, 2, 0],
                rotation[:, 1, 0] - rotation[:, 0, 1],
            )
        )
        / 2
    )
    sine = np.linalg.norm(skew, axis=-1)
    angle = np.arctan2(sine, cosine)
    factor = np.divide(angle, sine, out=np.ones_like(angle), where=sine > 1e-12)
    return rotation, skew * factor[:, None], residual, angle


def axial_spin_sequence(before: np.ndarray, after: np.ndarray):
    """Signed material-spin increments and fit RMS, with unresolved rotations masked."""
    _, rotvec, residual, angle = rigid_fit_sequence(before, after)
    axis, singular, _ = _pca_direction(before)
    good = (angle < MAX_FIT_ROTATION_RAD) & (singular[:, 1] >= singular[:, 0] * 1e-8)
    spins = np.sum(rotvec * axis, axis=-1) / (2 * np.pi)
    return np.where(good, spins, np.nan), residual


def pair_shared_length(
    positions: np.ndarray,
    body_indices: np.ndarray,
    rear: np.ndarray,
    first: np.ndarray,
    second: np.ndarray,
    width_um: float = PAIR_WIDTH_UM,
) -> np.ndarray:
    """Length of the rearward shared fitted-axis interval within the RMS width.

    Based on #275/#287's distal_bundle geometry: intersect the two tip-oriented
    fitted axes at common axial planes, then clip by pair RMS width and the
    rearmost body bead plane. The first (hook-side) bead is excluded for every
    length. No shared oriented axis/interval is zero; undefined PCA is NaN.
    """
    chains = [positions[:, ids[1:]] for ids in (first, second)]
    directions = []
    defined = np.isfinite(rear).all(axis=1)
    for points in chains:
        axis, singular, projection = _pca_direction(points)
        s0 = singular[:, 0]
        ratio = np.divide(singular[:, 1], s0, out=np.ones_like(s0), where=s0 > 0)
        defined &= (
            (s0 > 0)
            & (1 - ratio**2 >= 1e-8)
            & (np.abs(projection) > 64 * np.finfo(float).eps * s0)
        )
        directions.append(axis)
    axes = np.stack(directions, axis=1)
    means = _unit(axes.sum(axis=1))
    denominators = np.sum(axes * means[:, None], axis=-1)
    shared = (
        defined & np.isfinite(means).all(axis=1) & np.all(denominators > 1e-8, axis=1)
    )
    low = np.maximum(
        *(np.min(np.sum(points * means[:, None], axis=-1), axis=1) for points in chains)
    )
    high = np.minimum(
        *(np.max(np.sum(points * means[:, None], axis=-1), axis=1) for points in chains)
    )
    shared &= high > low
    result = np.where(defined, 0.0, np.nan)
    rows = np.flatnonzero(shared)
    if not len(rows):
        return result
    directions = axes[rows]
    common = means[rows]
    centers = np.stack([points[rows].mean(axis=1) for points in chains], axis=1)
    center_projections = np.sum(centers * common[:, None], axis=-1)
    distance_low = (low[rows, None] - center_projections) / denominators[rows]
    distance_high = (high[rows, None] - center_projections) / denominators[rows]
    points_low = centers + distance_low[..., None] * directions
    points_high = centers + distance_high[..., None] * directions
    delta = points_low[:, 0] - points_low[:, 1]
    change = points_high[:, 0] - points_high[:, 1] - delta
    # Two points have RMS width equal to half their separation.
    a = np.sum(change**2, axis=-1)
    b = 2 * np.sum(delta * change, axis=-1)
    c = np.sum(delta**2, axis=-1) - (2 * width_um) ** 2
    discriminant = b**2 - 4 * a * c
    varying = a > 1e-20
    width_valid = np.where(varying, discriminant >= 0, c <= 0)
    root = np.sqrt(np.maximum(discriminant, 0))
    lo = np.divide(-b - root, 2 * a, out=np.zeros_like(a), where=varying)
    hi = np.divide(-b + root, 2 * a, out=np.ones_like(a), where=varying)
    lo = np.maximum(lo, 0)
    hi = np.minimum(hi, 1)
    body_end = np.max(
        np.sum(positions[rows][:, body_indices] * rear[rows, None], axis=-1), axis=1
    )
    offsets_low = np.sum(points_low * rear[rows, None], axis=-1) - body_end[:, None]
    offsets_high = np.sum(points_high * rear[rows, None], axis=-1) - body_end[:, None]
    rear_valid = np.all(np.maximum(offsets_low, offsets_high) >= 0, axis=1)
    for pair_index in range(2):
        start, end = offsets_low[:, pair_index], offsets_high[:, pair_index]
        enter = (start < 0) & (end >= 0)
        leave = (start >= 0) & (end < 0)
        crossing = np.divide(
            -start, end - start, out=np.zeros_like(start), where=enter | leave
        )
        lo = np.where(enter, np.maximum(lo, crossing), lo)
        hi = np.where(leave, np.minimum(hi, crossing), hi)
    result[rows] = np.where(
        width_valid & rear_valid, np.maximum(hi - lo, 0) * (high[rows] - low[rows]), 0
    )
    return result


def _local_mean(values: np.ndarray, interval: float) -> np.ndarray:
    width = min(len(values), max(1, round(WOBBLE_WINDOW_S / interval)))
    return uniform_filter1d(values, size=width, axis=0, mode="nearest")


def _penetration(
    positions: np.ndarray, body_indices: np.ndarray, flag_indices: np.ndarray
):
    depth = np.zeros(len(positions))
    for index, pose in enumerate(positions):
        try:
            hull = ConvexHull(pose[body_indices])
        except QhullError:
            depth[index] = np.nan
            continue
        signed = pose[flag_indices] @ hull.equations[:, :3].T + hull.equations[:, 3]
        depth[index] = max(0.0, -float(np.min(np.max(signed, axis=1))))
    return depth


def motion_series(times: np.ndarray, positions: np.ndarray, model) -> dict[str, Any]:
    """Cell, per-flag and per-pair series on one common archive sampling grid."""
    interval = float(times[1] - times[0])
    body = positions[:, model.body_indices]
    centers = body.mean(axis=1)
    first = positions[:, model.body_layer_indices[0]].mean(axis=1)
    last = positions[:, model.body_layer_indices[-1]].mean(axis=1)
    axes = _unit(last - first)
    interval_axes = _unit(axes[1:] + axes[:-1])
    displacement = np.diff(centers, axis=0)
    rotation, rotvec, body_residual, angle = rigid_fit_sequence(body[:-1], body[1:])
    roll = np.where(
        angle < MAX_FIT_ROTATION_RAD,
        np.sum(rotvec * interval_axes, axis=-1) / (2 * np.pi),
        np.nan,
    )
    mean_body = _unit(_local_mean(axes, interval))
    orientation_residual = (
        axes - np.sum(axes * mean_body, axis=-1, keepdims=True) * mean_body
    )
    posture = np.rad2deg(np.arccos(np.clip(np.sum(axes * mean_body, axis=-1), -1, 1)))
    mean_path = _local_mean(centers, interval)
    path_axis = _unit(np.gradient(mean_path, interval, axis=0))
    residual = centers - mean_path
    lateral = (
        residual - np.sum(residual * path_axis, axis=-1, keepdims=True) * path_axis
    )
    mean_flag_axis = aligned_mean_helix_axis(
        np.stack(
            [
                _pca_direction(positions[:, ids[1:]])[0]
                for ids in model.flagella_indices
            ],
            axis=1,
        )
    )
    axis_angle = np.rad2deg(
        np.arccos(np.clip(np.abs(np.sum(axes * mean_flag_axis, axis=-1)), 0, 1))
    )
    aligned_after = (positions[1:] - centers[1:, None]) @ rotation + centers[:-1, None]
    lab_spins, relative_spins, distal_lab, distal_relative = [], [], [], []
    lab_residual, relative_residual = [], []
    for ids in model.flagella_indices:
        whole = ids[1:]
        distal = ids[-5:]
        spin, fit = axial_spin_sequence(positions[:-1, whole], positions[1:, whole])
        lab_spins.append(spin)
        lab_residual.append(fit)
        spin, fit = axial_spin_sequence(positions[:-1, whole], aligned_after[:, whole])
        relative_spins.append(spin)
        relative_residual.append(fit)
        distal_lab.append(
            axial_spin_sequence(positions[:-1, distal], positions[1:, distal])[0]
        )
        distal_relative.append(
            axial_spin_sequence(positions[:-1, distal], aligned_after[:, distal])[0]
        )
    pairs = list(combinations(range(len(model.flagella_indices)), 2))
    shared_lengths = (
        np.column_stack(
            [
                pair_shared_length(
                    positions,
                    model.body_indices,
                    -axes,
                    model.flagella_indices[i],
                    model.flagella_indices[j],
                )
                for i, j in pairs
            ]
        )
        if pairs
        else np.empty((len(times), 0))
    )
    return {
        "times_s": times,
        "forward_speed_um_s": np.sum(displacement * interval_axes, axis=1) / interval,
        "path_speed_um_s": np.linalg.norm(displacement, axis=1) / interval,
        "body_roll_rev": roll,
        "body_fit_um": body_residual,
        "posture_deg": posture,
        "posture_vector": orientation_residual,
        "lateral_um": np.linalg.norm(lateral, axis=-1),
        "lateral_vector_um": lateral,
        "body_flagella_angle_deg": axis_angle,
        "flag_lab_rev": np.column_stack(lab_spins),
        "flag_relative_rev": np.column_stack(relative_spins),
        "flag_lab_fit_um": np.column_stack(lab_residual),
        "flag_relative_fit_um": np.column_stack(relative_residual),
        "distal_lab_rev": np.column_stack(distal_lab),
        "distal_relative_rev": np.column_stack(distal_relative),
        "pair_ids": np.asarray(pairs, dtype=int).reshape(-1, 2),
        "pair_shared_um": shared_lengths,
        "penetration_um": _penetration(
            positions, model.body_indices, np.concatenate(model.flagella_indices)
        ),
    }


def _stats(values: np.ndarray) -> dict[str, float]:
    valid = values[np.isfinite(values)]
    if not len(valid):
        return {key: float("nan") for key in ("mean", "std", "rms", "p95", "max")}
    return {
        "mean": float(np.mean(valid)),
        "std": float(np.std(valid)),
        "rms": float(np.sqrt(np.mean(valid**2))),
        "p95": float(np.percentile(valid, 95)),
        "max": float(np.max(valid)),
    }


def _frequency(vector: np.ndarray, dt: float) -> float:
    """Report a spectral peak only when at least three cycles and a coherent peak exist."""
    if len(vector) < 8 or not np.isfinite(vector).all():
        return float("nan")
    centered = (vector - vector.mean(axis=0)) * np.hanning(len(vector))[:, None]
    power = np.sum(np.abs(np.fft.rfft(centered, axis=0)) ** 2, axis=1)
    frequencies = np.fft.rfftfreq(len(vector), dt)
    valid = frequencies * (len(vector) - 1) * dt >= 3
    if not np.any(valid) or not np.sum(power[1:]) > 0:
        return float("nan")
    peak = np.argmax(np.where(valid, power, -np.inf))
    if np.sum(power[max(1, peak - 1) : peak + 2]) / np.sum(power[1:]) < 0.2:
        return float("nan")
    return float(frequencies[peak])


def _spin_stats(spin: np.ndarray, dt: float) -> dict[str, float]:
    valid = np.isfinite(spin)
    duration = float(np.count_nonzero(valid) * dt)
    net = float(np.sum(spin[valid])) if duration else float("nan")
    return {
        "net_rev": net,
        "speed_rev_s": net / duration if duration else float("nan"),
        "valid_fraction": float(np.mean(valid)),
        "valid_s": duration,
    }


def _longest_shared(times: np.ndarray, values: np.ndarray) -> float:
    # Consecutive samples from the same pair, with strictly positive shared length.
    positive = np.isfinite(values) & (values > 1e-9)
    edges = np.flatnonzero(np.diff(np.r_[False, positive, False]))
    intervals = [times[end - 1] - times[start] for start, end in edges.reshape(-1, 2)]
    return float(max(intervals, default=0.0))


def read_internal_phase(
    path: Path, times: np.ndarray, nf: int, dt: float
) -> np.ndarray:
    import csv

    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    recorded_time = np.array([float(row["t_s"]) for row in rows])
    period = float(times[1] - times[0])
    ticks = np.rint(recorded_time / period).astype(int)
    if np.max(np.abs(recorded_time - ticks * period)) > dt + 1e-9:
        raise ValueError(f"Rotation diagnostics not aligned to archive: {path}")
    phase = np.full((len(times), nf), np.nan)
    for tick, row in zip(ticks, rows):
        if 0 <= tick < len(times):
            for i in range(nf):
                phase[tick, i] = (
                    float(row[f"flag{i}_phase_rad"]) / (2 * np.pi)
                    if row[f"flag{i}_valid"] == "1"
                    else np.nan
                )
    return np.diff(phase, axis=0)


def sampling_adjusted_lab_spin(
    lab: np.ndarray, relative: np.ndarray, internal_relative: np.ndarray
) -> np.ndarray:
    """Sensitivity estimate using the recorded relative-spin sampling difference.

    This is not an internal-step lab-frame measurement; a difference due to
    frame rotation and deformation may remain. Missing increments propagate.
    """
    return lab + (internal_relative - relative)


def window_summaries(
    series: dict[str, Any],
    *,
    condition: dict[str, Any],
    duration: float,
    axis_length_um: float,
    internal: np.ndarray,
):
    times = series["times_s"]
    dt = float(times[1] - times[0])
    windows = [("all", 0.0, duration)]
    if duration >= 2.0 - 1e-8:
        windows += [("main", 0.5, duration)] + [
            (f"segment_{i + 1}", i * 0.5, (i + 1) * 0.5) for i in range(4)
        ]
    cell_rows, flag_rows, pair_rows = [], [], []
    for name, start, stop in windows:
        frame = (times >= start - 1e-9) & (times <= stop + 1e-9)
        step = frame[:-1] & frame[1:]
        key = dict(condition, window=name, start_s=start, end_s=stop)
        cell = dict(key)
        for feature in ("forward_speed_um_s", "path_speed_um_s"):
            cell[feature] = _stats(series[feature][step])["mean"]
        for feature in (
            "posture_deg",
            "lateral_um",
            "body_flagella_angle_deg",
            "penetration_um",
        ):
            cell.update(
                {
                    f"{feature}_{suffix}": value
                    for suffix, value in _stats(series[feature][frame]).items()
                }
            )
        cell["axis_angle_valid_fraction"] = float(
            np.mean(np.isfinite(series["body_flagella_angle_deg"][frame]))
        )
        cell["body_flagella_angle_initial_deg"] = float(
            series["body_flagella_angle_deg"][0]
        )
        cell["body_flagella_angle_mean_minus_initial_deg"] = (
            cell["body_flagella_angle_deg_mean"]
            - cell["body_flagella_angle_initial_deg"]
        )
        depth = series["penetration_um"][frame]
        cell["penetration_valid_fraction"] = float(np.mean(np.isfinite(depth)))
        cell["penetration_frame_fraction"] = (
            float(np.mean(depth[np.isfinite(depth)] > 1e-9))
            if np.isfinite(depth).any()
            else float("nan")
        )
        cell["posture_frequency_hz"] = _frequency(series["posture_vector"][frame], dt)
        cell["lateral_frequency_hz"] = _frequency(
            series["lateral_vector_um"][frame], dt
        )
        cell["forward_time_fraction"] = float(
            np.mean(series["forward_speed_um_s"][step] > 0)
        )
        cell.update(
            {
                f"body_roll_{k}": val
                for k, val in _spin_stats(series["body_roll_rev"][step], dt).items()
            }
        )
        cell["body_fit_rms_p95_um"] = _stats(series["body_fit_um"][step])["p95"]
        flags_this_window = []
        for i in range(series["flag_lab_rev"].shape[1]):
            row = dict(key, flag_id=i)
            for feature in (
                "flag_lab_rev",
                "flag_relative_rev",
                "distal_lab_rev",
                "distal_relative_rev",
            ):
                row.update(
                    {
                        f"{feature.removesuffix('_rev')}_{k}": v
                        for k, v in _spin_stats(series[feature][step, i], dt).items()
                    }
                )
            for feature in ("flag_lab_fit_um", "flag_relative_fit_um"):
                row[feature + "_p95"] = _stats(series[feature][step, i])["p95"]
            observed = series["flag_relative_rev"][step, i]
            reference = internal[step, i]
            adjusted = sampling_adjusted_lab_spin(
                series["flag_lab_rev"][step, i], observed, reference
            )
            row.update(
                {
                    f"flag_lab_sampling_adjusted_{k}": v
                    for k, v in _spin_stats(adjusted, dt).items()
                }
            )
            common = np.isfinite(observed) & np.isfinite(reference)
            row["internal_common_valid_fraction"] = float(np.mean(common))
            # The recorder's cumulative phase stays invalid after its first invalid fit.
            unavailable = np.flatnonzero(~np.isfinite(internal[:, i]))
            row["internal_relative_first_unavailable_end_s"] = (
                float(times[unavailable[0] + 1]) if len(unavailable) else float("nan")
            )
            row["archive_relative_on_common_speed_rev_s"] = _spin_stats(
                np.where(common, observed, np.nan), dt
            )["speed_rev_s"]
            row["internal_relative_on_common_speed_rev_s"] = _spin_stats(
                np.where(common, reference, np.nan), dt
            )["speed_rev_s"]
            row.update(
                {
                    f"internal_relative_{k}": v
                    for k, v in _spin_stats(reference, dt).items()
                }
            )
            row["relative_reference_delta_rev"] = (
                float(np.sum(observed[common] - reference[common]))
                if np.any(common)
                else float("nan")
            )
            row["reference_common_net_rev"] = (
                float(np.sum(reference[common])) if np.any(common) else float("nan")
            )
            row["relative_reference_fractional_error"] = (
                row["relative_reference_delta_rev"]
                / abs(row["reference_common_net_rev"])
                if abs(row["reference_common_net_rev"]) > 1e-12
                else float("nan")
            )
            flag_rows.append(row)
            flags_this_window.append(row)
        for prefix in (
            "flag_lab",
            "flag_lab_sampling_adjusted",
            "flag_relative",
            "distal_lab",
            "distal_relative",
        ):
            cell[prefix + "_mean_speed_rev_s"] = _stats(
                np.array([row[prefix + "_speed_rev_s"] for row in flags_this_window])
            )["mean"]
            cell[prefix + "_mean_valid_fraction"] = _stats(
                np.array([row[prefix + "_valid_fraction"] for row in flags_this_window])
            )["mean"]
        cell["internal_relative_mean_speed_rev_s"] = _stats(
            np.array(
                [row["internal_relative_speed_rev_s"] for row in flags_this_window]
            )
        )["mean"]
        internal_coverage = np.array(
            [row["internal_common_valid_fraction"] for row in flags_this_window]
        )
        cell["internal_common_valid_fraction_mean"] = float(np.mean(internal_coverage))
        cell["internal_common_valid_fraction_min"] = float(np.min(internal_coverage))
        cell["internal_common_flags_with_data"] = int(
            np.count_nonzero(internal_coverage)
        )
        cell["internal_common_flags_full_window"] = int(
            np.count_nonzero(internal_coverage == 1.0)
        )
        cell["archive_relative_on_common_mean_speed_rev_s"] = _stats(
            np.array(
                [
                    row["archive_relative_on_common_speed_rev_s"]
                    for row in flags_this_window
                ]
            )
        )["mean"]
        cell["internal_relative_on_common_mean_speed_rev_s"] = _stats(
            np.array(
                [
                    row["internal_relative_on_common_speed_rev_s"]
                    for row in flags_this_window
                ]
            )
        )["mean"]
        cell["archive_relative_max_abs_fractional_error"] = _stats(
            np.abs(
                np.array(
                    [
                        row["relative_reference_fractional_error"]
                        for row in flags_this_window
                    ]
                )
            )
        )["max"]
        pairs_this_window = []
        for i, pair in enumerate(series["pair_ids"]):
            values = series["pair_shared_um"][frame, i]
            stats = _stats(values)
            row = dict(
                key,
                flag_a=int(pair[0]),
                flag_b=int(pair[1]),
                shared_length_mean_um=stats["mean"],
                shared_length_p95_um=stats["p95"],
                shared_length_max_um=stats["max"],
                shared_length_mean_fraction=stats["mean"] / axis_length_um,
                longest_shared_s=_longest_shared(times[frame], values)
                if np.isfinite(values).any()
                else float("nan"),
                valid_fraction=float(np.mean(np.isfinite(values))),
            )
            pair_rows.append(row)
            pairs_this_window.append(row)
        cell["mean_pair_shared_length_um"] = _stats(
            np.array([row["shared_length_mean_um"] for row in pairs_this_window])
        )["mean"]
        cell["mean_pair_shared_fraction"] = _stats(
            np.array([row["shared_length_mean_fraction"] for row in pairs_this_window])
        )["mean"]
        cell["longest_pair_shared_s"] = _stats(
            np.array([row["longest_shared_s"] for row in pairs_this_window])
        )["max"]
        cell_rows.append(cell)
    return cell_rows, flag_rows, pair_rows
