"""Compare Nord et al. Fig. 5 with archived 4 µs Issue #275 hook poses."""

import argparse
import ast
import csv
import hashlib
import json
import re
import subprocess
import zipfile
from collections import Counter
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import yaml
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

from sim_swim.analysis.flagella_count_behavior import normalize_base_overrides
from sim_swim.sim.params import SimulationConfig

SOURCE_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-022-30295-7/"
    "MediaObjects/41467_2022_30295_MOESM4_ESM.zip"
)
SOURCE_SHA = "fe2c86c5dbf8afbaeee27570a4d3c5dd17891a2a2e6735929d4cee74018ff3fa"
NORD_HOOK_M = 60e-9
PN_NM = 1e-21
MULTIPLIERS = (1, 2, 4, 8, 12)
TARGETS = (25, 50, 100, 200, 300)
GEOMETRIES = ("nonhex", "hex")
MODEL_STYLES = {"nonhex": ("#9a4131", "^", "-"), "hex": ("#254d85", "v", "--")}
LOAD_STYLES = {250: ("#1e796e", "o"), 500: ("#a76411", "s"), 1000: ("#735299", "P")}
SENSITIVITY_LENGTHS_NM = (60, 250, 830)
RESPONSE_PLOTS = (
    (
        "Bending angular stiffness",
        "Stiffness (pN·nm/rad)",
        "K_pNnm_per_rad",
        "positive_K_pNnm_per_rad",
    ),
    (
        "Torque / angular stiffness",
        "Torque / angular stiffness (rad)",
        "ratio",
        "active_positive_ratio",
    ),
)
TORQUE_LABEL = "Torque (pN·nm per motor)"
LENGTH_LABELS = {
    "attach_to_first": "Attachment bond length",
    "two_bond_path": "Two-bond path length",
}
FLAG_COLORS = ("#136582", "#a74b2c", "#6b478b")
OUTPUTS = (
    "experiment_windows.csv",
    "experiment_by_load.csv",
    "experiment_near_drive.csv",
    "condition_verdicts.csv",
    "flagellum_response.csv",
    "hook_length_summary.csv",
    "comparison.png",
    "hook_length_sensitivity.png",
    "hook_reference_torque_sensitivity.png",
    "hook_law_and_angles.png",
    "hook_length_timeseries.png",
    "run.log",
)


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def write_rows(path, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def quantiles(prefix, values):
    quantile_values = (
        np.quantile(values, [0, 0.05, 0.50, 0.95, 1]) if len(values) else [None] * 5
    )
    return dict(
        zip(
            (f"{prefix}_{q}" for q in ("min", "p05", "p50", "p95", "max")),
            quantile_values,
        )
    )


def read_source(source_zip, member):
    # The publisher concatenates Python dict representations without commas.
    raw = source_zip.read(member).decode()
    arrays_as_lists = raw.replace("array(", "").replace("])", "]")
    comma_separated = re.sub(r"}\s*{", "},{", arrays_as_lists)
    return ast.literal_eval(f"[{comma_separated}]")


def experiment_data(zip_path):
    if digest(zip_path) != SOURCE_SHA:
        raise ValueError("Nord source ZIP SHA-256 does not match the recorded version")
    with zipfile.ZipFile(zip_path) as source_zip:
        motors = read_source(source_zip, "fig5b.txt")
        angles = read_source(source_zip, "fig5c.txt")[0]
    np.testing.assert_allclose(
        np.concatenate([motor["torque"] for motor in motors]),
        angles["torque"],
        atol=5.1e-6,
        rtol=0,
    )
    np.testing.assert_array_equal(
        np.concatenate([motor["EI"] for motor in motors]), angles["EI"]
    )
    rows = []
    cursor = 0
    for motor_id, motor in enumerate(motors, start=1):
        for window, (torque, ei) in enumerate(
            zip(motor["torque"], motor["EI"], strict=True), start=1
        ):
            if not np.isfinite([torque, ei]).all() or torque <= 0 or ei <= 0:
                raise ValueError(
                    f"Invalid source pair in motor {motor_id} window {window}"
                )
            rows.append(
                {
                    "motor_id": motor_id,
                    "window_index": window,
                    "bead_radius_nm": motor["bead"] // 2,
                    "torque_pNnm": torque,
                    "EI_Nm2": ei,
                    "bead_angle_proxy_deg": float(np.rad2deg(angles["theta"][cursor])),
                    "K_pNnm_per_rad": ei / NORD_HOOK_M / PN_NM,
                    "ratio": torque * PN_NM * NORD_HOOK_M / ei,
                }
            )
            cursor += 1
    return rows


def experiment_summary(rows):
    motors = sorted({row["motor_id"] for row in rows})
    by_motor = [[row for row in rows if row["motor_id"] == motor] for motor in motors]
    stats = {"windows": len(rows), "motors": len(motors)}
    for field in (
        "torque_pNnm",
        "EI_Nm2",
        "bead_angle_proxy_deg",
        "K_pNnm_per_rad",
        "ratio",
    ):
        stats.update(quantiles(field, [row[field] for row in rows]))
        stats.update(
            quantiles(
                f"motor_{field}",
                [np.median([row[field] for row in group]) for group in by_motor],
            )
        )
    return stats


def repo_path(path, archive_root):
    # #275 manifests contain the absolute paths of the machine that assembled them.
    parts = Path(path).parts
    return archive_root.joinpath(*parts[parts.index("outputs") :])


def hook_angles(poses, triplets):
    points = poses[:, triplets]
    toward_body = points[:, :, 0] - points[:, :, 1]
    toward_distal = points[:, :, 2] - points[:, :, 1]
    dot = np.sum(toward_body * toward_distal, axis=-1)
    norm = np.linalg.norm(toward_body, axis=-1) * np.linalg.norm(toward_distal, axis=-1)
    if not np.isfinite(norm).all() or np.any(norm <= 0):
        raise ValueError("Nonfinite or degenerate saved hook triplet")
    return np.arccos(np.clip(dot / norm, -1, 1))


def hook_response(theta, coefficient):
    # M_theta = -dU/dtheta for U = k_b cos(theta)^2 / 2 on the active side.
    active = theta <= np.pi / 2
    moment = np.where(active, coefficient * np.cos(theta) * np.sin(theta), 0.0)
    stiffness = np.where(active, -coefficient * np.cos(2 * theta), 0.0)
    return active, moment, stiffness


def response_summary(theta, coefficient, torque):
    active, moment, stiffness = hook_response(theta, coefficient)
    positive = active & (stiffness > 0) & (theta > np.pi / 4)
    return {
        "poses": theta.size,
        "active_fraction": np.mean(active),
        "inactive_fraction": np.mean(~active),
        "active_nonpositive_fraction": np.mean(active & ~positive),
        "within_1deg_of_boundary_fraction": np.mean(
            np.abs(np.rad2deg(theta) - 90) <= 1
        ),
        **quantiles("theta_deg", np.rad2deg(theta)),
        **quantiles("moment_pNnm", moment),
        **quantiles("K_pNnm_per_rad", stiffness),
        **quantiles("positive_K_pNnm_per_rad", stiffness[positive]),
        **quantiles("active_positive_ratio", torque / stiffness[positive]),
    }


def hook_lengths(poses, triplets):
    points = poses[:, triplets] * 1000  # archive coordinates are in µm
    first_bond = np.linalg.norm(points[:, :, 1] - points[:, :, 0], axis=-1)
    second_bond = np.linalg.norm(points[:, :, 2] - points[:, :, 1], axis=-1)
    return {"attach_to_first": first_bond, "two_bond_path": first_bond + second_bond}


def summarize_hook_lengths(lengths, key, references, start):
    rows = []
    for quantity, series in lengths.items():
        window = series[start]
        for flag_id, values in [("all", window), *enumerate(window.T)]:
            percentiles = np.quantile(values, [0, 0.05, 0.25, 0.50, 0.75, 0.95, 1])
            rows.append(
                {
                    **key,
                    "quantity": quantity,
                    "flag_id": flag_id,
                    "reference_nm": references[quantity],
                    "poses": values.size,
                    "mean_nm": values.mean(),
                    **dict(
                        zip(
                            (
                                "min_nm",
                                "p05_nm",
                                "p25_nm",
                                "p50_nm",
                                "p75_nm",
                                "p95_nm",
                                "max_nm",
                            ),
                            percentiles,
                            strict=True,
                        )
                    ),
                }
            )
    return rows


def archived_condition(row, archive_root, config_repo):
    archive = repo_path(row["state_archive_path"], archive_root)
    summary_path = repo_path(row["run_summary_path"], archive_root)
    campaign_path = archive.parents[2] / "run_manifest.json"
    geometry_path = archive.with_name("initial_geometry_summary.json")
    job_path = archive.parents[3] / "job_manifest.json"
    files = {
        "archive": archive,
        "run_summary": summary_path,
        "geometry": geometry_path,
        "campaign": campaign_path,
        "job": job_path,
    }
    provenance = {
        name: {"path": str(path.relative_to(archive_root)), "sha256": digest(path)}
        for name, path in files.items()
    }
    if provenance["archive"]["sha256"] != row["state_archive_sha256"]:
        raise ValueError(f"SHA-256 mismatch for {archive}")
    campaign = json.loads(campaign_path.read_text())
    job = json.loads(job_path.read_text())
    commit = row["source_commit"]
    if job["provenance"]["git"]["commit"] != commit:
        raise ValueError(f"Fixed commit mismatch for {archive}")
    condition = row["condition"]
    record = next(
        item for item in campaign["conditions"] if item["condition_id"] == condition
    )
    base = campaign["base_config"]
    base_bytes = subprocess.check_output(
        ["git", "-C", str(config_repo), "show", f"{commit}:{base}"]
    )
    cfg = SimulationConfig.from_dict(yaml.safe_load(base_bytes)).with_overrides(
        normalize_base_overrides(record["config_overrides"])
    )
    provenance["fixed_config"] = {
        "commit": commit,
        "base_path": base,
        "base_sha256": hashlib.sha256(base_bytes).hexdigest(),
        "overrides": record["config_overrides"],
    }
    source_time = record["time"]
    coefficient_nm = cfg.hook.kb_over_T * cfg.torque_for_forces_Nm
    np.testing.assert_allclose(
        [
            cfg.motor_torque_Nm,
            cfg.reference_torque_Nm,
            cfg.torque_for_forces_Nm,
            coefficient_nm,
        ],
        [
            source_time["motor_torque_Nm"],
            source_time["reference_torque_Nm"],
            source_time["torque_for_forces_Nm"],
            source_time["material_coefficients"]["hook_bend_k_Nm"],
        ],
        rtol=1e-12,
        atol=0,
    )
    dt = int(row["dt_us"])
    multiplier = int(row["torque_multiplier"])
    np.testing.assert_allclose(
        [source_time["dt_internal_s"], cfg.motor_torque_Nm / cfg.reference_torque_Nm],
        [dt * 1e-6, multiplier],
        rtol=1e-12,
        atol=0,
    )
    if (
        not cfg.hook.enabled
        or cfg.hook.threshold_deg != 90
        or cfg.motor.local_hook_scale != 1
    ):
        raise ValueError(f"Unsupported hook force law configuration for {condition}")
    geometry = json.loads(geometry_path.read_text())
    counts = geometry["geometry"]["flagellum_beads"]
    starts = np.cumsum([geometry["geometry"]["body_beads"], *counts[:-1]])
    attachments = sorted(
        geometry["geometry"]["attachment_topology"], key=lambda item: item["flag_id"]
    )
    if attachments != sorted(
        record["geometry_preflight"]["attachments"], key=lambda item: item["flag_id"]
    ):
        raise ValueError(
            f"Archive geometry differs from condition preflight for {condition}"
        )
    triplets = np.column_stack(
        ([item["body_bead_index"] for item in attachments], starts, starts + 1)
    )
    with np.load(archive, allow_pickle=False) as values:
        if (
            values["archive_format"].item()
            != "sim_swim.flagella_count_behavior_state_archive"
        ):
            raise ValueError(f"Unsupported archive format for {condition}")
        times = values["t"]
        poses = values["bead_positions_um"]
    if (
        len(times) != len(poses)
        or poses.shape[1] != geometry["geometry"]["total_beads"]
    ):
        raise ValueError(f"Archive dimensions do not match geometry for {condition}")
    if np.any(np.diff(times) <= 0) or not np.isclose(times[-1], 2.0, atol=1e-7, rtol=0):
        raise ValueError(f"Nonmonotonic or incomplete saved trajectory for {condition}")
    theta = hook_angles(poses, triplets)
    np.testing.assert_allclose(
        np.rad2deg(theta[0]),
        [
            item["initial_hook_angle_deg"]
            for item in sorted(
                geometry["per_flagellum"], key=lambda item: item["flag_id"]
            )
        ],
        atol=1e-6,
        rtol=0,
    )
    start = times >= 0.5 - 1e-9
    late = times >= 1.0 - 1e-9
    key = {
        "dt_us": dt,
        "multiplier": multiplier,
        "geometry": row["geometry"],
        "condition": condition,
    }
    hook_reference_nm = cfg.hook.length_over_b * cfg.b_m * 1e9
    flag_bond_reference_nm = cfg.flagella.bond_L_over_b * cfg.b_m * 1e9
    initial_points_nm = poses[0, triplets] * 1000
    np.testing.assert_allclose(
        np.linalg.norm(np.diff(initial_points_nm, axis=1), axis=-1),
        np.tile([hook_reference_nm, flag_bond_reference_nm], (len(triplets), 1)),
        rtol=0,
        atol=1e-9,
    )
    length_series = hook_lengths(poses, triplets)
    references = {
        "attach_to_first": hook_reference_nm,
        "two_bond_path": hook_reference_nm + flag_bond_reference_nm,
    }
    lengths = summarize_hook_lengths(length_series, key, references, start)
    torque = cfg.motor_torque_Nm / PN_NM
    coefficient = coefficient_nm / PN_NM
    flags = [
        {
            **key,
            "flag_id": i,
            "triplet_indices": "/".join(map(str, triplets[i])),
            **response_summary(theta[start, i], coefficient, torque),
            "late_active_fraction": np.mean(theta[late, i] <= np.pi / 2),
        }
        for i in range(theta.shape[1])
    ]
    qc = json.loads(summary_path.read_text())
    metrics = qc["all_step_metrics"]
    saved_torque = metrics["motor_torque_Nm"]
    np.testing.assert_allclose(
        [saved_torque["min"], saved_torque["max"]],
        cfg.motor_torque_Nm,
        rtol=1e-12,
        atol=0,
    )
    np.testing.assert_allclose(
        metrics["motor_torque_balance_residual_ratio"]["max"],
        float(row["max_motor_torque_balance_residual_ratio"]),
        rtol=1e-12,
        atol=0,
    )
    result = {
        **key,
        "torque_pNnm": torque,
        "max_drive_axial_error_ratio": metrics["motor_drive_axial_error_ratio_max"][
            "max"
        ],
        "max_drive_transverse_ratio": metrics["motor_drive_transverse_ratio_max"][
            "max"
        ],
        "reference_pNnm": cfg.reference_torque_Nm / PN_NM,
        "hook_length_um": cfg.hook.length_over_b * cfg.b_m * 1e6,
        "kb_pNnm": coefficient,
        "coefficient_ratio": torque / coefficient,
        **response_summary(theta[start], coefficient, torque),
        "shape_qc": row["shape_qc"],
        "common_qc": row["common_qc"],
        "body_fail_step_fraction": int(row["body_shape_fail_steps"])
        / int(row["accepted_steps"]),
        "max_motor_residual_ratio": float(
            row["max_motor_torque_balance_residual_ratio"]
        ),
        "shared_distal_cycle_pairs": row["pairs_each_distal_turn_at_1p25um_after_0p5s"],
        "verdict": "未判定",
        "reason": "全hookの曲げ応答・ビーズ負荷への対応が未確立",
        "source_commit": commit,
        "archive_sha256": provenance["archive"]["sha256"],
    }
    if qc["execution"]["status"] != "completed" or qc["execution"]["row_count"] != int(
        row["accepted_steps"]
    ):
        raise ValueError(
            f"Archive condition compact QC step count mismatch for {condition}"
        )
    return result, flags, lengths, (times, length_series), provenance


def plot_hook_length_series(traces, summaries, output):
    figure = plt.figure(figsize=(15.5, 9.5), layout="constrained")
    grid = figure.add_gridspec(6, 4, height_ratios=[0.42, 1, 1, 1, 1, 1])
    figure.suptitle(
        "Hook-region length over time · 4 µs archived simulations\n"
        "Values above each panel are individual means over 0.5–2 s (nm)",
        fontsize=15,
    )
    figure.supxlabel("Time (s)")
    by_flag = {
        (row["condition"], row["quantity"], row["flag_id"]): row
        for row in summaries
        if row["flag_id"] != "all"
    }
    shared_time = None
    for block, (quantity, title) in enumerate(LENGTH_LABELS.items()):
        column = 2 * block
        header = figure.add_subplot(grid[0, column : column + 2])
        header.set_axis_off()
        header.text(
            0.5, 0.83, f"{title} (nm)", ha="center", fontsize=12, weight="medium"
        )
        for j, geometry in enumerate(GEOMETRIES):
            header.text(0.25 + 0.5 * j, 0.15, geometry, ha="center", fontsize=10)
        for i, torque in enumerate(TARGETS):
            shared_length = None
            for j, geometry in enumerate(GEOMETRIES):
                ax = figure.add_subplot(
                    grid[i + 1, column + j], sharex=shared_time, sharey=shared_length
                )
                if j == 0:
                    shared_length = ax
                if shared_time is None:
                    shared_time = ax
                ax.tick_params(labelbottom=i == len(TARGETS) - 1, labelleft=j == 0)
                if block == 0 and j == 0:
                    ax.set_ylabel(f"{torque} pN·nm", fontsize=9, weight="medium")
                condition, times, series = traces[torque, geometry]
                ax.axvline(0.5, lw=0.75, color="0.5", ls=":", zorder=1)
                reference = by_flag[condition, quantity, 0]["reference_nm"]
                ax.axhline(reference, lw=0.8, color="0.27", ls="--", zorder=1)
                for flag_id, (values, color) in enumerate(
                    zip(series[quantity].T, FLAG_COLORS, strict=True)
                ):
                    mean = by_flag[condition, quantity, flag_id]["mean_nm"]
                    ax.plot(
                        times,
                        values,
                        color=color,
                        lw=0.57,
                        alpha=0.85,
                        label=f"F{flag_id}  {mean:.1f}",
                    )
                ax.legend(
                    loc="lower left",
                    bbox_to_anchor=(0.01, 1.015, 0.98, 0),
                    mode="expand",
                    borderaxespad=0,
                    ncols=3,
                    fontsize=8,
                    frameon=False,
                    handlelength=1.5,
                    columnspacing=0.65,
                )
                ax.yaxis.set_major_locator(MaxNLocator(4))
                ax.grid(axis="y", alpha=0.16)
                ax.set_axisbelow(True)
    shared_time.set_xlim(-0.015, 2.015)
    shared_time.set_xticks([0, 0.5, 1, 1.5, 2])
    figure.savefig(output / "hook_length_timeseries.png", dpi=160)
    plt.close(figure)


def plot_torque_distributions(ax, experimental, model):
    # Common bins of 0.1 decade and a common width scale across bead loads.
    log_torques = np.log10([row["torque_pNnm"] for row in experimental])
    low_bin = int(np.floor(log_torques.min() * 10))
    high_bin = int(np.ceil(log_torques.max() * 10))
    edges = 10 ** (np.arange(low_bin, high_bin + 1) / 10)
    loads = []
    for radius in LOAD_STYLES:
        rows = [row for row in experimental if row["bead_radius_nm"] == radius]
        windows_by_motor = Counter(row["motor_id"] for row in rows)
        n_motors = len(windows_by_motor)
        weights = [1 / (n_motors * windows_by_motor[row["motor_id"]]) for row in rows]
        mass, _ = np.histogram(
            [row["torque_pNnm"] for row in rows], bins=edges, weights=weights
        )
        loads.append((radius, n_motors, mass))

    max_mass = max(mass.max() for _, _, mass in loads)
    for x, (radius, _, mass) in enumerate(loads):
        widths = 0.72 * mass / max_mass
        ax.barh(
            edges[:-1],
            widths,
            height=np.diff(edges),
            left=x - widths / 2,
            align="edge",
            color=LOAD_STYLES[radius][0],
            alpha=0.8,
            linewidth=0,
        )
    targets = sorted({round(row["torque_pNnm"]) for row in model})
    for torque in targets:
        ax.hlines(torque, -0.48, 2.43, color="0.25", lw=0.95, ls="--", zorder=3)
        ax.text(2.47, torque, f"{torque:g}", va="center", fontsize=9, color="0.23")
    ax.set(
        xlabel="Bead radius (nm)",
        ylabel="Torque (pN·nm per motor)",
        xlim=(-0.54, 2.8),
        ylim=(edges[0] / 1.13, edges[-1] * 1.20),
        yscale="log",
    )
    ax.set_title("A  Measured torque distributions", loc="left")
    ax.set_xticks(
        range(len(loads)),
        [f"{radius}\nn={n_motors} motors" for radius, n_motors, _ in loads],
    )
    ax.text(
        0.04,
        0.975,
        "Dashed lines: model drive torque",
        transform=ax.transAxes,
        fontsize=9,
        va="top",
        color="0.23",
    )
    ax.grid(axis="y", alpha=0.20)
    ax.set_axisbelow(True)


def plot_model_response(ax, model, model_field, *, alpha=1.0):
    for geometry, (color, marker, linestyle) in MODEL_STYLES.items():
        rows = sorted(
            (row for row in model if row["geometry"] == geometry),
            key=lambda row: row["torque_pNnm"],
        )
        midpoint = np.array([row[f"{model_field}_p50"] for row in rows])
        low = np.array([row[f"{model_field}_p05"] for row in rows])
        high = np.array([row[f"{model_field}_p95"] for row in rows])
        ax.errorbar(
            [row["torque_pNnm"] for row in rows],
            midpoint,
            yerr=[midpoint - low, high - midpoint],
            color=color,
            fmt=marker,
            ls=linestyle,
            lw=1.4,
            mfc="none",
            ms=6.5,
            capsize=2,
            alpha=alpha,
            zorder=4,
        )


def plot_measured_response(ax, experimental, field, scale=1):
    for radius, (color, marker) in LOAD_STYLES.items():
        rows = [row for row in experimental if row["bead_radius_nm"] == radius]
        ax.scatter(
            [row["torque_pNnm"] for row in rows],
            [row[field] * scale for row in rows],
            color=color,
            marker=marker,
            alpha=0.28,
            s=10,
            linewidths=0,
        )


def response_legend_handles():
    legend = [
        Line2D(
            [],
            [],
            marker=marker,
            ls=linestyle,
            color=color,
            mfc="none",
            label=f"Model {geometry}",
        )
        for geometry, (color, marker, linestyle) in MODEL_STYLES.items()
    ]
    legend.extend(
        Line2D(
            [],
            [],
            marker=marker,
            ls="none",
            color=color,
            label=f"Bead radius {radius} nm",
        )
        for radius, (color, marker) in LOAD_STYLES.items()
    )
    return legend


def plot_comparison(experimental, model, output):
    figure = plt.figure(figsize=(12.6, 7.8), layout="constrained")
    grid = figure.add_gridspec(3, 2, height_ratios=(0.25, 1, 1))
    header = figure.add_subplot(grid[0, :])
    header.set_axis_off()
    header.text(
        0.5,
        0.84,
        "4 µs simulation and bead-assay data",
        ha="center",
        va="center",
        fontsize=16,
    )
    distribution = figure.add_subplot(grid[1:, 0])
    stiffness = figure.add_subplot(grid[1, 1])
    ratio = figure.add_subplot(grid[2, 1], sharex=stiffness)
    plot_torque_distributions(distribution, experimental, model)

    for letter, ax, (title, ylabel, exp_field, model_field) in zip(
        ("B", "C"), (stiffness, ratio), RESPONSE_PLOTS, strict=True
    ):
        ax.set_title(f"{letter}  {title}", loc="left")
        ax.set(xscale="log", yscale="log", xlabel=TORQUE_LABEL, ylabel=ylabel)
        ax.grid(alpha=0.22)
        ax.set_axisbelow(True)
        plot_measured_response(ax, experimental, exp_field)
        plot_model_response(ax, model, model_field)
        ax.minorticks_off()
    torque_ticks = [1, 3, 10, 30, 100, 300, 1000, 3000]
    ratio.set_xticks(torque_ticks, [f"{tick:,}" for tick in torque_ticks])
    ratio.set_xlim(1, 3500)
    stiffness_ticks = [500, 1000, 3000, 10000, 30000, 100000]
    stiffness.set_yticks(stiffness_ticks, [f"{tick:,}" for tick in stiffness_ticks])
    stiffness.set_ylim(350, 120000)
    ratio_ticks = [0.0005, 0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1]
    ratio.set_yticks(ratio_ticks, [f"{tick:g}" for tick in ratio_ticks])
    ratio.set_ylim(0.0004, 1.2)

    header.legend(
        handles=response_legend_handles(),
        loc="center",
        bbox_to_anchor=(0.5, 0.23),
        ncols=5,
        frameon=False,
        fontsize=9,
    )
    figure.savefig(output / "comparison.png", dpi=160)
    plt.close(figure)


def rescale_hook_response_to_drive(model):
    scaled = []
    for row in model:
        factor = abs(row["torque_pNnm"]) / row["reference_pNnm"]
        response = row.copy()
        for quantile in ("p05", "p50", "p95"):
            stiffness = f"positive_K_pNnm_per_rad_{quantile}"
            ratio = f"active_positive_ratio_{quantile}"
            response[stiffness] *= factor
            response[ratio] /= factor
        scaled.append(response)
    return scaled


def plot_hook_length_sensitivity(
    experimental, model, output, *, match_reference_to_drive=False
):
    title = "Hook-length sensitivity · published EI held fixed"
    filename = "hook_length_sensitivity.png"
    legend = response_legend_handles()
    drive_scaled = None
    if match_reference_to_drive:
        title = "Hook reference set to drive torque · fixed saved poses"
        filename = "hook_reference_torque_sensitivity.png"
        drive_scaled = rescale_hook_response_to_drive(model)
        legend.append(
            Line2D([], [], color="0.70", label="Fixed 25 pN·nm reference (faint)")
        )
    figure = plt.figure(figsize=(13.4, 7.3), layout="constrained")
    grid = figure.add_gridspec(3, 3, height_ratios=(0.29, 1, 1))
    header = figure.add_subplot(grid[0, :])
    header.set_axis_off()
    header.text(
        0.5,
        0.82,
        title,
        ha="center",
        va="center",
        fontsize=15,
    )
    header.legend(
        handles=legend,
        loc="center",
        bbox_to_anchor=(0.5, 0.25),
        ncols=len(legend),
        frameon=False,
        fontsize=9,
    )
    figure.supxlabel(TORQUE_LABEL)
    first_axis = None
    reference_nm = NORD_HOOK_M * 1e9
    for i, (_, ylabel, exp_field, model_field) in enumerate(RESPONSE_PLOTS):
        row_axis = None
        for j, length in enumerate(SENSITIVITY_LENGTHS_NM):
            ax = figure.add_subplot(grid[i + 1, j], sharex=first_axis, sharey=row_axis)
            if first_axis is None:
                first_axis = ax
            if j == 0:
                row_axis = ax
                ax.set_ylabel(f"{'AB'[i]}  {ylabel}")
            if i == 0:
                ax.set_title(f"Hook reference length {length} nm")
            ax.tick_params(labelbottom=i == 1, labelleft=j == 0)
            ax.set(xscale="log", yscale="log")
            ax.minorticks_off()
            ax.grid(alpha=0.22)
            ax.set_axisbelow(True)
            scale = (
                length / reference_nm if exp_field == "ratio" else reference_nm / length
            )
            plot_measured_response(ax, experimental, exp_field, scale)
            if drive_scaled is None:
                plot_model_response(ax, model, model_field)
            else:
                plot_model_response(ax, model, model_field, alpha=0.32)
                plot_model_response(ax, drive_scaled, model_field)
        if i == 0:
            ticks = [50, 100, 300, 1000, 3000, 10000, 30000, 100000]
            row_axis.set_yticks(ticks, [f"{tick:,}" for tick in ticks])
            row_axis.set_ylim(34, 120000)
        else:
            ticks = [0.0005, 0.001, 0.01, 0.1, 1, 10]
            row_axis.set_yticks(ticks, [f"{tick:g}" for tick in ticks])
            row_axis.set_ylim(0.0004, 13)
    torque_ticks = [1, 10, 100, 300, 1000, 3000]
    first_axis.set_xticks(torque_ticks, [f"{tick:,}" for tick in torque_ticks])
    first_axis.set_xlim(1, 3500)
    figure.savefig(output / filename, dpi=160)
    plt.close(figure)


def plot_hook_response(flags, lengths, model, output):
    figure = plt.figure(figsize=(15.2, 5.1), layout="constrained")
    grid = figure.add_gridspec(1, 4, width_ratios=(1.45, 1.05, 1, 1))
    law = figure.add_subplot(grid[0, 0])
    observed = figure.add_subplot(grid[0, 1])
    distributions = {
        quantity: figure.add_subplot(grid[0, column], sharey=observed)
        for column, quantity in enumerate(LENGTH_LABELS, start=2)
    }
    figure.suptitle(
        "Hook response and per-flagellum distributions · 0.5–2 s medians and 5–95%",
        fontsize=15,
    )
    angles = np.linspace(0, 180, 1801)
    _, moment, stiffness = hook_response(np.deg2rad(angles), 500)
    law.plot(angles, moment, color="#087c72", label=r"$M_\theta$")
    law.plot(
        angles[angles <= 90],
        stiffness[angles <= 90],
        color="#4857a7",
        label=r"$K_\theta=-\mathrm{d}M_\theta/\mathrm{d}\theta$",
    )
    law.plot(angles[angles > 90], stiffness[angles > 90], color="#4857a7")
    law.scatter([90, 90], [500, 0], facecolors="white", edgecolors="#4857a7", zorder=3)
    law.set(
        xlabel="Model triplet angle θ (deg)",
        ylabel="pN·nm or pN·nm/rad",
        title="One-sided angle term",
    )
    law.axvline(90, linestyle=":", color="0.45")
    law.legend(loc="upper right")
    torques = {row["condition"]: round(row["torque_pNnm"]) for row in model}
    rows = sorted(
        (row for row in flags if torques[row["condition"]] in (200, 300)),
        key=lambda row: (
            torques[row["condition"]],
            GEOMETRIES.index(row["geometry"]),
            row["flag_id"],
        ),
    )
    position = list(range(len(rows)))
    colors = [FLAG_COLORS[row["flag_id"]] for row in rows]
    observed.set_yticks(
        position,
        [
            f"{torques[row['condition']]} {row['geometry']} F{row['flag_id']}"
            for row in rows
        ],
    )
    observed.set_ylim(len(rows) - 0.5, -0.5)
    observed.axvline(90, linestyle=":", color="0.45")
    observed.set(xlabel="Model triplet angle θ (deg)", title="Angle distribution")

    by_flag = {
        (row["condition"], row["quantity"], row["flag_id"]): row
        for row in lengths
        if row["flag_id"] != "all"
    }
    panels = [(observed, rows, ("theta_deg_p05", "theta_deg_p50", "theta_deg_p95"))]
    for quantity, ax in distributions.items():
        subset = [by_flag[row["condition"], quantity, row["flag_id"]] for row in rows]
        reference = subset[0]["reference_nm"]
        ax.axvline(reference, linestyle="--", color="0.38", linewidth=0.9)
        ax.set(
            xlabel=f"Length (nm) · ref. {reference:g} nm",
            title=LENGTH_LABELS[quantity],
        )
        ax.tick_params(axis="y", left=False, labelleft=False)
        panels.append((ax, subset, ("p05_nm", "p50_nm", "p95_nm")))
    for ax, data, fields in panels:
        for boundary in (2.5, 5.5, 8.5):
            ax.axhline(boundary, color="0.87", lw=0.75, zorder=0)
        ax.hlines(
            position,
            [row[fields[0]] for row in data],
            [row[fields[2]] for row in data],
            color=colors,
            linewidth=1.3,
        )
        ax.scatter(
            [row[fields[1]] for row in data], position, color=colors, s=19, zorder=3
        )
        ax.xaxis.set_major_locator(MaxNLocator(5))
    figure.savefig(output / "hook_law_and_angles.png", dpi=150)
    plt.close(figure)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive-root", type=Path, required=True)
    parser.add_argument("--source-zip", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    root = args.archive_root.resolve()
    config_repo = Path(__file__).resolve().parents[2]
    index = root / "outputs/00_issue275_torque_dt/condition_comparison.csv"
    with index.open() as handle:
        source_conditions = [
            row for row in csv.DictReader(handle) if row["dt_us"] == "4"
        ]
    keys = {
        (row["dt_us"], row["torque_multiplier"], row["geometry"])
        for row in source_conditions
    }
    expected = {
        ("4", str(multiplier), geometry)
        for multiplier in MULTIPLIERS
        for geometry in GEOMETRIES
    }
    if keys != expected or len(source_conditions) != len(expected):
        raise ValueError("Expected the complete Issue #275 4 µs comparison")
    experimental = experiment_data(args.source_zip)
    load_rows, nearby = [], []
    for radius in sorted({row["bead_radius_nm"] for row in experimental}):
        rows = [row for row in experimental if row["bead_radius_nm"] == radius]
        load_rows.append({"bead_radius_nm": radius, **experiment_summary(rows)})
        for torque in TARGETS:
            matching = [
                row for row in rows if abs(row["torque_pNnm"] - torque) <= 0.1 * torque
            ]
            nearby.append(
                {
                    "bead_radius_nm": radius,
                    "target_pNnm": torque,
                    **experiment_summary(matching),
                }
            )

    conditions, flags, lengths, traces, provenance = [], [], [], {}, {}
    for row in source_conditions:
        result, by_flag, by_length, series, inputs = archived_condition(
            row, root, config_repo
        )
        anchor = next(
            sample
            for sample in nearby
            if sample["bead_radius_nm"] == 250
            and np.isclose(
                sample["target_pNnm"], result["torque_pNnm"], atol=1e-9, rtol=0
            )
        )
        result["nearby_250nm_motors"] = anchor["motors"]
        result["nearby_250nm_motor_ratio_p50"] = anchor["motor_ratio_p50"]
        result["conditional_ratio_fold_250nm"] = (
            result["active_positive_ratio_p50"] / anchor["motor_ratio_p50"]
        )
        traces[anchor["target_pNnm"], result["geometry"]] = (
            result["condition"],
            *series,
        )
        conditions.append(result)
        flags.extend(by_flag)
        lengths.extend(by_length)
        provenance[result["condition"]] = inputs
    args.output.mkdir(parents=True, exist_ok=False)
    for name, rows in zip(
        OUTPUTS[:6],
        (experimental, load_rows, nearby, conditions, flags, lengths),
        strict=True,
    ):
        write_rows(args.output / name, rows)
    plot_comparison(experimental, conditions, args.output)
    plot_hook_length_sensitivity(experimental, conditions, args.output)
    plot_hook_length_sensitivity(
        experimental, conditions, args.output, match_reference_to_drive=True
    )
    plot_hook_length_series(traces, lengths, args.output)
    plot_hook_response(flags, lengths, conditions, args.output)
    log = (
        f"Verified Nord archive and cross-checked Fig. 5b/5c: {len(experimental)} windows\n"
        f"Verified archive hashes, configuration and initial geometry: {len(conditions)} conditions\n"
        f"Processed {len(flags)} flagella and {len(lengths)} length summaries; post-0.5 s, sensitivity window post-1.0 s\n"
        "Archived states only. New simulation count: 0.\n"
    )
    (args.output / "run.log").write_text(log)
    manifest = {
        "source": {
            "url": SOURCE_URL,
            "sha256": SOURCE_SHA,
            "files": ["fig5b.txt", "fig5c.txt"],
        },
        "script_sha256": digest(Path(__file__)),
        "index": {"path": str(index.relative_to(root)), "sha256": digest(index)},
        "archive_inputs": provenance,
        "analysis": {
            "dt_us": 4,
            "start_s": 0.5,
            "late_start_s": 1.0,
            "hook_length_exp_m": NORD_HOOK_M,
            "torque_neighborhood_fraction": 0.1,
            "torque_distribution_bin_decades": 0.1,
            "torque_distribution_weight": "equal per motor within bead load",
            "comparison_scatter": "all published measurement windows",
            "length_sensitivity_nm": list(SENSITIVITY_LENGTHS_NM),
            "length_sensitivity_scatter": "all published measurement windows",
            "model_trend_lines": "drive-ordered medians by geometry",
            "hook_reference_torque_sensitivity": {
                "poses": "fixed archived poses",
                "baseline_reference_pNnm": 25,
                "alternate_reference": "absolute drive torque",
                "scaled_term": "hook bending only",
            },
            "length_plot_window_s": [0, 2],
            "length_mean_window_s": [0.5, 2],
            "length_distribution_percentiles": [5, 50, 95],
        },
        "output_sha256": {name: digest(args.output / name) for name in OUTPUTS},
    }
    (args.output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(log, end="")


if __name__ == "__main__":
    main()
