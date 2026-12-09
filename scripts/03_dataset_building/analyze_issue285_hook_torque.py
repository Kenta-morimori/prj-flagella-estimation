"""Compare Nord et al. Fig. 5 with archived 4 µs Issue #275 hook poses."""

import argparse
import ast
import csv
import hashlib
import json
import re
import subprocess
import zipfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import yaml
from matplotlib.lines import Line2D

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
MODEL_STYLES = {"nonhex": ("#9a4131", "^"), "hex": ("#254d85", "v")}
LOAD_STYLES = {250: ("#1e796e", "o"), 500: ("#a76411", "s"), 1000: ("#735299", "P")}
OUTPUTS = (
    "experiment_windows.csv",
    "experiment_by_load.csv",
    "experiment_near_drive.csv",
    "condition_verdicts.csv",
    "flagellum_response.csv",
    "hook_length_summary.csv",
    "comparison.png",
    "hook_law_and_angles.png",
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


def summarize_hook_lengths(
    poses, triplets, key, hook_reference_nm, flag_bond_reference_nm
):
    points = poses[:, triplets] * 1000  # archive coordinates are in µm
    first_bond = np.linalg.norm(points[:, :, 1] - points[:, :, 0], axis=-1)
    second_bond = np.linalg.norm(points[:, :, 2] - points[:, :, 1], axis=-1)
    rows = []
    for quantity, values, reference_nm in (
        ("attach_to_first", first_bond, hook_reference_nm),
        (
            "two_bond_path",
            first_bond + second_bond,
            hook_reference_nm + flag_bond_reference_nm,
        ),
    ):
        percentiles = np.quantile(values, [0, 0.05, 0.25, 0.50, 0.75, 0.95, 1])
        rows.append(
            {
                **key,
                "quantity": quantity,
                "reference_nm": reference_nm,
                "poses": values.size,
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
    lengths = summarize_hook_lengths(
        poses[start], triplets, key, hook_reference_nm, flag_bond_reference_nm
    )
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
    return result, flags, lengths, provenance


def plot_length_distributions(figure, area, lengths):
    layout = area.subgridspec(3, 1, height_ratios=(1, 1, 0.34), hspace=0.1)
    path_axis = figure.add_subplot(layout[0])
    hook_axis = figure.add_subplot(layout[1], sharex=path_axis)
    nord_axis = figure.add_subplot(layout[2], sharex=path_axis)

    path_axis.set_title("D  Hook-region length distributions", loc="left")
    for ax, quantity, label in (
        (path_axis, "two_bond_path", "Two-bond path"),
        (hook_axis, "attach_to_first", "Attachment bond"),
    ):
        subset = [row for row in lengths if row["quantity"] == quantity]
        references = {round(row["reference_nm"], 6) for row in subset}
        if len(references) != 1:
            raise ValueError(f"Expected a common reference length for {quantity}")
        reference_nm = references.pop()
        ax.axhline(reference_nm, ls="--", color="0.28", lw=0.85)
        for geometry, offset in zip(GEOMETRIES, (-0.14, 0.14), strict=True):
            selected = sorted(
                (row for row in subset if row["geometry"] == geometry),
                key=lambda row: row["multiplier"],
            )
            stats = [
                {
                    "whislo": row["p05_nm"],
                    "q1": row["p25_nm"],
                    "med": row["p50_nm"],
                    "q3": row["p75_nm"],
                    "whishi": row["p95_nm"],
                }
                for row in selected
            ]
            ax.bxp(
                stats,
                positions=np.arange(len(selected)) + offset,
                widths=0.20,
                manage_ticks=False,
                showfliers=False,
                patch_artist=True,
                boxprops={"facecolor": MODEL_STYLES[geometry][0], "alpha": 0.72},
                medianprops={"color": "white", "lw": 1.25},
                whiskerprops={"color": "0.25"},
                capprops={"color": "0.25"},
            )
        lower = min(row["p05_nm"] for row in subset)
        upper = max(row["p95_nm"] for row in subset)
        span = upper - lower
        ax.set_ylim(lower - 0.11 * span, upper + 0.19 * span)
        ax.text(
            0.015,
            0.97,
            f"{label} · model reference {reference_nm:g} nm",
            transform=ax.transAxes,
            va="top",
            fontsize=8.5,
        )
        ax.set_ylabel("Length (nm)")
        ax.tick_params(axis="x", labelbottom=False, bottom=False)
        ax.grid(axis="y", alpha=0.15)
        ax.set_axisbelow(True)

    reference_nm = NORD_HOOK_M * 1e9
    nord_axis.axhline(reference_nm, color="#287044", lw=0.9, ls=":")
    nord_axis.text(
        0.015,
        0.83,
        f"Nord et al. · {reference_nm:g} nm anatomical reference",
        transform=nord_axis.transAxes,
        va="top",
        fontsize=8.5,
        color="#245d36",
    )
    nord_axis.set_yticks([round(reference_nm)])
    nord_axis.set_ylim(reference_nm - 8, reference_nm + 18)
    nord_axis.set_xticks(range(len(MULTIPLIERS)), [f"{m}×" for m in MULTIPLIERS])
    nord_axis.set_xlim(-0.52, len(MULTIPLIERS) - 0.48)
    nord_axis.set_xlabel("Drive multiplier")


def plot_comparison(nearby, model, lengths, output):
    figure = plt.figure(figsize=(12.4, 9), layout="constrained")
    grid = figure.add_gridspec(3, 2, height_ratios=(0.23, 1, 1.45))
    header = figure.add_subplot(grid[0, :])
    header.set_axis_off()
    header.text(
        0.5,
        0.87,
        "4 µs simulation and matched bead-assay data",
        ha="center",
        va="center",
        fontsize=16,
    )
    axes = (
        figure.add_subplot(grid[1, 0]),
        figure.add_subplot(grid[1, 1]),
        figure.add_subplot(grid[2, 0]),
    )
    panels = (
        ("A  Drive torque", "Motor torque (pN·nm per motor)", "torque_pNnm", None),
        (
            "B  Bending angular stiffness",
            "Stiffness (pN·nm/rad)",
            "K_pNnm_per_rad",
            "positive_K_pNnm_per_rad",
        ),
        (
            "C  Torque / angular stiffness",
            "Torque / angular stiffness",
            "ratio",
            "active_positive_ratio",
        ),
    )
    motor_offsets = dict(zip(LOAD_STYLES, (-0.32, -0.13, 0.06), strict=True))
    model_offsets = dict(zip(GEOMETRIES, (0.22, 0.37), strict=True))
    for ax, (title, ylabel, exp_field, model_field) in zip(axes, panels, strict=True):
        ax.set_title(title, loc="left")
        ax.set_ylabel(ylabel)
        ax.set_xlabel("Drive multiplier")
        ax.set_xticks(range(len(MULTIPLIERS)), [f"{m}×" for m in MULTIPLIERS])
        ax.set_xlim(-0.53, len(MULTIPLIERS) - 0.45)
        ax.grid(axis="y", alpha=0.22)
        ax.set_axisbelow(True)
        if model_field is None:
            ax.plot(
                np.arange(len(TARGETS)) + 0.30,
                TARGETS,
                ls="none",
                marker="D",
                color="#24272e",
                ms=5,
            )
            ax.set_ylim(0, 363)
        else:
            ax.set_yscale("log")
            if exp_field == "K_pNnm_per_rad":
                ax.set_yticks(
                    [500, 1000, 2000, 5000], ["500", "1,000", "2,000", "5,000"]
                )
                ax.set_ylim(360, 9000)
            else:
                ax.set_yticks(
                    [0.01, 0.02, 0.05, 0.1, 0.2, 0.5],
                    ["0.01", "0.02", "0.05", "0.1", "0.2", "0.5"],
                )
                ax.set_ylim(0.0075, 0.8)
            ax.minorticks_off()
            for row in model:
                x = (
                    MULTIPLIERS.index(row["multiplier"])
                    + model_offsets[row["geometry"]]
                )
                midpoint = row[f"{model_field}_p50"]
                style = MODEL_STYLES[row["geometry"]]
                ax.errorbar(
                    x,
                    midpoint,
                    yerr=[
                        [midpoint - row[f"{model_field}_p05"]],
                        [row[f"{model_field}_p95"] - midpoint],
                    ],
                    color=style[0],
                    fmt=style[1],
                    ms=5,
                    capsize=2,
                )
        for row in nearby:
            if not row["motors"]:
                continue
            radius = row["bead_radius_nm"]
            x = TARGETS.index(row["target_pNnm"]) + motor_offsets[radius]
            field = f"motor_{exp_field}"
            midpoint = row[f"{field}_p50"]
            color, marker = LOAD_STYLES[radius]
            ax.errorbar(
                x,
                midpoint,
                yerr=[
                    [midpoint - row[f"{field}_min"]],
                    [row[f"{field}_max"] - midpoint],
                ],
                color=color,
                fmt=marker,
                mfc="white",
                ms=5,
                capsize=2,
            )
            if model_field is None:
                ax.annotate(
                    f"n={row['motors']}",
                    (x, row[f"{field}_max"]),
                    xytext={250: (-3, 6), 500: (3, 15), 1000: (0, 6)}[radius],
                    textcoords="offset points",
                    ha="center",
                    color=color,
                    fontsize=7.5,
                )

    plot_length_distributions(figure, grid[2, 1], lengths)
    legend = [
        Line2D([], [], marker="D", ls="none", color="#24272e", label="Model drive in A")
    ]
    legend.extend(
        Line2D([], [], marker=marker, ls="none", color=color, label=f"Model {geometry}")
        for geometry, (color, marker) in MODEL_STYLES.items()
    )
    legend.extend(
        Line2D(
            [],
            [],
            marker=marker,
            ls="none",
            color=color,
            mfc="white",
            label=f"Bead radius {radius} nm",
        )
        for radius, (color, marker) in LOAD_STYLES.items()
    )
    header.legend(
        handles=legend,
        loc="center",
        bbox_to_anchor=(0.5, 0.28),
        ncols=6,
        frameon=False,
        fontsize=9,
    )
    figure.savefig(output / "comparison.png", dpi=160)
    plt.close(figure)


def plot_hook_response(flags, output):
    figure, (law, observed) = plt.subplots(
        1, 2, figsize=(10, 4.4), layout="constrained"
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
    rows = [row for row in flags if row["dt_us"] == 4 and row["multiplier"] in (8, 12)]
    y = list(range(len(rows)))
    observed.hlines(
        y,
        [row["theta_deg_p05"] for row in rows],
        [row["theta_deg_p95"] for row in rows],
        color="#4857a7",
    )
    observed.scatter([row["theta_deg_p50"] for row in rows], y, color="#4857a7", s=20)
    labels = [
        f"{row['multiplier']}× {row['geometry']} F{row['flag_id']}" for row in rows
    ]
    observed.set_yticks(y, labels)
    observed.invert_yaxis()
    observed.axvline(90, linestyle=":", color="0.45")
    observed.set(
        xlabel="Model triplet angle θ (deg)", title="0.5–2 s: median and 5–95%"
    )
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

    conditions, flags, lengths, provenance = [], [], [], {}
    for row in source_conditions:
        result, by_flag, by_length, inputs = archived_condition(row, root, config_repo)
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
    plot_comparison(nearby, conditions, lengths, args.output)
    plot_hook_response(flags, args.output)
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
            "length_whisker_percentiles": [5, 95],
        },
        "output_sha256": {name: digest(args.output / name) for name in OUTPUTS},
    }
    (args.output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(log, end="")


if __name__ == "__main__":
    main()
