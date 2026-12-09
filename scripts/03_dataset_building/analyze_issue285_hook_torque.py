"""Compare Nord et al. Fig. 5 with archived Issue #275 hook poses."""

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
from matplotlib.transforms import offset_copy

from sim_swim.analysis.flagella_count_behavior import normalize_base_overrides
from sim_swim.sim.params import SimulationConfig

SOURCE_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-022-30295-7/"
    "MediaObjects/41467_2022_30295_MOESM4_ESM.zip"
)
SOURCE_SHA = "fe2c86c5dbf8afbaeee27570a4d3c5dd17891a2a2e6735929d4cee74018ff3fa"
NORD_HOOK_M = 60e-9
PN_NM = 1e-21
TARGETS = (25, 50, 100, 200, 250, 300)
OUTPUTS = (
    "experiment_windows.csv",
    "experiment_by_load.csv",
    "experiment_near_drive.csv",
    "condition_verdicts.csv",
    "flagellum_response.csv",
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
        "reason": "全hookの曲げ応答・ビーズ負荷への対応が未確立"
        + ("／菌体形状が持続破綻" if dt == 40 and multiplier >= 4 else ""),
        "source_commit": commit,
        "archive_sha256": provenance["archive"]["sha256"],
    }
    if qc["execution"]["status"] != "completed" or qc["execution"]["row_count"] != int(
        row["accepted_steps"]
    ):
        raise ValueError(
            f"Archive condition compact QC step count mismatch for {condition}"
        )
    return result, flags, provenance


def plot_comparison(experiment, nearby, model, output):
    colors = {250: "#087c72", 500: "#b45917", 1000: "#4857a7"}
    figure, (overview, detail, exposure) = plt.subplots(
        3, 1, figsize=(9, 10), layout="constrained", height_ratios=[1, 1, 0.75]
    )
    for radius, color in colors.items():
        selection = [row for row in experiment if row["bead_radius_nm"] == radius]
        overview.scatter(
            [row["torque_pNnm"] for row in selection],
            [row["ratio"] for row in selection],
            color=color,
            s=5,
            alpha=0.24,
            label=f"Bead radius {radius} nm",
        )
        for row in nearby:
            if row["bead_radius_nm"] != radius or not row["motors"]:
                continue
            x = row["target_pNnm"]
            display = offset_copy(
                detail.transData,
                fig=figure,
                x={250: -9, 500: -3, 1000: 3}[radius],
                units="points",
            )
            detail.vlines(
                x,
                row["motor_ratio_min"],
                row["motor_ratio_max"],
                color=color,
                transform=display,
            )
            detail.scatter(
                x,
                row["motor_ratio_p50"],
                marker="o",
                s=30,
                facecolors="white",
                edgecolors=color,
                transform=display,
            )
    for ax in (overview, detail):
        ax.plot(
            TARGETS,
            np.array(TARGETS) / 500,
            "--",
            color="0.45",
            label="T / kᵦ (coefficient)",
        )
        ax.set_yscale("log")
        ax.set_xscale("log")
        ax.set_ylabel("Torque / angular stiffness")
        ax.grid(axis="y", alpha=0.2)
    overview.set_title("Nord et al. Fig. 5b: paired measurement windows")
    overview.legend(ncols=2, loc="lower right", fontsize=8, markerscale=2)
    markers = {
        (4, "hex"): "^",
        (4, "nonhex"): "v",
        (40, "hex"): "s",
        (40, "nonhex"): "D",
    }
    offsets = {
        (4, "hex"): -6,
        (4, "nonhex"): -2,
        (40, "hex"): 2,
        (40, "nonhex"): 6,
    }
    for key, marker in markers.items():
        rows = [row for row in model if (row["dt_us"], row["geometry"]) == key]
        x = [row["torque_pNnm"] for row in rows]
        display = offset_copy(
            detail.transData, fig=figure, x=offsets[key] + 10, units="points"
        )
        exposure_display = offset_copy(
            exposure.transData, fig=figure, x=offsets[key], units="points"
        )
        label = f"Model {key[0]} µs {key[1]}"
        detail.scatter(
            x,
            [row["active_positive_ratio_p50"] for row in rows],
            marker=marker,
            color="#232b38",
            s=28,
            label=label,
            transform=display,
        )
        exposure.scatter(
            x,
            [row["inactive_fraction"] * 100 for row in rows],
            marker=marker,
            color="#232b38",
            s=28,
            transform=exposure_display,
        )
        exposure.scatter(
            x,
            [row["active_nonpositive_fraction"] * 100 for row in rows],
            marker=marker,
            color="#ae492c",
            s=23,
            facecolors="none",
            transform=exposure_display,
        )
    for ax in (detail, exposure):
        ax.set_xscale("log")
        ax.set_xticks(TARGETS, labels=TARGETS)
        ax.set_xlim(20, 375)
        ax.minorticks_off()
    detail.set_title(
        "Local comparison at ±10% torque\nOpen circles: median and range of motor medians"
    )
    detail.set_ylim(0.006, 1.25)
    detail.legend(loc="upper left", ncols=2, fontsize=8)
    exposure.set_title("Model poses without a positive local bending stiffness")
    exposure.set_ylabel("Saved poses (%)")
    exposure.set_ylim(-4, 105)
    exposure.set_xlabel("Motor torque per flagellum (pN·nm)")
    exposure.text(
        0.04,
        0.79,
        "Filled: term off\nOpen: term on, stiffness ≤ 0",
        transform=exposure.transAxes,
        fontsize=8,
    )
    overview.set_xlabel("Motor torque per flagellum (pN·nm)")
    figure.savefig(output / "comparison.png", dpi=150)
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
        source_conditions = list(csv.DictReader(handle))
    keys = {
        (row["dt_us"], row["torque_multiplier"], row["geometry"])
        for row in source_conditions
    }
    expected = {
        (dt, str(multiplier), geometry)
        for dt, multipliers in (("4", (1, 2, 4, 8, 12)), ("40", (1, 4, 8, 10, 12)))
        for multiplier in multipliers
        for geometry in ("hex", "nonhex")
    }
    if keys != expected or len(source_conditions) != len(expected):
        raise ValueError("Expected the complete Issue #275 20-condition comparison")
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

    conditions, flags, provenance = [], [], {}
    for row in source_conditions:
        result, by_flag, inputs = archived_condition(row, root, config_repo)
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
        provenance[result["condition"]] = inputs
    args.output.mkdir(parents=True, exist_ok=False)
    for name, rows in zip(
        OUTPUTS[:5], (experimental, load_rows, nearby, conditions, flags), strict=True
    ):
        write_rows(args.output / name, rows)
    plot_comparison(experimental, nearby, conditions, args.output)
    plot_hook_response(flags, args.output)
    log = (
        f"Verified Nord archive and cross-checked Fig. 5b/5c: {len(experimental)} windows\n"
        f"Verified archive hashes, configuration and initial geometry: {len(conditions)} conditions\n"
        f"Processed {len(flags)} flagella; post-0.5 s, sensitivity window post-1.0 s\n"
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
            "start_s": 0.5,
            "late_start_s": 1.0,
            "hook_length_exp_m": NORD_HOOK_M,
            "torque_neighborhood_fraction": 0.1,
        },
        "output_sha256": {name: digest(args.output / name) for name in OUTPUTS},
    }
    (args.output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(log, end="")


if __name__ == "__main__":
    main()
