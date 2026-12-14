"""Compare the #287 flagella-count archives with the #285 hook-torque analysis."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import subprocess
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import yaml
from matplotlib.lines import Line2D

from sim_swim.sim.debug_summary import (
    NONBODY_FLAG_BEND_ERR_MAX_DEG_LIMIT,
    NONBODY_FLAG_BOND_REL_ERR_MAX_LIMIT,
    NONBODY_FLAG_TORSION_ERR_MAX_DEG_LIMIT,
    NONBODY_HOOK_REL_ERR_MAX_LIMIT,
)
from sim_swim.sim.params import SimulationConfig

PN_NM = 1e-21
DRIVE_PN_NM = 200.0
LENGTHS_NM = (60, 250, 830)
BEAD_COLORS = {250: "#16758d", 500: "#a75e30", 1000: "#775b8e"}
FLAG_COLORS = ("#126982", "#ab472f", "#70508d", "#3b773c", "#987621", "#1f2b50")
LENGTH_COLUMNS = ("attach_to_first_nm", "two_bond_path_nm")
LENGTH_LABELS = ("Attachment bond length (nm)", "Two-bond path length (nm)")


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def percentiles(name, values):
    result = np.quantile(values, (0.05, 0.50, 0.95)) if values.size else [None] * 3
    return dict(
        zip((f"{name}_{q}" for q in ("p05", "p50", "p95")), result, strict=True)
    )


def hook_geometry(poses_um, triplets):
    points = poses_um[:, triplets]
    toward_body = points[:, :, 0] - points[:, :, 1]
    toward_second = points[:, :, 2] - points[:, :, 1]
    bond_01 = np.linalg.norm(toward_body, axis=-1)
    bond_12 = np.linalg.norm(toward_second, axis=-1)
    product = bond_01 * bond_12
    if not np.isfinite(product).all() or np.any(product <= 0):
        raise ValueError("Nonfinite or degenerate coordinates in a saved hook triplet")
    cosine = np.sum(toward_body * toward_second, axis=-1) / product
    theta = np.arccos(np.clip(cosine, -1, 1))
    return theta, 1000 * bond_01, 1000 * (bond_01 + bond_12)


def summarize(theta, lengths, coefficient, drive):
    active = theta <= np.pi / 2
    moment = np.where(active, coefficient * np.cos(theta) * np.sin(theta), 0.0)
    stiffness = np.where(active, -coefficient * np.cos(2 * theta), 0.0)
    positive = active & (stiffness > 0) & (theta > np.pi / 4)
    return {
        "saved_poses": theta.size,
        "active_fraction": float(np.mean(active)),
        "inactive_fraction": float(np.mean(~active)),
        "active_nonpositive_fraction": float(np.mean(active & ~positive)),
        "positive_fraction": float(np.mean(positive)),
        **percentiles("theta_deg", np.rad2deg(theta)),
        **percentiles("moment_pNnm", moment),
        **percentiles("K_pNnm_per_rad", stiffness),
        **percentiles("positive_K_pNnm_per_rad", stiffness[positive]),
        **percentiles("active_positive_ratio_rad", drive / stiffness[positive]),
        **{
            key: value
            for name, length in zip(LENGTH_COLUMNS, lengths, strict=True)
            for key, value in {
                f"{name}_mean": length.mean(),
                **percentiles(name, length),
            }.items()
        },
    }


def campaign_commit(campaign):
    for path in (campaign / "job_manifest.json", campaign.parent / "job_manifest.json"):
        if path.is_file():
            return read_json(path)["provenance"]["git"]["commit"]
    raise FileNotFoundError(f"Missing parallel job provenance for {campaign}")


def read_condition(
    campaign, manifest, record, git_commit, *, expected_drive=DRIVE_PN_NM
):
    cid = record["condition_id"]
    path = campaign / "conditions" / cid
    archive = path / "state_archive.npz"
    geometry_file = path / "initial_geometry_summary.json"
    summary_file = path / "run_summary.json"
    geometry_summary = read_json(geometry_file)
    geometry = geometry_summary["geometry"]
    compact = read_json(summary_file)
    if compact["execution"]["status"] != "completed":
        raise ValueError(f"{cid} has no completed execution")
    base_config = manifest["base_config"]
    base = subprocess.check_output(
        ["git", "show", f"{git_commit}:{base_config}"], text=True
    )
    config = SimulationConfig.from_dict(yaml.safe_load(base)).with_overrides(
        record["config_overrides"]
    )
    if (
        not config.hook.enabled
        or config.hook.threshold_deg != 90
        or config.motor.local_hook_scale != 1
    ):
        raise ValueError(f"Unsupported hook force law in {cid}")
    coefficient = config.hook.kb_over_T * config.torque_for_forces_Nm / PN_NM
    drive = config.motor_torque_Nm / PN_NM
    ref_nm = config.hook.length_over_b * config.b_m * 1e9
    second_nm = config.flagella.bond_L_over_b * config.b_m * 1e9
    source_time = record["time"]
    metrics = compact["all_step_metrics"]
    np.testing.assert_allclose(
        [
            source_time["dt_internal_s"],
            drive,
            config.reference_torque_Nm / PN_NM,
            coefficient,
            source_time["material_coefficients"]["hook_bend_k_Nm"] / PN_NM,
            metrics["motor_torque_Nm"]["min"] / PN_NM,
            metrics["motor_torque_Nm"]["max"] / PN_NM,
            ref_nm,
            ref_nm + second_nm,
        ],
        [4e-6, expected_drive, 25, 500, 500, expected_drive, expected_drive, 250, 830],
        rtol=1e-12,
        atol=0,
    )
    attachments = sorted(
        geometry["attachment_topology"], key=lambda row: row["flag_id"]
    )
    if attachments != sorted(
        record["geometry_preflight"]["attachments"], key=lambda row: row["flag_id"]
    ):
        raise ValueError(f"Saved attachment topology differs from preflight in {cid}")
    n = config.flagella.n_flagella
    starts = np.cumsum([geometry["body_beads"], *geometry["flagellum_beads"][:-1]])
    triplets = np.column_stack(
        ([row["body_bead_index"] for row in attachments], starts, starts + 1)
    )
    with np.load(archive, allow_pickle=False) as data:
        if (
            data["archive_format"].item()
            != "sim_swim.flagella_count_behavior_state_archive"
        ):
            raise ValueError(f"Unsupported archive format in {cid}")
        times = data["t"]
        coordinates = data["bead_positions_um"]
    if (
        coordinates.shape != (len(times), geometry["total_beads"], 3)
        or len(triplets) != n
    ):
        raise ValueError(f"Saved bead dimensions differ from preflight in {cid}")
    if not np.isfinite(times).all() or np.any(np.diff(times) <= 0):
        raise ValueError(f"Nonmonotonic saved times in {cid}")
    np.testing.assert_allclose(
        [times[0], times[-1], compact["execution"]["observed_final_t_s"]],
        [0, config.time.duration_s, config.time.duration_s],
        atol=1e-7,
        rtol=0,
    )
    theta, length_01, length_path = hook_geometry(coordinates, triplets)
    np.testing.assert_allclose(
        np.rad2deg(theta[0]),
        [
            row["initial_hook_angle_deg"]
            for row in sorted(
                geometry_summary["per_flagellum"], key=lambda row: row["flag_id"]
            )
        ],
        atol=1e-6,
        rtol=0,
    )
    np.testing.assert_allclose(length_01[0], ref_nm, atol=1e-8, rtol=0)
    np.testing.assert_allclose(length_path[0], ref_nm + second_nm, atol=1e-8, rtol=0)
    return {
        "condition_id": cid,
        "nf": n,
        "phase_seed": config.seed.phase_seed,
        "commit": git_commit,
        "drive": drive,
        "coefficient": coefficient,
        "times": times,
        "force_windows": path / "force_window_diagnostics.csv",
        "theta": theta,
        "lengths": (length_01, length_path),
        "triplets": triplets,
        "metrics": metrics,
        "execution": compact["execution"],
        "gates": compact["gates"],
        "provenance": {
            name: {"path": str(file.resolve()), "sha256": digest(file)}
            for name, file in {
                "archive": archive,
                "geometry": geometry_file,
                "run_summary": summary_file,
            }.items()
        },
    }


def calculate_rows(data, source, start_s, end_s):
    selected = (data["times"] >= start_s - 1e-9) & (data["times"] <= end_s + 1e-9)
    times = data["times"][selected]
    if (
        not len(times)
        or times[0] < start_s - 1e-9
        or not np.isclose(times[-1], end_s, atol=1e-7, rtol=0)
    ):
        raise ValueError(f"Missing archive data in {source} ending at {end_s} s")
    theta = data["theta"][selected]
    lengths = tuple(length[selected] for length in data["lengths"])
    keys = {
        "source": source,
        "condition_id": data["condition_id"],
        "nf": data["nf"],
        "phase_seed": data["phase_seed"],
        "window_start_s": start_s,
        "window_end_s": end_s,
        "saved_frames": len(times),
        "drive_pNnm_per_motor": data["drive"],
        "hook_bend_coefficient_pNnm": data["coefficient"],
    }
    rows = []
    for flag in ("all", *range(data["nf"])):
        index = slice(None) if flag == "all" else flag
        rows.append(
            {
                **keys,
                "flag_id": flag,
                "bead_triplet": ""
                if flag == "all"
                else "/".join(map(str, data["triplets"][flag])),
                **summarize(
                    theta[:, index],
                    [length[:, index] for length in lengths],
                    data["coefficient"],
                    data["drive"],
                ),
            }
        )
    return rows


def read_experiment(path):
    with path.open(encoding="utf-8", newline="") as handle:
        records = list(csv.DictReader(handle))
    rows = np.array(
        [
            (
                int(row["motor_id"]),
                int(row["bead_radius_nm"]),
                float(row["torque_pNnm"]),
                float(row["EI_Nm2"]),
            )
            for row in records
        ],
        dtype=[("motor", int), ("bead", int), ("torque", float), ("EI", float)],
    )
    if (
        len(rows) != 5749
        or len(np.unique(rows["motor"])) != 84
        or not np.isfinite(rows["EI"]).all()
        or not np.isfinite(rows["torque"]).all()
        or (rows["torque"] <= 0).any()
        or (rows["EI"] <= 0).any()
    ):
        raise ValueError("Input must be the 5,749 positive-EI windows from #285")
    return rows


def experiment_comparison(experiment, *, drive=DRIVE_PN_NM):
    selected = experiment[np.abs(experiment["torque"] - drive) <= drive * 0.10]
    out = []
    for length in LENGTHS_NM:
        for bead in BEAD_COLORS:
            data = selected[selected["bead"] == bead]
            angular = data["EI"] * 1e30 / length
            sample = {
                "torque_pNnm": data["torque"],
                "K_pNnm_per_rad": angular,
                "T_over_K_rad": data["torque"] / angular,
            }
            motors = np.unique(data["motor"])
            out.append(
                {
                    "conversion_length_nm": length,
                    "bead_radius_nm": bead,
                    "n_windows": len(data),
                    "n_motor_records": len(motors),
                    **{
                        f"{name}_{stat}": float(
                            function(
                                [
                                    np.median(values[data["motor"] == motor])
                                    for motor in motors
                                ]
                            )
                        )
                        if len(motors)
                        else None
                        for name, values in sample.items()
                        for stat, function in (
                            ("min", np.min),
                            ("median", np.median),
                            ("max", np.max),
                        )
                    },
                }
            )
    return out


def plot_hook_distributions(rows, path):
    flags = [
        row for row in rows if row["source"] == "issue287" and row["flag_id"] != "all"
    ]
    panels = (
        ("theta_deg", "Hook angle (deg)", 90),
        ("attach_to_first_nm", LENGTH_LABELS[0], 250),
        ("two_bond_path_nm", LENGTH_LABELS[1], 830),
    )
    fig, axes = plt.subplots(
        1, 3, figsize=(9.7, 6.4), sharey=True, layout="constrained"
    )
    positions = np.arange(len(flags)) + 0.5 * np.cumsum(
        [
            index > 0 and row["nf"] != flags[index - 1]["nf"]
            for index, row in enumerate(flags)
        ]
    )
    for axis, (metric, label, benchmark) in zip(axes, panels, strict=True):
        axis.axvline(benchmark, color="#4e5660", lw=1, ls="--")
        for pos, row in zip(positions, flags, strict=True):
            color = FLAG_COLORS[row["flag_id"]]
            axis.hlines(pos, row[f"{metric}_p05"], row[f"{metric}_p95"], color=color)
            axis.plot(row[f"{metric}_p50"], pos, "o", color=color, ms=3.5)
        axis.set_xlabel(label)
        axis.grid(axis="x", alpha=0.18)
    axes[0].set_yticks(
        positions, [f"n={row['nf']} · F{row['flag_id']}" for row in flags], fontsize=8
    )
    axes[0].invert_yaxis()
    fig.savefig(path, dpi=165)
    plt.close(fig)


def plot_hook_timeseries(conditions, path, *, annotate_means=False):
    is_long = conditions[0]["times"][-1] > 1
    scale = 1 if is_long else 1000
    fig, axes = plt.subplots(
        len(conditions),
        2,
        figsize=(9.5, 8),
        sharex=True,
        sharey="col",
        layout="constrained",
    )
    for col, (label, benchmark) in enumerate(
        zip(LENGTH_LABELS, (250, 830), strict=True)
    ):
        axes[0, col].set_title(label, loc="left", fontsize=10)
        for index, condition in enumerate(conditions):
            axis = axes[index, col]
            axis.axhline(benchmark, ls="--", color="#4e5660", lw=0.75)
            if is_long:
                axis.axvline(0.5, ls=":", color="#738698", lw=0.75)
            for flag, series in enumerate(condition["lengths"][col].T):
                axis.plot(
                    condition["times"] * scale, series, color=FLAG_COLORS[flag], lw=0.8
                )
            if annotate_means:
                selected = condition["times"] >= 0.5 - 1e-9
                means = condition["lengths"][col][selected].mean(axis=0)
                label_text = "  ".join(
                    f"F{i} {value:.1f}" for i, value in enumerate(means)
                )
                axis.text(
                    0.01,
                    0.98,
                    label_text,
                    transform=axis.transAxes,
                    va="top",
                    fontsize=6.4,
                    color="#223046",
                    bbox={
                        "facecolor": "white",
                        "edgecolor": "none",
                        "alpha": 0.78,
                        "pad": 1.5,
                    },
                )
            axis.grid(alpha=0.16)
            if col == 0:
                axis.set_ylabel(f"n={condition['nf']}", rotation=0, labelpad=16)
        axes[-1, col].set_xlabel("Time (s)" if is_long else "Time (ms)")
    axes[-1, 0].legend(
        handles=[
            Line2D([0], [0], color=color, label=f"F{i}")
            for i, color in enumerate(FLAG_COLORS)
        ],
        ncols=6,
        loc="upper left",
        frameon=False,
        fontsize=7,
    )
    fig.savefig(path, dpi=155)
    plt.close(fig)


def draw_interval(axis, x, row, key, color):
    if row[f"{key}_p50"] is not None:
        axis.vlines(x, row[f"{key}_p05"], row[f"{key}_p95"], color=color, lw=1.2)
        axis.plot(x, row[f"{key}_p50"], "o", color=color, ms=4)


def plot_experiment_windows(experiment, conditions, path):
    fig = plt.figure(figsize=(10, 7.7), layout="constrained")
    grid = fig.add_gridspec(3, 3, height_ratios=(0.95, 1, 1))
    torque = fig.add_subplot(grid[0, :])
    for position, (radius, color) in enumerate(BEAD_COLORS.items(), start=1):
        observed = experiment["torque"][experiment["bead"] == radius]
        offsets = np.random.default_rng(radius).uniform(-0.16, 0.16, observed.size)
        torque.scatter(position + offsets, observed, color=color, s=3, lw=0, alpha=0.18)
        torque.boxplot(
            observed,
            positions=[position],
            widths=0.42,
            showfliers=False,
            patch_artist=True,
            boxprops={"edgecolor": color, "facecolor": "none"},
            whiskerprops={"color": color},
            capprops={"color": color},
            medianprops={"color": "#223046"},
        )
    torque.set_xticks((1, 2, 3), list(BEAD_COLORS))
    torque.set_xlabel("Bead radius (nm)")
    torque.set_ylabel("Torque (pN·nm)")
    torque.set_yscale("log")
    torque.axhline(DRIVE_PN_NM, color="#23344d", lw=1, ls="--")
    torque.grid(axis="y", alpha=0.17)

    keys = ("positive_K_pNnm_per_rad", "active_positive_ratio_rad")
    labels = ("Angular stiffness (pN·nm/rad)", "Torque / stiffness (rad)")
    for col, length in enumerate(LENGTHS_NM):
        angular = experiment["EI"] * 1e30 / length
        for row, values in enumerate((angular, experiment["torque"] / angular)):
            axis = fig.add_subplot(grid[row + 1, col])
            for radius, color in BEAD_COLORS.items():
                selected = experiment["bead"] == radius
                axis.scatter(
                    experiment["torque"][selected],
                    values[selected],
                    s=4,
                    alpha=0.26,
                    color=color,
                    lw=0,
                )
            axis.axvline(DRIVE_PN_NM, color="#23344d", lw=0.7, ls="--")
            for condition in conditions:
                draw_interval(axis, DRIVE_PN_NM, condition, keys[row], "#23344d")
            axis.set_xscale("log")
            axis.set_yscale("log")
            axis.grid(alpha=0.17, which="major")
            if row == 0:
                axis.set_title(f"Length for EI conversion: {length} nm", fontsize=10)
            else:
                axis.set_xlabel("Torque (pN·nm per motor)")
            if col == 0:
                axis.set_ylabel(labels[row])
    fig.legend(
        handles=[
            Line2D(
                [0],
                [0],
                ls="none",
                marker="o",
                color=color,
                label=f"{radius} nm bead radius",
            )
            for radius, color in BEAD_COLORS.items()
        ]
        + [Line2D([0], [0], color="#23344d", ls="--", label="200 pN·nm / motor")],
        loc="outside lower center",
        ncols=4,
        frameon=False,
        fontsize=8,
    )
    fig.savefig(path, dpi=160)
    plt.close(fig)


def plot_count_comparison(conditions, reference, experiment, path, *, pilot):
    metrics = ("positive_K_pNnm_per_rad", "active_positive_ratio_rad")
    labels = ("Angular stiffness (pN·nm/rad)", "Torque / stiffness (rad)")
    fig, axes = plt.subplots(2, 3, figsize=(10, 4.6), sharex=True, layout="constrained")
    for col, length in enumerate(LENGTHS_NM):
        axes[0, col].set_title(f"Length for EI conversion: {length} nm", fontsize=10)
        for row_index, metric in enumerate(metrics):
            axis = axes[row_index, col]
            expr_key = ("K_pNnm_per_rad", "T_over_K_rad")[row_index]
            for data in experiment:
                if (
                    data["conversion_length_nm"] != length
                    or not data["n_motor_records"]
                ):
                    continue
                color = BEAD_COLORS[data["bead_radius_nm"]]
                axis.axhspan(
                    data[f"{expr_key}_min"],
                    data[f"{expr_key}_max"],
                    color=color,
                    alpha=0.12,
                )
                axis.axhline(data[f"{expr_key}_median"], color=color, ls="--", lw=0.8)
            for condition in conditions:
                draw_interval(axis, condition["nf"], condition, metric, "#23344d")
            for x, control, color in zip(
                (2.84, 3.16), reference, ("#ba571d", "#5e5f64"), strict=True
            ):
                draw_interval(axis, x, control, metric, color)
            axis.set_yscale("log")
            axis.set_xticks(range(1, 7))
            axis.grid(axis="y", alpha=0.17, which="major")
            if col == 0:
                axis.set_ylabel(labels[row_index])
        axes[1, col].set_xlabel("Flagella count")
    fig.legend(
        handles=[
            Line2D(
                [0],
                [0],
                marker="o",
                color="#23344d",
                ls="none",
                label="#287, 0–40 ms" if pilot else "#287, 0.5–2 s",
            ),
            Line2D(
                [0], [0], marker="o", color="#ba571d", ls="none", label="#275, 0–40 ms"
            ),
            Line2D(
                [0], [0], marker="o", color="#5e5f64", ls="none", label="#285, 0.5–2 s"
            ),
            *[
                Line2D([0], [0], ls="--", color=BEAD_COLORS[r], label=f"{r} nm bead")
                for r in (250, 1000)
            ],
        ],
        loc="outside lower center",
        ncols=5,
        frameon=False,
        fontsize=8,
    )
    fig.savefig(path, dpi=170)
    plt.close(fig)


def motor_residual_windows(path, expected_steps, limit):
    rows = np.genfromtxt(path, delimiter=",", names=True, encoding="utf-8")
    step_count = rows["motor_torque_balance_residual_ratio_valid_steps"]
    if int(step_count.sum()) != expected_steps:
        raise ValueError(
            f"Expected all accepted motor steps to be summarized in {path}"
        )
    all_above = rows["motor_torque_balance_residual_ratio_min"] > limit
    any_above = rows["motor_torque_balance_residual_ratio_max"] > limit
    return {
        "motor_torque_residual_mean": np.average(
            rows["motor_torque_balance_residual_ratio_mean"], weights=step_count
        ),
        "residual_exceedance_fraction_lower": step_count[all_above].sum()
        / expected_steps,
        "residual_exceedance_fraction_upper": step_count[any_above].sum()
        / expected_steps,
    }


def qc_row(condition, baseline_qc, limits):
    observed = condition["metrics"]
    with_shape_limits = {
        "local_attach_first_rel_err": NONBODY_HOOK_REL_ERR_MAX_LIMIT,
        "hook_len_rel_err_max": NONBODY_HOOK_REL_ERR_MAX_LIMIT,
        "flag_bond_rel_err_max": NONBODY_FLAG_BOND_REL_ERR_MAX_LIMIT,
        "flag_bend_err_max_deg": NONBODY_FLAG_BEND_ERR_MAX_DEG_LIMIT,
        "flag_torsion_err_max_deg": NONBODY_FLAG_TORSION_ERR_MAX_DEG_LIMIT,
    }
    shape_excess = [
        key
        for key, limit in with_shape_limits.items()
        if not observed[key]["max"] <= limit
    ]
    motor_ok = all(
        observed[key]["max"] <= float(limits[f"max_{key}"])
        for key in (
            "motor_force_balance_residual_ratio",
            "motor_torque_balance_residual_ratio",
        )
    )
    finite_ok = not condition["gates"]["finite"]["any_fail"]
    shape_ok = not condition["gates"]["shape_body"]["any_fail"] and not shape_excess
    if (baseline_qc["screen_status"] == "pass") != (
        finite_ok and shape_ok and motor_ok
    ):
        raise ValueError(
            f"QC decomposition disagrees with common QC for {condition['condition_id']}"
        )
    return {
        **baseline_qc,
        "finite_ok": finite_ok,
        "shape_ok": shape_ok,
        "shape_excess": "/".join(shape_excess),
        "motor_ok": motor_ok,
        "accepted_steps": condition["execution"]["row_count"],
        "final_time_s": condition["execution"]["observed_final_t_s"],
        "max_drive_axial_error_ratio": observed["motor_drive_axial_error_ratio_max"][
            "max"
        ],
        "max_drive_transverse_ratio": observed["motor_drive_transverse_ratio_max"][
            "max"
        ],
        **motor_residual_windows(
            condition["force_windows"],
            condition["execution"]["row_count"],
            float(limits["max_motor_torque_balance_residual_ratio"]),
        ),
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--campaign", type=Path, required=True)
    parser.add_argument("--reference-campaign", type=Path, required=True)
    parser.add_argument("--experiment-windows", type=Path, required=True)
    parser.add_argument("--evaluation-summary", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    args.output.mkdir(parents=True, exist_ok=True)

    manifest = read_json(args.campaign / "run_manifest.json")
    campaign_config = yaml.safe_load(Path(manifest["campaign_config"]).read_text())
    evaluation = campaign_config["development_evaluation"]
    pilot = evaluation["stage"] == "short_screen"
    primary_start, end_s = (
        (0, 0.04) if pilot else (0.5, float(evaluation["long_duration"]["duration_s"]))
    )
    expected_steps = (
        10000 if pilot else int(evaluation["long_duration"]["expected_steps"])
    )
    commit = campaign_commit(args.campaign)
    conditions = sorted(
        [
            read_condition(args.campaign, manifest, record, commit)
            for record in manifest["conditions"]
        ],
        key=lambda row: row["nf"],
    )
    if [row["nf"] for row in conditions] != list(range(1, 7)):
        raise ValueError("Missing or duplicate flagella counts in #287")
    for condition in conditions:
        if (
            condition["phase_seed"] != 24
            or condition["execution"]["row_count"] != expected_steps
            or not np.isclose(condition["times"][-1], end_s, atol=1e-7, rtol=0)
        ):
            raise ValueError(f"Unexpected #287 execution: {condition['condition_id']}")
    baseline = read_json(args.reference_campaign / "run_manifest.json")
    previous = read_condition(
        args.reference_campaign,
        baseline,
        next(
            row for row in baseline["conditions"] if row["condition_id"] == "hex_t08x"
        ),
        campaign_commit(args.reference_campaign),
    )
    if previous["nf"] != 3 or previous["phase_seed"] != 0:
        raise ValueError("Unexpected #275 reference shape or phase seed")
    model_rows = [
        row
        for data in conditions
        for row in calculate_rows(data, "issue287", primary_start, end_s)
    ]
    startup_rows = (
        []
        if pilot
        else [
            row
            for data in conditions
            for row in calculate_rows(data, "issue287_startup", 0, 0.04)
        ]
    )
    legacy_rows = [
        *calculate_rows(previous, "issue275_startup", 0, 0.04),
        *calculate_rows(previous, "issue285_main", 0.5, 2.0),
    ]
    model = [row for row in model_rows if row["flag_id"] == "all"]
    startup = [row for row in startup_rows if row["flag_id"] == "all"]
    control = [row for row in legacy_rows if row["flag_id"] == "all"]
    previous_manifest = read_json(args.experiment_windows.with_name("manifest.json"))
    reference_inputs = previous_manifest["archive_inputs"]["hex_t08x"]
    if previous["commit"] != reference_inputs["fixed_config"]["commit"] or any(
        entry["sha256"] != reference_inputs[name]["sha256"]
        for name, entry in previous["provenance"].items()
    ):
        raise ValueError(
            "The three-flagellum simulation does not match the #285 manifest"
        )
    experiment_hash = digest(args.experiment_windows)
    if (
        experiment_hash
        != previous_manifest["output_sha256"][args.experiment_windows.name]
    ):
        raise ValueError("The experimental windows do not match the #285 manifest")
    experiment = read_experiment(args.experiment_windows)
    averages = experiment_comparison(experiment)

    with args.evaluation_summary.open(encoding="utf-8", newline="") as handle:
        qc_rows = {row["condition_id"]: row for row in csv.DictReader(handle)}
    if set(qc_rows) != {row["condition_id"] for row in conditions}:
        raise ValueError("QC summary must have all six #287 conditions")
    qc_limits = evaluation["qc"]
    qc = [qc_row(row, qc_rows[row["condition_id"]], qc_limits) for row in conditions]

    write_csv(
        args.output / "flagellum_hook_response.csv",
        [*model_rows, *startup_rows, *legacy_rows],
    )
    write_csv(args.output / "count_hook_response.csv", [*model, *startup, *control])
    write_csv(args.output / "experiment_near_drive.csv", averages)
    write_csv(args.output / "count_qc.csv", qc)
    plot_hook_distributions(
        model_rows, args.output / "hook_angle_length_distributions.png"
    )
    plot_hook_timeseries(conditions, args.output / "hook_length_timeseries.png")
    plot_experiment_windows(
        experiment, model, args.output / "experiment_torque_stiffness.png"
    )
    plot_count_comparison(
        model,
        control,
        averages,
        args.output / "count_torque_stiffness.png",
        pilot=pilot,
    )

    files = (
        "flagellum_hook_response.csv",
        "count_hook_response.csv",
        "count_qc.csv",
        "experiment_near_drive.csv",
        "hook_angle_length_distributions.png",
        "hook_length_timeseries.png",
        "experiment_torque_stiffness.png",
        "count_torque_stiffness.png",
    )
    provenance = {
        "analysis": "issue287_count_hook_torque",
        "simulation_commit": commit,
        "primary_window_s": [primary_start, end_s],
        "reference_commit": previous["commit"],
        "experiment_windows_sha256": experiment_hash,
        "evaluation_summary_sha256": digest(args.evaluation_summary),
        "force_diagnostics_sha256": {
            row["condition_id"]: digest(row["force_windows"]) for row in conditions
        },
        "analysis_script_sha256": digest(Path(__file__)),
        "input_archive_files": {
            row["condition_id"]: row["provenance"] for row in [*conditions, previous]
        },
        "output_sha256": {name: digest(args.output / name) for name in files},
    }
    (args.output / "hook_analysis_manifest.json").write_text(
        json.dumps(provenance, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
