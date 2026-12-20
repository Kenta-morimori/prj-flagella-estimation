"""Combine separately verified length/count archives for features and replay."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np

from sim_swim.analysis.archive_swim_features import (
    MAX_FIT_ROTATION_RAD,
    PAIR_WIDTH_UM,
    WOBBLE_WINDOW_S,
    load_uniform_archive,
    motion_series,
    read_internal_phase,
    sampling_adjusted_lab_spin,
    window_summaries,
)
from sim_swim.analysis.flagella_length_count import sha256
from sim_swim.analysis.model_development_evaluation import collect_rows
from sim_swim.analysis.multi_run_campaign import load_yaml
from sim_swim.model.builder import ModelBuilder
from sim_swim.sim.params import SimulationConfig


def _write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _write_json(path: Path, data: dict[str, Any]) -> None:
    path.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


def _qc_diagnostic_details(source: Path) -> dict[str, Any]:
    """Preserve all-step QC occurrence counts and the timing of large excursions."""
    summary = json.loads((source / "run_summary.json").read_text(encoding="utf-8"))
    row_count = summary["execution"]["row_count"]
    all_steps = (
        summary["sampling"].get("episode_definition")
        == "every internal step aggregated online"
    )
    details: dict[str, Any] = {
        "qc_internal_step_count": row_count if all_steps else None
    }
    for gate in ("finite", "shape_nonbody", "shape_body"):
        record = summary["gates"][gate]
        count = record.get("observed_fail_sample_count")
        details.update(
            {
                f"{gate}_failed_observed_samples": count,
                f"{gate}_failed_step_fraction": count / row_count
                if all_steps and row_count and count is not None
                else None,
                f"{gate}_first_fail_s": record.get("first_observed_fail_t_s"),
                f"{gate}_last_fail_s": record.get("last_observed_fail_t_s"),
                f"{gate}_final_pass": record.get("final_pass"),
            }
        )
    for metric in (
        "flag_bond_rel_err_max",
        "flag_torsion_err_max_deg",
        "body_spring_max_stretch_ratio",
        "motor_reaction_transverse_residual_ratio_max",
    ):
        details[f"{metric}_t_s"] = summary["extrema"].get(metric, {}).get("t_s")
    return details


def _sources(config_path: Path, run: Path, *, reference: bool):
    config = load_yaml(config_path)
    qc, provenance = collect_rows(config=config, run_dirs=[run])
    source_manifest = run / "run_manifest.json"
    manifest = json.loads(source_manifest.read_text(encoding="utf-8"))
    by_id = {row["condition_id"]: row for row in qc}
    with (run / "summary.csv").open(encoding="utf-8", newline="") as handle:
        summaries = {row["condition_id"]: row for row in csv.DictReader(handle)}
    for record in manifest["conditions"]:
        source_id = record["condition_id"]
        if reference and not source_id.endswith("__ref25"):
            continue
        base = SimulationConfig.from_dict(load_yaml(Path(manifest["base_config"])))
        cfg = base.with_overrides(record["config_overrides"])
        yield (
            cfg,
            record,
            by_id[source_id],
            summaries[source_id],
            run / "conditions" / source_id,
            source_manifest,
            provenance[0]["git"]["commit"],
        )


def _comparison_plot(rows, fields, path: Path):
    ncols = min(2, len(fields))
    nrows = (len(fields) + ncols - 1) // ncols
    fig, ax_array = plt.subplots(
        nrows, ncols, figsize=(6.2 * ncols, 3.9 * nrows), squeeze=False
    )
    for ax, (field, label) in zip(ax_array.flat, fields):
        for length in sorted({row["axis_length_target_over_b"] for row in rows}):
            group = sorted(
                [row for row in rows if row["axis_length_target_over_b"] == length],
                key=lambda r: r["n_flagella"],
            )
            ax.plot(
                [row["n_flagella"] for row in group],
                [row[field] for row in group],
                marker="o",
                label=f"{length:g}b",
            )
        ax.set(xlabel="Flagella count", ylabel=label, xticks=range(1, 7))
        ax.grid(alpha=0.3)
        ax.legend()
    for ax in list(ax_array.flat)[len(fields) :]:
        ax.set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def _panels(series_by_condition, path: Path, *, field: str, label: str, spin=False):
    fig, axes = plt.subplots(
        3, 6, figsize=(20, 9), sharex=True, sharey=True, squeeze=False
    )
    for key, series in series_by_condition:
        ax = axes[key["grid_row_index"], key["n_flagella"] - 1]
        ax.set_title(f"{key['axis_length_target_over_b']:g}b, nf={key['n_flagella']}")
        times = series["times_s"]
        values = series[field]
        if len(values) == len(times) - 1:
            times = times[1:]
        if spin:
            valid = np.isfinite(values)
            values = np.where(
                valid, np.cumsum(np.where(valid, values, 0), axis=0), np.nan
            )
        if values.size == 0:
            ax.text(0.5, 0.5, "N/A", transform=ax.transAxes, ha="center", va="center")
            continue
        stride = max(1, len(values) // 1000)
        ax.plot(times[::stride], values[::stride], linewidth=0.8)
        ax.grid(alpha=0.2)
    fig.supxlabel("Time (s)")
    fig.supylabel(label)
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)


def _flag_rotation_plot(
    rows: list[dict[str, Any]], cell_rows: list[dict[str, Any]], path: Path
):
    fig, axes = plt.subplots(3, 6, figsize=(20, 9), sharey=True, squeeze=False)
    by_id = {row["condition_id"]: row for row in cell_rows}
    for cid, cell in by_id.items():
        ax = axes[cell["grid_row_index"], cell["n_flagella"] - 1]
        flags = sorted(
            (row for row in rows if row["condition_id"] == cid),
            key=lambda row: row["flag_id"],
        )
        x = np.array([row["flag_id"] for row in flags]) + 1
        ax.plot(x, [row["flag_lab_speed_rev_s"] for row in flags], "o-", label="Lab")
        ax.plot(
            x,
            [row["flag_relative_speed_rev_s"] for row in flags],
            "s-",
            label="Body relative",
        )
        ax.plot(
            x,
            [row["internal_relative_on_common_speed_rev_s"] for row in flags],
            "d--",
            label="Internal relative (common valid time)",
        )
        ax.axhline(
            cell["body_roll_speed_rev_s"],
            color="black",
            linestyle="--",
            label="Body roll",
        )
        ax.set_title(f"{cell['axis_length_target_over_b']:g}b, nf={cell['n_flagella']}")
        ax.set_xticks(x)
        ax.grid(alpha=0.2)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=4)
    fig.supxlabel("Flagellum ID", y=0.05)
    fig.supylabel("Signed rotation speed (rev/s, about each object's own axis)")
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.savefig(path, dpi=140)
    plt.close(fig)


def _differences(rows: list[dict[str, Any]], fields: list[str]) -> list[dict[str, Any]]:
    """Adjacent-count and adjacent-length effects, with interaction contrasts."""
    cells = {(row["axis_length_target_over_b"], row["n_flagella"]): row for row in rows}
    differences = []
    for field in fields:
        for length in (2.5, 5.0, 7.5):
            for nf in range(1, 6):
                delta = cells[length, nf + 1][field] - cells[length, nf][field]
                differences.append(
                    dict(
                        feature=field,
                        comparison="count_increment",
                        axis_length_from=length,
                        axis_length_to=length,
                        nf_from=nf,
                        nf_to=nf + 1,
                        difference=delta,
                    )
                )
        for low, high in ((2.5, 5.0), (5.0, 7.5)):
            for nf in range(1, 7):
                delta = cells[high, nf][field] - cells[low, nf][field]
                differences.append(
                    dict(
                        feature=field,
                        comparison="length_increment",
                        axis_length_from=low,
                        axis_length_to=high,
                        nf_from=nf,
                        nf_to=nf,
                        difference=delta,
                    )
                )
            for nf in range(1, 6):
                delta = (cells[high, nf + 1][field] - cells[high, nf][field]) - (
                    cells[low, nf + 1][field] - cells[low, nf][field]
                )
                differences.append(
                    dict(
                        feature=field,
                        comparison="count_by_length_difference",
                        axis_length_from=low,
                        axis_length_to=high,
                        nf_from=nf,
                        nf_to=nf + 1,
                        difference=delta,
                    )
                )
    return differences


def compare_archives(
    *,
    reference_config: Path,
    reference_run: Path,
    campaign_config: Path,
    new_run: Path,
    output: Path,
    reuse_audit: Path | None = None,
) -> dict[str, Any]:
    """Evaluate both original contracts independently, then build an archive comparison."""
    output.mkdir(parents=True, exist_ok=True)
    replay_input = output / "replay_input"
    replay_input.mkdir(exist_ok=True)
    series_dir = output / "series"
    series_dir.mkdir(exist_ok=True)
    reuse = {}
    if reuse_audit is not None:
        audit = json.loads(reuse_audit.read_text(encoding="utf-8"))
        if (
            sha256(reference_run / "run_manifest.json")
            != audit["reference_run_manifest_sha256"]
        ):
            raise ValueError("Reference campaign manifest differs from reuse audit")
        if (
            sha256(reference_run / "job_manifest.json")
            != audit["reference_job_manifest_sha256"]
        ):
            raise ValueError("Reference job manifest differs from reuse audit")
        reuse = {item["condition_id"]: item for item in audit["reusable_conditions"]}
    samples = [
        *_sources(campaign_config, new_run, reference=False),
        *_sources(reference_config, reference_run, reference=True),
    ]
    cell_rows, flag_rows, pair_rows, qc_rows = [], [], [], []
    replay_rows, replay_records, plotted = [], [], []
    duration = None
    for cfg, record, qc, summary, source, source_manifest, commit in samples:
        n = cfg.flagella.n_beads_per_flagellum
        nf = cfg.flagella.n_flagella
        target_length = (n - 1) * 0.5
        row_index = (6, 11, 16).index(n)
        cid = f"l{target_length:.1f}".replace(".", "p") + f"__nf{nf:02d}"
        archive = source / "state_archive.npz"
        rotation = source / "rotation_diagnostics.csv"
        archive_sha = sha256(archive)
        rotation_sha = sha256(rotation)
        if n == 16 and reuse:
            expected = reuse[record["condition_id"]]
            if (
                archive_sha != expected["archive_sha256"]
                or rotation_sha != expected["rotation_sha256"]
            ):
                raise ValueError(f"Source archive changed after reuse audit: {source}")
        sample_duration = float(cfg.total_steps * cfg.dt_s)
        if duration is not None and not np.isclose(
            duration, sample_duration, atol=1e-9
        ):
            raise ValueError("Conditions must share an observation time")
        duration = sample_duration
        times, coordinates = load_uniform_archive(
            archive, cfg.output.archive_interval_s, duration
        )
        model = ModelBuilder(cfg).build()
        if coordinates.shape[1:] != model.positions_m.shape:
            raise ValueError(f"Archive topology mismatch: {source}")
        axis_length_um = float(
            np.mean(
                [
                    np.linalg.norm(coordinates[0, ids[-1]] - coordinates[0, ids[0]])
                    for ids in model.flagella_indices
                ]
            )
        )
        key = {
            "condition_id": cid,
            "n_flagella": nf,
            "n_beads_per_flagellum": n,
            "axis_length_target_over_b": target_length,
            "axis_length_initial_um": axis_length_um,
            "phase_seed": cfg.seed.phase_seed,
            "grid_row_index": row_index,
            "source_reused": n == 16,
        }
        print(f"Analyzing {cid}: {len(times)} samples", flush=True)
        data = motion_series(times, coordinates, model)
        internal = read_internal_phase(rotation, times, nf, cfg.dt_s)
        cells, flags, pairs = window_summaries(
            data,
            condition=key,
            duration=duration,
            axis_length_um=axis_length_um,
            internal=internal,
        )
        cell_rows.extend(cells)
        flag_rows.extend(flags)
        pair_rows.extend(pairs)
        qc_rows.append(
            dict(
                qc,
                **_qc_diagnostic_details(source),
                **{k: v for k, v in key.items() if k != "condition_id"},
                condition_id=cid,
            )
        )
        series_file = series_dir / f"{cid}.npz"
        np.savez_compressed(
            series_file,
            **data,
            internal_relative_rev=internal,
            flag_lab_sampling_adjusted_rev=sampling_adjusted_lab_spin(
                data["flag_lab_rev"], data["flag_relative_rev"], internal
            ),
        )
        # Keep only series needed for plotting; the complete series are on disk.
        plotted.append(
            (
                key,
                {
                    field: data[field]
                    for field in (
                        "times_s",
                        "body_flagella_angle_deg",
                        "body_roll_rev",
                        "flag_relative_rev",
                        "flag_lab_rev",
                        "posture_deg",
                        "lateral_um",
                        "forward_speed_um_s",
                        "path_speed_um_s",
                        "distal_relative_rev",
                        "pair_shared_um",
                    )
                },
            )
        )
        replay_rows.append(
            dict(
                summary,
                condition_id=cid,
                condition_label=f"L={target_length:g}b, nf={nf}",
                grid_row_index=row_index,
                grid_col_index=nf - 1,
                grid_row_label=f"{target_length:g}b",
                grid_col_label=f"nf={nf}",
                development_evaluation_status="diagnostic_only",
            )
        )
        replay_records.append(
            dict(
                record,
                condition_id=cid,
                source_condition_id=record["condition_id"],
                output_dir=str(source.resolve()),
                source_git_commit=commit,
                source_run_manifest=str(source_manifest.resolve()),
                source_run_manifest_sha256=sha256(source_manifest),
                source_reused=n == 16,
                artifact_sha256={
                    "state_archive.npz": archive_sha,
                    "rotation_diagnostics.csv": rotation_sha,
                },
            )
        )
    expected_conditions = {
        f"l{length:.1f}".replace(".", "p") + f"__nf{nf:02d}"
        for length in (2.5, 5.0, 7.5)
        for nf in range(1, 7)
    }
    if (
        len(replay_records) != 18
        or {rec["condition_id"] for rec in replay_records} != expected_conditions
    ):
        raise ValueError("Expected the complete 3-length by 6-count comparison")
    replay_rows.sort(key=lambda row: (row["grid_row_index"], row["grid_col_index"]))
    _write_csv(replay_input / "summary.csv", replay_rows)
    _write_json(
        replay_input / "run_manifest.json",
        {
            "kind": "archive_comparison_replay",
            "base_config": load_yaml(campaign_config)["base_config"],
            "condition_order": [row["condition_id"] for row in replay_rows],
            "conditions": replay_records,
        },
    )
    _write_csv(output / "condition_features.csv", cell_rows)
    _write_csv(output / "flagella_features.csv", flag_rows)
    _write_csv(output / "pair_features.csv", pair_rows)
    _write_csv(output / "qc_summary.csv", qc_rows)
    main_window = "main" if duration >= 2.0 - 1e-8 else "all"
    main_rows = [row for row in cell_rows if row["window"] == main_window]
    _write_csv(
        output / "comparison_differences.csv",
        _differences(
            main_rows,
            [
                "forward_speed_um_s",
                "path_speed_um_s",
                "posture_deg_rms",
                "lateral_um_rms",
                "posture_frequency_hz",
                "lateral_frequency_hz",
                "body_flagella_angle_deg_mean",
                "body_roll_speed_rev_s",
                "flag_lab_mean_speed_rev_s",
                "flag_relative_mean_speed_rev_s",
                "distal_relative_mean_speed_rev_s",
                "mean_pair_shared_length_um",
                "mean_pair_shared_fraction",
                "longest_pair_shared_s",
            ],
        ),
    )
    _comparison_plot(
        main_rows,
        [
            ("forward_speed_um_s", "Forward speed (µm/s)"),
            ("path_speed_um_s", "Path speed (µm/s)"),
            ("posture_deg_rms", "Body-axis wobble RMS (°)"),
            ("lateral_um_rms", "Centroid wobble RMS (µm)"),
        ],
        output / "propulsion_wobble.png",
    )
    _comparison_plot(
        main_rows,
        [
            ("body_roll_speed_rev_s", "Body roll (rev/s)"),
            ("flag_lab_mean_speed_rev_s", "Mean flagellar lab spin (rev/s)"),
            (
                "flag_relative_mean_speed_rev_s",
                "Mean body-relative flagellar spin (rev/s)",
            ),
            ("distal_relative_mean_speed_rev_s", "Mean distal relative spin (rev/s)"),
        ],
        output / "rotations.png",
    )
    _comparison_plot(
        main_rows,
        [
            (
                "internal_relative_mean_speed_rev_s",
                "Internal-step relative spin (rev/s)",
            ),
            (
                "archive_relative_max_abs_fractional_error",
                "Max fractional archive/internal difference",
            ),
            (
                "flag_lab_sampling_adjusted_mean_speed_rev_s",
                "Sampling-adjusted lab estimate (rev/s)",
            ),
            (
                "internal_common_valid_fraction_min",
                "Min per-flag common-valid time fraction",
            ),
        ],
        output / "rotation_precision.png",
    )
    _flag_rotation_plot(
        [row for row in flag_rows if row["window"] == main_window],
        main_rows,
        output / "per_flag_rotation.png",
    )
    _comparison_plot(
        main_rows,
        [
            ("posture_frequency_hz", "Posture wobble frequency (Hz)"),
            ("lateral_frequency_hz", "Centroid wobble frequency (Hz)"),
        ],
        output / "wobble_frequency.png",
    )
    _comparison_plot(
        main_rows,
        [
            ("body_flagella_angle_deg_mean", "Mean axis angle (°)"),
            ("mean_pair_shared_length_um", "Mean pair shared length (µm)"),
            ("mean_pair_shared_fraction", "Mean pair shared fraction"),
            ("longest_pair_shared_s", "Longest same-pair interval (s)"),
        ],
        output / "axes_bundle.png",
    )
    _comparison_plot(
        main_rows,
        [
            ("body_flagella_angle_initial_deg", "Initial PCA axis angle (°)"),
            (
                "body_flagella_angle_mean_minus_initial_deg",
                "Mean minus initial axis angle (°)",
            ),
        ],
        output / "axis_initial_offset.png",
    )
    _comparison_plot(
        qc_rows,
        [
            ("flag_bond_rel_err_max", "Max flag bond relative error"),
            ("flag_torsion_err_max_deg", "Max flag torsion error (°)"),
            (
                "motor_reaction_axial_residual_ratio_max",
                "Max axial reaction residual ratio",
            ),
            (
                "motor_reaction_transverse_residual_ratio_max",
                "Max transverse reaction residual ratio",
            ),
        ],
        output / "qc_diagnostics.png",
    )
    _comparison_plot(
        qc_rows,
        [
            (
                "shape_nonbody_failed_step_fraction",
                "Nonbody shape threshold step fraction",
            ),
            ("shape_body_failed_step_fraction", "Body shape threshold step fraction"),
        ],
        output / "qc_excursion_frequency.png",
    )
    for field, label, spin in [
        ("forward_speed_um_s", "Signed axial forward speed (µm/s)", False),
        ("path_speed_um_s", "Path speed (µm/s)", False),
        ("body_flagella_angle_deg", "Body–mean flagellar axis angle (°)", False),
        ("body_roll_rev", "Body roll (rev)", True),
        ("flag_relative_rev", "Each flagellum relative spin (rev)", True),
        ("flag_lab_rev", "Each flagellum lab spin (rev)", True),
        ("distal_relative_rev", "Each distal segment relative spin (rev)", True),
        ("posture_deg", "Body axis wobble (°)", False),
        ("lateral_um", "Centroid lateral displacement (µm)", False),
        ("pair_shared_um", "Pair shared length (µm)", False),
    ]:
        _panels(
            plotted,
            output / f"{field}_timeseries.png",
            field=field,
            label=label,
            spin=spin,
        )
    (output / "run.log").write_text(
        f"Compared {len(samples)} verified conditions, duration {duration:g} s, main window {main_window}.\n",
        encoding="utf-8",
    )
    result = {
        "condition_count": len(samples),
        "duration_s": duration,
        "main_window": main_window,
        "wobble_local_mean_window_s": WOBBLE_WINDOW_S,
        "pair_width_rms_um": PAIR_WIDTH_UM,
        "rotation_max_increment_rad": MAX_FIT_ROTATION_RAD,
        "distal_beads": 5,
        "sources": replay_records,
        "sha256": {
            str(path.relative_to(output)): sha256(path)
            for path in sorted(output.rglob("*"))
            if path.is_file() and path.name != "manifest.json"
        },
    }
    _write_json(output / "manifest.json", result)
    return result


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-config", type=Path, required=True)
    parser.add_argument("--reference-run", type=Path, required=True)
    parser.add_argument("--campaign-config", type=Path, required=True)
    parser.add_argument("--new-run", type=Path, required=True)
    parser.add_argument("--reuse-audit", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    manifest = compare_archives(**vars(args))
    print(f"Compared {manifest['condition_count']} conditions: {args.output}")


if __name__ == "__main__":
    main()
