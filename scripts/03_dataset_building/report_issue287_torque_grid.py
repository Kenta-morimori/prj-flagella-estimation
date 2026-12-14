"""Build the #285 report figures from completed #287 2 s torque-grid archives."""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import shutil
from pathlib import Path
from urllib.parse import quote

import matplotlib.pyplot as plt
import numpy as np
import yaml
from analyze_issue287_hook_torque import (
    BEAD_COLORS,
    FLAG_COLORS,
    LENGTHS_NM,
    PN_NM,
    calculate_rows,
    campaign_commit,
    digest,
    experiment_comparison,
    plot_hook_distributions,
    plot_hook_timeseries,
    qc_row,
    read_condition,
    read_experiment,
    read_json,
    write_csv,
)
from matplotlib.lines import Line2D

DRIVES = (25, 50, 100, 200, 300)
METRICS = (
    ("positive_K_pNnm_per_rad", "Angular stiffness (pN·nm/rad)"),
    ("active_positive_ratio_rad", "Torque / stiffness (rad)"),
)
MARKERS = ("o", "s", "^", "D", "v", "P")
QC_LABELS = {
    "local_attach_first_rel_err": "付着直後の結合長",
    "hook_len_rel_err_max": "フック長",
    "flag_bond_rel_err_max": "べん毛結合長",
    "flag_bend_err_max_deg": "べん毛曲げ角",
    "flag_torsion_err_max_deg": "べん毛ねじれ角",
    "motor_force_balance_residual_ratio": "モーター力収支",
    "motor_torque_balance_residual_ratio": "モータートルク収支",
}


def qc_for_report(data, baseline, limits):
    row = qc_row(data, baseline, limits)
    failures = []
    if not row["finite_ok"]:
        failures.append("有限性")
    if data["gates"]["shape_body"]["any_fail"]:
        failures.append("菌体形状")
    failures.extend(QC_LABELS[item] for item in row["shape_excess"].split("/") if item)
    failures.extend(
        QC_LABELS[key]
        for key in (
            "motor_force_balance_residual_ratio",
            "motor_torque_balance_residual_ratio",
        )
        if not float(row[key]) <= float(limits[f"max_{key}"])
    )
    if bool(failures) == (row["screen_status"] == "pass"):
        raise ValueError(
            f"QC failure list contradicts evaluator status: {data['condition_id']}"
        )
    return {
        "nf": data["nf"],
        "drive_pNnm_per_motor": round(data["drive"]),
        "failed_items_ja": " / ".join(failures),
        **row,
    }


def collect_campaign(root, expected_drives):
    campaign = root / "campaign"
    manifest = read_json(campaign / "run_manifest.json")
    commit = campaign_commit(campaign)
    settings = yaml.safe_load(Path(manifest["campaign_config"]).read_text())
    evaluation_path = root / "evaluation" / "summary.csv"
    with evaluation_path.open(newline="", encoding="utf-8") as handle:
        evaluations = {r["condition_id"]: r for r in csv.DictReader(handle)}
    all_data = {}
    for record in manifest["conditions"]:
        condition_id = record["condition_id"]
        drive = round(float(record["axis_values"].get("motor_torque", 2e-19)) / PN_NM)
        data = read_condition(campaign, manifest, record, commit, expected_drive=drive)
        coordinate = data["nf"], drive
        if coordinate in all_data or data["phase_seed"] != 24:
            raise ValueError(f"Unexpected count, drive, or phase seed: {condition_id}")
        if data["execution"]["row_count"] != 500000:
            raise ValueError(f"Expected exactly 500,000 accepted steps: {condition_id}")
        qc = qc_for_report(
            data, evaluations[condition_id], settings["development_evaluation"]["qc"]
        )
        all_data[coordinate] = (data, qc)
    expected = {(count, drive) for count in range(1, 7) for drive in expected_drives}
    if set(all_data) != expected:
        raise ValueError(f"Unexpected campaign coverage in {campaign}")
    return all_data, {
        "fixed_commit": commit,
        "campaign_manifest_sha256": digest(campaign / "run_manifest.json"),
        "evaluation_summary_sha256": digest(evaluation_path),
    }


def plot_measured(axis, experiment, values):
    for radius, color in BEAD_COLORS.items():
        mask = experiment["bead"] == radius
        axis.scatter(
            experiment["torque"][mask],
            values[mask],
            s=4,
            alpha=0.24,
            color=color,
            lw=0,
            rasterized=True,
        )


def plot_model(axis, model, key):
    for count, (color, marker) in enumerate(
        zip(FLAG_COLORS, MARKERS, strict=True), start=1
    ):
        series = [row for row in model if row["nf"] == count]
        tau = [row["drive_pNnm_per_motor"] for row in series]
        mids = [row[f"{key}_p50"] for row in series]
        axis.plot(
            tau,
            [v if v is not None else np.nan for v in mids],
            color=color,
            marker=marker,
            lw=1.15,
            ms=3.4,
            zorder=4,
        )
        for t, row in zip(tau, series, strict=True):
            if row[f"{key}_p50"] is not None:
                axis.vlines(
                    t,
                    row[f"{key}_p05"],
                    row[f"{key}_p95"],
                    color=color,
                    lw=0.62,
                    zorder=3,
                )
    axis.set(xscale="log", yscale="log")
    torque_ticks = (1, 10, *DRIVES, 1000)
    axis.set_xticks(torque_ticks, [str(t) for t in torque_ticks])
    axis.grid(which="major", alpha=0.18)


def figure_legend(fig):
    handles = [
        Line2D([0], [0], ls="none", marker="o", color=color, label=f"{bead} nm bead")
        for bead, color in BEAD_COLORS.items()
    ]
    handles += [
        Line2D([0], [0], color=color, marker=marker, label=f"n={i}", lw=1, ms=3)
        for i, (color, marker) in enumerate(
            zip(FLAG_COLORS, MARKERS, strict=True), start=1
        )
    ]
    fig.legend(
        handles=handles, loc="outside lower center", ncols=5, fontsize=8, frameon=False
    )


def plot_torque_distribution(ax, experiment):
    edges = np.arange(-0.2, 3.701, 0.1)
    centers = edges[:-1] + 0.05
    groups = []
    for radius, color in BEAD_COLORS.items():
        samples = experiment[experiment["bead"] == radius]
        motors = np.unique(samples["motor"])
        fraction = np.stack(
            [
                np.histogram(
                    np.log10(samples["torque"][samples["motor"] == motor]), bins=edges
                )[0]
                / np.count_nonzero(samples["motor"] == motor)
                for motor in motors
            ]
        ).mean(axis=0)
        groups.append((radius, color, fraction))
    peak = max(fraction.max() for _, _, fraction in groups)
    for i, (radius, color, fraction) in enumerate(groups, start=1):
        width = 0.40 * fraction / peak
        ax.fill_betweenx(10**centers, i - width, i + width, color=color, alpha=0.56)
    for t in DRIVES:
        ax.axhline(t, color="#263141", ls="--", lw=0.6, alpha=0.6)
        ax.text(
            0.992,
            t,
            str(t),
            transform=ax.get_yaxis_transform(),
            ha="right",
            va="center",
            fontsize=7,
            color="#263141",
            bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.8},
        )
    ax.set(yscale="log", ylabel="Torque (pN·nm)", xlabel="Bead radius (nm)")
    ax.set_xticks(range(1, 4), list(BEAD_COLORS))
    ax.set_xlim(0.5, 3.5)
    ax.grid(axis="y", alpha=0.15)


def plot_fig5(experiment, model, path):
    fig = plt.figure(figsize=(11, 6.0), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=(1, 1.18))
    torque = fig.add_subplot(grid[0, :])
    plot_torque_distribution(torque, experiment)
    torque.set_title("A  Measured torque by bead radius", loc="left")
    k = experiment["EI"] * 1e30 / 60
    for i, ((key, label), values) in enumerate(
        zip(METRICS, (k, experiment["torque"] / k), strict=True)
    ):
        ax = fig.add_subplot(grid[1, i])
        plot_measured(ax, experiment, values)
        plot_model(ax, model, key)
        ax.set(xlabel="Torque (pN·nm per motor)", ylabel=label)
        ax.set_title(("B  " if i == 0 else "C  ") + "60 nm conversion", loc="left")
    figure_legend(fig)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def plot_fig6(experiment, model, path):
    fig, axes = plt.subplots(
        2, 3, figsize=(11, 5.45), sharex=True, sharey="row", layout="constrained"
    )
    for i, length in enumerate(LENGTHS_NM):
        k = experiment["EI"] * 1e30 / length
        axes[0, i].set_title(f"Length for EI conversion: {length} nm")
        for j, ((key, label), values) in enumerate(
            zip(METRICS, (k, experiment["torque"] / k), strict=True)
        ):
            ax = axes[j, i]
            plot_measured(ax, experiment, values)
            plot_model(ax, model, key)
            if i == 0:
                ax.set_ylabel(label)
            if j == 1:
                ax.set_xlabel("Torque (pN·nm per motor)")
                plt.setp(ax.get_xticklabels(), rotation=35, ha="right")
    figure_legend(fig)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def plot_bending_law(path):
    theta = np.linspace(45, 125, 321)
    active = theta <= 90
    angle = np.deg2rad(theta)
    fig, axes = plt.subplots(1, 2, figsize=(9, 2.6), sharex=True, layout="constrained")
    for ax, values, ylabel in zip(
        axes,
        (500 * np.sin(angle) * np.cos(angle), -500 * np.cos(2 * angle)),
        ("Restoring moment (pN·nm)", "Angular stiffness (pN·nm/rad)"),
        strict=True,
    ):
        ax.plot(theta[active], values[active], color="#144b6a", lw=1.5)
        ax.plot(
            theta[~active], np.zeros(np.count_nonzero(~active)), color="#774a38", lw=1.5
        )
        ax.axvline(90, color="#56636c", ls="--", lw=0.8)
        ax.set(xlabel="Hook angle (deg)", ylabel=ylabel)
        ax.grid(alpha=0.18)
    fig.savefig(path, dpi=170)
    plt.close(fig)


def markdown_table(headers, rows):
    head = "| " + " | ".join(headers) + " |"
    divider = "| " + " | ".join("---" for _ in headers) + " |"
    values = ["| " + " | ".join(map(str, row)) + " |" for row in rows]
    return "\n".join([head, divider, *values])


def model_summaries(model):
    lookup = {(r["nf"], r["drive_pNnm_per_motor"]): r for r in model}
    for drive in DRIVES:
        rows = [lookup[(count, drive)] for count in range(1, 7)]
        stiffness = [
            r["positive_K_pNnm_per_rad_p50"]
            for r in rows
            if r["positive_K_pNnm_per_rad_p50"] is not None
        ]
        ratio = [
            r["active_positive_ratio_rad_p50"]
            for r in rows
            if r["active_positive_ratio_rad_p50"] is not None
        ]
        active = [r["active_fraction"] * 100 for r in rows]
        nf3 = lookup[(3, drive)]["active_positive_ratio_rad_p50"]
        max_gap = (
            max((abs(v / nf3 - 1) * 100 for v in ratio), default=None) if nf3 else None
        )
        yield (
            drive,
            f"{min(stiffness):.1f}–{max(stiffness):.1f}" if stiffness else "—",
            f"{min(ratio):.4f}–{max(ratio):.4f}" if ratio else "—",
            f"{nf3:.4f}" if nf3 is not None else "—",
            f"{max_gap:.1f}%" if max_gap is not None else "—",
            f"{min(active):.1f}–{max(active):.1f}%",
        )


def torque_dependence(model):
    for count in range(1, 7):
        series = [r for r in model if r["nf"] == count]
        values = [
            (r["drive_pNnm_per_motor"], r["active_positive_ratio_rad_p50"])
            for r in series
            if r["active_positive_ratio_rad_p50"] is not None
        ]
        if len(values) == len(DRIVES):
            torque, ratio = np.asarray(values).T
            slope = f"{np.polyfit(np.log(torque), np.log(ratio), 1)[0]:.3f}"
        else:
            slope = "—"
        yield count, len(values), slope


def original_seed_comparison(source, model):
    with source.open(newline="", encoding="utf-8") as handle:
        previous = {
            float(row["torque_pNnm"]): row
            for row in csv.DictReader(handle)
            if float(row["dt_us"]) == 4 and row["geometry"] == "hex"
        }
    if set(previous) != set(DRIVES):
        raise ValueError("Expected the five original 4 µs hex drive points")
    for row in model:
        if row["nf"] != 3:
            continue
        drive = row["drive_pNnm_per_motor"]
        old = float(previous[drive]["active_positive_ratio_p50"])
        new = row["active_positive_ratio_rad_p50"]
        yield (
            drive,
            f"{old:.4f}",
            f"{new:.4f}" if new is not None else "—",
            f"{100 * (new / old - 1):+.1f}%" if new is not None else "—",
        )


def high_drive_motion(reused, primary, cases):
    if (
        reused["previous_analysis_module_sha256"]
        != primary["previous_analysis_module_sha256"]
        or reused["geometry"] != primary["geometry"]
        or reused["reference_overlap_um"] != 1.25
        or primary["reference_overlap_um"] != 1.25
    ):
        raise ValueError("The high-drive pair diagnostics use different methods")
    for drive, source in ((200, reused), (300, primary)):
        expected = {cases[(nf, drive)][0]["condition_id"]: nf for nf in range(1, 7)}
        observed = {row["condition_id"]: row for row in source["conditions"]}
        if set(observed) != set(expected) or source["analysis_window_start_s"] != 0.5:
            raise ValueError(
                f"High-drive motion has incorrect coverage at {drive} pN·nm"
            )
        for condition, nf in expected.items():
            row = observed[condition]
            if row["n_flagella"] != nf or len(row["pairs"]) != nf * (nf - 1) // 2:
                raise ValueError(
                    f"High-drive motion has an incorrect count: {condition}"
                )
            if not (
                abs(row["time_start_s"] - 0.5) < 1e-8
                and abs(row["time_end_s"] - 2.0) < 1e-8
            ):
                raise ValueError(
                    f"High-drive motion has an insufficient window: {condition}"
                )
            turns = row["distal_motion"]["net_turns"]
            lengths = [
                pair["max_rear_shared_um"]
                for pair in row["pairs"]
                if pair["max_rear_shared_um"] is not None
            ]
            yield {
                "drive_pNnm_per_motor": drive,
                "nf": nf,
                "resolved_distal_rotation_count": sum(v is not None for v in turns),
                "distal_net_turns": " / ".join(
                    f"{v:.2f}" if v is not None else "—" for v in turns
                ),
                "max_rear_shared_um": max(lengths, default=None),
                "qualifying_pair_count": sum(
                    pair["distal_shared_rotation"] is not None for pair in row["pairs"]
                ),
                "pair_count": len(row["pairs"]),
            }


def measurement_folds(model, measurements):
    for m in measurements:
        drive = m["drive_pNnm_per_motor"]
        if drive not in (200, 300) or m["bead_radius_nm"] != 250:
            continue
        experimental = m["T_over_K_rad_median"]
        model_values = [
            row["active_positive_ratio_rad_p50"]
            for row in model
            if row["drive_pNnm_per_motor"] == drive
            and row["active_positive_ratio_rad_p50"] is not None
        ]
        yield (
            drive,
            m["conversion_length_nm"],
            m["n_motor_records"],
            f"{experimental:.4f}" if experimental is not None else "—",
            f"{min(model_values) / experimental:.2f}–{max(model_values) / experimental:.2f}"
            if model_values and experimental
            else "—",
        )


def findings(model, rotation_rows):
    series = {
        nf: sorted(
            (row for row in model if row["nf"] == nf),
            key=lambda row: row["drive_pNnm_per_motor"],
        )
        for nf in range(1, 7)
    }
    increasing = 0
    for rows in series.values():
        ratios = [row["active_positive_ratio_rad_p50"] for row in rows]
        if all(ratio is not None for ratio in ratios) and np.all(np.diff(ratios) > 0):
            increasing += 1
    slopes = [float(slope) for _, _, slope in torque_dependence(model) if slope != "—"]
    slope_range = f"{min(slopes):.3f}〜{max(slopes):.3f}" if slopes else "算出なし"
    gaps = {nf: [] for nf in series}
    for nf, rows in series.items():
        for row, ref in zip(rows, series[3], strict=True):
            ratio = row["active_positive_ratio_rad_p50"]
            reference = ref["active_positive_ratio_rad_p50"]
            if ratio is not None and reference is not None:
                gaps[nf].append(100 * abs(ratio / reference - 1))
    single_gap = max(gaps[1], default=None)
    multiple_gap = max((gap for nf in range(2, 7) for gap in gaps[nf]), default=None)
    gap_summary = (
        f"同じ駆動での3本との差は、2〜6本で最大{multiple_gap:.2f}%、1本で最大{single_gap:.1f}%。"
        if single_gap is not None and multiple_gap is not None
        else ""
    )
    high_drive_counts = []
    for drive in (200, 300):
        qualifying = [
            row["nf"]
            for row in rotation_rows
            if row["drive_pNnm_per_motor"] == drive and row["qualifying_pair_count"]
        ]
        counts = "、".join(map(str, qualifying))
        high_drive_counts.append(
            f"{drive} pN·nm/本で{counts}本" if counts else f"{drive} pN·nm/本で0条件"
        )
    return (
        f"**フック応答。** 駆動に伴うT/K中央値の増加を、1〜6本のうち{increasing}種類の本数で確認した。"
        f"対数軸の傾きは{slope_range}。{gap_summary}この比較では曲げ係数を500 pN·nmに固定しており、"
        "正の局所角剛性の変化には保存姿勢の曲げ角が反映される。\n\n"
        f"**高トルク時の運動。** 後方共有長と遠位部の各1周を両方満たすペアは、"
        f"{'、'.join(high_drive_counts)}の条件で観察された。"
        "各ペアの成立は診断結果として扱い、設定トルクの採用判断には下記の共通QCを用いる。"
    )


def build_markdown(original, out, model, qc_rows, rotation_rows, measurements):
    text = (original / "report.md").read_text(encoding="utf-8")
    link_pattern = re.compile(r"\]\(([^)#]+)\)")
    repo_root = Path(__file__).resolve().parents[2]
    local_assets = {
        href
        for href in link_pattern.findall(text)
        if not href.startswith(("https://", "http://"))
    }
    source_links = {}
    for name in local_assets:
        path = Path(name)
        source = original / path
        if path.is_absolute() or not source.is_file():
            raise ValueError(f"Cannot preserve original report asset: {name}")
        if ".." in path.parts:
            # Repository source references stay in place when the report moves.
            source = source.resolve()
            if not source.is_relative_to(repo_root):
                raise ValueError(f"Original report link leaves the repository: {name}")
            relative_source = Path(os.path.relpath(source, out.resolve()))
            source_links[name] = quote(relative_source.as_posix())
            continue
        (out / path).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, out / path)
    text = link_pattern.sub(
        lambda match: f"]({source_links[match[1]]})"
        if match[1] in source_links
        else match[0],
        text,
    )

    failures = [
        (
            r["drive_pNnm_per_motor"],
            r["nf"],
            r["accepted_steps"],
            r["screen_status"].upper(),
            r["failed_items_ja"].replace(" / ", "、") or "—",
            f"{float(r['motor_torque_balance_residual_ratio']):.3f}",
        )
        for r in qc_rows
    ]
    comparisons = markdown_table(
        (
            "駆動",
            "正の局所角剛性の中央値範囲",
            "T/K中央値範囲",
            "3本のT/K",
            "同じ駆動での3本からの最大差",
            "曲げ項が有効な割合",
        ),
        model_summaries(model),
    )
    slopes = markdown_table(
        ("本数", "比を算出できた駆動点数", "log(T/K) 対 log(T) の傾き"),
        torque_dependence(model),
    )
    seed_comparison = markdown_table(
        ("駆動", "旧3本 seed 0", "今回の3本 seed 24", "比の差"),
        original_seed_comparison(original / "condition_verdicts.csv", model),
    )
    measured_comparison = markdown_table(
        ("駆動", "換算長（nm）", "独立モーター数", "実測T/K（rad）", "モデル／実測"),
        measurement_folds(model, measurements),
    )
    high_drive = markdown_table(
        (
            "駆動",
            "本数",
            "遠位部の正味回転数 F0〜F5",
            "最大後方共有長（µm）",
            "基準を満たすペア",
        ),
        (
            (
                row["drive_pNnm_per_motor"],
                row["nf"],
                row["distal_net_turns"],
                f"{row['max_rear_shared_um']:.3f}"
                if row["max_rear_shared_um"] is not None
                else "—",
                f"{row['qualifying_pair_count']}/{row['pair_count']}"
                if row["pair_count"]
                else "—",
            )
            for row in rotation_rows
        ),
    )
    qc_table = markdown_table(
        ("駆動", "本数", "受理ステップ", "共通QC", "不合格項目", "トルク収支残差最大"),
        failures,
    )
    passed = sum(r["screen_status"] == "pass" for r in qc_rows)
    section = f"""
## 7. 複数べん毛条件の検証

### 検証条件

hexでべん毛1〜6本を比較した。基準トルク25 pN·nm/本、位相seed 24、刻み4 µs、各2秒・50万ステップをそろえ、駆動を25・50・100・200・300 pN·nm/本とした。200の6条件は予約66を再利用し、残り24条件を新規計算した。フック応答の解析窓は0.5〜2秒。QCには全2秒を用いた。元レポートの3本（位相seed 0）は、今回の同じ位相seedでそろえた本数比較とは別の基準として参照する。 [完走条件と入力ハッシュ](torque_grid_manifest.json) · [Issue #287](https://github.com/Kenta-morimori/prj-flagella-estimation/issues/287)

### 結果の要約

{findings(model, rotation_rows)}

### トルク、フック曲げ角剛性、トルク／剛性

正の局所角剛性が得られた保存姿勢で曲げ角剛性とT/Kを集計した。曲げ項が有効な割合には、0.5〜2秒に保存した全姿勢を分母とした。以下の範囲は6本数の条件別中央値の最小と最大。駆動はpN·nm/本、角剛性はpN·nm/rad、T/Kはrad。 [条件別の統計](grid_hook_per_condition.csv) · [べん毛別の統計](grid_hook_per_flag.csv)

{comparisons}

5点がそろった本数では、対数軸で条件別T/K中央値の傾きを求めた。傾き1は正の局所角剛性がおおむね一定のときの参照値。各本数は1配置・1位相seedで、傾きは今回の軌跡の記述統計である。

{slopes}

同じhex・4 µsの旧3本と今回の3本のT/K中央値（rad）を照合した。「比の差」は旧3本を分母とする。 [旧3本の条件別判定表](condition_verdicts.csv)

{seed_comparison}

![Fig. 5の本数別比較](grid_fig5.png)

**Fig. 5. ビーズ半径別の実測トルクと、本数別の曲げ角剛性・T/K。** Aはビーズ半径別の実測トルクをモーター等重みで集計し、5つの駆動値を横線で示す。B、Cは60 nm換算の実測を1窓1点で表示する。モデルは本数別に中央値を結び、縦線は5〜95パーセンタイル。横軸はトルクの実値。

![Fig. 6の換算長感度](grid_fig6.png)

**Fig. 6. 実測換算長60・250・830 nmでの比較。** 上段は曲げ角剛性、下段はT/K。実測の各窓のトルクは丸めずに使い、同じモデル値を3列に表示する。 [駆動近傍の実測集計](grid_experiment_near_drive.csv)

高トルクの差の大きさは、半径250 nmビーズについて駆動の±10%に入る実測窓から算出した。モーターごとのT/K中央値を求め、その中央値で各本数のモデルT/K中央値を割った。表にはモデル6条件の最小と最大を示す。Fig. 5、6には全5,749窓を表示した。換算長は実測の$EI$から角剛性を得るための仮定で、拘束や負荷の差が残る。

{measured_comparison}

### 高トルクでの回転と後方部分束

200・300 pN·nm/本で遠位部の正味回転と後方共有長を求めた。複数本では、同じペアが後方共有長1.25 µm以上を保つ区間内に遠位部がそれぞれ正方向に1周したかを判定した。ペアごとの成立時刻は異なりうる。1本では単独回転を示す。 [条件別集計](grid_high_drive_motion.csv) · [200 pN·nmの判定根拠](grid_rear_pair_t200.json) · [300 pN·nmの判定根拠](grid_rear_pair_t300.json)

{high_drive}

### 完走とQC

全30条件を完走し、共通QCは{passed}/30条件が合格した。QC不合格は表に記録し、計算中の形状QCを停止条件にしていない。トルク収支残差の上限は0.02。局所応答の比較にはQC基準外の軌跡の診断も含む。 [QCの詳細](grid_qc.csv)

{qc_table}

### 追記部分の再現

同期済みの予約66と今回の2秒キャンペーンの軌跡、共通evaluatorの出力、元レポートの実測窓と条件表を使った。300 pN·nm/本の回転判定には `analyze_issue287_pairs.py --start-s 0.5` と予約66で使った判定コードを用いた。図表とMarkdownの生成には `report_issue287_torque_grid.py` を使った。入力と出力はSHA-256で照合できる。 [入出力manifest](torque_grid_manifest.json)

""".strip()
    anchor = "\n## Appendix A."
    if text.count(anchor) != 1:
        raise ValueError("Original Appendix A heading is missing or ambiguous")
    text = text.replace(anchor, "\n" + section + "\n\n## Appendix A.", 1)
    appendix = [
        "## Appendix B. 複数べん毛条件のフック応答",
        "",
        "### B.1 接続ばね長と2辺の経路長",
        "",
        "F0〜F5を識別し、接続ばね長と2辺の経路長を横並びで示す。図中の各べん毛の平均は0.5〜2秒。破線はモデル基準長250・830 nm。 [べん毛別の平均と分位点](grid_hook_per_flag.csv)",
        "",
    ]
    for i, drive in enumerate(DRIVES):
        appendix.extend(
            [
                f"![駆動{drive}の長さ時系列](grid_hook_length_t{drive:03}.png)",
                "",
                f"**Fig. B1{chr(97 + i)}. 駆動{drive} pN·nm/本のフック近傍長。** 上から1〜6本。左が接続ばね、右が2辺の経路。",
                "",
            ]
        )
    appendix.extend(
        [
            "### B.2 角度応答とべん毛別の分布",
            "",
            "![90度の両側の曲げ応答](grid_hook_law.png)",
            "",
            "**Fig. B2a. フックの角度則。** 90°の両側の復元モーメントと角剛性。",
            "",
        ]
    )
    for i, drive in enumerate(DRIVES):
        appendix.extend(
            [
                f"![駆動{drive}の角度と長さ分布](grid_hook_distributions_t{drive:03}.png)",
                "",
                f"**Fig. B2{chr(98 + i)}. 駆動{drive} pN·nm/本の角度と長さ分布。** 各行は個別のべん毛。点は中央値、線は5〜95パーセンタイル。基準線は90°、250 nm、830 nm。",
                "",
            ]
        )
    (out / "report.md").write_text(
        text.rstrip() + "\n\n" + "\n".join(appendix), encoding="utf-8"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sweep", type=Path, required=True)
    parser.add_argument("--reservation-66", type=Path, required=True)
    parser.add_argument("--original", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--high-drive-motion", type=Path, required=True)
    args = parser.parse_args()
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    primary, primary_prov = collect_campaign(args.sweep, (25, 50, 100, 300))
    reused, reused_prov = collect_campaign(args.reservation_66, (200,))
    cases = primary | reused
    original_manifest = read_json(args.original / "manifest.json")
    exp_file = args.original / "experiment_windows.csv"
    old_verdicts = args.original / "condition_verdicts.csv"
    for path in (exp_file, old_verdicts):
        if digest(path) != original_manifest["output_sha256"][path.name]:
            raise ValueError(f"Source hash differs from #285: {path.name}")
    experiment = read_experiment(exp_file)
    rows = []
    qc_rows = []
    model = []
    for drive in DRIVES:
        selected = [cases[(nf, drive)] for nf in range(1, 7)]
        conditions = [case[0] for case in selected]
        summaries = [
            row
            for case in conditions
            for row in calculate_rows(case, "issue287", 0.5, 2.0)
        ]
        rows.extend(summaries)
        model.extend(row for row in summaries if row["flag_id"] == "all")
        qc_rows.extend(case[1] for case in selected)
        plot_hook_timeseries(
            conditions, out / f"grid_hook_length_t{drive:03}.png", annotate_means=True
        )
        plot_hook_distributions(
            summaries, out / f"grid_hook_distributions_t{drive:03}.png"
        )
    write_csv(out / "grid_hook_per_flag.csv", rows)
    write_csv(out / "grid_hook_per_condition.csv", model)
    write_csv(out / "grid_qc.csv", qc_rows)
    measurements = [
        {"drive_pNnm_per_motor": drive, **row}
        for drive in DRIVES
        for row in experiment_comparison(experiment, drive=drive)
    ]
    write_csv(out / "grid_experiment_near_drive.csv", measurements)
    plot_fig5(experiment, model, out / "grid_fig5.png")
    plot_fig6(experiment, model, out / "grid_fig6.png")
    plot_bending_law(out / "grid_hook_law.png")
    reused_motion = args.reservation_66 / "rear_pair_rotation.json"
    rotation_rows = list(
        high_drive_motion(
            read_json(reused_motion), read_json(args.high_drive_motion), cases
        )
    )
    write_csv(out / "grid_high_drive_motion.csv", rotation_rows)
    for source, drive in ((reused_motion, 200), (args.high_drive_motion, 300)):
        shutil.copy2(source, out / f"grid_rear_pair_t{drive}.json")
    build_markdown(args.original, out, model, qc_rows, rotation_rows, measurements)
    files = [
        out / "report.md",
        *sorted(out.glob("grid_*.csv")),
        *sorted(out.glob("grid_*.png")),
        *sorted(out.glob("grid_*.json")),
    ]
    provenance = {
        "window_s": [0.5, 2.0],
        "completed_conditions": len(cases),
        "sweep": primary_prov,
        "reservation_66": reused_prov,
        "input_archive_files": {
            data["condition_id"]: data["provenance"] for data, _ in cases.values()
        },
        "experiment_windows_sha256": digest(exp_file),
        "original_report_md_sha256": digest(args.original / "report.md"),
        "original_condition_verdicts_sha256": digest(old_verdicts),
        "output_sha256": {path.name: digest(path) for path in files},
    }
    (out / "torque_grid_manifest.json").write_text(
        json.dumps(provenance, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
