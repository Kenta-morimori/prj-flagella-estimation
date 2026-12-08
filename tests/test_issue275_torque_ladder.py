"""Validate the torque-only ladder and its opt-in diagnostic output."""

import csv
from dataclasses import asdict
from pathlib import Path

import numpy as np
import pytest

from sim_swim.analysis.multi_run_campaign import (
    build_campaign_conditions,
    load_yaml,
    normalize_campaign_config,
)
from sim_swim.analysis.parallel_job import (
    build_plan,
    load_parallel_job,
    resolve_execution,
)
from sim_swim.sim.core import Simulator
from sim_swim.sim.params import SimulationConfig

ROOT = Path(__file__).resolve().parents[1]
JOBS = ROOT / "conf/phase2_parallel/issue275_diffusive_torque"
TORQUES = {1: 2.5e-20, 2: 5e-20, 4: 1e-19, 8: 2e-19, 10: 2.5e-19, 12: 3e-19}


def condition_configs(path):
    raw = load_yaml(path)
    config = normalize_campaign_config(raw)
    base = SimulationConfig.from_dict(load_yaml(ROOT / config["base_config"]))
    return {
        row["condition_id"]: base.with_overrides(row["config_overrides"])
        for row in build_campaign_conditions(config)
    }


@pytest.mark.parametrize(
    "job_name,duration,conditions_by_dt",
    [
        ("job.yaml", 0.04, {4e-6: (10000, {2, 4, 8, 12})}),
        ("step_check_job.yaml", 0.04, {2e-6: (20000, {2, 4, 8, 12})}),
        ("long_duration_job.yaml", 2.0, {4e-6: (500000, {4, 12})}),
        ("long_duration_remaining_job.yaml", 2.0, {4e-6: (500000, {2, 8})}),
        ("long_duration_4x_job.yaml", 2.0, {4e-6: (500000, {4})}),
        (
            "high_torque_short_screen_job.yaml",
            0.04,
            {4e-6: (10000, {10}), 2e-6: (20000, {10})},
        ),
        ("high_torque_2s_job.yaml", 2.0, {4e-6: (500000, {10, 12})}),
        (
            "coarse_torque_2s_job.yaml",
            2.0,
            {4e-6: (500000, {12}), 40e-6: (50000, {1, 4, 8, 10, 12})},
        ),
    ],
)
def test_torque_jobs_change_only_drive_and_diagnostic_settings(
    job_name, duration, conditions_by_dt, tmp_path
):
    job = load_parallel_job(JOBS / job_name)
    config = condition_configs(job.configs[0])
    baseline = condition_configs(
        ROOT / "conf/phase2_multi_run/2010_diffusive_nonhex_hex_2s_issue275.yaml"
    )
    plan = build_plan(job, resolve_execution(job, None), tmp_path)
    expected_conditions = {
        (geom, level, dt)
        for geom in ("nonhex", "hex")
        for dt, (_, levels) in conditions_by_dt.items()
        for level in levels
    }
    assert plan["execution"]["max_workers"] == min(8, len(expected_conditions))
    assert plan["execution"]["worker_policy"] == "cs10_qualified"
    assert len({cell["output_dir"] for cell in plan["configs"]}) == len(
        expected_conditions
    )
    observed = set()
    for name in job.condition_ids:
        geom, torque_level, *_ = name.split("_")
        level = int(torque_level[1:-1])
        cfg = config[name]
        dt = round(cfg.dt_s, 10)
        observed.add((geom, level, dt))
        cfg.validate_time_scaling()
        assert cfg.motor_torque_Nm == TORQUES[level]
        assert cfg.torque_for_forces_Nm == cfg.reference_torque_Nm == 2.5e-20
        assert cfg.time.duration_s == pytest.approx(duration)
        assert cfg.total_steps == conditions_by_dt[dt][0]
        assert cfg.output.force_window_diagnostics and cfg.output.rotation_diagnostics
        ref = next(v for k, v in baseline.items() if k.startswith(geom + "_"))
        actual, expected = asdict(cfg), asdict(ref)
        actual.pop("time")
        expected.pop("time")
        actual["motor"]["torque_Nm"] = expected["motor"]["torque_Nm"]
        actual["motor"]["allow_reference_torque_mismatch"] = False
        actual["output"]["force_window_diagnostics"] = False
        assert actual == expected
    assert observed == expected_conditions


def test_force_windows_include_terminal_partial_bin_without_affecting_trajectory(
    tmp_path,
):
    cfg = condition_configs(
        ROOT / "conf/phase2_multi_run/2010_diffusive_torque_40ms_issue275.yaml"
    )["hex_t12x_dt4us"]
    control = cfg.with_overrides({"output": {"force_window_diagnostics": False}})
    runs = []
    for name, config in (("enabled", cfg), ("disabled", control)):
        destination = tmp_path / name
        states = Simulator(config).run(
            54.8 * cfg.dt_s,
            step_summary_dir=destination,
            output_policy="compact",
        )
        runs.append(states)
    assert len(runs[0]) == len(runs[1])
    for recorded, reference in zip(*runs, strict=True):
        np.testing.assert_array_equal(
            recorded.bead_positions_um, reference.bead_positions_um
        )
    output = "force_window_diagnostics.csv"
    assert not (tmp_path / "disabled" / output).exists()
    with (tmp_path / "enabled" / output).open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert [int(row["accepted_steps"]) for row in rows] == [25, 25, 5]
    assert [float(row["end_s"]) for row in rows] == pytest.approx(
        [100e-6, 200e-6, 220e-6]
    )
    assert rows[1]["start_s"] == rows[0]["end_s"]
    for row in rows:
        key = "body_motor_axial_torque_Nm"
        assert (
            float(row[f"{key}_min"])
            <= float(row[f"{key}_mean"])
            <= float(row[f"{key}_max"])
        )
        assert (
            row["motor_torque_balance_residual_ratio_valid_steps"]
            == row["accepted_steps"]
        )
