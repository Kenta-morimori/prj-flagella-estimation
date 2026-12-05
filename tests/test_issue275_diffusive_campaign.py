"""Guard the matched-geometry standard diffusive comparison for Issue #275."""

import json
from dataclasses import asdict
from pathlib import Path

import numpy as np
import pytest
import yaml

from sim_swim.analysis import model_development_evaluation as evaluation
from sim_swim.analysis.model_development_evaluation import _development_contract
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
from sim_swim.model.builder import ModelBuilder
from sim_swim.sim.core import Simulator
from sim_swim.sim.params import SimulationConfig

ROOT = Path(__file__).resolve().parents[1]
JOB_DIR = ROOT / "conf/phase2_parallel/issue263_2010_diffusive_baseline"


def campaign_configs(job_name):
    job = load_parallel_job(JOB_DIR / job_name)
    raw = load_yaml(job.configs[0])
    campaign = normalize_campaign_config(raw)
    base = SimulationConfig.from_dict(load_yaml(ROOT / campaign["base_config"]))
    records = build_campaign_conditions(campaign)
    return job, raw, [base.with_overrides(r["config_overrides"]) for r in records]


@pytest.mark.parametrize(
    "job_name,duration,steps,stage",
    [
        ("job.yaml", 0.12, 30000, "short_screen"),
        ("long_duration_job.yaml", 2.0, 500000, "long_duration"),
    ],
)
def test_matched_geometry_and_parallel_plan(job_name, duration, steps, stage, tmp_path):
    job, raw, configs = campaign_configs(job_name)
    contract = _development_contract(raw)
    assert contract["stage"] == stage
    assert contract["expected_condition_count"] == 2
    assert contract["accepted_source_campaigns"] == [
        str(job.configs[0].relative_to(ROOT))
    ]
    assert contract["qc"]["required_gates"] == [
        "finite",
        "shape_body",
        "hook_length",
        "flag",
        "motor",
    ]
    assert job.max_workers == "auto" and job.worker_policy == "cs10_qualified"
    assert job.preflight == "geometry_all_conditions"
    plan = build_plan(job, resolve_execution(job, None), tmp_path / "plan")
    assert plan["execution"]["max_workers"] == 2
    assert set(plan["execution"]["thread_environment"].values()) == {"1"}
    assert [r["condition_id"] for r in plan["configs"]] == [
        "nonhex_as000_ps000",
        "hex_slots024_ps000",
    ]
    assert len({r["output_dir"] for r in plan["configs"]}) == 2
    assert all(len(r["config_sha256"]) == 64 for r in plan["configs"])
    assert len(plan["job_config_sha256"]) == 64
    models = [ModelBuilder(cfg).build() for cfg in configs]
    assert [len(m.body_indices) for m in models] == [15, 30]
    attachments = [m.positions_m[m.flagella_attach_body_indices] for m in models]
    np.testing.assert_allclose(attachments[0], attachments[1], rtol=0, atol=1e-20)
    distances = np.linalg.norm(
        attachments[0][:, None] - attachments[0][None, :], axis=-1
    )
    np.testing.assert_allclose(distances[np.triu_indices(3, 1)] * 1e6, np.sqrt(3) / 2)
    for i in range(3):
        np.testing.assert_allclose(
            models[0].positions_m[models[0].flagella_indices[i]],
            models[1].positions_m[models[1].flagella_indices[i]],
            rtol=0,
            atol=1e-20,
        )
    standard = SimulationConfig.from_dict(load_yaml(ROOT / "conf/sim_swim_2010.yaml"))
    for cfg in configs:
        assert cfg.time.duration_s == pytest.approx(duration)
        assert cfg.total_steps == steps
        assert cfg.tau_s == pytest.approx(0.04)
        assert cfg.dt_s == pytest.approx(4e-6)
        assert cfg.dt_star == 1e-4
        assert (
            cfg.motor == standard.motor
        )  # No Issue #255 corrections/ramp/support changes.
        assert not cfg.brownian.enabled and not cfg.motor.enable_switching
        repulsion = cfg.potentials.spring_spring_repulsion
        assert (
            not repulsion.body_flagella_enabled and repulsion.flagella_flagella_enabled
        )
        assert cfg.output.rotation_diagnostics and cfg.output.archive_interval_s == 1e-4
    # Everything except geometry/attachment selectors and source-profile provenance
    # matches the standard project configuration after the common output/time changes.
    control = standard.with_overrides(
        {
            "time": {
                "duration": raw["base_overrides"]["time.duration"],
                "scale_policy": "reference_torque",
                "integration": {"dt_star": 1e-4},
            },
            "output": asdict(configs[0].output),
            "output_sampling": asdict(configs[0].output_sampling),
            "render": asdict(configs[0].render),
            "seed": asdict(configs[0].seed),
            "potentials": {"spring_spring_repulsion": {"body_flagella_enabled": False}},
            "flagella": {
                "placement_mode": "seeded_surface",
                "initial_phase_mode": "seeded",
                "attachment_slots": [],
            },
        }
    )
    actual, expected = asdict(configs[0]), asdict(control)
    actual.pop("model_profile")
    expected.pop("model_profile")
    assert actual == expected
    left, right = [asdict(cfg) for cfg in configs]
    left["body"]["prism"].pop("n_prism")
    right["body"]["prism"].pop("n_prism")
    for config in (left, right):
        config["flagella"].pop("placement_mode")
        config["flagella"].pop("attachment_slots")
    assert left == right  # Body geometry and its equivalent attachment selectors only.


def test_long_duration_changes_only_time():
    _, _, short = campaign_configs("job.yaml")
    _, _, long = campaign_configs("long_duration_job.yaml")
    for screen_cfg, long_cfg in zip(short, long, strict=True):
        screen, extended = asdict(screen_cfg), asdict(long_cfg)
        screen.pop("time")
        extended.pop("time")
        assert screen == extended


def test_bounded_smoke_preserves_rotation_diagnostics(tmp_path):
    _, _, configs = campaign_configs("job.yaml")
    for index, cfg in enumerate(configs):
        cfg = cfg.with_overrides({"output": {"archive_interval_s": 2e-5}})
        directory = tmp_path / str(index)
        states = Simulator(cfg).run(
            8e-5,
            step_summary_dir=directory,
            output_policy="compact",
            archive_interval_s=2e-5,
        )
        assert states and np.isfinite(states[-1].bead_positions_um).all()
        assert (directory / "rotation_diagnostics.csv").is_file()


@pytest.mark.parametrize("body_slots", [(3, 6), (6, 6)])
def test_common_evaluator_keeps_replay_for_mixed_bodies(
    body_slots, tmp_path, monkeypatch
):
    from sim_swim.analysis import attachment_slot_map, initial_geometry_plot

    job, raw, _ = campaign_configs("job.yaml")
    if body_slots == (6, 6):
        values = raw["sweep"]["axes"]["attachment_pattern"]["values"]
        values[0] = dict(values[1])
    config_path = tmp_path / "campaign.yaml"
    config_path.write_text(yaml.safe_dump(raw))
    rows = [
        {
            "condition_id": name,
            "screen_status": "pass",
            "n_flagella": 3,
            "attachment_pattern": name,
            "attachment_slots": "[]",
        }
        for name in job.condition_ids
    ]
    replay_input = tmp_path / "replay_input"
    replay_input.mkdir()
    monkeypatch.setattr(evaluation, "collect_rows", lambda **kw: (rows, []))
    monkeypatch.setattr(evaluation, "_write_replay_input", lambda **kw: replay_input)
    calls = []
    monkeypatch.setattr(
        evaluation, "_plot_attachment_patterns", lambda *a: calls.append("qc")
    )
    monkeypatch.setattr(
        evaluation, "_render_replays", lambda *a, **kw: calls.append("replay")
    )
    monkeypatch.setattr(
        attachment_slot_map,
        "render_attachment_slot_map",
        lambda *a: calls.append("hex_slots") or {},
    )
    monkeypatch.setattr(
        initial_geometry_plot,
        "render_initial_geometry",
        lambda *a, **kw: calls.append("hex_initial") or {},
    )
    outputs = evaluation.build_evaluation(
        config_path=config_path,
        run_dirs=[],
        output_dir=tmp_path / "evaluation",
        render_replay=True,
    )
    assert calls == (
        ["qc", "hex_slots", "hex_initial", "replay"]
        if body_slots == (6, 6)
        else ["qc", "replay"]
    )
    assert outputs["summary_csv"].is_file() and outputs["manifest"].is_file()
    assert json.loads(outputs["manifest"].read_text())["status_counts"] == {
        "pass": 2,
        "fail": 0,
    }
