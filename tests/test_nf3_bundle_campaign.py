import csv
import hashlib
import json
from dataclasses import asdict
from pathlib import Path

import numpy as np
import pytest

from sim_swim.analysis.bundle_rotation import analyze
from sim_swim.analysis.distal_bundle import DistalBundleLimits
from sim_swim.analysis.model_development_evaluation import load_run_qc
from sim_swim.analysis.multi_run_campaign import (
    build_campaign_conditions,
    load_yaml,
    normalize_campaign_config,
)
from sim_swim.analysis.rear_pair_bundle import (
    saved_distal_phase_rad,
    summarize_rear_pair,
)
from sim_swim.sim.core import Simulator
from sim_swim.sim.params import SimulationConfig

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("portable", [True, False])
def test_common_qc_matches_source_in_a_combined_evaluation(tmp_path, portable):
    run = tmp_path / "campaign"
    condition_root = run / "conditions" if portable else run
    condition = condition_root / "shared"
    condition.mkdir(parents=True)
    summary = condition / "run_summary.json"
    summary.write_text("{}")
    manifest = {
        "conditions": [{"condition_id": "shared"}],
        "campaign_config": "campaign.yaml",
        "git": {"commit": "revision", "is_clean": True},
    }
    digest = hashlib.sha256(json.dumps(manifest).encode()).hexdigest()
    row = dict(
        condition_id="canonical",
        source_condition_id="shared",
        screen_status="pass",
        source_git_commit="revision",
        source_campaign="campaign.yaml",
        source_run_manifest_sha256=digest,
        run_summary_sha256=hashlib.sha256(summary.read_bytes()).hexdigest(),
    )

    def select(*rows):
        with (tmp_path / "summary.csv").open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=row.keys())
            writer.writeheader()
            writer.writerows(rows)
        return load_run_qc(tmp_path, run, manifest, digest)

    foreign = {**row, "source_run_manifest_sha256": "another run"}
    assert select(foreign, row)["shared"] == row
    for field in ("source_git_commit", "source_campaign", "source_run_manifest_sha256"):
        with pytest.raises(ValueError, match="No matching common QC"):
            select({**row, field: "different"})
    with pytest.raises(ValueError, match="Ambiguous common QC"):
        select(row, row)
    with pytest.raises(ValueError, match="run_summary.json"):
        select({**row, "run_summary_sha256": "different"})


def configurations():
    path = ROOT / "conf/phase2_multi_run/2010_hex_project_nf3_bundle_1tau_issue255.yaml"
    campaign = normalize_campaign_config(load_yaml(path))
    base = SimulationConfig.from_dict(load_yaml(ROOT / campaign["base_config"]))
    records = build_campaign_conditions(campaign)
    return (
        campaign,
        records,
        [base.with_overrides(r["config_overrides"]) for r in records],
    )


def test_four_conditions_change_only_two_modes_and_preserve_initial_geometry():
    _, _, configs = configurations()
    assert len(configs) == 4
    comparable = []
    positions = []
    for cfg in configs:
        assert cfg.flagella.n_flagella == 3
        assert cfg.flagella.attachment_slots == (0, 2, 4)
        assert cfg.potentials.torsion.force_method == "analytic"
        assert cfg.output.rotation_diagnostics
        sim = Simulator(cfg)
        positions.append(sim.model.positions_m.copy())
        d = asdict(cfg)
        d["motor"].pop("local_attach_frame_position_scale")
        d["motor"].pop("segment_torque_correction")
        comparable.append(d)
    assert all(d == comparable[0] for d in comparable)
    for p in positions[1:]:
        np.testing.assert_array_equal(p, positions[0])
    assert {
        (c.motor.local_attach_frame_position_scale, c.motor.segment_torque_correction)
        for c in configs
    } == {(f, t) for f in [1.0, 1.25] for t in ["none", "minimum_norm"]}


@pytest.mark.parametrize("portable", [True, False])
def test_internal_step_recorder_and_reusable_analysis(tmp_path, portable):
    campaign, records, configs = configurations()
    # Bounded integration is an output/diagnostic test, not a physical screen.
    record = records[0]
    cfg = configs[0].with_overrides({"output": {"archive_interval_s": 0.00002}})
    sim = Simulator(cfg)
    run = tmp_path / "run"
    condition_root = run / "conditions" if portable else run
    condition = condition_root / record["condition_id"]
    condition.mkdir(parents=True)
    states = sim.run(
        0.00008,
        step_summary_dir=condition,
        output_policy="compact",
        archive_interval_s=0.00002,
    )
    assert len(states) >= 5
    rows = list(csv.DictReader((condition / "rotation_diagnostics.csv").open()))
    assert len(rows) >= 5 and float(rows[-1]["t_s"]) >= 0.00008 - 1e-12
    assert all(r["flag0_valid"] == "1" for r in rows)
    np.savez(
        condition / "state_archive.npz",
        t=np.array([s.t for s in states]),
        bead_positions_um=np.array([s.bead_positions_um for s in states]),
    )
    record["config_overrides"]["output"]["archive_interval_s"] = 0.00002
    (run / "run_manifest.json").write_text(
        json.dumps({"base_config": campaign["base_config"], "conditions": [record]})
    )
    evaluation = tmp_path / "evaluation"
    evaluation.mkdir()
    (evaluation / "summary.csv").write_text(
        "condition_id,screen_status\n" + record["condition_id"] + ",pass\n"
    )
    limits = DistalBundleLimits(3, 0.286543, 20, 15)
    analyze(
        run,
        evaluation,
        tmp_path / "analysis",
        material_turns=True,
        distal_bundle=limits,
        motion_split_bead=3,
        rear_pair_overlaps_um=(1.25, 2.5),
    )
    window_path = tmp_path / "analysis/bundle_rotation_windows.csv"
    with window_path.open() as stream:
        window = next(csv.DictReader(stream))
    with (tmp_path / "analysis/bundle_rotation_timeseries.csv").open() as stream:
        frames = list(csv.DictReader(stream))
    assert len(frames) == int(window["samples"])
    components = (
        "body_deformation",
        "proximal",
        "distal_rigid",
        "distal_deformation",
        "unexplained",
    )
    assert sum(
        float(window[f"motion_{name}_um"]) for name in components
    ) == pytest.approx(float(window["forward_displacement_um"]), abs=1e-13)
    assert sum(
        float(window[f"motion_flag{i}_proximal_um"]) for i in range(3)
    ) == pytest.approx(float(window["motion_proximal_um"]), abs=1e-13)
    passing = sum(r["distal_within_limits"] == "True" for r in frames)
    assert int(window["distal_joint_pass_samples"]) == passing
    assert float(window["distal_joint_pass_fraction_saved"]) == passing / len(frames)
    turns = json.loads((tmp_path / "analysis/material_turns.json").read_text())
    entry = turns[record["condition_id"]]
    body = entry["body"]
    assert body["cycles"] == [] and body["whole_net_turns"] is not None
    assert float(frames[-1]["body_material_phase_rad"]) / (2 * np.pi) == pytest.approx(
        body["whole_net_turns"]
    )
    assert float(window["body_net_turns"]) == pytest.approx(body["whole_net_turns"])
    assert entry["common_start_s"] is None
    assert len(entry["flags"]) == cfg.flagella.n_flagella
    assert entry["status"].startswith("insufficient coverage")
    pair_report = tmp_path / "analysis/rear_pair_bundle.json"
    pairs = json.loads(pair_report.read_text())[record["condition_id"]]
    assert [pair["flag_indices"] for pair in pairs] == [[0, 1], [0, 2], [1, 2]]
    for pair in pairs:
        comparisons = pair["overlap_comparisons"]
        assert pair["saved_distal_after_pair_relaxation"]["status"] == (
            "pending_pair_relaxation"
        )
        assert [item["minimum_overlap_um"] for item in comparisons] == [1.25, 2.5]
        for item in comparisons:
            for option in ("width_only", "width_and_reference_angles"):
                assert item[option]["after_pair_relaxation"]["status"] == (
                    "pending_turn_coverage"
                )
                assert len(item[option]["after_pair_relaxation"]["phase_coverage"]) == 2
    analyze(run, evaluation, tmp_path / "analysis")
    assert not (tmp_path / "analysis/material_turns.json").exists()
    assert not pair_report.exists()
    assert "motion_proximal_um" not in window_path.read_text().splitlines()[0]
    result = json.loads((tmp_path / "analysis/manifest.json").read_text())
    assert result["conditions"][0]["rotation_valid_fraction"] == 1.0
    assert result["conditions"][0]["state_count"] == len(states)
    assert result["acceptance_gate"] is False
    assert (tmp_path / "analysis/bundle_rotation.png").is_file()


def test_saved_pair_distal_spin_is_relative_to_body():
    from scipy.spatial.transform import Rotation

    body = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
    distal = np.array(
        [[0, 0, -2], [1, 0, 0], [0, 1, 0], [-1, 0, 0], [0, -1, 0], [0, 0, 2]]
    )
    before = np.vstack((body, distal))
    moving = before.copy().astype(float)
    moving[4:] = Rotation.from_rotvec([0, 0, 0.1]).apply(distal)
    global_motion = Rotation.from_rotvec([0.03, -0.04, 0.08])
    after = global_motion.apply(moving) + [3, 2, 1]

    phase = saved_distal_phase_rad(
        np.array([before, after]), np.arange(4), [np.arange(4, 10)], 0
    )
    assert phase[:, 0] == pytest.approx([0.0, 0.1])


def test_same_pair_windows_require_both_distal_first_passages():
    times = np.arange(6, dtype=float)
    phases = np.column_stack((times, -0.5 * times)) * (2 * np.pi)
    geometry = [
        {
            "distal_rear_bundle_length_um": length,
            "distal_rear_bundle_start_um": 0.0,
            "distal_rear_bundle_end_um": length,
            "distal_pair_0_1_rear_bundle_max_um": 0.1,
            "distal_pair_angle_max_deg": 5.0,
            "distal_bundle_rear_angle_deg": 10.0,
        }
        for length in (1.0, 1.0, 0.0, 1.0, 1.0, 1.0)
    ]
    limits = DistalBundleLimits(3, 0.286543, 20.0, 15.0)
    turn_report = {
        "common_start_s": 0.5,
        "flags": [{"direction": 1, "cycles": []}, {"direction": -1, "cycles": []}],
    }
    item = summarize_rear_pair(
        times, geometry, phases, turn_report, (0.5,), limits, distal_phases=phases
    )
    report = item["saved_distal_after_pair_relaxation"]
    assert report["status"] == "available"
    assert report["saved_reverse_turns_by_filament"] == [0.0, 0.0]
    first, second = report["complete_pair_windows"]
    assert [first["start_s"], first["end_s"], second["end_s"]] == pytest.approx(
        [0.5, 2.5, 4.5]
    )
    assert first["first_turn_end_s_by_filament"] == pytest.approx([1.5, 2.5])
    width = first["overlap_comparisons"][0]["width_only"]
    assert width["fraction_supported_by_both_poses"] == pytest.approx(0.25)
    assert width["fraction_including_transitions"] == pytest.approx(1.0)

    distal_phases = phases.copy()
    distal_phases[-1, 0] = np.nan
    item = summarize_rear_pair(
        times,
        geometry,
        phases,
        turn_report,
        (0.5,),
        limits,
        distal_phases=distal_phases,
    )
    report = item["saved_distal_after_pair_relaxation"]
    assert report["status"] == "unresolved_saved_distal_phase"
    assert report["first_unresolved_s"] == times[-1]
    assert report["complete_pair_windows"] == [first]


def test_four_conditions_internal_torque_balance_on_deformed_geometry():
    from sim_swim.dynamics.engine import DynamicsEngine
    from sim_swim.model.builder import ModelBuilder

    _, _, configs = configurations()
    for cfg in configs:
        model = ModelBuilder(cfg).build()
        model.positions_m[model.flagella_indices[0][3]] += (
            np.array([0.004, -0.003, 0.002]) * cfg.b_m
        )
        engine = DynamicsEngine(model, cfg)
        diagnostics = engine.step(cfg.dt_star)
        metrics = diagnostics.force_balance_diagnostics
        assert metrics["component_torsion_torque_norm_Nm"] < 1e-30
        assert metrics["component_total_torque_norm_Nm"] < 1e-30
        assert metrics["motor_reaction_solver_success"] == 1
        assert metrics["motor_reaction_fallback_used"] == 0
