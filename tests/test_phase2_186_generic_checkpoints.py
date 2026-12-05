from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from sim_swim.analysis.sweeps.generic_multi_run import run_campaign
from sim_swim.dynamics.contact_events import ContactWorkBalanceError
from sim_swim.dynamics.engine import DynamicsEngine


class _ImmediateStop:
    """Test double: request a cooperative stop after the first internal step."""

    instances: list["_ImmediateStop"] = []

    def __init__(self) -> None:
        self.restored = False
        self.instances.append(self)

    def requested(self) -> str:
        return "interrupted by test SIGINT"

    def restore(self) -> None:
        self.restored = True


def test_generic_compact_interrupt_keeps_atomic_partial_evidence(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _ImmediateStop.instances.clear()
    campaign_path = tmp_path / "campaign.yaml"
    output_dir = tmp_path / "campaign-output"
    campaign_path.write_text(
        "\n".join(
            [
                "kind: generic_multi_run",
                "base_config: conf/sim_swim_2010.yaml",
                "base_overrides:",
                "  time.duration_s: 0.0001",
                "  output.policy: compact",
                "  output.checkpoint_interval_steps: 2500",
                "  motor.reference_torque_Nm: 2.0e-20",
                "sweep:",
                "  axes:",
                "    torque:",
                "      key: motor.torque_Nm",
                "      values: [2.0e-20]",
                "output:",
                f"  base_dir: {output_dir}",
                "  timestamp_subdir: false",
                "  save_state_archive: true",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    monkeypatch.setattr("sim_swim.core.run_context._require_clean_git", lambda: None)
    monkeypatch.setattr(
        "sim_swim.analysis.sweeps.generic_multi_run._StopRequest", _ImmediateStop
    )

    with pytest.raises(SystemExit) as exc_info:
        run_campaign(["--campaign-config", str(campaign_path)])
    assert exc_info.value.code == 130

    condition_dir = next(
        path
        for path in output_dir.iterdir()
        if path.is_dir() and (path / "progress.json").is_file()
    )
    progress = json.loads((condition_dir / "progress.json").read_text())
    summary = json.loads((condition_dir / "run_summary.json").read_text())
    performance = json.loads((condition_dir / "performance.json").read_text())
    completion = json.loads((output_dir / "campaign_completion.json").read_text())
    assert progress["status"] == "partial"
    assert progress["execution"]["completed_steps"] == 1
    samples_path = condition_dir / "diagnostic_samples.csv"
    assert samples_path.is_file()
    sample_header = samples_path.read_text(encoding="utf-8").splitlines()[0]
    assert "diagnostic_step" in sample_header
    assert "body_step" in sample_header
    assert (condition_dir / "state_archive.partial.npz").is_file()
    assert (condition_dir / "trajectory.partial.csv").is_file()
    assert summary["execution"]["status"] == "partial"
    assert performance["completed_steps"] == 1
    assert completion["status"] == "partial"
    assert completion["exit_code"] == 130
    assert not (output_dir / "summary.csv").exists()
    assert not (output_dir / "run_manifest.json").exists()
    assert _ImmediateStop.instances[0].restored is True


def test_generic_failure_records_exact_terminal_pose_and_work(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr("sim_swim.core.run_context._require_clean_git", lambda: None)
    original = DynamicsEngine.step
    accepted = []

    def step(engine, dt_star):
        if len(accepted) == 1:
            raise ContactWorkBalanceError(3e-22, 1e-22, 1e-24, True)
        result = original(engine, dt_star)
        accepted.append(result.positions_after_m.copy())
        return result

    monkeypatch.setattr(DynamicsEngine, "step", step)
    campaign_path = tmp_path / "fault.yaml"
    output_dir = tmp_path / "fault-output"
    campaign_path.write_text(
        f"""kind: generic_multi_run
base_config: conf/sim_swim_2010.yaml
base_overrides:
  time.duration_s: 0.0001
  output.policy: compact
  output.archive_interval_s: 0.00004
  output.checkpoint_interval_steps: 2500
  output.rotation_diagnostics: true
sweep:
  axes:
    n_flagella:
      key: flagella.n_flagella
      values: [1]
      ids: [nf01]
output:
  base_dir: {output_dir}
  timestamp_subdir: false
  save_state_archive: true
""",
        encoding="utf-8",
    )

    with pytest.raises(ContactWorkBalanceError):
        run_campaign(["--campaign-config", str(campaign_path)])

    condition = output_dir / "nf01"
    failure = json.loads((condition / "failure_record.json").read_text())
    checkpoint = failure["checkpoint"]
    assert failure["error_type"] == "ContactWorkBalanceError"
    assert failure["work_error"]["residual_J"] == pytest.approx(2e-22)
    assert checkpoint["last_accepted_step"] == 1
    assert checkpoint["attempted_step"] == 2
    assert checkpoint["attempted_t_s"] == pytest.approx(
        2 * checkpoint["last_accepted_t_s"]
    )
    assert checkpoint["work_at_last_accepted"]["motor_work_J"] is not None
    with np.load(condition / checkpoint["state_file"], allow_pickle=False) as raw:
        assert raw["completed_steps"] == 1
        np.testing.assert_array_equal(raw["positions_m"], accepted[0])
    with np.load(
        condition / checkpoint["partial_archive_file"], allow_pickle=False
    ) as states:
        assert states["t"][-1] == checkpoint["last_accepted_t_s"]
        np.testing.assert_allclose(states["bead_positions_um"][-1] * 1e-6, accepted[0])


def test_generic_debug_campaign_does_not_install_cooperative_signal_handler(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    campaign_path = tmp_path / "debug-campaign.yaml"
    output_dir = tmp_path / "debug-output"
    campaign_path.write_text(
        "\n".join(
            [
                "kind: generic_multi_run",
                "base_config: conf/sim_swim_2010.yaml",
                "base_overrides:",
                "  time.duration_s: 5.0e-6",
                "  output.policy: debug",
                "  motor.reference_torque_Nm: 2.0e-20",
                "sweep:",
                "  axes:",
                "    torque:",
                "      key: motor.torque_Nm",
                "      values: [2.0e-20]",
                "output:",
                f"  base_dir: {output_dir}",
                "  timestamp_subdir: false",
                "  save_state_archive: false",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    class _ForbiddenStop:
        def __init__(self) -> None:
            raise AssertionError("debug campaign must not replace signal handlers")

    monkeypatch.setattr("sim_swim.core.run_context._require_clean_git", lambda: None)
    monkeypatch.setattr(
        "sim_swim.analysis.sweeps.generic_multi_run._StopRequest", _ForbiddenStop
    )

    run_campaign(["--campaign-config", str(campaign_path)])

    assert (output_dir / "summary.csv").is_file()
