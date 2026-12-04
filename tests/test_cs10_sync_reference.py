from __future__ import annotations

import hashlib
import importlib.util
import json
import shutil
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

ROOT = Path(__file__).resolve().parents[1]
SYNC_SCRIPT = ROOT / "scripts/cs10/sync_reference_from_cs10.py"


def _module():
    spec = importlib.util.spec_from_file_location(
        "cs10_sync_reference_test", SYNC_SCRIPT
    )
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def _campaign(tmp_path: Path) -> tuple[Path, Path]:
    campaign = tmp_path / "remote/campaign"
    child = tmp_path / "remote/children/nf01__slots0"
    child.mkdir(parents=True)
    (child / "state_archive.npz").write_bytes(b"completed archive")
    (child / "run_summary.json").write_bytes(b"summary")
    (child / "performance.json").write_bytes(b"performance")
    (child / "run.log").write_bytes(b"operational log")
    conditions = campaign / "conditions"
    conditions.mkdir(parents=True)
    (conditions / "nf01__slots0").symlink_to(child, target_is_directory=True)
    for name in (
        "run_manifest.json",
        "manifest.json",
        "summary.csv",
        "campaign_completion.json",
    ):
        (campaign / name).write_bytes(name.encode())
    (campaign.parent / "job_manifest.json").write_bytes(b"job provenance")
    return campaign, child


def test_parallel_campaign_dry_run_selects_only_live_artifacts(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    module = _module()
    commands: list[list[str]] = []
    monkeypatch.setattr(module, "_run", lambda args, *, dry_run: commands.append(args))
    destination = tmp_path / "local"
    module.sync(
        "cs10",
        "/remote/campaign",
        destination,
        layout="parallel-campaign",
        dry_run=True,
    )
    assert not destination.exists()
    assert commands[0][:4] == [
        "rsync",
        "-aL",
        "--exclude=run.log",
        "--exclude=render.log",
    ]
    assert commands[0][4] == "cs10:/remote/campaign/conditions/"
    assert [Path(command[1]).name for command in commands[1:]] == [
        *module.PARALLEL_CAMPAIGN_ROOT_FILES,
        module.PARALLEL_CAMPAIGN_PROVENANCE_FILE,
    ]
    assert commands[-1][1] == "cs10:/remote/job_manifest.json"
    assert not any(
        "/analysis" in item or "reference_manifest" in item
        for command in commands
        for item in command
    )


def test_reference_layout_retains_existing_transfer_list(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    module = _module()
    commands: list[list[str]] = []
    monkeypatch.setattr(module, "_run", lambda args, *, dry_run: commands.append(args))
    module.sync("cs10", "/remote/reference", tmp_path / "local", dry_run=True)
    assert commands[0][:3] == ["scp", "-r", "cs10:/remote/reference/conditions"]
    assert commands[1][:3] == ["scp", "-r", "cs10:/remote/reference/analysis"]
    assert any(
        "reference_manifest.json" in item for command in commands for item in command
    )


def test_remote_hashes_follow_parallel_symlinks_and_exclude_logs(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    module = _module()
    commands: list[list[str]] = []

    def fake_run(args: list[str], **_kwargs: object) -> SimpleNamespace:
        commands.append(args)
        if "sha256sum ../job_manifest.json" in args[2]:
            return SimpleNamespace(stdout="def456  ../job_manifest.json\n")
        return SimpleNamespace(
            stdout="abc123  conditions/nf01__slots0/state_archive.npz\n"
        )

    monkeypatch.setattr(module.subprocess, "run", fake_run)
    result = module._remote_hashes(
        "cs10", "/remote/campaign", layout="parallel-campaign"
    )
    assert result == {
        "conditions/nf01__slots0/state_archive.npz": "abc123",
        "job_manifest.json": "def456",
    }
    command = commands[0][2]
    assert (
        "find -L conditions run_manifest.json manifest.json summary.csv campaign_completion.json"
        in command
    )
    assert "! -name run.log ! -name render.log" in command
    assert "sha256sum ../job_manifest.json" in commands[1][2]


def test_parallel_campaign_sync_dereferences_and_verifies_hashes(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    module = _module()
    campaign, child = _campaign(tmp_path)
    local = tmp_path / "local"

    def fake_transfer(args: list[str], *, dry_run: bool) -> None:
        assert not dry_run
        if args[0] == "rsync":
            shutil.copytree(
                campaign / "conditions",
                local / "conditions",
                symlinks=False,
                dirs_exist_ok=True,
                ignore=shutil.ignore_patterns("run.log", "render.log"),
            )
        else:
            source_root = (
                campaign.parent if "job_manifest.json" in args[1] else campaign
            )
            source = source_root / Path(args[1]).name
            if not source.is_file():
                raise FileNotFoundError(source)
            shutil.copy2(source, local)

    def remote_hashes(_host: str, _remote_dir: str, *, layout: str) -> dict[str, str]:
        assert layout == "parallel-campaign"
        files = {
            f"conditions/nf01__slots0/{name}": child / name
            for name in ("state_archive.npz", "run_summary.json", "performance.json")
        }
        files.update(
            {name: campaign / name for name in module.PARALLEL_CAMPAIGN_ROOT_FILES}
        )
        files[module.PARALLEL_CAMPAIGN_PROVENANCE_FILE] = (
            campaign.parent / module.PARALLEL_CAMPAIGN_PROVENANCE_FILE
        )
        return {
            name: hashlib.sha256(path.read_bytes()).hexdigest()
            for name, path in files.items()
        }

    monkeypatch.setattr(module, "_run", fake_transfer)
    monkeypatch.setattr(module, "_remote_hashes", remote_hashes)
    assert (
        module.sync("cs10", str(campaign), local, layout="parallel-campaign") == local
    )
    assert (
        local / "conditions/nf01__slots0/state_archive.npz"
    ).read_bytes() == b"completed archive"
    assert not (local / "conditions/nf01__slots0").is_symlink()
    assert not (local / "conditions/nf01__slots0/run.log").exists()
    assert (local / "job_manifest.json").read_bytes() == b"job provenance"


def test_parallel_campaign_sync_rejects_missing_artifact_and_hash_mismatch(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    module = _module()
    campaign, _child = _campaign(tmp_path)

    def fake_transfer(args: list[str], *, dry_run: bool) -> None:
        assert not dry_run
        destination = Path(args[-1])
        if args[0] == "rsync":
            shutil.copytree(
                campaign / "conditions", destination, symlinks=False, dirs_exist_ok=True
            )
        else:
            source_root = (
                campaign.parent if "job_manifest.json" in args[1] else campaign
            )
            source = source_root / Path(args[1]).name
            if not source.is_file():
                raise FileNotFoundError(source)
            shutil.copy2(source, destination)

    monkeypatch.setattr(module, "_run", fake_transfer)
    (campaign / "summary.csv").unlink()
    with pytest.raises(FileNotFoundError, match="summary.csv"):
        module.sync(
            "cs10", str(campaign), tmp_path / "missing", layout="parallel-campaign"
        )

    (campaign / "summary.csv").write_bytes(b"summary.csv")
    monkeypatch.setattr(
        module,
        "_remote_hashes",
        lambda *_args, **_kwargs: {"manifest.json": "0" * 64},
    )
    with pytest.raises(RuntimeError, match="checksum mismatch"):
        module.sync(
            "cs10", str(campaign), tmp_path / "mismatch", layout="parallel-campaign"
        )


def test_terminal_parallel_job_sync_preserves_only_portable_shard_evidence(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    module = _module()
    remote = tmp_path / "remote"
    payloads = {
        "job_manifest.json": b'{"status":"failed"}\n',
        "children/001/run/finished/state_archive.npz": b"complete",
        "children/001/run/finished/state_archive.partial.npz": b"older complete",
        "children/001/run/finished/run_summary.json": b"completed summary",
        "children/002/run/stopped/state_archive.partial.npz": b"partial",
        "children/002/run/stopped/terminal_checkpoint.npz": b"last accepted step",
        "children/002/run/stopped/failure_record.json": b"reason",
    }
    for filename, data in payloads.items():
        path = remote / filename
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    log = remote / "children/002/stderr.log"
    log.write_bytes(b"operational log")

    def inventory(args: list[str], **_kwargs: object) -> SimpleNamespace:
        command = args[-1]
        if "cat job_manifest.json" in command:
            return SimpleNamespace(stdout=(remote / "job_manifest.json").read_text())
        assert "find children" in command
        assert "-name terminal_checkpoint.npz" in command
        assert "stderr.log" not in command
        stdout = "".join(
            f"{hashlib.sha256(data).hexdigest()}  {filename}\n"
            for filename, data in payloads.items()
        )
        return SimpleNamespace(stdout=stdout)

    def transfer(args: list[str], *, dry_run: bool) -> None:
        assert not dry_run
        manifest = Path(args[2].split("=", 1)[1])
        destination = Path(args[-1])
        for filename in manifest.read_text().splitlines():
            path = destination / filename
            path.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(remote / filename, path)

    monkeypatch.setattr(module.subprocess, "run", inventory)
    monkeypatch.setattr(module, "_run", transfer)
    local = module.sync("cs10", str(remote), tmp_path / "local", layout="parallel-job")
    assert (local / "children/001/run/finished/state_archive.npz").is_file()
    assert not (local / "children/001/run/finished/state_archive.partial.npz").exists()
    assert (local / "children/002/run/stopped/state_archive.partial.npz").is_file()
    assert (local / "children/002/run/stopped/terminal_checkpoint.npz").is_file()
    assert (local / "children/002/run/stopped/failure_record.json").is_file()
    assert not (local / "children/002/stderr.log").exists()
    receipt = json.loads((local / "transfer.json").read_text())
    assert receipt["remote_host"] == "cs10"
    assert receipt["remote_dir"] == str(remote)
    assert receipt["file_sha256"] == {
        name: hashlib.sha256(data).hexdigest()
        for name, data in payloads.items()
        if name != "children/001/run/finished/state_archive.partial.npz"
    }

    (remote / "job_manifest.json").write_text(json.dumps({"status": "running"}))
    with pytest.raises(ValueError, match="requires a terminal job"):
        module.sync("cs10", str(remote), tmp_path / "live", layout="parallel-job")
    assert not (tmp_path / "live").exists()
