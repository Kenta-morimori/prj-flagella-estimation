from __future__ import annotations

import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def _load_queue(name: str):
    path = ROOT / "scripts/cs10/queue.py"
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def test_store_orders_by_priority_then_fifo_and_persists_pause(tmp_path: Path) -> None:
    queue = _load_queue("cs10_queue_store")
    store = queue.QueueStore(tmp_path)
    try:
        first = store.add(
            branch="origin/a", commit_sha="a" * 40, config="conf/a.yaml", priority=0
        )
        highest = store.add(
            branch="origin/b", commit_sha="b" * 40, config="conf/b.yaml", priority=2
        )
        second = store.add(
            branch="origin/c", commit_sha="c" * 40, config="conf/c.yaml", priority=0
        )
        assert store.next().id == highest.id
        assert [item.id for item in store.list()] == [highest.id, first.id, second.id]
        store.set_paused(True)
    finally:
        store.close()
    reopened = queue.QueueStore(tmp_path)
    try:
        assert reopened.paused()
    finally:
        reopened.close()


def test_dispatch_once_only_runs_the_expected_head(monkeypatch, tmp_path: Path) -> None:
    queue = _load_queue("cs10_queue_restricted_dispatch")
    monkeypatch.setattr(queue, "validate_notification_setup", lambda: None)
    launched = []
    monkeypatch.setattr(
        queue,
        "run_reservation",
        lambda store, reservation: launched.append(reservation.id),
    )
    store = queue.QueueStore(tmp_path)
    try:
        pending = store.add(
            branch="old", commit_sha="a" * 40, config="conf/old.yaml", priority=0
        )
        approved = store.add(
            branch="new", commit_sha="b" * 40, config="conf/new.yaml", priority=1
        )
        with pytest.raises(RuntimeError, match="no longer first"):
            queue.dispatch(
                store, once=True, poll_seconds=0, only_reservation=pending.id
            )
        assert launched == []
        queue.dispatch(store, once=True, poll_seconds=0, only_reservation=approved.id)
        assert launched == [approved.id]
        assert store.get(pending.id).state == "queued"
    finally:
        store.close()


def test_validate_config_requires_checked_in_relative_yaml(
    monkeypatch, tmp_path: Path
) -> None:
    queue = _load_queue("cs10_queue_config")
    repository = tmp_path / "repository"
    config = repository / "conf/job.yaml"
    config.parent.mkdir(parents=True)
    config.write_text("job_id: example\n", encoding="utf-8")
    monkeypatch.setattr(queue, "REPOSITORY_ROOT", repository)
    commands: list[tuple[str, ...]] = []
    monkeypatch.setattr(queue, "_git", lambda *args: commands.append(args) or "")
    assert queue.validate_config("conf/job.yaml", "a" * 40) == "conf/job.yaml"
    assert commands == [("cat-file", "-e", f"{'a' * 40}:conf/job.yaml")]
    with pytest.raises(ValueError, match="repository-relative"):
        queue.validate_config("../outside.yaml", "a" * 40)
    with pytest.raises(ValueError, match="YAML"):
        queue.validate_config("conf/job.txt", "a" * 40)


def test_ensure_worktree_uses_fixed_commit(monkeypatch, tmp_path: Path) -> None:
    queue = _load_queue("cs10_queue_worktree")
    monkeypatch.setattr(queue, "_worktree_dir", lambda: tmp_path / "worktrees")
    commands: list[tuple[str, ...]] = []
    monkeypatch.setattr(queue, "_git", lambda *args: commands.append(args) or "")
    reservation = queue.Reservation(
        7,
        "origin/topic",
        "abc123def4567890",
        "conf/job.yaml",
        0,
        "queued",
        "now",
        None,
        None,
        None,
        None,
        None,
        None,
    )
    path = queue.ensure_worktree(reservation)
    assert path.name == "queue-00007-abc123def456"
    assert commands == [
        ("worktree", "add", "--detach", str(path), reservation.commit_sha)
    ]


def test_manifest_success_requires_all_condition_summaries(tmp_path: Path) -> None:
    queue = _load_queue("cs10_queue_manifest")
    root = tmp_path / "output"
    (root / "campaign/conditions/a").mkdir(parents=True)
    (root / "campaign/conditions/a/run_summary.json").write_text("{}", encoding="utf-8")
    (root / "job_manifest.json").write_text(
        json.dumps(
            {
                "status": "succeeded",
                "failed_configs": [],
                "configs": [{"status": "succeeded"}],
                "aggregation": {"status": "completed"},
            }
        ),
        encoding="utf-8",
    )
    (root / "campaign/campaign_completion.json").write_text(
        json.dumps(
            {"status": "completed", "exit_code": 0, "expected_condition_count": 1}
        ),
        encoding="utf-8",
    )
    assert queue._manifest_succeeded({"output_root": str(root)}) == (
        True,
        "manifest and campaign completed",
    )
    (root / "campaign/conditions/a/run_summary.json").unlink()
    assert queue._manifest_succeeded({"output_root": str(root)})[0] is False


def test_manifest_success_allows_completed_nongeneric_parallel_job(
    tmp_path: Path,
) -> None:
    queue = _load_queue("cs10_queue_nongeneric_manifest")
    root = tmp_path / "output"
    root.mkdir()
    (root / "job_manifest.json").write_text(
        json.dumps(
            {
                "status": "succeeded",
                "failed_configs": [],
                "configs": [{"status": "succeeded"}],
            }
        ),
        encoding="utf-8",
    )
    assert queue._manifest_succeeded({"output_root": str(root)}) == (
        True,
        "job manifest completed",
    )


def test_manifest_failure_explains_the_failed_condition_and_checkpoint(
    tmp_path: Path,
) -> None:
    queue = _load_queue("cs10_queue_condition_failure")
    condition = tmp_path / "child" / "branch_a"
    condition.mkdir(parents=True)
    (condition / "failure_record.json").write_text(
        json.dumps(
            {
                "error": "Frozen contact work differs from dissipation",
                "checkpoint": {"last_accepted_step": 5, "attempted_step": 6},
            }
        ),
        encoding="utf-8",
    )
    (tmp_path / "job_manifest.json").write_text(
        json.dumps(
            {
                "status": "failed",
                "failed_configs": [1],
                "configs": [
                    {
                        "status": "failed",
                        "condition_id": "branch_a",
                        "output_dir": str(condition.parent),
                    },
                    {"status": "succeeded", "condition_id": "branch_b"},
                ],
            }
        ),
        encoding="utf-8",
    )
    assert queue._manifest_succeeded({"output_root": str(tmp_path)}) == (
        False,
        "branch_a: Frozen contact work differs from dissipation "
        "(accepted step 5, attempted step 6)",
    )


def test_cancel_queued_and_running_reservations(monkeypatch, tmp_path: Path) -> None:
    queue = _load_queue("cs10_queue_cancel")
    store = queue.QueueStore(tmp_path)
    try:
        notifications: list[int | None] = []
        monkeypatch.setattr(
            queue,
            "_notify_completion",
            lambda _store, reservation: notifications.append(reservation.id),
        )
        queued = store.add(
            branch="a", commit_sha="a" * 40, config="conf/a.yaml", priority=0
        )
        assert queue.cancel(store, queued.id).state == "cancelled"
        assert notifications == [queued.id]
        running = store.add(
            branch="b", commit_sha="b" * 40, config="conf/b.yaml", priority=0
        )
        store.update(running.id, state="running", pid=1234)
        sent: list[tuple[int, int]] = []
        monkeypatch.setattr(
            queue.os, "killpg", lambda pid, sig: sent.append((pid, sig))
        )
        assert queue.cancel(store, running.id).state == "cancel_requested"
        assert sent == [(1234, queue.signal.SIGTERM)]
    finally:
        store.close()


def test_reconcile_blocks_unknown_running_process_and_pauses_queue(
    monkeypatch, tmp_path: Path
) -> None:
    queue = _load_queue("cs10_queue_reconcile")
    store = queue.QueueStore(tmp_path)
    try:
        reservation = store.add(
            branch="a", commit_sha="a" * 40, config="conf/a.yaml", priority=0
        )
        store.update(reservation.id, state="running", pid=9999)
        monkeypatch.setattr(
            queue.os, "kill", lambda *_: (_ for _ in ()).throw(OSError())
        )
        queue.reconcile(store)
        assert store.get(reservation.id).state == "blocked"
        assert store.paused()
    finally:
        store.close()


def test_reconcile_blocks_live_running_process_and_pauses_queue(
    monkeypatch, tmp_path: Path
) -> None:
    queue = _load_queue("cs10_queue_live_reconcile")
    store = queue.QueueStore(tmp_path)
    try:
        reservation = store.add(
            branch="a", commit_sha="a" * 40, config="conf/a.yaml", priority=0
        )
        store.update(reservation.id, state="running", pid=9999)
        monkeypatch.setattr(queue.os, "kill", lambda *_: None)
        queue.reconcile(store)
        result = store.get(reservation.id)
        assert result is not None
        assert result.state == "blocked"
        assert "live child" in str(result.error)
        assert store.paused()
    finally:
        store.close()


def test_dispatcher_lock_rejects_a_second_dispatcher(tmp_path: Path) -> None:
    queue = _load_queue("cs10_queue_lock")
    store = queue.QueueStore(tmp_path)
    try:
        with queue.dispatcher_lock(store):
            with pytest.raises(RuntimeError, match="already running"):
                with queue.dispatcher_lock(store):
                    pass
    finally:
        store.close()


def test_notification_setup_requires_github_cli_and_authentication(monkeypatch) -> None:
    queue = _load_queue("cs10_queue_notify_setup")
    monkeypatch.setattr(queue.shutil, "which", lambda _: None)
    with pytest.raises(RuntimeError, match="GitHub CLI is unavailable"):
        queue.validate_notification_setup()

    monkeypatch.setattr(queue.shutil, "which", lambda _: "/usr/bin/gh")
    monkeypatch.setattr(
        queue.subprocess,
        "run",
        lambda command, **kwargs: subprocess.CompletedProcess(command, 1, "", ""),
    )
    with pytest.raises(RuntimeError, match="not authenticated"):
        queue.validate_notification_setup()


def test_notify_dispatches_actions_workflow_without_recipient(
    monkeypatch, tmp_path: Path
) -> None:
    queue = _load_queue("cs10_queue_notify_dispatch")
    monkeypatch.setattr(queue, "validate_notification_setup", lambda: None)
    monkeypatch.setattr(queue, "_state_dir", lambda: tmp_path / "state")
    commands: list[list[str]] = []

    def fake_run(command, **kwargs):
        commands.append(command)
        return subprocess.CompletedProcess(command, 0, "", "")

    monkeypatch.setattr(queue.subprocess, "run", fake_run)
    reservation = queue.Reservation(
        7,
        "@origin/topic",
        "a" * 40,
        "conf/job.yaml",
        0,
        "failed",
        "now",
        None,
        "/control",
        "/output",
        None,
        1,
        "@manifest failed",
    )
    queue.notify(reservation)

    assert commands == [
        [
            "gh",
            "workflow",
            "run",
            "cs10-queue-notify.yml",
            "--repo",
            "Kenta-morimori/prj-flagella-estimation",
            "--ref",
            "main",
            "--raw-field",
            "event_type=job_completed",
            "--raw-field",
            "reservation_id=7",
            "--raw-field",
            "branch=@origin/topic",
            "--raw-field",
            f"commit_sha={'a' * 40}",
            "--raw-field",
            "state=failed",
            "--raw-field",
            f"logs={tmp_path}/state/reservation-00007",
            "--raw-field",
            "control_dir=/control",
            "--raw-field",
            "output_root=/output",
            "--raw-field",
            "error=@manifest failed",
        ]
    ]
    assert commands[0].count("--raw-field") == 9
    assert "--field" not in commands[0]

    monkeypatch.setenv(
        "CS10_QUEUE_NOTIFICATION_REF", "codex/issue-61-2015-10tau-stability"
    )
    commands.clear()
    queue.notify(reservation)
    assert (
        commands[0][commands[0].index("--ref") + 1]
        == "codex/issue-61-2015-10tau-stability"
    )

    monkeypatch.setattr(
        queue.subprocess,
        "run",
        lambda command, **kwargs: subprocess.CompletedProcess(command, 1, "", ""),
    )
    with pytest.raises(RuntimeError, match="dispatch failed with exit code 1"):
        queue.notify(reservation)


def test_runtime_python_can_be_explicit_for_clean_dispatcher_worktree(
    monkeypatch, tmp_path: Path
) -> None:
    queue = _load_queue("cs10_queue_runtime_python")
    runtime = tmp_path / "python"
    runtime.touch()
    monkeypatch.setenv("CS10_RUNTIME_PYTHON", str(runtime))
    assert queue._runtime_python() == runtime
    monkeypatch.setenv("CS10_RUNTIME_PYTHON", "relative/python")
    with pytest.raises(RuntimeError, match="absolute"):
        queue._runtime_python()


def test_final_notification_is_attempted_once_and_records_dispatch_result(
    monkeypatch, tmp_path: Path
) -> None:
    queue = _load_queue("cs10_queue_notify_events")
    store = queue.QueueStore(tmp_path)
    try:
        reservation = store.add(
            branch="a", commit_sha="a" * 40, config="conf/a.yaml", priority=0
        )
        store.update(reservation.id, state="succeeded")
        completed = store.get(reservation.id)
        assert completed is not None
        calls: list[int] = []
        monkeypatch.setattr(queue, "notify", lambda item: calls.append(item.id))
        queue._notify_completion(store, completed)
        queue._notify_completion(store, completed)
        assert calls == [reservation.id]
        assert store.get(reservation.id).notification_attempted == 1

        monkeypatch.setattr(
            queue,
            "notify",
            lambda *args: (_ for _ in ()).throw(RuntimeError("dispatch failed")),
        )
        failed = store.add(
            branch="b", commit_sha="b" * 40, config="conf/b.yaml", priority=0
        )
        store.update(failed.id, state="failed")
        failed_result = store.get(failed.id)
        assert failed_result is not None
        queue._notify_completion(store, failed_result)
        queue._notify_completion(store, failed_result)
        events = store.connection.execute(
            "SELECT kind, detail FROM events "
            "WHERE kind LIKE 'notification_%' ORDER BY id"
        ).fetchall()
        assert [(row["kind"], row["detail"]) for row in events] == [
            (
                "notification_dispatched",
                "GitHub Actions accepted job_completed notification dispatch",
            ),
            ("notification_failed", "dispatch failed"),
        ]
        assert store.get(failed.id).notification_attempted == 1
    finally:
        store.close()


def test_final_notification_records_oserror_without_retry(
    monkeypatch, tmp_path: Path
) -> None:
    queue = _load_queue("cs10_queue_notify_config_oserror")
    store = queue.QueueStore(tmp_path)
    try:
        reservation = store.add(
            branch="a", commit_sha="a" * 40, config="conf/a.yaml", priority=0
        )
        store.update(reservation.id, state="cancelled")
        result = store.get(reservation.id)
        assert result is not None
        monkeypatch.setattr(
            queue,
            "validate_notification_setup",
            lambda: (_ for _ in ()).throw(OSError("authentication cache unreadable")),
        )
        queue._notify_completion(store, result)
        queue._notify_completion(store, result)
        event = store.connection.execute(
            "SELECT kind, detail FROM events WHERE kind='notification_failed'"
        ).fetchone()
        assert event["kind"] == "notification_failed"
        assert "OSError" in event["detail"]
        assert store.get(reservation.id).notification_attempted == 1
    finally:
        store.close()


def test_notification_attempt_is_not_repeated_after_dispatcher_restart(
    monkeypatch, tmp_path: Path
) -> None:
    queue = _load_queue("cs10_queue_notify_restart")
    store = queue.QueueStore(tmp_path)
    reservation = store.add(
        branch="a", commit_sha="a" * 40, config="conf/a.yaml", priority=0
    )
    store.update(reservation.id, state="succeeded")
    result = store.get(reservation.id)
    assert result is not None
    calls: list[int] = []
    monkeypatch.setattr(queue, "notify", lambda item: calls.append(item.id))
    queue._notify_completion(store, result)
    store.close()

    reopened = queue.QueueStore(tmp_path)
    try:
        current = reopened.get(reservation.id)
        assert current is not None
        queue._notify_completion(reopened, current)
        assert calls == [reservation.id]
    finally:
        reopened.close()


def test_dispatch_runs_two_reservations_sequentially(
    monkeypatch, tmp_path: Path
) -> None:
    queue = _load_queue("cs10_queue_sequential_dispatch")
    store = queue.QueueStore(tmp_path)
    try:
        first = store.add(
            branch="a", commit_sha="a" * 40, config="conf/a.yaml", priority=0
        )
        second = store.add(
            branch="b", commit_sha="b" * 40, config="conf/b.yaml", priority=0
        )
        started: list[int] = []
        monkeypatch.setattr(queue, "validate_notification_setup", lambda: None)

        def fake_run_reservation(current_store, reservation):
            started.append(reservation.id)
            current_store.update(reservation.id, state="succeeded")
            result = current_store.get(reservation.id)
            assert result is not None
            return result

        monkeypatch.setattr(queue, "run_reservation", fake_run_reservation)

        class DispatcherFinished(Exception):
            pass

        monkeypatch.setattr(
            queue.time,
            "sleep",
            lambda _: (_ for _ in ()).throw(DispatcherFinished()),
        )
        with pytest.raises(DispatcherFinished):
            queue.dispatch(store, once=False, poll_seconds=0)

        assert started == [first.id, second.id]
        assert [item.state for item in store.list()] == ["succeeded", "succeeded"]
    finally:
        store.close()


def test_dispatch_does_not_send_an_extra_notification_when_queue_drains(
    monkeypatch, tmp_path: Path
) -> None:
    queue = _load_queue("cs10_queue_no_drain_notification")
    store = queue.QueueStore(tmp_path)
    try:
        first = store.add(
            branch="a", commit_sha="a" * 40, config="conf/a.yaml", priority=0
        )
        second = store.add(
            branch="b", commit_sha="b" * 40, config="conf/b.yaml", priority=0
        )
        calls: list[int] = []
        monkeypatch.setattr(queue, "validate_notification_setup", lambda: None)
        monkeypatch.setattr(queue, "notify", lambda item: calls.append(item.id))

        def fake_run_reservation(current_store, reservation):
            return queue._finalize_reservation(
                current_store,
                reservation.id,
                state="succeeded",
                detail="all conditions and aggregate completed",
            )

        monkeypatch.setattr(queue, "run_reservation", fake_run_reservation)

        class DispatcherFinished(Exception):
            pass

        monkeypatch.setattr(
            queue.time,
            "sleep",
            lambda _: (_ for _ in ()).throw(DispatcherFinished()),
        )
        with pytest.raises(DispatcherFinished):
            queue.dispatch(store, once=False, poll_seconds=0)

        assert calls == [first.id, second.id]
    finally:
        store.close()
