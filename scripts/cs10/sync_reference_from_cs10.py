#!/usr/bin/env python3
"""Copy a cs10 reference or parallel campaign locally and verify hashes."""

from __future__ import annotations

import argparse
import hashlib
import json
import shlex
import subprocess
from pathlib import Path
from tempfile import NamedTemporaryFile
from typing import Literal

EXCLUDED_NAMES = {"run.log", "render.log"}
PARALLEL_CAMPAIGN_ROOT_FILES = (
    "run_manifest.json",
    "manifest.json",
    "summary.csv",
    "campaign_completion.json",
)
PARALLEL_CAMPAIGN_PROVENANCE_FILE = "job_manifest.json"
PARALLEL_JOB_ARTIFACTS = frozenset(
    {
        *PARALLEL_CAMPAIGN_ROOT_FILES,
        "diagnostic_samples.csv",
        "failure_record.json",
        "hydro_archive.npz",
        "initial_geometry_summary.json",
        "performance.json",
        "progress.json",
        "rotation_diagnostics.csv",
        "rotation_diagnostics_manifest.json",
        "run_summary.json",
        "state_archive.npz",
        "state_archive.partial.npz",
        "terminal_checkpoint.npz",
        "trajectory.csv",
        "trajectory.partial.csv",
    }
)
SyncLayout = Literal["reference", "parallel-campaign", "parallel-job"]


def _run(args: list[str], *, dry_run: bool) -> None:
    print(" ".join(args))
    if not dry_run:
        subprocess.run(args, check=True)


def _local_hashes(root: Path) -> dict[str, str]:
    hashes = {}
    for path in sorted(root.rglob("*")):
        if path.is_file() and path.name not in EXCLUDED_NAMES:
            with path.open("rb") as stream:
                hashes[str(path.relative_to(root))] = hashlib.file_digest(
                    stream, "sha256"
                ).hexdigest()
    return hashes


def _parallel_job_hashes(host: str, remote_dir: str) -> dict[str, str]:
    working_dir = f"cd {shlex.quote(remote_dir)}"
    manifest = subprocess.run(
        ["ssh", host, f"{working_dir} && cat job_manifest.json"],
        check=True,
        text=True,
        capture_output=True,
    )
    if json.loads(manifest.stdout)["status"] not in {"succeeded", "failed"}:
        raise ValueError("parallel-job sync requires a terminal job")
    names = " -o ".join(
        f"-name {shlex.quote(name)}" for name in sorted(PARALLEL_JOB_ARTIFACTS)
    )
    command = (
        f"{working_dir} && sha256sum job_manifest.json && "
        f"if [ -d children ]; then find children -type f \\( {names} \\) "
        "-exec sha256sum {} +; fi"
    )
    result = subprocess.run(
        ["ssh", host, command], check=True, text=True, capture_output=True
    )
    hashes = {}
    for line in result.stdout.splitlines():
        checksum, filename = line.split(maxsplit=1)
        path = Path(filename)
        if filename != "job_manifest.json" and (
            path.is_absolute()
            or ".." in path.parts
            or path.parts[0] != "children"
            or path.name not in PARALLEL_JOB_ARTIFACTS
        ):
            raise ValueError(f"Unexpected parallel job artifact: {filename}")
        hashes[filename] = checksum
    if (
        hashes.get("job_manifest.json")
        != hashlib.sha256(manifest.stdout.encode()).hexdigest()
    ):
        raise RuntimeError("cs10 job manifest changed while listing artifacts")
    for name in list(hashes):
        if name.replace(".partial.", ".") != name and (
            name.replace(".partial.", ".") in hashes
        ):
            del hashes[name]
    return hashes


def _remote_hashes(
    host: str, remote_dir: str, *, layout: SyncLayout = "reference"
) -> dict[str, str]:
    if layout == "parallel-campaign":
        paths = " ".join(("conditions", *PARALLEL_CAMPAIGN_ROOT_FILES))
        find = f"find -L {paths}"
    elif layout == "reference":
        find = "find ."
    else:
        raise ValueError(f"Unsupported sync layout: {layout}")
    command = (
        f"cd {shlex.quote(remote_dir)} && {find} "
        "-type f ! -name run.log ! -name render.log "
        "-print0 | sort -z | xargs -0 sha256sum"
    )
    result = subprocess.run(
        ["ssh", host, command], check=True, text=True, capture_output=True
    )
    hashes = {
        line.split(maxsplit=1)[1].removeprefix("./"): line.split(maxsplit=1)[0]
        for line in result.stdout.splitlines()
    }
    if layout == "parallel-campaign":
        provenance = (
            subprocess.run(
                [
                    "ssh",
                    host,
                    f"cd {shlex.quote(remote_dir)} && sha256sum ../{PARALLEL_CAMPAIGN_PROVENANCE_FILE}",
                ],
                check=True,
                text=True,
                capture_output=True,
            )
            .stdout.strip()
            .split(maxsplit=1)
        )
        if len(provenance) != 2:
            raise RuntimeError("cs10 job manifest checksum was not produced")
        hashes[PARALLEL_CAMPAIGN_PROVENANCE_FILE] = provenance[0]
    return hashes


def sync(
    host: str,
    remote_dir: str,
    local_dir: Path,
    *,
    layout: SyncLayout = "reference",
    dry_run: bool = False,
) -> Path:
    """Synchronize portable artifacts and verify the copied file set."""
    remote = f"{host}:{remote_dir.rstrip('/')}"
    if layout == "parallel-job":
        hashes = _parallel_job_hashes(host, remote_dir)
        with NamedTemporaryFile(mode="w", encoding="utf-8") as listing:
            listing.write("".join(f"{name}\n" for name in sorted(hashes)))
            listing.flush()
            if not dry_run:
                local_dir.mkdir(parents=True, exist_ok=False)
            _run(
                [
                    "rsync",
                    "-a",
                    f"--files-from={listing.name}",
                    remote + "/",
                    str(local_dir) + "/",
                ],
                dry_run=dry_run,
            )
        if not dry_run:
            if _local_hashes(local_dir) != hashes:
                raise RuntimeError("cs10 parallel-job checksum mismatch")
            receipt = {
                "remote_host": host,
                "remote_dir": remote_dir,
                "file_sha256": hashes,
            }
            (local_dir / "transfer.json").write_text(
                json.dumps(receipt, sort_keys=True, indent=2) + "\n", encoding="utf-8"
            )
        return local_dir
    if layout == "parallel-campaign":
        transfers = [
            [
                "rsync",
                "-aL",
                "--exclude=run.log",
                "--exclude=render.log",
                f"{remote}/conditions/",
                str(local_dir / "conditions") + "/",
            ],
            *[
                ["scp", f"{remote}/{name}", str(local_dir)]
                for name in PARALLEL_CAMPAIGN_ROOT_FILES
            ],
            [
                "scp",
                f"{host}:{remote_dir.rstrip('/').rsplit('/', 1)[0]}/{PARALLEL_CAMPAIGN_PROVENANCE_FILE}",
                str(local_dir),
            ],
        ]
    elif layout == "reference":
        transfers = [
            ["scp", "-r", f"{remote}/conditions", str(local_dir)],
            ["scp", "-r", f"{remote}/analysis", str(local_dir)],
            *[
                ["scp", f"{remote}/{name}", str(local_dir)]
                for name in (
                    "run_manifest.json",
                    "manifest.json",
                    "reference_manifest.json",
                    "summary.csv",
                    "campaign_completion.json",
                )
            ],
        ]
    else:
        raise ValueError(f"Unsupported sync layout: {layout}")
    if dry_run:
        for command in transfers:
            _run(command, dry_run=True)
        return local_dir
    local_dir.mkdir(parents=True, exist_ok=False)
    if layout == "parallel-campaign":
        (local_dir / "conditions").mkdir()
    try:
        for command in transfers:
            _run(command, dry_run=False)
        for name in EXCLUDED_NAMES:
            for path in local_dir.rglob(name):
                path.unlink()
        if _local_hashes(local_dir) != _remote_hashes(host, remote_dir, layout=layout):
            raise RuntimeError(f"cs10 {layout} checksum mismatch")
    except Exception:
        raise
    return local_dir


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--host", required=True)
    parser.add_argument("--remote-dir", required=True)
    parser.add_argument("--local-dir", type=Path, required=True)
    parser.add_argument(
        "--layout",
        choices=("reference", "parallel-campaign", "parallel-job"),
        default="reference",
    )
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args(argv)
    print(
        sync(
            args.host,
            args.remote_dir,
            args.local_dir,
            layout=args.layout,
            dry_run=args.dry_run,
        )
    )


if __name__ == "__main__":
    main()
