from __future__ import annotations

import hashlib
import json
import runpy
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts/cs10/check_work_balance.py"
ASSESS = runpy.run_path(str(SCRIPT))["assess"]
HEADER = b"t_s,motor_work_J,motor_work_abs_J,frozen_discrete_contact_dissipation_J\n"
TRACE = HEADER + b"0,0,0,0\n0.001,1,1,1.05\n0.002,1.5,2,3\n0.003,5,6,5.3\n"


def _assess(diagnostics: bytes = TRACE, *, minimum_abs_work_j: float = 1.0):
    return ASSESS(
        diagnostics,
        initial_potential_upper_j=0.2,
        minimum_abs_work_j=minimum_abs_work_j,
        maximum_defect_ratio=0.1,
    )


def test_reports_first_proven_breach_even_if_latest_bound_is_small() -> None:
    report = _assess()
    assert report["status"] == "threshold_exceeded"
    assert report["sample_count"] == 4
    assert report["eligible_sample_count"] == 3
    assert report["first_breach"]["t_s"] == 0.002
    assert report["first_breach"]["defect_ratio_lower_bound"] == pytest.approx(0.65)
    assert report["latest_sample"]["defect_ratio_lower_bound"] == pytest.approx(1 / 60)
    assert report["diagnostics_sha256"] == hashlib.sha256(TRACE).hexdigest()


def test_unproven_bound_and_zero_input_have_distinct_statuses() -> None:
    small = _assess(HEADER + b"0,0,0,0\n0.001,1,1,1.05\n")
    assert small["status"] == "threshold_not_proven"
    assert small["first_breach"] is None
    insufficient = _assess(minimum_abs_work_j=10.0)
    assert insufficient["status"] == "insufficient_work"
    assert insufficient["latest_sample"]["defect_ratio_lower_bound"] is None


@pytest.mark.parametrize(
    "diagnostics",
    [
        HEADER + b"0,0,0,0\n0.001,nan,1,1\n",
        HEADER + b"0,0,0,0\n0.001,2,1,1\n",
        HEADER + b"0,0,0,0\n0.001,0,1,1\n0.002,0,0.5,1\n",
        HEADER + b"0,0,0,0\n0.001,0,1,1\n0.001,0,2,1\n",
        HEADER + b"0.001,1,1,1\n",
        HEADER + b"0,0,0,0\n0.001,0,1,\n",
        b"t_s,motor_work_J\n0,0\n",
    ],
)
def test_invalid_or_mismatched_cumulative_diagnostics_are_rejected(diagnostics) -> None:
    with pytest.raises(ValueError):
        _assess(diagnostics)


def test_cli_checks_source_hash_before_classifying(tmp_path: Path) -> None:
    source = tmp_path / "rotation_diagnostics.csv"
    source.write_bytes(TRACE)
    command = [
        sys.executable,
        str(SCRIPT),
        str(source),
        "--initial-potential-upper-j",
        "0.2",
        "--minimum-abs-work-j",
        "1",
        "--maximum-defect-ratio",
        "0.1",
        "--expected-sha256",
    ]
    digest = hashlib.sha256(TRACE).hexdigest()
    result = subprocess.run(
        [*command, digest], check=True, capture_output=True, text=True
    )
    assert json.loads(result.stdout)["status"] == "threshold_exceeded"
    source.write_bytes(TRACE + b"0.004,5,6,6\n")
    mismatch = subprocess.run(
        [*command, digest], check=False, capture_output=True, text=True
    )
    assert mismatch.returncode != 0
    assert "does not match the verified snapshot" in mismatch.stderr
