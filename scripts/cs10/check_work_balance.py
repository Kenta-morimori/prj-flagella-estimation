"""Find a proven work-balance breach in saved contact diagnostics."""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
from typing import Any

TIME = "t_s"
WORK = "motor_work_J"
ABS_WORK = "motor_work_abs_J"
DISSIPATION = "frozen_discrete_contact_dissipation_J"


def assess(
    diagnostics: bytes,
    *,
    initial_potential_upper_j: float,
    minimum_abs_work_j: float,
    maximum_defect_ratio: float,
) -> dict[str, Any]:
    """Use U(t) >= 0 to bound (U(t) - U(0) + dissipation - motor work) / |work|."""
    if not math.isfinite(initial_potential_upper_j) or initial_potential_upper_j < 0:
        raise ValueError(
            "The initial potential upper bound must be finite and nonnegative"
        )
    for value in (minimum_abs_work_j, maximum_defect_ratio):
        if not math.isfinite(value) or value <= 0:
            raise ValueError(
                "The absolute-work floor and defect limit must be finite and positive"
            )

    reader = csv.DictReader(io.StringIO(diagnostics.decode("utf-8"), newline=""))
    columns = (TIME, WORK, ABS_WORK, DISSIPATION)
    if reader.fieldnames is None or any(
        reader.fieldnames.count(key) != 1 for key in columns
    ):
        raise ValueError("Missing or ambiguous contact work diagnostics")

    previous_t = -math.inf
    previous_abs_work = 0.0
    latest = first_breach = None
    sample_count = eligible_count = 0
    for row in reader:
        try:
            t, work, abs_work, loss = (float(row[key]) for key in columns)
        except (TypeError, ValueError) as exc:
            raise ValueError(
                f"Invalid work diagnostics on CSV line {reader.line_num}"
            ) from exc
        if (
            not all(map(math.isfinite, (t, work, abs_work, loss)))
            or t < 0
            or t <= previous_t
            or abs_work < previous_abs_work
            or loss < 0
            or abs(work) - abs_work > 1e-12 * abs_work
            or (sample_count == 0 and (t, work, abs_work, loss) != (0.0, 0.0, 0.0, 0.0))
        ):
            raise ValueError(
                f"Inconsistent cumulative work on CSV line {reader.line_num}"
            )
        sample_count += 1
        previous_t, previous_abs_work = t, abs_work
        lower_bound = None
        if abs_work >= minimum_abs_work_j:
            lower_bound = (loss - initial_potential_upper_j - work) / abs_work
            if not math.isfinite(lower_bound):
                raise ValueError(
                    f"Work-defect ratio overflow on CSV line {reader.line_num}"
                )
            eligible_count += 1
        latest = {
            "t_s": t,
            "signed_motor_work_J": work,
            "absolute_motor_work_J": abs_work,
            "dissipation_J": loss,
            "defect_ratio_lower_bound": lower_bound,
        }
        if (
            first_breach is None
            and lower_bound is not None
            and lower_bound >= maximum_defect_ratio
        ):
            first_breach = latest
    if latest is None:
        raise ValueError("No work diagnostics rows")

    if first_breach is not None:
        status = "threshold_exceeded"
    elif eligible_count:
        status = "threshold_not_proven"
    else:
        status = "insufficient_work"
    return {
        "status": status,
        "sample_count": sample_count,
        "eligible_sample_count": eligible_count,
        "initial_potential_upper_J": initial_potential_upper_j,
        "minimum_abs_work_J": minimum_abs_work_j,
        "maximum_defect_ratio": maximum_defect_ratio,
        "diagnostics_sha256": hashlib.sha256(diagnostics).hexdigest(),
        "first_breach": first_breach,
        "latest_sample": latest,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("diagnostics_csv", type=Path)
    parser.add_argument("--expected-sha256", required=True)
    parser.add_argument("--initial-potential-upper-j", required=True, type=float)
    parser.add_argument("--minimum-abs-work-j", required=True, type=float)
    parser.add_argument("--maximum-defect-ratio", required=True, type=float)
    args = parser.parse_args()
    try:
        diagnostics = args.diagnostics_csv.read_bytes()
        if hashlib.sha256(diagnostics).hexdigest() != args.expected_sha256.lower():
            raise ValueError(
                "The work CSV does not match the verified snapshot SHA-256"
            )
        result = assess(
            diagnostics,
            initial_potential_upper_j=args.initial_potential_upper_j,
            minimum_abs_work_j=args.minimum_abs_work_j,
            maximum_defect_ratio=args.maximum_defect_ratio,
        )
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
