"""Compact archive-cadence summaries of accepted-step forces and torques."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np

_FORCE_TERMS = ("motor", "spring", "bend", "torsion", "hook", "repulsion", "total")
_STEP_METRICS = (
    "motor_torque_balance_residual_ratio",
    "flag_flag_repulsion_force_max_N",
    "flag_flag_helix_bead_dist_min_um",
    "flag_flag_helix_close_pair_count",
)
_METRICS = (
    tuple(f"body_{term}_axial_torque_Nm" for term in _FORCE_TERMS) + _STEP_METRICS
)
_STATS = ("mean", "min", "max", "valid_steps")


class ForceWindowDiagnosticsRecorder:
    """Aggregate without retaining step rows or changing the integration."""

    def __init__(self, model, output_dir: Path, interval_s: float):
        self.body = model.body_indices
        self.first, self.last = (
            model.body_layer_indices[0],
            model.body_layer_indices[-1],
        )
        self.interval_s = interval_s
        self.next_t_s = interval_s
        self.start_s = self.end_s = 0.0
        self._reset()
        self.file = (output_dir / "force_window_diagnostics.csv").open(
            "w", encoding="utf-8", newline=""
        )
        self.writer = csv.writer(self.file)
        self.writer.writerow(
            ["start_s", "end_s", "accepted_steps"]
            + [f"{name}_{stat}" for name in _METRICS for stat in _STATS]
        )
        (output_dir / "force_window_diagnostics_manifest.json").write_text(
            json.dumps(
                {
                    "interval_s": interval_s,
                    "window": "Accepted steps with end time in (start_s, end_s]; final partial window is retained.",
                    "torque": "Body-bead force terms about the body-bead centroid, projected on the axis from first to last body layer at step start.",
                    "hook": "Includes the attachment frame term where enabled.",
                    "interpretation": "Direct torque on body beads; not an angular velocity or an RPY mobility decomposition.",
                    "contact": "Existing step-summary bead proximity and repulsion proxies.",
                    "statistics": "Unweighted mean, min, max over finite samples; blank when no valid steps.",
                    "qc_gate": False,
                },
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )

    def _reset(self):
        self.steps = 0
        self.count = np.zeros(len(_METRICS), dtype=int)
        self.total = np.zeros(len(_METRICS))
        self.minimum = np.full(len(_METRICS), np.inf)
        self.maximum = np.full(len(_METRICS), -np.inf)

    def record(self, diag, t_s: float, step_row):
        pos = diag.positions_before_m
        axis = pos[self.last].mean(axis=0) - pos[self.first].mean(axis=0)
        norm = np.linalg.norm(axis)
        if norm > 0 and np.isfinite(norm):
            # a·(r×F) = (a×r)·F: project each force term with the same moment arm.
            body = pos[self.body]
            arms = np.cross(axis / norm, body - body.mean(axis=0))
            torques = [
                np.einsum("ij,ij->", arms, getattr(diag, f"{term}_forces")[self.body])
                for term in _FORCE_TERMS
            ]
        else:
            torques = [np.nan] * len(_FORCE_TERMS)
        row = step_row or {}
        values = np.asarray(
            torques + [row.get(name, np.nan) for name in _STEP_METRICS], dtype=float
        )
        valid = np.isfinite(values)
        self.count += valid
        self.total += np.where(valid, values, 0.0)
        np.minimum(self.minimum, values, out=self.minimum, where=valid)
        np.maximum(self.maximum, values, out=self.maximum, where=valid)
        self.steps += 1
        self.end_s = t_s
        if t_s + 1e-12 >= self.next_t_s:
            self._write()
            while self.next_t_s <= t_s + 1e-12:
                self.next_t_s += self.interval_s

    def _write(self):
        if not self.steps:
            return
        values = [self.start_s, self.end_s, self.steps]
        for i, count in enumerate(self.count):
            values.extend(
                (self.total[i] / count, self.minimum[i], self.maximum[i], count)
                if count
                else ("", "", "", 0)
            )
        self.writer.writerow(values)
        self.start_s = self.end_s
        self._reset()

    def flush(self):
        if not self.file.closed:
            self.file.flush()

    def close(self):
        self._write()
        self.file.close()
