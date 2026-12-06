"""bead-spring + RPY のシミュレーションラッパ。"""

from __future__ import annotations

import json
import logging
import math
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, List, Tuple

import numpy as np

from sim_swim.analysis.hydrodynamics import HydroSample
from sim_swim.analysis.online_run_summary import OnlineRunSummary
from sim_swim.analysis.run_summary import write_run_summary
from sim_swim.dynamics.engine import DynamicsEngine
from sim_swim.model.builder import ModelBuilder
from sim_swim.sim.debug_summary import (
    BodyConstraintDiagnosticsRecorder,
    BodyConstraintLocalDiagnosticsRecorder,
    StepSummaryRecorder,
)
from sim_swim.sim.flagella_geometry import FlagellaRig
from sim_swim.sim.helix_axis import estimate_helix_radius_pitch_over_b
from sim_swim.sim.params import SimulationConfig
from sim_swim.sim.rotation_diagnostics import RotationDiagnosticsRecorder

M_TO_UM = 1e6

INITIAL_GEOMETRY_CONTRACT = {
    "bond_mean_rel_tol": 0.02,
    "bond_minmax_rel_tol": 0.05,
    "helix_radius_abs_tol_over_b": 0.035,
    "helix_pitch_rel_tol": 0.05,
    "bend_err_max_deg": 5.0,
    "torsion_err_max_deg": 5.0,
    "tangent_vs_rear_target_deg": 90.0,
    "tangent_vs_rear_abs_tol_deg": 10.0,
}


class SimulationInterrupted(RuntimeError):
    """A cooperative stop requested at a completed internal-step boundary."""


def _quat_normalize(q: np.ndarray) -> np.ndarray:
    norm = np.linalg.norm(q)
    if norm == 0:
        return np.array([0.0, 0.0, 0.0, 1.0], dtype=float)
    return q / norm


def _quat_multiply(q1: np.ndarray, q2: np.ndarray) -> np.ndarray:
    """Hamilton積でクォータニオンを合成する。"""
    x1, y1, z1, w1 = q1
    x2, y2, z2, w2 = q2
    return np.array(
        [
            w1 * x2 + x1 * w2 + y1 * z2 - z1 * y2,
            w1 * y2 - x1 * z2 + y1 * w2 + z1 * x2,
            w1 * z2 + x1 * y2 - y1 * x2 + z1 * w2,
            w1 * w2 - x1 * x2 - y1 * y2 - z1 * z2,
        ],
        dtype=float,
    )


def _rotate_vec(q: np.ndarray, v: np.ndarray) -> np.ndarray:
    """クォータニオンでベクトルを回転する。"""
    v_q = np.array([v[0], v[1], v[2], 0.0], dtype=float)
    q_conj = np.array([-q[0], -q[1], -q[2], q[3]], dtype=float)
    return _quat_multiply(_quat_multiply(q, v_q), q_conj)[:3]


def _quat_to_rotmat(q: np.ndarray) -> np.ndarray:
    """クォータニオンから回転行列を計算する。"""
    x, y, z, w = q
    return np.array(
        [
            [1 - 2 * (y**2 + z**2), 2 * (x * y - z * w), 2 * (x * z + y * w)],
            [2 * (x * y + z * w), 1 - 2 * (x**2 + z**2), 2 * (y * z - x * w)],
            [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x**2 + y**2)],
        ],
        dtype=float,
    )


def _quat_from_two_vectors(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    a_n = a / max(np.linalg.norm(a), 1e-12)
    b_n = b / max(np.linalg.norm(b), 1e-12)
    dot = float(np.clip(np.dot(a_n, b_n), -1.0, 1.0))

    if dot < -0.999999:
        axis = np.array([0.0, 1.0, 0.0], dtype=float)
        if abs(a_n[1]) > 0.9:
            axis = np.array([0.0, 0.0, 1.0], dtype=float)
        axis = axis - np.dot(axis, a_n) * a_n
        axis = axis / max(np.linalg.norm(axis), 1e-12)
        return np.array([axis[0], axis[1], axis[2], 0.0], dtype=float)

    cross = np.cross(a_n, b_n)
    q = np.array([cross[0], cross[1], cross[2], 1.0 + dot], dtype=float)
    return _quat_normalize(q)


def _omega_from_quats(q_prev: np.ndarray, q_curr: np.ndarray, dt: float) -> np.ndarray:
    if dt <= 0:
        return np.zeros(3, dtype=float)
    q_prev_conj = np.array([-q_prev[0], -q_prev[1], -q_prev[2], q_prev[3]], dtype=float)
    dq = _quat_multiply(q_curr, q_prev_conj)
    dq = _quat_normalize(dq)

    if dq[3] < 0.0:
        dq = -dq

    v = dq[:3]
    w = float(np.clip(dq[3], -1.0, 1.0))
    nv = np.linalg.norm(v)
    if nv < 1e-12:
        return np.zeros(3, dtype=float)

    axis = v / nv
    angle = 2.0 * math.atan2(nv, w)
    return axis * (angle / dt)


def _triplet_angle_deg(positions_m: np.ndarray, triplet: np.ndarray) -> float:
    i, j, k = (int(triplet[0]), int(triplet[1]), int(triplet[2]))
    u = positions_m[i] - positions_m[j]
    v = positions_m[k] - positions_m[j]
    nu = max(float(np.linalg.norm(u)), 1e-18)
    nv = max(float(np.linalg.norm(v)), 1e-18)
    c = float(np.clip(np.dot(u, v) / (nu * nv), -1.0, 1.0))
    return float(np.rad2deg(np.arccos(c)))


def _vector_angle_deg(a: np.ndarray, b: np.ndarray) -> float:
    na = max(float(np.linalg.norm(a)), 1e-18)
    nb = max(float(np.linalg.norm(b)), 1e-18)
    c = float(np.clip(np.dot(a, b) / (na * nb), -1.0, 1.0))
    return float(np.rad2deg(np.arccos(c)))


def _dihedral_angle_deg(positions_m: np.ndarray, quad: np.ndarray) -> float:
    a_i, b_i, c_i, d_i = (int(quad[0]), int(quad[1]), int(quad[2]), int(quad[3]))
    a = positions_m[a_i]
    b = positions_m[b_i]
    c = positions_m[c_i]
    d = positions_m[d_i]

    b0 = a - b
    b1 = c - b
    b2 = d - c
    b1n = b1 / max(float(np.linalg.norm(b1)), 1e-18)
    v = b0 - np.dot(b0, b1n) * b1n
    w = b2 - np.dot(b2, b1n) * b1n
    x = float(np.dot(v, w))
    y = float(np.dot(np.cross(b1n, v), w))
    return float(np.rad2deg(np.arctan2(y, x)))


def _wrap_deg(deg: float) -> float:
    return float((deg + 180.0) % 360.0 - 180.0)


def _duration_matches_config(duration_s: float, config_duration_s: float) -> bool:
    return math.isclose(
        float(duration_s),
        float(config_duration_s),
        rel_tol=1.0e-12,
        abs_tol=1.0e-15,
    )


@dataclass
class SimulationState:
    """1時刻分の観測互換データ。"""

    t: float
    position_um: Tuple[float, float, float]
    quaternion: Tuple[float, float, float, float]
    velocity_um_s: Tuple[float, float, float]
    omega_rad_s: Tuple[float, float, float]
    bead_positions_um: np.ndarray
    flag_states: Tuple[int, ...] = ()
    reverse_flagella: Tuple[int, ...] = ()


def _interpolate_state(
    before: SimulationState, after: SimulationState, target_t: float
) -> SimulationState:
    """Interpolate an archive-only state at an exact physical time.

    The integrator still advances with its configured fixed ``dt_star``.  This
    only makes compact archive timestamps comparable when an archive interval
    is not an integer multiple of that internal step.
    """

    span = max(float(after.t - before.t), 1e-30)
    fraction = float(np.clip((target_t - before.t) / span, 0.0, 1.0))

    q0 = np.asarray(before.quaternion, dtype=float)
    q1 = np.asarray(after.quaternion, dtype=float)
    if float(np.dot(q0, q1)) < 0.0:
        q1 = -q1
    dot = float(np.clip(np.dot(q0, q1), -1.0, 1.0))
    angle = math.acos(dot)
    if angle <= 1e-12:
        quaternion = q0 + fraction * (q1 - q0)
    else:
        scale = math.sin(angle)
        quaternion = (
            math.sin((1.0 - fraction) * angle) / scale * q0
            + math.sin(fraction * angle) / scale * q1
        )
    quaternion /= max(float(np.linalg.norm(quaternion)), 1e-30)

    def linear(first: Tuple[float, float, float], second: Tuple[float, float, float]):
        return tuple(
            (
                np.asarray(first, dtype=float)
                + fraction
                * (np.asarray(second, dtype=float) - np.asarray(first, dtype=float))
            ).tolist()
        )

    return SimulationState(
        t=float(target_t),
        position_um=linear(before.position_um, after.position_um),
        quaternion=tuple(quaternion.tolist()),
        velocity_um_s=linear(before.velocity_um_s, after.velocity_um_s),
        omega_rad_s=linear(before.omega_rad_s, after.omega_rad_s),
        bead_positions_um=(
            before.bead_positions_um
            + fraction * (after.bead_positions_um - before.bead_positions_um)
        ),
        flag_states=after.flag_states if fraction > 0.0 else before.flag_states,
        reverse_flagella=(
            after.reverse_flagella if fraction > 0.0 else before.reverse_flagella
        ),
    )


class Simulator:
    """時間ループと出力変換を担う薄いラッパ。"""

    def __init__(self, config: SimulationConfig):
        self.config = config
        self.config.validate_execution_supported()
        self.config.validate_time_scaling()
        self.model = ModelBuilder(config).build()
        self.engine = DynamicsEngine(self.model, config)
        self.rig = FlagellaRig(
            body_layer_indices=[arr.copy() for arr in self.model.body_layer_indices],
            body_ring_edges=self.model.body_ring_edges.copy(),
            body_vertical_edges=self.model.body_vertical_edges.copy(),
            body_spring_edges=self._body_spring_edges_for_render(),
            flagella_indices=[arr.copy() for arr in self.model.flagella_indices],
            hook_triplets=self.model.hook_triplets.copy(),
        )
        self.initial_geometry_summary = self._build_initial_geometry_summary()
        self.hydro_samples: list[HydroSample] = []

    def _body_spring_edges_for_render(self) -> np.ndarray:
        pairs = self.model.spring_pairs
        if pairs.size == 0:
            return np.zeros((0, 2), dtype=int)
        bi = self.model.bead_is_body[pairs[:, 0]]
        bj = self.model.bead_is_body[pairs[:, 1]]
        body_rows = np.where(bi & bj)[0]
        return pairs[body_rows].astype(int, copy=True)

    def implementation_manifest(self) -> dict[str, Any]:
        """Return provenance enriched with observed motor reaction diagnostics."""

        manifest = self.config.implementation_manifest(
            reaction_support_bead_counts=sorted(
                self.engine.motor_reaction_support_bead_counts_observed
            ),
            reaction_fallback_used=self.engine.motor_reaction_fallback_used,
        )
        manifest["geometry"]["actual"] = self.initial_geometry_summary["geometry"]
        if self.model.initial_geometry_metadata:
            manifest["geometry"]["initial_state"] = self.model.initial_geometry_metadata
        manifest["topology"] = {
            "total_beads": int(self.model.positions_m.shape[0]),
            "body_beads": int(self.model.body_indices.size),
            "flagella_count": len(self.model.flagella_indices),
            "flagellum_beads_per_filament": [
                int(indices.size) for indices in self.model.flagella_indices
            ],
            "spring_segment_count": int(self.model.spring_pairs.shape[0]),
            "segment_repulsion_pair_count": int(
                self.engine.segment_pair_indices_for_repulsion.shape[0]
            ),
            "segment_repulsion_pair_counts": dict(
                self.engine.segment_repulsion_pair_counts
            ),
        }
        return manifest

    def _build_initial_geometry_summary(self) -> dict[str, Any]:
        pos = self.model.positions_m
        b_m = max(self.config.b_m, 1e-30)

        first_layer = np.mean(pos[self.model.body_layer_indices[0]], axis=0)
        last_layer = np.mean(pos[self.model.body_layer_indices[-1]], axis=0)
        body_axis = last_layer - first_layer
        body_axis = body_axis / max(float(np.linalg.norm(body_axis)), 1e-18)
        rear_dir = -body_axis

        bend_target = float(self.config.potentials.bend.theta0_deg["normal"])
        torsion_target = float(self.config.potentials.torsion.phi0_deg["normal"])
        bond_target_over_b = float(self.config.flagella.bond_L_over_b)
        radius_target_over_b = float(self.config.flagella.helix_init.radius_over_b)
        pitch_target_over_b = float(self.config.flagella.helix_init.pitch_over_b)
        layer_centroids = np.asarray(
            [np.mean(pos[layer], axis=0) for layer in self.model.body_layer_indices]
        )
        layer_radii = np.asarray(
            [
                np.mean(np.linalg.norm(pos[layer] - centroid, axis=1))
                for layer, centroid in zip(
                    self.model.body_layer_indices, layer_centroids, strict=True
                )
            ]
        )
        body_length_over_b = float(
            np.linalg.norm(layer_centroids[-1] - layer_centroids[0]) / b_m
        )
        body_width_over_b = float(2.0 * np.mean(layer_radii) / b_m)
        attach_topology: list[dict[str, int]] = []
        for flag_id, attach_raw in enumerate(self.model.flagella_attach_body_indices):
            attach = int(attach_raw)
            for layer_id, layer in enumerate(self.model.body_layer_indices):
                slots = np.where(layer.astype(int, copy=False) == attach)[0]
                if slots.size:
                    attach_topology.append(
                        {
                            "flag_id": int(flag_id),
                            "body_bead_index": attach,
                            "layer": int(layer_id),
                            "slot": int(slots[0]),
                        }
                    )
                    break

        geometry = {
            "total_beads": int(pos.shape[0]),
            "body_beads": int(self.model.body_indices.size),
            "flagellum_beads": [
                int(indices.size) for indices in self.model.flagella_indices
            ],
            "body_layers": int(len(self.model.body_layer_indices)),
            "body_slots_per_layer": int(self.config.body.prism.n_prism),
            "body_length_over_b": body_length_over_b,
            "body_width_over_b": body_width_over_b,
            "body_layer_radius_over_b": [float(radius / b_m) for radius in layer_radii],
            "body_ring_edges": int(self.model.body_ring_edges.shape[0]),
            "body_vertical_edges": int(self.model.body_vertical_edges.shape[0]),
            "body_diagonal_edges": int(self.model.body_diagonal_edges.shape[0]),
            "diagonal_braces_enabled": bool(
                self.config.body.prism.diagonal_braces_enabled
            ),
            "hook_length_over_b": float(self.config.hook.length_over_b),
            "flagellum_bond_length_over_b": bond_target_over_b,
            "attachment_topology": attach_topology,
        }

        summary: dict[str, Any] = {
            "geometry": geometry,
            "potentials": {
                "spring_formulation": str(self.config.potentials.spring.formulation),
                "spring_H_over_T_over_b": float(
                    self.config.potentials.spring.H_over_T_over_b
                ),
                "spring_s": float(self.config.potentials.spring.s),
            },
            "flagella": {
                "init_mode": str(self.config.flagella.init_mode),
                "placement_mode": str(self.config.flagella.placement_mode),
                "initial_phase_mode": str(self.config.flagella.initial_phase_mode),
                "initial_helix_axis_from_rear_deg": (
                    float(self.config.flagella.initial_helix_axis_from_rear_deg)
                    if self.config.flagella.initial_helix_axis_from_rear_deg is not None
                    else None
                ),
                "stub_mode": str(self.config.flagella.stub_mode),
                "n_flagella": int(self.config.flagella.n_flagella),
                "n_beads_per_flagellum": int(
                    self.config.flagella.n_beads_per_flagellum
                ),
                "bond_L_over_b": bond_target_over_b,
                "hook_length_over_b": float(self.config.hook.length_over_b),
                "target_helix_radius_over_b": radius_target_over_b,
                "target_helix_pitch_over_b": pitch_target_over_b,
                "target_theta0_deg_normal": bend_target,
                "target_phi0_deg_normal": torsion_target,
                "geometry_contract": {
                    "target_bond_length_over_b": bond_target_over_b,
                    "target_helix_radius_over_b": radius_target_over_b,
                    "target_helix_pitch_over_b": pitch_target_over_b,
                    "target_bend_angle_deg": bend_target,
                    "target_torsion_angle_deg": torsion_target,
                    "tolerances": dict(INITIAL_GEOMETRY_CONTRACT),
                },
                "source_of_truth": (
                    [
                        "bond_L_over_b",
                        "potentials.bend.theta0_deg.normal",
                        "potentials.torsion.phi0_deg.normal",
                        "n_beads_per_flagellum",
                        "n_flagella",
                    ]
                    if self.config.flagella.init_mode == "paper_table1"
                    else [
                        "helix_init.radius_over_b",
                        "helix_init.pitch_over_b",
                        "bond_L_over_b",
                        "length_over_b",
                        "n_flagella",
                    ]
                ),
            },
            "seed": {
                "global_seed": int(self.config.seed.global_seed),
                "attach_seed": (
                    int(self.config.seed.attach_seed)
                    if self.config.seed.attach_seed is not None
                    else int(self.config.seed.global_seed)
                ),
                "phase_seed": (
                    int(self.config.seed.phase_seed)
                    if self.config.seed.phase_seed is not None
                    else int(self.config.seed.global_seed)
                ),
            },
            "per_flagellum": [],
        }
        tangent_target_deg = INITIAL_GEOMETRY_CONTRACT["tangent_vs_rear_target_deg"]
        enforce_base_tangent = (
            self.config.flagella.initial_helix_axis_from_rear_deg is None
        )
        summary["flagella"]["geometry_contract"]["enforce_base_tangent"] = (
            enforce_base_tangent
        )

        for f_id, idxs in enumerate(self.model.flagella_indices):
            idx = idxs.astype(int, copy=False)
            pts = pos[idx]
            bonds = np.linalg.norm(pts[1:] - pts[:-1], axis=1)
            contour_len_um = float(np.sum(bonds) * M_TO_UM)
            end_to_end_len_um = float(np.linalg.norm(pts[-1] - pts[0]) * M_TO_UM)
            bond_mean_um = float(np.mean(bonds) * M_TO_UM)
            bond_min_um = float(np.min(bonds) * M_TO_UM)
            bond_max_um = float(np.max(bonds) * M_TO_UM)
            bond_mean_over_b = float(np.mean(bonds) / b_m)
            bond_min_over_b = float(np.min(bonds) / b_m)
            bond_max_over_b = float(np.max(bonds) / b_m)
            radius_over_b, pitch_over_b = estimate_helix_radius_pitch_over_b(
                pts,
                b_m,
            )

            attach_first_len_um = float("nan")
            hook_angle_deg = float("nan")
            attach_first_vs_body_axis_angle_deg = float("nan")
            for triplet in self.model.hook_triplets:
                a, first, second = (int(triplet[0]), int(triplet[1]), int(triplet[2]))
                if first == int(idx[0]) and second == int(idx[1]):
                    attach_first = pos[first] - pos[a]
                    attach_first_len_um = float(np.linalg.norm(attach_first) * M_TO_UM)
                    hook_angle_deg = _triplet_angle_deg(pos, triplet)
                    attach_first_vs_body_axis_angle_deg = _vector_angle_deg(
                        attach_first,
                        body_axis,
                    )
                    break

            bend_rows = np.where(self.model.bending_flag_ids == f_id)[0]
            if bend_rows.size > 0:
                bend_deg = np.asarray(
                    [
                        _triplet_angle_deg(pos, self.model.bending_triplets[row])
                        for row in bend_rows
                    ],
                    dtype=float,
                )
                bend_err = np.abs(bend_deg - bend_target)
            else:
                bend_deg = np.asarray([float("nan")], dtype=float)
                bend_err = np.asarray([float("nan")], dtype=float)

            torsion_rows = np.where(self.model.torsion_flag_ids == f_id)[0]
            if torsion_rows.size > 0:
                torsion_deg = np.asarray(
                    [
                        _dihedral_angle_deg(pos, self.model.torsion_quads[row])
                        for row in torsion_rows
                    ],
                    dtype=float,
                )
                torsion_err = np.asarray(
                    [abs(_wrap_deg(float(v - torsion_target))) for v in torsion_deg],
                    dtype=float,
                )
            else:
                torsion_deg = np.asarray([float("nan")], dtype=float)
                torsion_err = np.asarray([float("nan")], dtype=float)

            tangent0 = pts[1] - pts[0]
            tangent0 = tangent0 / max(float(np.linalg.norm(tangent0)), 1e-18)
            tangent_vs_rear_deg = float(
                np.rad2deg(
                    np.arccos(float(np.clip(np.dot(tangent0, rear_dir), -1.0, 1.0)))
                )
            )

            tol = INITIAL_GEOMETRY_CONTRACT
            failures: list[str] = []
            if (
                abs(bond_mean_over_b - bond_target_over_b)
                > tol["bond_mean_rel_tol"] * bond_target_over_b
            ):
                failures.append("bond_mean")
            if (
                bond_min_over_b
                < (1.0 - tol["bond_minmax_rel_tol"]) * bond_target_over_b
            ):
                failures.append("bond_min")
            if (
                bond_max_over_b
                > (1.0 + tol["bond_minmax_rel_tol"]) * bond_target_over_b
            ):
                failures.append("bond_max")
            if (
                np.isfinite(radius_over_b)
                and abs(radius_over_b - radius_target_over_b)
                > tol["helix_radius_abs_tol_over_b"]
            ):
                failures.append("helix_radius")
            if (
                np.isfinite(pitch_over_b)
                and abs(pitch_over_b - pitch_target_over_b)
                > tol["helix_pitch_rel_tol"] * pitch_target_over_b
            ):
                failures.append("helix_pitch")
            if float(np.max(bend_err)) > tol["bend_err_max_deg"]:
                failures.append("bend_angle")
            if float(np.max(torsion_err)) > tol["torsion_err_max_deg"]:
                failures.append("torsion_angle")
            if (
                enforce_base_tangent
                and abs(tangent_vs_rear_deg - tangent_target_deg)
                > tol["tangent_vs_rear_abs_tol_deg"]
            ):
                failures.append("base_tangent")

            summary["per_flagellum"].append(
                {
                    "flag_id": int(f_id),
                    "attach_body_bead_index": int(
                        self.model.flagella_attach_body_indices[f_id]
                    ),
                    "initial_phase_deg": float(
                        np.rad2deg(self.model.flagella_initial_phases_rad[f_id]) % 360.0
                    ),
                    "bead_count": int(idx.size),
                    "contour_length_um": contour_len_um,
                    "end_to_end_length_um": end_to_end_len_um,
                    "attach_first_length_um": attach_first_len_um,
                    "attach_first_vs_body_axis_angle_deg": (
                        attach_first_vs_body_axis_angle_deg
                    ),
                    "bond_length_mean_um": bond_mean_um,
                    "bond_length_min_um": bond_min_um,
                    "bond_length_max_um": bond_max_um,
                    "bond_length_mean_over_b": bond_mean_over_b,
                    "bond_length_min_over_b": bond_min_over_b,
                    "bond_length_max_over_b": bond_max_over_b,
                    "derived_helix_radius_over_b": radius_over_b,
                    "derived_helix_pitch_over_b": pitch_over_b,
                    "initial_hook_angle_deg": hook_angle_deg,
                    "initial_bend_angle_mean_deg": float(np.mean(bend_deg)),
                    "initial_bend_angle_max_deg": float(np.max(bend_deg)),
                    "initial_bend_err_mean_deg": float(np.mean(bend_err)),
                    "initial_bend_err_max_deg": float(np.max(bend_err)),
                    "initial_torsion_angle_mean_deg": (
                        float(
                            np.rad2deg(
                                np.arctan2(
                                    np.mean(np.sin(np.deg2rad(torsion_deg))),
                                    np.mean(np.cos(np.deg2rad(torsion_deg))),
                                )
                            )
                        )
                        if np.isfinite(torsion_deg).all()
                        else float("nan")
                    ),
                    "initial_torsion_angle_max_deg": float(np.max(torsion_deg)),
                    "initial_torsion_err_mean_deg": float(np.mean(torsion_err)),
                    "initial_torsion_err_max_deg": float(np.max(torsion_err)),
                    "initial_tangent_vs_rear_direction_angle_deg": tangent_vs_rear_deg,
                    "initial_geometry_pass": not failures,
                    "initial_geometry_failures": failures,
                }
            )

        if self.model.initial_geometry_metadata:
            summary["initial_geometry_state"] = self.model.initial_geometry_metadata
            summary["flagella"]["initial_phase_source"] = "imported common distal phase"
            summary["flagella"]["source_of_truth"].append(
                "flagella.initial_bundle_state_path + SHA-256"
            )
        return summary

    def _observe(self, t: float, prev: SimulationState | None) -> SimulationState:
        body_pts = self.model.positions_m[self.model.body_indices]
        center_m = body_pts.mean(axis=0)

        first_layer = self.model.positions_m[self.model.body_layer_indices[0]].mean(
            axis=0
        )
        last_layer = self.model.positions_m[self.model.body_layer_indices[-1]].mean(
            axis=0
        )
        axis = last_layer - first_layer
        if np.linalg.norm(axis) < 1e-15:
            axis = np.array([1.0, 0.0, 0.0], dtype=float)
        q = _quat_from_two_vectors(np.array([1.0, 0.0, 0.0], dtype=float), axis)

        if prev is None:
            vel_um_s = np.zeros(3, dtype=float)
            omega = np.zeros(3, dtype=float)
        else:
            dt = max(t - prev.t, 1e-12)
            prev_center_m = np.array(prev.position_um, dtype=float) / M_TO_UM
            vel_um_s = ((center_m - prev_center_m) / dt) * M_TO_UM
            prev_q = np.array(prev.quaternion, dtype=float)
            omega = _omega_from_quats(prev_q, q, dt)

        return SimulationState(
            t=float(t),
            position_um=tuple((center_m * M_TO_UM).tolist()),
            quaternion=tuple(q.tolist()),
            velocity_um_s=tuple(vel_um_s.tolist()),
            omega_rad_s=tuple(omega.tolist()),
            bead_positions_um=self.model.positions_m.copy() * M_TO_UM,
            flag_states=tuple(int(s) for s in self.model.flag_states.tolist()),
            reverse_flagella=tuple(
                int(i) for i in self.model.reverse_flagella.tolist()
            ),
        )

    def run(
        self,
        duration_s: float,
        logger: logging.Logger | None = None,
        progress_interval: int | None = None,
        step_summary_dir: Path | None = None,
        stop_on_shape_fail: bool = False,
        flush_interval_steps: int = 1,
        record_body_diagnostics: bool | None = None,
        record_body_local_diagnostics: bool | None = None,
        state_sample_interval_steps: int = 1,
        output_policy: str | None = None,
        archive_interval_s: float | None = None,
        checkpoint_callback: Callable[..., None] | None = None,
        interrupt_requested: Callable[[], str | None] | None = None,
    ) -> List[SimulationState]:
        """与えた時間だけシミュレーションして状態列を返す。

        Args:
            duration_s: シミュレーション時間 [s]。
            logger: 進捗を出力するロガー（任意）。
            progress_interval: 進捗ログのステップ間隔。None なら自動設定。
            stop_on_shape_fail: True の場合、`shape_pass_nonbody` が False
                になった時点で早期停止する。sweep用の診断補助で、通常実行では
                False のままにする。
            flush_interval_steps: CSV flush の記録 row 間隔。
            record_body_diagnostics: True の場合、長時間runでも body constraint
                diagnostics を記録する。None では従来互換として 0.05 s 以下だけ
                記録する。
            record_body_local_diagnostics: body local diagnosticsの出力指定。
                Noneではrecord_body_diagnosticsと同じ判定を使う。
            state_sample_interval_steps: 返却stateのstep間隔。初期・最終stateは常に残す。
            output_policy: ``debug`` は従来互換の全step CSV/state、``compact`` は
                物理時間一様 archive とオンラインQC集約を使う。
            checkpoint_callback: compact runの定期evidence保存callback。
            interrupt_requested: 停止要求を返すcallback。次のstep境界で安全停止する。
        """

        tau_s = self.config.tau_s
        dt_star = max(self.config.dt_star, 1e-12)
        duration_star = max(float(duration_s), 0.0) / max(tau_s, 1e-30)
        if _duration_matches_config(duration_s, self.config.time.duration_s):
            total_steps = self.config.total_steps
        else:
            total_steps = max(0, int(math.ceil(duration_star / dt_star)))
        flush_interval_steps = max(1, int(flush_interval_steps))
        state_sample_interval_steps = max(1, int(state_sample_interval_steps))
        output_policy = output_policy or self.config.output.policy
        if output_policy not in {"debug", "compact"}:
            raise ValueError("output_policy must be 'debug' or 'compact'")
        checkpoint_interval_steps = (
            self.config.output.checkpoint_interval_steps
            if output_policy == "compact" and checkpoint_callback is not None
            else 0
        )
        archive_interval_s = float(
            self.config.output.archive_interval_s
            if archive_interval_s is None
            else archive_interval_s
        )
        if archive_interval_s <= 0.0:
            raise ValueError("archive_interval_s must be positive")
        if (
            self.config.hydrodynamics.enabled
            and archive_interval_s < self.config.dt_s - 1.0e-15
        ):
            raise ValueError(
                "hydrodynamics archive_interval_s must be at least the integration dt"
            )

        states: List[SimulationState] = []
        self.hydro_samples = []
        wall_start = time.perf_counter()

        if progress_interval is None:
            progress_interval = 1000 if total_steps >= 10000 else 100
        progress_interval = max(1, int(progress_interval))

        if logger is not None:
            logger.info(
                (
                    "Simulation loop start: total_steps=%d, dt_star=%.6e, "
                    "dt_s=%.6e s, duration_star=%.6e, progress_interval=%d"
                ),
                total_steps,
                dt_star,
                self.config.dt_s,
                duration_star,
                progress_interval,
            )

        prev = None
        states.append(self._observe(0.0, prev))
        compact_step_start = states[0]
        debug_recorder = (
            StepSummaryRecorder(
                self.model,
                self.config,
                step_summary_dir,
                flush_interval_steps=flush_interval_steps,
                emit_csv=output_policy == "debug",
            )
            if step_summary_dir is not None
            else None
        )
        if step_summary_dir is not None:
            step_summary_dir.mkdir(parents=True, exist_ok=True)
            initial_summary_path = step_summary_dir / "initial_geometry_summary.json"
            initial_summary_path.write_text(
                json.dumps(self.initial_geometry_summary, ensure_ascii=False, indent=2),
                encoding="utf-8",
            )
            if logger is not None:
                logger.info(
                    "Saved initial geometry summary to %s", initial_summary_path
                )
        record_body_diag = (
            duration_s <= 0.05
            if record_body_diagnostics is None
            else bool(record_body_diagnostics)
        )
        if output_policy == "compact":
            record_body_diag = True
        body_diag_recorder = (
            BodyConstraintDiagnosticsRecorder(
                self.model,
                self.config,
                step_summary_dir,
                emit_csv=output_policy == "debug",
            )
            if step_summary_dir is not None and record_body_diag
            else None
        )
        body_local_diag_recorder = (
            BodyConstraintLocalDiagnosticsRecorder(self.model, step_summary_dir)
            if step_summary_dir is not None
            and output_policy == "debug"
            and (
                record_body_diag
                if record_body_local_diagnostics is None
                else bool(record_body_local_diagnostics)
            )
            else None
        )
        online_summary = OnlineRunSummary(expected_steps=total_steps)
        rotation_recorder = (
            RotationDiagnosticsRecorder(
                self.model,
                step_summary_dir,
                archive_interval_s,
                frozen_torsion_work=self.config.time.integration_method
                == "torsion_exponential",
                discrete_contact_work=self.config.time.uses_contact_integration,
            )
            if step_summary_dir is not None and self.config.output.rotation_diagnostics
            else None
        )
        next_archive_t_s = archive_interval_s
        next_hydro_sample_t_s = 0.0
        completed_normally = False
        completion_reason = "completed all planned steps"
        completed = 0
        attempting_step = None
        partial_checkpoint_written = False

        def emit_checkpoint(*, status: str, reason: str) -> None:
            nonlocal partial_checkpoint_written
            if checkpoint_callback is None:
                return
            terminal_state = None
            terminal_work = None
            if status == "partial":
                accepted_t_s = self.engine.t_star * tau_s
                if states[-1].t < accepted_t_s - 1e-15:
                    boundary = compact_step_start
                    if boundary.t < accepted_t_s - 1e-15:
                        boundary = self._observe(accepted_t_s, boundary)
                    states.append(boundary)
                if rotation_recorder is not None:
                    rotation_recorder.write(accepted_t_s)
                    terminal_work = {
                        "motor_work_J": rotation_recorder.motor_work,
                        "motor_work_abs_J": rotation_recorder.motor_work_abs,
                        "total_force_work_J": rotation_recorder.total_work,
                        "dissipation_J": rotation_recorder.frozen_dissipation
                        if rotation_recorder.dissipation_column
                        else None,
                    }
                terminal_state = {
                    "positions_m": self.model.positions_m,
                    "flag_states": self.model.flag_states,
                    "torque_signs": self.model.torque_signs,
                    **{
                        f"local_twist_{index}": orientation
                        for index, orientation in enumerate(
                            self.engine.local_twist_orientations
                        )
                    },
                    "completed_steps": completed,
                    "t_star": self.engine.t_star,
                }
            elapsed_s = time.perf_counter() - wall_start
            checkpoint_callback(
                status=status,
                reason=reason,
                completed_steps=completed,
                total_steps=total_steps,
                t_star=float(self.engine.t_star),
                t_s=float(self.engine.t_star * tau_s),
                wall_time_s=elapsed_s,
                steps_per_s=online_summary.count / max(elapsed_s, 1.0e-12),
                online_summary=online_summary,
                states=states,
                diagnostic_row=(debug_recorder.last_row if debug_recorder else None),
                body_row=(body_diag_recorder.last_row if body_diag_recorder else None),
                attempted_step=attempting_step,
                terminal_state=terminal_state,
                terminal_work=terminal_work,
            )
            partial_checkpoint_written = status == "partial"

        try:
            for step in range(total_steps):
                t_star_before = self.engine.t_star
                attempting_step = step + 1
                step_diag = self.engine.step(dt_star)
                t_star_after = self.engine.t_star
                completed = attempting_step
                attempting_step = None
                if rotation_recorder is not None:
                    rotation_recorder.record(
                        step_diag, t_star_after * tau_s, final=completed == total_steps
                    )

                if self.config.hydrodynamics.enabled:
                    t_before_s = t_star_before * tau_s
                    while next_hydro_sample_t_s <= t_before_s + 1e-15:
                        self.hydro_samples.append(
                            HydroSample(
                                t_s=t_before_s,
                                positions_m=step_diag.positions_before_m.copy(),
                                total_forces_N=step_diag.total_forces.copy(),
                            )
                        )
                        next_hydro_sample_t_s += archive_interval_s

                if debug_recorder is not None:
                    debug_recorder.record(
                        step=step, t_star=t_star_after, diag=step_diag
                    )
                    if debug_recorder.last_row is not None:
                        online_summary.record(debug_recorder.last_row)
                    if (
                        stop_on_shape_fail
                        and debug_recorder.last_row is not None
                        and not bool(
                            debug_recorder.last_row.get("shape_pass_nonbody", True)
                        )
                    ):
                        completion_reason = "stopped on shape failure"
                        break
                if body_diag_recorder is not None:
                    body_diag_recorder.record(
                        step=step, t_s=t_star_after * tau_s, diag=step_diag
                    )
                    if body_diag_recorder.last_row is not None:
                        online_summary.record_body(body_diag_recorder.last_row)
                if body_local_diag_recorder is not None:
                    body_local_diag_recorder.record(
                        step=step,
                        t_s=t_star_before * tau_s,
                        pos_after=step_diag.positions_after_m,
                    )

                t_now = self.engine.t_star * tau_s
                if output_policy == "compact":
                    compact_step_end = self._observe(t_now, compact_step_start)
                    while next_archive_t_s <= t_now + 1e-15:
                        states.append(
                            _interpolate_state(
                                compact_step_start,
                                compact_step_end,
                                next_archive_t_s,
                            )
                        )
                        next_archive_t_s += archive_interval_s
                    if completed == total_steps and states[-1].t < t_now - 1e-15:
                        states.append(compact_step_end)
                    compact_step_start = compact_step_end
                elif (
                    completed == total_steps
                    or completed % state_sample_interval_steps == 0
                ):
                    prev = states[-1]
                    states.append(self._observe(t_now, prev))

                if logger is not None and (
                    completed % progress_interval == 0 or completed == total_steps
                ):
                    logger.info(
                        "Simulation progress: step=%d/%d (%.1f%%), t_star=%.6f, t_s=%.6f s",
                        completed,
                        total_steps,
                        (completed / total_steps) * 100.0,
                        self.engine.t_star,
                        t_now,
                    )
                if (
                    checkpoint_interval_steps
                    and completed % checkpoint_interval_steps == 0
                ):
                    emit_checkpoint(status="running", reason="checkpoint")
                if interrupt_requested is not None and (
                    reason := interrupt_requested()
                ):
                    completion_reason = reason
                    emit_checkpoint(status="partial", reason=completion_reason)
                    raise SimulationInterrupted(completion_reason)
            else:
                completed_normally = True
        except Exception as exc:
            if not isinstance(exc, SimulationInterrupted):
                completion_reason = f"exception: {type(exc).__name__}: {exc}"
            try:
                if checkpoint_callback is not None and not partial_checkpoint_written:
                    emit_checkpoint(status="partial", reason=completion_reason)
            finally:
                if rotation_recorder is not None:
                    rotation_recorder.close()
            if step_summary_dir is not None and output_policy == "compact":
                online_summary.write(
                    run_dir=step_summary_dir,
                    completed=False,
                    reason=completion_reason,
                    time_manifest=self.config.time_manifest(),
                    policy=output_policy,
                )
                elapsed_s = time.perf_counter() - wall_start
                (step_summary_dir / "performance.json").write_text(
                    json.dumps(
                        {
                            "wall_time_s": elapsed_s,
                            "steps_per_s": online_summary.count / max(elapsed_s, 1e-12),
                            "total_steps": total_steps,
                            "completed_steps": online_summary.count,
                            "archive_sampling_interval_s": archive_interval_s,
                            "saved_state_count": len(states),
                            "output_policy": output_policy,
                        },
                        ensure_ascii=False,
                        indent=2,
                    )
                    + "\n",
                    encoding="utf-8",
                )
            raise

        try:
            if checkpoint_callback is not None:
                emit_checkpoint(
                    status="completed" if completed_normally else "partial",
                    reason=completion_reason,
                )
        finally:
            if rotation_recorder is not None:
                rotation_recorder.close()

        if logger is not None:
            logger.info(
                "Simulation loop end: total_steps=%d, elapsed=%.2f s",
                total_steps,
                time.perf_counter() - wall_start,
            )

        if debug_recorder is not None:
            step_csv = debug_recorder.write_csv()
            if logger is not None:
                logger.info("Saved step summary to %s", step_csv)
        if body_diag_recorder is not None:
            body_csv = body_diag_recorder.write_csv()
            if logger is not None:
                logger.info("Saved body diagnostics to %s", body_csv)
        if body_local_diag_recorder is not None:
            body_local_csv = body_local_diag_recorder.write_csv()
            if logger is not None:
                logger.info("Saved body local diagnostics to %s", body_local_csv)
        if step_summary_dir is not None:
            run_summary = (
                write_run_summary(
                    step_summary_dir,
                    time_manifest=self.config.time_manifest(),
                    overwrite=True,
                )
                if output_policy == "debug"
                else online_summary.write(
                    run_dir=step_summary_dir,
                    completed=completed_normally,
                    reason=completion_reason,
                    time_manifest=self.config.time_manifest(),
                    policy=output_policy,
                )
            )
            if logger is not None:
                logger.info("Saved run summary to %s", run_summary)
        if step_summary_dir is not None:
            elapsed_s = time.perf_counter() - wall_start
            (step_summary_dir / "performance.json").write_text(
                json.dumps(
                    {
                        "wall_time_s": elapsed_s,
                        "steps_per_s": online_summary.count / max(elapsed_s, 1e-12),
                        "total_steps": total_steps,
                        "completed_steps": online_summary.count,
                        "archive_sampling_interval_s": archive_interval_s,
                        "saved_state_count": len(states),
                        "output_policy": output_policy,
                    },
                    ensure_ascii=False,
                    indent=2,
                )
                + "\n",
                encoding="utf-8",
            )

        return states
