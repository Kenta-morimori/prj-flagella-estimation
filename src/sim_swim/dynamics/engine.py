"""overdamped dynamics エンジン。"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Callable

import numpy as np

from sim_swim.dynamics.balance_diagnostics import BALANCE_COLUMNS, component_balance
from sim_swim.dynamics.brownian import sample_brownian_displacement
from sim_swim.dynamics.forces import (
    MotorForceDiagnostics,
    NearContactRepulsion,
    _attach_body_support,
    compute_attach_first_body_axis_angle_forces,
    compute_attach_frame_basal_bearing_forces,
    compute_attach_frame_target_forces,
    compute_bending_forces,
    compute_effective_vector_torque_forces,
    compute_hook_coupled_body_reaction_forces,
    compute_hook_forces,
    compute_motor_forces,
    compute_root_torque_axis_projection_forces,
    compute_root_torque_segment_couples_forces,
    compute_segment_repulsion_forces,
    compute_spring_forces,
    compute_torsion_forces,
)
from sim_swim.dynamics.frame_potential import attachment_frame_energy_forces
from sim_swim.dynamics.hydro_rpy import compute_rpy_mobility
from sim_swim.dynamics.phase_drive import PhaseWorkDrive
from sim_swim.dynamics.segment_contact_diagnostics import (
    SegmentContactTracker,
    segment_contact_groups,
)
from sim_swim.dynamics.time_integration import (
    torsion_exponential_step,
    verify_frozen_dihedral_increment,
    weighted_spring_tangents,
)
from sim_swim.model.types import PolymorphState, SimModel
from sim_swim.sim.hook_frame import (
    hook_attach_frame,
    hook_attach_layer_indices,
    hook_frame_local_vectors,
    hook_frame_target_vectors,
)
from sim_swim.sim.params import SimulationConfig

_SPRING_CLAMP_EPS = 1e-3


def _triplet_angle_rad(r_i: np.ndarray, r_j: np.ndarray, r_k: np.ndarray) -> float:
    u = r_i - r_j
    v = r_k - r_j
    nu = max(float(np.linalg.norm(u)), 1e-18)
    nv = max(float(np.linalg.norm(v)), 1e-18)
    c = float(np.clip(np.dot(u, v) / (nu * nv), -1.0, 1.0))
    return math.acos(c)


def _dihedral_angle(
    a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray
) -> float:
    b0 = a - b
    b1 = c - b
    b2 = d - c

    b1n = b1 / max(float(np.linalg.norm(b1)), 1e-18)
    v = b0 - np.dot(b0, b1n) * b1n
    w = b2 - np.dot(b2, b1n) * b1n

    x = float(np.dot(v, w))
    y = float(np.dot(np.cross(b1n, v), w))
    return math.atan2(y, x)


def _wrap_angle(rad: float) -> float:
    return (rad + math.pi) % (2.0 * math.pi) - math.pi


@dataclass(frozen=True)
class StepDiagnostics:
    """1ステップ分の診断情報。"""

    dt_star: float
    dt_s: float
    positions_before_m: np.ndarray
    positions_after_m: np.ndarray
    spring_forces: np.ndarray
    bend_forces: np.ndarray
    torsion_forces: np.ndarray
    hook_forces: np.ndarray
    repulsion_forces: np.ndarray
    motor_forces: np.ndarray
    total_forces: np.ndarray
    brownian_enabled: bool
    brownian_disp_m: np.ndarray
    motor_degenerate_axis_count: int
    motor_split_rank_deficient_count: int
    motor_bond_length_clipped_count: int
    motor_ra_len_m: float
    motor_rb_len_m: float
    motor_Ta_norm: float
    motor_Tb_norm: float
    motor_Fa_norm: float
    motor_Fb_norm: float
    motor_axis_vs_rear_direction_angle_deg: float
    motor_attach_force_norm: float
    motor_first_force_norm: float
    motor_second_force_norm: float
    motor_split_residual_norm: float
    motor_ta_dot_ra_abs: float
    motor_tb_dot_rb_abs: float
    body_equiv_load_mode: str
    body_equiv_load_target_torque_Nm: float
    body_equiv_load_target_force_N: float
    body_equiv_attach_region_id: int
    body_equiv_force_mean: float
    body_equiv_force_max: float
    torsion_fd_eps_m: float
    local_twist_root_orientation_deg: float
    local_twist_tip_orientation_deg: float
    local_twist_abs_mean_deg: float
    local_twist_abs_max_deg: float
    local_twist_tip_activity_ratio: float
    force_balance_diagnostics: dict[str, float] = field(default_factory=dict)
    frozen_torsion_dissipation_J: float | None = None
    frozen_discrete_contact_dissipation_J: float | None = None


class DynamicsEngine:
    """力計算と時間積分を担うクラス。"""

    def __init__(self, model: SimModel, cfg: SimulationConfig):
        self.model = model
        self.cfg = cfg
        self.t_star = 0.0
        self.rng = np.random.default_rng(cfg.seed.global_seed)
        self.external_force_callback: (
            Callable[[np.ndarray, float], np.ndarray] | None
        ) = None
        self.motor_reaction_fallback_used = False
        self.motor_reaction_support_bead_counts_observed: set[int] = set()

        torque = max(cfg.torque_for_forces_Nm, 1e-30)
        b_m = cfg.b_m
        self.spring_h = cfg.potentials.spring.H_over_T_over_b * torque / max(b_m, 1e-30)
        self.spring_s = cfg.potentials.spring.s
        self.spring_formulation = cfg.potentials.spring.formulation
        self.b_m = b_m
        self.k_bend = cfg.potentials.bend.kb_over_T * torque
        bend = cfg.potentials.bend
        root_scales = bend.root_triplet_stiffness_scales
        flag_scales = bend.flag_triplet_stiffness_scales
        self.root_bend_factors = self._make_bend_factors(root_scales, flag_scales)
        if (
            self.root_bend_factors is None
            and bend.root_triplet_stiffness_scales_after is not None
        ):
            self.root_bend_factors = np.ones(len(model.bending_triplets))
        self.root_bend_factors_after = (
            self._make_bend_factors(
                bend.root_triplet_stiffness_scales_after, flag_scales
            )
            if bend.root_triplet_stiffness_scales_after is not None
            else None
        )
        self.bend_factor_schedule: list[tuple[float, np.ndarray | None]] = []
        for change in bend.stiffness_schedule:
            if change.root_triplet_stiffness_scales is not None:
                root_scales = change.root_triplet_stiffness_scales
            if change.flag_triplet_stiffness_scales is not None:
                flag_scales = change.flag_triplet_stiffness_scales
            self.bend_factor_schedule.append(
                (change.time_s, self._make_bend_factors(root_scales, flag_scales))
            )
        self.k_torsion = cfg.potentials.torsion.kt_over_T * torque
        self.torsion_fd_eps_m = max(cfg.potentials.torsion.fd_eps_over_b * b_m, 1e-12)
        self.k_hook = cfg.hook.kb_over_T * torque
        self.repulsion_A = cfg.potentials.spring_spring_repulsion.A_ss_over_T * torque
        self.repulsion_a_m = cfg.potentials.spring_spring_repulsion.a_ss_over_b * b_m
        self.repulsion_cutoff_m = (
            cfg.potentials.spring_spring_repulsion.cutoff_over_b * b_m
        )
        # Read stiffness scale multipliers from configuration. Defaults are
        # 1.0 for paper-consistent behavior.
        # NOTE: `body_stiffness_scale` was previously hardcoded to 50.0 in the
        # repo; we remove that hidden multiplier and drive behavior from
        # `SimulationConfig.stiffness_scales`.
        self.body_stiffness_scale = float(cfg.stiffness_scales.body)
        self.flag_spring_stiffness_scale = float(cfg.stiffness_scales.flag_spring)
        self.proximal_flag_spring_stiffness_scale = float(
            cfg.stiffness_scales.proximal_flag_spring
        )
        self.flag_bend_stiffness_scale = float(cfg.stiffness_scales.flag_bend)
        self.flag_torsion_stiffness_scale = float(cfg.stiffness_scales.flag_torsion)
        self.theta0_ref_rad, self.phi0_ref_rad = self._initial_reference_angles_rad()
        spring_pairs = self.model.spring_pairs
        if spring_pairs.size == 0:
            self.body_spring_rows = np.zeros((0,), dtype=int)
            self.other_spring_rows = np.zeros((0,), dtype=int)
            self.hook_spring_rows = np.zeros((0,), dtype=int)
            self.flag_intra_spring_rows = np.zeros((0,), dtype=int)
        else:
            bi = self.model.bead_is_body[spring_pairs[:, 0]]
            bj = self.model.bead_is_body[spring_pairs[:, 1]]
            fi = self.model.bead_flag_ids[spring_pairs[:, 0]]
            fj = self.model.bead_flag_ids[spring_pairs[:, 1]]
            self.body_spring_rows = np.where(bi & bj)[0]
            self.other_spring_rows = np.where(~(bi & bj))[0]
            self.hook_spring_rows = np.where(np.logical_xor(bi, bj))[0]
            self.flag_intra_spring_rows = np.where(
                (~bi) & (~bj) & (fi == fj) & (fi >= 0)
            )[0]
        self.body_bending_rows = np.where(self.model.bending_flag_ids < 0)[0]
        self.flag_bending_rows = np.where(self.model.bending_flag_ids >= 0)[0]
        self.body_torsion_rows = np.where(self.model.torsion_flag_ids < 0)[0]
        self.flag_torsion_rows = np.where(self.model.torsion_flag_ids >= 0)[0]
        self.flag_local_spring_rows = np.zeros((0,), dtype=int)
        self.flag_proximal_spring_rows = np.zeros((0,), dtype=int)
        self.flag_nonlocal_spring_rows = self.flag_intra_spring_rows.copy()
        self.flag_local_bending_rows = np.zeros((0,), dtype=int)
        self.flag_nonlocal_bending_rows = self.flag_bending_rows.copy()
        self.flag_local_torsion_rows = np.zeros((0,), dtype=int)
        self.flag_nonlocal_torsion_rows = self.flag_torsion_rows.copy()

        local_spring_rows: list[int] = []
        proximal_spring_rows: list[int] = []
        local_bending_rows: list[int] = []
        local_torsion_rows: list[int] = []
        for flag_id, flag_idxs in enumerate(self.model.flagella_indices):
            idx = flag_idxs.astype(int, copy=False)
            if idx.size >= 2:
                pair_mask = (
                    (self.model.spring_pairs[:, 0] == int(idx[0]))
                    & (self.model.spring_pairs[:, 1] == int(idx[1]))
                ) | (
                    (self.model.spring_pairs[:, 0] == int(idx[1]))
                    & (self.model.spring_pairs[:, 1] == int(idx[0]))
                )
                local_spring_rows.extend(np.where(pair_mask)[0].tolist())
            for local_start in (1, 2):
                if idx.size > local_start + 1:
                    pair_mask = (
                        (self.model.spring_pairs[:, 0] == int(idx[local_start]))
                        & (self.model.spring_pairs[:, 1] == int(idx[local_start + 1]))
                    ) | (
                        (self.model.spring_pairs[:, 0] == int(idx[local_start + 1]))
                        & (self.model.spring_pairs[:, 1] == int(idx[local_start]))
                    )
                    proximal_spring_rows.extend(np.where(pair_mask)[0].tolist())
            if idx.size >= 3:
                bend_mask = (
                    (self.model.bending_triplets[:, 0] == int(idx[0]))
                    & (self.model.bending_triplets[:, 1] == int(idx[1]))
                    & (self.model.bending_triplets[:, 2] == int(idx[2]))
                )
                local_bending_rows.extend(np.where(bend_mask)[0].tolist())
            if idx.size >= 4:
                torsion_mask = (
                    (self.model.torsion_quads[:, 0] == int(idx[0]))
                    & (self.model.torsion_quads[:, 1] == int(idx[1]))
                    & (self.model.torsion_quads[:, 2] == int(idx[2]))
                    & (self.model.torsion_quads[:, 3] == int(idx[3]))
                )
                local_torsion_rows.extend(np.where(torsion_mask)[0].tolist())

        if local_spring_rows:
            self.flag_local_spring_rows = np.asarray(
                sorted(set(local_spring_rows)), dtype=int
            )
        if proximal_spring_rows:
            self.flag_proximal_spring_rows = np.asarray(
                sorted(set(proximal_spring_rows)), dtype=int
            )
        if local_spring_rows or proximal_spring_rows:
            self.flag_nonlocal_spring_rows = np.setdiff1d(
                self.flag_intra_spring_rows,
                np.concatenate(
                    [self.flag_local_spring_rows, self.flag_proximal_spring_rows]
                ),
                assume_unique=False,
            )
        if local_bending_rows:
            self.flag_local_bending_rows = np.asarray(
                sorted(set(local_bending_rows)), dtype=int
            )
            self.flag_nonlocal_bending_rows = np.setdiff1d(
                self.flag_bending_rows,
                self.flag_local_bending_rows,
                assume_unique=False,
            )
        if local_torsion_rows:
            self.flag_local_torsion_rows = np.asarray(
                sorted(set(local_torsion_rows)), dtype=int
            )
            self.flag_nonlocal_torsion_rows = np.setdiff1d(
                self.flag_torsion_rows,
                self.flag_local_torsion_rows,
                assume_unique=False,
            )
        self.near_straight_bend_gains = None
        if bend.near_straight_bend_gain > 0.0:
            filament_quads = model.torsion_quads[self.flag_torsion_rows]
            torsion_planes = {
                tuple(triplet)
                for quad in filament_quads
                for triplet in (quad[:3], quad[1:])
            }
            gains = np.zeros(len(model.bending_triplets))
            for row in self.flag_bending_rows:
                if tuple(model.bending_triplets[row]) in torsion_planes:
                    gains[row] = bend.near_straight_bend_gain
            self.near_straight_bend_gains = gains
        self.body_spring_mask = np.zeros(
            (self.model.spring_pairs.shape[0],),
            dtype=bool,
        )
        self.body_spring_mask[self.body_spring_rows] = True
        self.segment_repulsion_pair_counts = self._select_segment_repulsion_pairs()
        repulsion = cfg.potentials.spring_spring_repulsion
        self.near_contact_repulsion = None
        if repulsion.near_contact_radius_over_b > 0.0:
            groups = segment_contact_groups(
                model.spring_pairs,
                self.segment_pair_indices_for_repulsion,
                model.bead_is_body,
                model.bead_flag_ids,
            )
            self.near_contact_repulsion = NearContactRepulsion(
                pair_mask=groups == 1,
                radius_m=repulsion.near_contact_radius_over_b * b_m,
                scale_over_base=repulsion.near_contact_force_scale,
            )
        self.segment_contact_tracker = (
            SegmentContactTracker(
                model.spring_pairs,
                self.segment_pair_indices_for_repulsion,
                model.bead_is_body,
                model.bead_flag_ids,
            )
            if cfg.output.segment_contact_diagnostics
            else None
        )
        self.body_indices = self.model.body_indices.astype(int, copy=False)
        self.bead_is_body = self.model.bead_is_body.astype(bool, copy=False)
        self.motor_local_hook_scale = float(cfg.motor.local_hook_scale)
        self.motor_local_spring_scale = float(cfg.motor.local_spring_scale)
        self.motor_local_attach_first_spring_scale = float(
            cfg.motor.local_attach_first_spring_scale
        )
        self.motor_local_attach_first_body_axis_angle_scale = float(
            cfg.motor.local_attach_first_body_axis_angle_scale
        )
        self.motor_local_first_second_spring_scale = float(
            cfg.motor.local_first_second_spring_scale
        )
        self.motor_local_attach_frame_position_scale = float(
            cfg.motor.local_attach_frame_position_scale
        )
        self.motor_local_attach_frame_tangent_scale = float(
            cfg.motor.local_attach_frame_tangent_scale
        )
        self.motor_local_attach_frame_tangent_mode = (
            cfg.motor.local_attach_frame_tangent_mode
        )
        self.motor_local_bend_scale = float(cfg.motor.local_bend_scale)
        self.motor_local_torsion_scale = float(cfg.motor.local_torsion_scale)
        if cfg.time.integration_method != "euler":
            stiffness = np.zeros(len(model.torsion_quads), dtype=float)
            stiffness[self.flag_torsion_rows] = (
                self.k_torsion * self.flag_torsion_stiffness_scale
            )
            if not cfg.is_motor_off_torque:
                stiffness[self.flag_local_torsion_rows] *= (
                    self.motor_local_torsion_scale
                )
            if np.any(~np.isfinite(stiffness)) or np.any(stiffness < 0):
                raise ValueError(
                    "torsion_exponential requires finite nonnegative torsion stiffness"
                )
            active = stiffness > 0
            self.integration_torsion_quads = model.torsion_quads[active]
            self.integration_torsion_stiffness = stiffness[active]
        self.hook_attach_first_rest_lengths_m = self._hook_attach_first_rest_lengths_m()
        self.hook_first_second_rest_lengths_m = self._hook_first_second_rest_lengths_m()
        self.hook_attach_layer_indices = hook_attach_layer_indices(self.model)
        self.phase_drive = None
        if cfg.motor.force_distribution == "relative_phase_work":
            supports, axes = [], []
            body_axis = self._body_axis_unit(self.model.positions_m)
            for attach in self.model.flagella_attach_body_indices:
                supports.append(
                    _attach_body_support(
                        attach_index=int(attach),
                        body_ring_edges=self.model.body_ring_edges,
                        body_vertical_edges=self.model.body_vertical_edges,
                    )
                )
                layer_index = next(
                    (
                        j
                        for j, layer in enumerate(self.model.body_layer_indices)
                        if int(attach) in layer
                    ),
                    -1,
                )
                if layer_index < 0:
                    raise ValueError(
                        "Phase drive requires a labelled body attachment layer"
                    )
                frame = hook_attach_frame(
                    self.model.positions_m,
                    self.model,
                    int(attach),
                    layer_index,
                    body_axis,
                )
                axes.append(frame[:, 1])
            self.phase_drive = PhaseWorkDrive(
                self.model.positions_m, self.model.flagella_indices, supports, axes
            )
        (
            self.hook_attach_first_frame_local_m,
            self.hook_first_second_frame_local_m,
        ) = hook_frame_local_vectors(
            positions_m=self.model.positions_m,
            model=self.model,
            attach_layer_indices=self.hook_attach_layer_indices,
            body_axis_unit=self._body_axis_unit(self.model.positions_m),
        )
        self.local_twist_orientations = [
            np.zeros((max(int(idxs.size) - 1, 1),), dtype=float)
            for idxs in self.model.flagella_indices
        ]
        self.local_twist_latest_diag = {
            "root_orientation_deg": float("nan"),
            "tip_orientation_deg": float("nan"),
            "abs_mean_deg": float("nan"),
            "abs_max_deg": float("nan"),
            "tip_activity_ratio": float("nan"),
        }

    def _hook_attach_first_rest_lengths_m(self) -> np.ndarray:
        return self._hook_pair_rest_lengths_m(pair="attach_first")

    def _make_bend_factors(
        self,
        root_scales: tuple[float, ...] | None,
        flag_scales: tuple[float, ...] | None,
    ) -> np.ndarray | None:
        bend = self.cfg.potentials.bend
        model = self.model
        normalized = bend.root_response == "normalized_tangent"
        root_calibrated = (
            normalized or bend.root_stiffness_scale != 1.0 or root_scales is not None
        )
        if not root_calibrated and flag_scales is None:
            return None
        factors = np.ones(len(model.bending_triplets))
        if root_calibrated:
            if not model.root_bending_rest_rad:
                raise ValueError(
                    "Root bend calibration needs fixed natural root angles"
                )
            for row, target in model.root_bending_rest_rad.items():
                factors[row] = bend.root_stiffness_scale
                if root_scales is not None:
                    flag = int(model.bending_flag_ids[row])
                    first = model.bending_triplets[row, 0]
                    start = np.flatnonzero(model.flagella_indices[flag] == first).item()
                    factors[row] = root_scales[start]
                if normalized:
                    denominator = math.sin(target) ** 2
                    if denominator <= 1e-8:
                        raise ValueError(
                            "Normalized root bend has a degenerate natural angle"
                        )
                    normal = math.radians(bend.theta0_deg["normal"])
                    factors[row] *= math.sin(normal) ** 2 / denominator
        if flag_scales is not None:
            for chain in model.flagella_indices:
                if len(flag_scales) > len(chain) - 2:
                    raise ValueError(
                        "Flag bend stiffness scales exceed the number of filament triplets"
                    )
                for start, factor in enumerate(flag_scales):
                    if factor != 1.0:
                        triplet = chain[start : start + 3]
                        rows = np.flatnonzero(
                            np.all(model.bending_triplets == triplet, axis=1)
                        )
                        if len(rows) != 1:
                            raise ValueError(
                                "Flag bend stiffness scale needs a unique triplet"
                            )
                        factors[rows] *= factor
        return factors

    def _bend_coefficients(self, base: float, rows: np.ndarray, dt_s: float):
        factors = self.root_bend_factors
        switch_s = self.cfg.potentials.bend.root_triplet_stiffness_switch_s
        if (
            self.root_bend_factors_after is not None
            and switch_s is not None
            and self._time_switch_reached(switch_s, dt_s)
        ):
            factors = self.root_bend_factors_after
        for time_s, scheduled_factors in reversed(self.bend_factor_schedule):
            if self._time_switch_reached(time_s, dt_s):
                factors = scheduled_factors
                break
        if factors is None:
            return base
        return base * factors[rows]

    def _hook_first_second_rest_lengths_m(self) -> np.ndarray:
        return self._hook_pair_rest_lengths_m(pair="first_second")

    def _hook_pair_rest_lengths_m(self, *, pair: str) -> np.ndarray:
        pair_to_rest: dict[tuple[int, int], float] = {}
        for row, spring_pair in enumerate(
            self.model.spring_pairs.astype(int, copy=False)
        ):
            a = int(spring_pair[0])
            b = int(spring_pair[1])
            key = (a, b) if a < b else (b, a)
            pair_to_rest[key] = float(self.model.spring_rest_lengths_m[row])

        rests: list[float] = []
        for attach_raw, first_raw, second_raw in self.model.hook_triplets.astype(
            int, copy=False
        ):
            attach = int(attach_raw)
            first = int(first_raw)
            second = int(second_raw)
            if pair == "attach_first":
                a, b = attach, first
            elif pair == "first_second":
                a, b = first, second
            else:
                raise ValueError(f"Unsupported hook pair: {pair!r}")
            key = (a, b) if a < b else (b, a)
            rests.append(float(pair_to_rest.get(key, 0.0)))
        return np.asarray(rests, dtype=float)

    def set_external_force_callback(
        self,
        callback: Callable[[np.ndarray, float], np.ndarray] | None,
    ) -> None:
        """各ステップの外力（N）を返すコールバックを設定する。"""

        self.external_force_callback = callback

    def _select_segment_repulsion_pairs(self) -> dict[str, int | bool]:
        """Select active segment repulsion pairs and retain their provenance.

        A body-only segment has two body endpoints. Every other segment
        contains at least one flagellar bead, including a hook segment.
        """

        from sim_swim.model.segment_contacts import select_repulsion_segment_pairs

        self.segment_pair_indices_for_repulsion, counts = (
            select_repulsion_segment_pairs(
                self.model.segment_pair_indices,
                self.body_spring_mask,
                self.cfg.potentials.spring_spring_repulsion.body_flagella_enabled,
                self.cfg.potentials.spring_spring_repulsion.flagella_flagella_enabled,
            )
        )
        return counts

    def _initial_reference_angles_rad(self) -> tuple[np.ndarray, np.ndarray]:
        theta0 = np.zeros((self.model.bending_triplets.shape[0],), dtype=float)
        for idx, (i, j, k) in enumerate(self.model.bending_triplets):
            theta0[idx] = _triplet_angle_rad(
                self.model.positions_m[int(i)],
                self.model.positions_m[int(j)],
                self.model.positions_m[int(k)],
            )

        phi0 = np.zeros((self.model.torsion_quads.shape[0],), dtype=float)
        for idx, (i, j, k, ell) in enumerate(self.model.torsion_quads):
            phi0[idx] = _dihedral_angle(
                self.model.positions_m[int(i)],
                self.model.positions_m[int(j)],
                self.model.positions_m[int(k)],
                self.model.positions_m[int(ell)],
            )

        return theta0, phi0

    def _state_angles_rad(self) -> tuple[np.ndarray, np.ndarray]:
        bend_map = self.cfg.potentials.bend.theta0_deg or {
            "normal": 142.0,
            "semicoiled": 90.0,
            "curly1": 105.0,
        }
        torsion_map = self.cfg.potentials.torsion.phi0_deg or {
            "normal": -60.0,
            "semicoiled": 65.0,
            "curly1": 120.0,
        }

        theta0 = self.theta0_ref_rad.copy()
        phi0 = self.phi0_ref_rad.copy()

        for i, flag_id in enumerate(self.model.bending_flag_ids):
            if flag_id < 0:
                continue
            state = int(self.model.flag_states[int(flag_id)])
            key = (
                "normal"
                if state == int(PolymorphState.NORMAL)
                else (
                    "semicoiled"
                    if state == int(PolymorphState.SEMICOILED)
                    else "curly1"
                )
            )
            theta0[i] = math.radians(float(bend_map[key]))

        for i, flag_id in enumerate(self.model.torsion_flag_ids):
            if flag_id < 0:
                continue
            state = int(self.model.flag_states[int(flag_id)])
            key = (
                "normal"
                if state == int(PolymorphState.NORMAL)
                else (
                    "semicoiled"
                    if state == int(PolymorphState.SEMICOILED)
                    else "curly1"
                )
            )
            phi0[i] = _wrap_angle(math.radians(float(torsion_map[key])))

        for row, target in self.model.root_bending_rest_rad.items():
            theta0[row] = target
        for row, target in self.model.root_torsion_rest_rad.items():
            phi0[row] = target
        return theta0, phi0

    def _update_run_tumble_state(self) -> None:
        if not self.cfg.motor.enable_switching:
            return

        rt = self.cfg.run_tumble

        run_tau = max(rt.run_tau, 0.0)
        tumble_tau = max(rt.tumble_tau, 0.0)
        semicoiled_tau = max(rt.semicoiled_tau, 0.0)
        curly1_tau = max(rt.curly1_tau, 0.0)

        self.model.flag_states[:] = int(PolymorphState.NORMAL)
        self.model.torque_signs[:] = 1.0

        if self.model.flag_states.size == 0:
            return

        cycle = max(run_tau + tumble_tau, 1e-12)
        phase_tau = self.t_star % cycle
        if phase_tau < run_tau:
            return

        tumble_phase_tau = phase_tau - run_tau
        reversed_flags = self.model.reverse_flagella
        if reversed_flags.size == 0:
            return

        self.model.torque_signs[reversed_flags] = -1.0
        if tumble_phase_tau < semicoiled_tau:
            self.model.flag_states[reversed_flags] = int(PolymorphState.SEMICOILED)
        elif tumble_phase_tau < (semicoiled_tau + curly1_tau):
            self.model.flag_states[reversed_flags] = int(PolymorphState.CURLY1)
        else:
            self.model.flag_states[reversed_flags] = int(PolymorphState.NORMAL)

    def _body_axis_unit(self, positions_m: np.ndarray) -> np.ndarray:
        if len(self.model.body_layer_indices) >= 2:
            first = self.model.body_layer_indices[0].astype(int, copy=False)
            last = self.model.body_layer_indices[-1].astype(int, copy=False)
            c_first = np.mean(positions_m[first], axis=0)
            c_last = np.mean(positions_m[last], axis=0)
            axis = c_last - c_first
            n_axis = float(np.linalg.norm(axis))
            if n_axis > 1e-18:
                return axis / n_axis

        if self.body_indices.shape[0] >= 2:
            i0 = int(self.body_indices[0])
            i1 = int(self.body_indices[-1])
            axis = positions_m[i1] - positions_m[i0]
            n_axis = float(np.linalg.norm(axis))
            if n_axis > 1e-18:
                return axis / n_axis

        axis_key = str(self.cfg.body.prism.axis).lower()
        if axis_key == "y":
            return np.array([0.0, 1.0, 0.0], dtype=float)
        if axis_key == "z":
            return np.array([0.0, 0.0, 1.0], dtype=float)
        return np.array([1.0, 0.0, 0.0], dtype=float)

    def _motor_axis_vs_rear_direction_angle_deg(self, positions_m: np.ndarray) -> float:
        if self.model.motor_triplets.size == 0:
            return float("nan")
        rear_dir = -self._body_axis_unit(positions_m)
        angles_deg: list[float] = []
        for ib, jf, kf in self.model.motor_triplets:
            r_b = positions_m[int(kf)] - positions_m[int(jf)]
            n_rb = float(np.linalg.norm(r_b))
            if n_rb <= 1e-18:
                continue
            axis = r_b / n_rb
            dot = float(np.clip(np.dot(axis, rear_dir), -1.0, 1.0))
            angles_deg.append(math.degrees(math.acos(dot)))
        if not angles_deg:
            return float("nan")
        return float(np.mean(np.asarray(angles_deg, dtype=float)))

    def _motor_torque_ramp_scale(self) -> float:
        if not self.cfg.motor.torque_ramp_enabled:
            return 1.0
        duration_s = max(float(self.cfg.motor.torque_ramp_duration_s), 0.0)
        if duration_s <= 0.0:
            return 1.0
        t_s = max(float(self.t_star * self.cfg.tau_s), 0.0)
        x = float(np.clip(t_s / duration_s, 0.0, 1.0))
        # Smoothstep ramp: monotonic, with zero slope at start and end.
        return float(x * x * (3.0 - 2.0 * x))

    def _time_switch_reached(self, switch_s: float, dt_s: float) -> bool:
        # The accepted clock is accumulated in tau units; tolerate roundoff at the switch.
        tolerance_s = min(switch_s * 5e-12, dt_s * 1e-3)
        return self.t_star * self.cfg.tau_s >= switch_s - tolerance_s

    def _motor_segment_force_placement(self, dt_s: float) -> str:
        motor = self.cfg.motor
        for change in reversed(motor.segment_force_placement_schedule):
            if self._time_switch_reached(change.time_s, dt_s):
                return change.placement
        switch_s = motor.segment_force_placement_switch_s
        if switch_s is not None and motor.segment_force_placement_after is not None:
            if self._time_switch_reached(switch_s, dt_s):
                return motor.segment_force_placement_after
        return motor.segment_force_placement

    def _body_equiv_load_forces(self, positions_m: np.ndarray) -> np.ndarray:
        out = np.zeros_like(positions_m)
        cfg = self.cfg.body_equiv_load
        if (not cfg.enabled) or self.body_indices.size == 0:
            return out

        mode = str(cfg.mode).strip().lower()
        if mode in {"", "none", "off", "disabled"}:
            return out

        if len(self.model.body_layer_indices) == 0:
            return out
        rear_layer = self.model.body_layer_indices[0].astype(int, copy=False)
        if rear_layer.size < 2:
            return out

        axis = self._body_axis_unit(positions_m)
        rear_dir = -axis
        rear_center = np.mean(positions_m[rear_layer], axis=0)

        if mode == "pure_couple":
            torque = abs(float(cfg.target_torque_Nm))
            if torque <= 0.0:
                torque = abs(float(self.cfg.motor_torque_Nm))
            if torque <= 0.0:
                return out

            # Use the farthest rear-layer bead pair to avoid over-concentrated local twist.
            rear_pos = positions_m[rear_layer]
            pair_i = 0
            pair_j = 1
            pair_dist = -1.0
            for i in range(rear_layer.size):
                for j in range(i + 1, rear_layer.size):
                    d = float(np.linalg.norm(rear_pos[j] - rear_pos[i]))
                    if d > pair_dist:
                        pair_dist = d
                        pair_i = i
                        pair_j = j

            i0 = int(rear_layer[pair_i])
            i1 = int(rear_layer[pair_j])
            arm_vec = positions_m[i1] - positions_m[i0]
            arm_perp = arm_vec - float(np.dot(arm_vec, rear_dir)) * rear_dir
            arm = max(float(np.linalg.norm(arm_perp)), 1e-18)
            arm_hat = arm_perp / arm
            force_dir = np.cross(arm_hat, rear_dir)
            n_force = float(np.linalg.norm(force_dir))
            if n_force <= 1e-18:
                return out
            force_dir = force_dir / n_force
            f_mag = torque / arm
            out[i0] += force_dir * f_mag
            out[i1] -= force_dir * f_mag
            return out

        if mode == "attach_proxy_local":
            f_mag = abs(float(cfg.target_force_N))
            if f_mag <= 0.0:
                return out

            idx = int(cfg.attach_region_id) % int(rear_layer.size)
            i0 = int(rear_layer[idx])
            i1 = int(rear_layer[(idx + 1) % int(rear_layer.size)])
            i2 = int(rear_layer[(idx + 2) % int(rear_layer.size)])
            r0 = positions_m[i0] - rear_center
            tangential = np.cross(rear_dir, r0)
            n_t = float(np.linalg.norm(tangential))
            if n_t <= 1e-18:
                return out
            tangential = tangential / n_t

            out[i0] += tangential * f_mag
            out[i1] -= tangential * (0.5 * f_mag)
            out[i2] -= tangential * (0.5 * f_mag)
            return out

        if mode == "distributed_rear_load":
            f_mag = abs(float(cfg.target_force_N))
            if f_mag <= 0.0:
                return out
            for bead in rear_layer:
                i = int(bead)
                radial = positions_m[i] - rear_center
                tangential = np.cross(rear_dir, radial)
                n_t = float(np.linalg.norm(tangential))
                if n_t <= 1e-18:
                    continue
                out[i] += (tangential / n_t) * f_mag
            mean_force = np.mean(out[rear_layer], axis=0)
            out[rear_layer] -= mean_force[None, :]
            return out

        return out

    def _profile_from_activity(
        self,
        *,
        profile: str,
        count: int,
        activity: np.ndarray,
        segment_based: bool,
    ) -> np.ndarray:
        if count <= 0:
            return np.zeros((0,), dtype=float)
        if profile == "uniform":
            return np.ones((count,), dtype=float)

        signal = np.asarray(activity, dtype=float).reshape((-1,))
        if segment_based:
            profile_signal = signal
        else:
            profile_signal = np.zeros((count,), dtype=float)
            if signal.size == 0:
                profile_signal.fill(1.0)
            elif signal.size == 1:
                profile_signal.fill(float(signal[0]))
            else:
                profile_signal[0] = float(signal[0])
                profile_signal[-1] = float(signal[-1])
                if count > 2:
                    profile_signal[1:-1] = 0.5 * (signal[:-1] + signal[1:])
        if profile_signal.shape[0] != count:
            profile_signal = np.resize(profile_signal, (count,))
        if float(np.max(np.abs(profile_signal))) <= 1e-12:
            return np.ones((count,), dtype=float)
        normalized = np.abs(profile_signal) / max(
            float(np.max(np.abs(profile_signal))), 1e-12
        )
        if profile == "diffusive_sqrt":
            return np.sqrt(normalized)
        if profile == "diffusive_floor_0p2":
            return 0.2 + 0.8 * normalized
        if profile == "diffusive_floor_0p4":
            return 0.4 + 0.6 * normalized
        return normalized

    def _advance_local_twist_state(
        self,
        torque_per_flag: np.ndarray,
        dt_s: float,
    ) -> tuple[list[np.ndarray], list[np.ndarray]]:
        """root torque を局所回転状態として先端側へ拡散し、分配重みを返す。"""

        torque_ref = 2.0e-20
        drive_rate_ref_rad_s = 2.0 * math.pi * 2.2
        diffusion_rate_s = 80.0
        relaxation_rate_s = 0.05
        segment_weights: list[np.ndarray] = []
        bead_weights: list[np.ndarray] = []

        root_orientation = float("nan")
        tip_orientation = float("nan")
        abs_mean = float("nan")
        abs_max = float("nan")
        tip_activity_ratio = float("nan")

        for f_id, orientation in enumerate(self.local_twist_orientations):
            if f_id >= torque_per_flag.shape[0]:
                segment_weights.append(np.ones_like(orientation))
                bead_weights.append(np.ones((orientation.size + 1,), dtype=float))
                continue

            tau = float(torque_per_flag[f_id])
            drive_rate = drive_rate_ref_rad_s * (tau / torque_ref)

            lap = np.zeros_like(orientation)
            if orientation.size > 1:
                lap[0] = orientation[1] - orientation[0]
                lap[-1] = orientation[-2] - orientation[-1]
                if orientation.size > 2:
                    lap[1:-1] = (
                        orientation[:-2] - 2.0 * orientation[1:-1] + orientation[2:]
                    )
            orientation += dt_s * (
                diffusion_rate_s * lap - relaxation_rate_s * orientation
            )
            orientation[0] += drive_rate * dt_s

            activity = np.abs(orientation)
            profile = self.cfg.motor.torque_distribution_profile
            segment_weights.append(
                self._profile_from_activity(
                    profile=profile,
                    count=orientation.size,
                    activity=activity,
                    segment_based=True,
                )
            )
            bead_weights.append(
                self._profile_from_activity(
                    profile=profile,
                    count=orientation.size + 1,
                    activity=activity,
                    segment_based=False,
                )
            )

            if f_id == 0:
                local_twist = (
                    np.diff(orientation)
                    if orientation.size > 1
                    else np.zeros((0,), dtype=float)
                )
                root_orientation = float(math.degrees(orientation[0]))
                tip_orientation = float(math.degrees(orientation[-1]))
                if local_twist.size > 0:
                    abs_twist_deg = np.abs(np.rad2deg(local_twist))
                    abs_mean = float(np.mean(abs_twist_deg))
                    abs_max = float(np.max(abs_twist_deg))
                else:
                    abs_mean = 0.0
                    abs_max = 0.0
                tip_activity_ratio = (
                    float(activity[-1] / max(float(activity[0]), 1e-12))
                    if activity.size > 0
                    else float("nan")
                )

        self.local_twist_latest_diag = {
            "root_orientation_deg": root_orientation,
            "tip_orientation_deg": tip_orientation,
            "abs_mean_deg": abs_mean,
            "abs_max_deg": abs_max,
            "tip_activity_ratio": tip_activity_ratio,
        }
        return segment_weights, bead_weights

    def step(self, dt_star: float) -> StepDiagnostics:
        """1ステップ更新する。

        Args:
            dt_star: 無次元時間刻み（dt/tau）。
        """

        if (
            not self.cfg.time.uses_contact_integration
            and self.cfg.time.integration_method != "torsion_exponential"
        ):
            return self._step(dt_star)

        # A frozen step can fail after updating motor state. Preserve the
        # accepted state for checkpointing and retries.
        arrays = [
            self.model.flag_states,
            self.model.torque_signs,
            *self.local_twist_orientations,
        ]
        tracker = self.segment_contact_tracker
        if tracker is not None:
            arrays.extend((tracker.first, tracker.first_segments, tracker.duration))
            tracker_steps = tracker.steps
        saved_arrays = [array.copy() for array in arrays]
        position, time = self.model.positions_m, self.t_star
        twist_diag = self.local_twist_latest_diag
        support = self.motor_reaction_support_bead_counts_observed.copy()
        fallback = self.motor_reaction_fallback_used
        phase = self.phase_drive
        if phase is not None:
            phase_work, phase_start = phase.work_total_J, phase._before_phases
        try:
            return self._step(dt_star)
        except Exception:
            self.model.positions_m, self.t_star = position, time
            self.local_twist_latest_diag = twist_diag
            self.motor_reaction_fallback_used = fallback
            self.motor_reaction_support_bead_counts_observed.clear()
            self.motor_reaction_support_bead_counts_observed.update(support)
            for array, saved in zip(arrays, saved_arrays, strict=True):
                np.copyto(array, saved)
            if tracker is not None:
                tracker.steps = tracker_steps
            if phase is not None:
                phase.work_total_J, phase._before_phases = phase_work, phase_start
            raise

    def _step(self, dt_star: float) -> StepDiagnostics:
        dt_star_eff = max(float(dt_star), 0.0)
        dt_s = dt_star_eff * self.cfg.tau_s
        self._update_run_tumble_state()

        theta0, phi0 = self._state_angles_rad()

        pos_before = self.model.positions_m.copy()
        pos = pos_before
        motor_on = not self.cfg.is_motor_off_torque
        tangent_threshold = self.cfg.time.spring_tangent_activation_fraction
        spring_scales = (
            np.zeros(len(self.model.spring_pairs))
            if tangent_threshold is not None
            else None
        )
        hook_scale = (
            self.motor_local_spring_scale * self.motor_local_attach_first_spring_scale
        )
        local_scale = (
            self.motor_local_spring_scale * self.motor_local_first_second_spring_scale
        )
        spring_groups = (
            (self.body_spring_rows, self.spring_h * self.body_stiffness_scale),
            (self.hook_spring_rows, self.spring_h * (hook_scale if motor_on else 1.0)),
            (
                self.flag_local_spring_rows,
                self.spring_h
                * self.flag_spring_stiffness_scale
                * (local_scale if motor_on else 1.0),
            ),
            (
                self.flag_proximal_spring_rows,
                self.spring_h
                * self.flag_spring_stiffness_scale
                * self.proximal_flag_spring_stiffness_scale,
            ),
            (
                self.flag_nonlocal_spring_rows,
                self.spring_h * self.flag_spring_stiffness_scale,
            ),
        )
        spring_forces = np.zeros_like(pos)
        for rows, force_scale in spring_groups:
            if not rows.size:
                continue
            if spring_scales is not None:
                spring_scales[rows] = force_scale
            spring_forces += compute_spring_forces(
                positions_m=pos,
                spring_pairs=self.model.spring_pairs[rows],
                spring_rest_lengths_m=self.model.spring_rest_lengths_m[rows],
                h_const=force_scale,
                s=self.spring_s,
                b_m=self.b_m,
                formulation=self.spring_formulation,
                clamp_eps=_SPRING_CLAMP_EPS,
            )
        bend_forces = np.zeros_like(pos)
        if self.body_bending_rows.size > 0:
            bend_forces += compute_bending_forces(
                positions_m=pos,
                triplets=self.model.bending_triplets[self.body_bending_rows],
                theta0_rad=theta0[self.body_bending_rows],
                kb=self.k_bend * self.body_stiffness_scale,
            )
        for rows, scale in (
            (
                self.flag_local_bending_rows,
                self.motor_local_bend_scale if motor_on else 1.0,
            ),
            (self.flag_nonlocal_bending_rows, 1.0),
        ):
            if not rows.size:
                continue
            bend_forces += compute_bending_forces(
                positions_m=pos,
                triplets=self.model.bending_triplets[rows],
                theta0_rad=theta0[rows],
                kb=self._bend_coefficients(
                    self.k_bend * self.flag_bend_stiffness_scale * scale,
                    rows,
                    dt_s,
                ),
                near_straight_gains=(
                    self.near_straight_bend_gains[rows]
                    if self.near_straight_bend_gains is not None
                    else None
                ),
            )
        torsion_forces = np.zeros_like(pos)
        if self.flag_local_torsion_rows.size > 0:
            torsion_forces += compute_torsion_forces(
                positions_m=pos,
                quads=self.model.torsion_quads[self.flag_local_torsion_rows],
                phi0_rad=phi0[self.flag_local_torsion_rows],
                kt=self.k_torsion
                * self.flag_torsion_stiffness_scale
                * (self.motor_local_torsion_scale if motor_on else 1.0),
                fd_eps_m=self.torsion_fd_eps_m,
                method=self.cfg.potentials.torsion.force_method,
            )
        if self.flag_nonlocal_torsion_rows.size > 0:
            torsion_forces += compute_torsion_forces(
                positions_m=pos,
                quads=self.model.torsion_quads[self.flag_nonlocal_torsion_rows],
                phi0_rad=phi0[self.flag_nonlocal_torsion_rows],
                kt=self.k_torsion * self.flag_torsion_stiffness_scale,
                fd_eps_m=self.torsion_fd_eps_m,
                method=self.cfg.potentials.torsion.force_method,
            )

        frame_forces = np.zeros_like(pos)
        hook_forces = np.zeros_like(pos)
        if self.cfg.hook.enabled:
            hook_forces = compute_hook_forces(
                positions_m=pos,
                hook_triplets=self.model.hook_triplets,
                kb_hook=self.k_hook,
                threshold_deg=self.cfg.hook.threshold_deg,
            )
            if motor_on:
                hook_forces *= self.motor_local_hook_scale
                body_axis_angle_extra_scale = max(
                    self.motor_local_attach_first_body_axis_angle_scale - 1.0,
                    0.0,
                )
                if body_axis_angle_extra_scale > 0.0:
                    hook_forces += compute_attach_first_body_axis_angle_forces(
                        positions_m=pos,
                        hook_triplets=self.model.hook_triplets,
                        attach_first_rest_lengths_m=(
                            self.hook_attach_first_rest_lengths_m
                        ),
                        body_axis_unit=self._body_axis_unit(pos),
                        k_angle=self.k_hook * body_axis_angle_extra_scale,
                    )
                frame_position_extra_scale = max(
                    self.motor_local_attach_frame_position_scale - 1.0,
                    0.0,
                )
                frame_tangent_extra_scale = max(
                    self.motor_local_attach_frame_tangent_scale - 1.0,
                    0.0,
                )
                if frame_position_extra_scale > 0.0 or frame_tangent_extra_scale > 0.0:
                    attach_first_targets, first_second_targets = (
                        hook_frame_target_vectors(
                            positions_m=pos,
                            model=self.model,
                            attach_layer_indices=self.hook_attach_layer_indices,
                            attach_first_local_m=(self.hook_attach_first_frame_local_m),
                            first_second_local_m=(self.hook_first_second_frame_local_m),
                            body_axis_unit=self._body_axis_unit(pos),
                        )
                    )
                    vector_tangent_scale = (
                        frame_tangent_extra_scale
                        if self.motor_local_attach_frame_tangent_mode == "vector"
                        else 0.0
                    )
                    if self.cfg.motor.attach_frame_reaction == "energy_gradient":
                        _, frame_forces = attachment_frame_energy_forces(
                            pos,
                            self.model,
                            self.hook_attach_layer_indices,
                            (
                                self.hook_attach_first_frame_local_m,
                                self.hook_first_second_frame_local_m,
                            ),
                            (
                                self.hook_attach_first_rest_lengths_m,
                                self.hook_first_second_rest_lengths_m,
                            ),
                            (
                                self.k_hook * frame_position_extra_scale,
                                self.k_hook * vector_tangent_scale,
                            ),
                        )
                    else:
                        frame_forces = compute_attach_frame_target_forces(
                            positions_m=pos,
                            hook_triplets=self.model.hook_triplets,
                            attach_first_target_vectors_m=attach_first_targets,
                            first_second_target_vectors_m=first_second_targets,
                            attach_first_rest_lengths_m=(
                                self.hook_attach_first_rest_lengths_m
                            ),
                            first_second_rest_lengths_m=(
                                self.hook_first_second_rest_lengths_m
                            ),
                            k_position=self.k_hook * frame_position_extra_scale,
                            k_tangent=self.k_hook * vector_tangent_scale,
                        )
                    hook_forces += frame_forces
                    if (
                        self.motor_local_attach_frame_tangent_mode == "basal_bearing"
                        and frame_tangent_extra_scale > 0.0
                    ):
                        hook_forces += compute_attach_frame_basal_bearing_forces(
                            positions_m=pos,
                            hook_triplets=self.model.hook_triplets,
                            first_second_target_vectors_m=first_second_targets,
                            first_second_rest_lengths_m=(
                                self.hook_first_second_rest_lengths_m
                            ),
                            k_tangent=self.k_hook * frame_tangent_extra_scale,
                        )

        contact_step = (
            self.segment_contact_tracker.new_step()
            if self.segment_contact_tracker is not None
            else None
        )
        near_contact_tangents: list[np.ndarray] | None = (
            [] if self.cfg.time.near_contact_tangent else None
        )
        repulsion_forces = compute_segment_repulsion_forces(
            positions_m=pos,
            spring_pairs=self.model.spring_pairs,
            segment_pair_indices=self.segment_pair_indices_for_repulsion,
            a_ss=self.repulsion_A,
            cutoff=self.repulsion_cutoff_m,
            a_length=self.repulsion_a_m,
            force_curve=self.cfg.potentials.spring_spring_repulsion.force_curve,
            contact_diagnostics=contact_step,
            near_contact=self.near_contact_repulsion,
            near_contact_tangents=near_contact_tangents,
        )

        motor_forces = np.zeros_like(pos)
        motor_diag = MotorForceDiagnostics()
        if self.model.motor_triplets.shape[0] > 0:
            ramp_scale = self._motor_torque_ramp_scale()
            torque_per_flag = (
                self.cfg.motor_torque_Nm * ramp_scale
            ) * self.model.torque_signs[: self.model.motor_triplets.shape[0]]
            distribution = self.cfg.motor.force_distribution
            if distribution == "triplet":
                motor_forces, motor_diag = compute_motor_forces(
                    positions_m=pos,
                    motor_triplets=self.model.motor_triplets,
                    torque_per_flag=torque_per_flag,
                    body_axis_unit=self._body_axis_unit(pos),
                )
            elif distribution == "hook_coupled_body_reaction":
                motor_forces, motor_diag = compute_hook_coupled_body_reaction_forces(
                    positions_m=pos,
                    flagella_indices=self.model.flagella_indices,
                    flagella_attach_body_indices=(
                        self.model.flagella_attach_body_indices
                    ),
                    body_indices=self.model.body_indices,
                    body_ring_edges=self.model.body_ring_edges,
                    body_vertical_edges=self.model.body_vertical_edges,
                    torque_per_flag=torque_per_flag,
                )
            elif distribution == "effective_vector_torque":
                motor_forces, motor_diag = compute_effective_vector_torque_forces(
                    positions_m=pos,
                    flagella_indices=self.model.flagella_indices,
                    flagella_attach_body_indices=self.model.flagella_attach_body_indices,
                    body_ring_edges=self.model.body_ring_edges,
                    body_vertical_edges=self.model.body_vertical_edges,
                    torque_per_flag=torque_per_flag,
                )
            elif distribution == "relative_phase_work":
                motor_forces, motor_diag = self.phase_drive.forces(pos, torque_per_flag)
            elif distribution == "root_torque_axis_projection":
                _segment_weights, bead_weights = self._advance_local_twist_state(
                    torque_per_flag=torque_per_flag,
                    dt_s=dt_s,
                )
                motor_forces, motor_diag = compute_root_torque_axis_projection_forces(
                    positions_m=pos,
                    flagella_indices=self.model.flagella_indices,
                    body_indices=self.model.body_indices,
                    torque_per_flag=torque_per_flag,
                    bead_weights=bead_weights,
                )
            elif distribution == "root_torque_segment_couples":
                segment_weights, _bead_weights = self._advance_local_twist_state(
                    torque_per_flag=torque_per_flag,
                    dt_s=dt_s,
                )
                motor_forces, motor_diag = compute_root_torque_segment_couples_forces(
                    positions_m=pos,
                    flagella_indices=self.model.flagella_indices,
                    body_indices=self.model.body_indices,
                    torque_per_flag=torque_per_flag,
                    segment_weights=segment_weights,
                    full_vector_body_reaction=(
                        self.cfg.motor.body_reaction_full_vector
                    ),
                    body_reaction_support=self.cfg.motor.body_reaction_support,
                    segment_torque_correction=self.cfg.motor.segment_torque_correction,
                    segment_torque_distribution=(
                        self.cfg.motor.segment_torque_distribution
                    ),
                    segment_torque_lever_guard_m=self.cfg.motor.segment_torque_lever_guard_m,
                    segment_force_placement=self._motor_segment_force_placement(dt_s),
                    root_three_distributed_fraction=(
                        self.cfg.motor.root_three_distributed_fraction
                    ),
                    root_three_proximal_five_fraction=(
                        self.cfg.motor.root_three_proximal_five_fraction
                    ),
                    flagella_attach_body_indices=(
                        self.model.flagella_attach_body_indices
                    ),
                    body_ring_edges=self.model.body_ring_edges,
                    body_vertical_edges=self.model.body_vertical_edges,
                )
            else:
                raise ValueError(
                    "Unsupported motor.force_distribution: "
                    f"{distribution!r}. Use 'triplet', "
                    "'hook_coupled_body_reaction', "
                    "'root_torque_axis_projection', "
                    "'root_torque_segment_couples'."
                )
            self.motor_reaction_fallback_used = (
                self.motor_reaction_fallback_used or motor_diag.reaction_fallback_used
            )
            self.motor_reaction_support_bead_counts_observed.update(
                motor_diag.reaction_support_bead_counts
            )
        motor_axis_vs_rear_direction_angle_deg = (
            self._motor_axis_vs_rear_direction_angle_deg(pos)
        )
        body_equiv_forces = self._body_equiv_load_forces(pos)

        forces = (
            spring_forces
            + bend_forces
            + torsion_forces
            + hook_forces
            + repulsion_forces
            + motor_forces
            + body_equiv_forces
        )
        if self.external_force_callback is not None:
            external_forces = self.external_force_callback(pos, self.t_star)
            if external_forces.shape != forces.shape:
                raise ValueError(
                    "External force callback must return shape "
                    f"{forces.shape}, got {external_forces.shape}."
                )
            forces = forces + external_forces

        mobility = compute_rpy_mobility(
            positions_m=pos_before,
            bead_radius_m=self.model.bead_radius_m,
            viscosity_Pa_s=self.cfg.fluid.viscosity_Pa_s,
        )

        drift = mobility @ forces.reshape(-1)
        xi = np.zeros_like(drift)
        if self.cfg.brownian.enabled:
            xi = sample_brownian_displacement(
                mobility=mobility,
                dt=dt_s,
                temperature_K=self.cfg.brownian.temperature_K,
                rng=self.rng,
                method=self.cfg.brownian.method,
                jitter=self.cfg.brownian.jitter,
            )

        brownian_disp = xi.reshape((-1, 3))
        frozen_dissipation = None
        contact_dissipation = None
        tangent_options = {}
        if spring_scales is not None and tangent_threshold is not None:
            tangent_options["spring_tangent_basis"] = weighted_spring_tangents(
                pos_before,
                self.model.spring_pairs,
                self.model.spring_rest_lengths_m,
                spring_scales,
                self.spring_s,
                tangent_threshold,
                clamp_eps=_SPRING_CLAMP_EPS,
            )
        if near_contact_tangents:
            spring_tangents = tangent_options.get("spring_tangent_basis")
            tangent_options["spring_tangent_basis"] = np.vstack(
                near_contact_tangents
                if spring_tangents is None
                else [spring_tangents, *near_contact_tangents]
            )
        if self.cfg.time.uses_contact_integration:
            if self.cfg.time.integration_method == "torsion_event_contact":
                from sim_swim.dynamics.contact_events import (
                    event_contact_step as integrate_contact,
                )
            else:
                from sim_swim.dynamics.contact_integration import (
                    discrete_contact_step as integrate_contact,
                )

            delta, contact_dissipation = integrate_contact(
                pos_before,
                self.integration_torsion_quads,
                self.integration_torsion_stiffness,
                mobility,
                forces,
                repulsion_forces,
                self.model.spring_pairs,
                self.segment_pair_indices_for_repulsion,
                self.repulsion_A,
                max(
                    self.repulsion_a_m, 1e-12
                ),  # Same decay floor as the instantaneous force.
                self.repulsion_cutoff_m,
                dt_s,
                **tangent_options,
            )
            pos_after = pos_before + delta
            if dt_s:
                verify_frozen_dihedral_increment(
                    pos_before, pos_after, self.integration_torsion_quads
                )
        elif self.cfg.time.integration_method == "torsion_exponential":
            delta, stiffness_work = torsion_exponential_step(
                pos_before,
                self.integration_torsion_quads,
                self.integration_torsion_stiffness,
                mobility,
                drift,
                dt_s,
                **tangent_options,
            )
            frozen_dissipation = float(np.sum(forces * delta)) - stiffness_work
            pos_after = pos_before + delta
        else:
            pos_after = pos_before + (drift * dt_s + xi).reshape((-1, 3))
        self.model.positions_m = pos_after
        self.t_star += dt_star_eff
        body_equiv_norm = np.linalg.norm(body_equiv_forces, axis=1)
        balance = dict.fromkeys(BALANCE_COLUMNS, 0.0)
        balance.update(
            component_balance(
                pos_before,
                {
                    "spring": spring_forces,
                    "bend": bend_forces,
                    "torsion": torsion_forces,
                    "hook": hook_forces - frame_forces,
                    "frame": frame_forces,
                    "repulsion": repulsion_forces,
                    "motor": motor_forces,
                    "total": forces,
                },
            )
        )
        if contact_step is not None:
            balance.update(
                self.segment_contact_tracker.metrics(
                    contact_step,
                    evaluation_t_s=self.t_star * self.cfg.tau_s - dt_s,
                    dt_s=dt_s,
                )
            )
        balance.update(dict(motor_diag.drive_metrics))
        if (
            self.phase_drive is not None
            and motor_on
            and self.model.motor_triplets.size > 0
        ):
            balance.update(
                self.phase_drive.record_displacement(
                    pos_before, pos_after, torque_per_flag, motor_forces
                )
            )
        support = motor_diag.reaction_support_bead_counts
        balance.update(
            {
                "force_evaluation_t_s": self.t_star * self.cfg.tau_s - dt_s,
                "motor_reaction_support_count_min": min(support, default=0),
                "motor_reaction_support_count_max": max(support, default=0),
                "motor_reaction_fallback_used": int(motor_diag.reaction_fallback_used),
                "motor_reaction_solver_success": int(
                    bool(support) and not motor_diag.degenerate_axis_count
                ),
            }
        )
        return StepDiagnostics(
            frozen_torsion_dissipation_J=frozen_dissipation,
            frozen_discrete_contact_dissipation_J=contact_dissipation,
            force_balance_diagnostics=balance,
            dt_star=dt_star_eff,
            dt_s=dt_s,
            positions_before_m=pos_before,
            positions_after_m=pos_after,
            spring_forces=spring_forces,
            bend_forces=bend_forces,
            torsion_forces=torsion_forces,
            hook_forces=hook_forces,
            repulsion_forces=repulsion_forces,
            motor_forces=motor_forces,
            total_forces=forces,
            brownian_enabled=bool(self.cfg.brownian.enabled),
            brownian_disp_m=brownian_disp,
            motor_degenerate_axis_count=motor_diag.degenerate_axis_count,
            motor_split_rank_deficient_count=motor_diag.split_rank_deficient_count,
            motor_bond_length_clipped_count=motor_diag.bond_length_clipped_count,
            motor_ra_len_m=float(motor_diag.ra_len_mean_m),
            motor_rb_len_m=float(motor_diag.rb_len_mean_m),
            motor_Ta_norm=float(motor_diag.Ta_norm_mean),
            motor_Tb_norm=float(motor_diag.Tb_norm_mean),
            motor_Fa_norm=float(motor_diag.Fa_norm_mean),
            motor_Fb_norm=float(motor_diag.Fb_norm_mean),
            motor_axis_vs_rear_direction_angle_deg=float(
                motor_axis_vs_rear_direction_angle_deg
            ),
            motor_attach_force_norm=float(motor_diag.attach_force_norm_mean),
            motor_first_force_norm=float(motor_diag.first_force_norm_mean),
            motor_second_force_norm=float(motor_diag.second_force_norm_mean),
            motor_split_residual_norm=float(motor_diag.split_residual_norm_mean),
            motor_ta_dot_ra_abs=float(motor_diag.ta_dot_ra_abs_mean),
            motor_tb_dot_rb_abs=float(motor_diag.tb_dot_rb_abs_mean),
            body_equiv_load_mode=str(self.cfg.body_equiv_load.mode),
            body_equiv_load_target_torque_Nm=float(
                self.cfg.body_equiv_load.target_torque_Nm
            ),
            body_equiv_load_target_force_N=float(
                self.cfg.body_equiv_load.target_force_N
            ),
            body_equiv_attach_region_id=int(self.cfg.body_equiv_load.attach_region_id),
            body_equiv_force_mean=float(np.mean(body_equiv_norm)),
            body_equiv_force_max=float(np.max(body_equiv_norm)),
            torsion_fd_eps_m=self.torsion_fd_eps_m,
            local_twist_root_orientation_deg=float(
                self.local_twist_latest_diag["root_orientation_deg"]
            ),
            local_twist_tip_orientation_deg=float(
                self.local_twist_latest_diag["tip_orientation_deg"]
            ),
            local_twist_abs_mean_deg=float(
                self.local_twist_latest_diag["abs_mean_deg"]
            ),
            local_twist_abs_max_deg=float(self.local_twist_latest_diag["abs_max_deg"]),
            local_twist_tip_activity_ratio=float(
                self.local_twist_latest_diag["tip_activity_ratio"]
            ),
        )
