"""モデル幾何とトポロジの構築。"""

from __future__ import annotations

import math
from itertools import combinations, product

import numpy as np

from sim_swim.model.types import PolymorphState, SimModel
from sim_swim.sim.params import SimulationConfig

UM_TO_M = 1e-6


def _solve_helix_dx_um(radius_um: float, pitch_um: float, bond_len_um: float) -> float:
    """隣接3D距離が bond_len_um になる軸方向刻み Δx を二分法で解く。"""

    r = max(float(radius_um), 0.0)
    p = max(float(pitch_um), 1e-12)
    target_len = max(float(bond_len_um), 1e-12)
    if r <= 0.0:
        return target_len

    def dist(dx: float) -> float:
        return math.sqrt(dx * dx + (2.0 * r * math.sin(math.pi * dx / p)) ** 2)

    lo = 0.0
    hi = target_len
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if dist(mid) < target_len:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def _generate_chain_from_bend_torsion(
    n_beads: int,
    bond_len_um: float,
    theta_deg: float,
    phi_deg: float,
) -> np.ndarray:
    """一定 bond / bend / torsion を満たす初期鎖を生成する。"""

    n = max(2, int(n_beads))
    bond = max(float(bond_len_um), 1e-12)
    # 入力theta_degはtriplet角（0..180）。接線の回転角はその補角を使う。
    theta = math.pi - math.radians(float(theta_deg))
    phi = math.radians(float(phi_deg))

    p = [np.zeros(3, dtype=float)]
    t_prev = np.array([1.0, 0.0, 0.0], dtype=float)
    p.append(p[-1] + bond * t_prev)
    if n == 2:
        return np.asarray(p, dtype=float)

    n0 = np.array([0.0, 1.0, 0.0], dtype=float)
    b0 = np.array([0.0, 0.0, 1.0], dtype=float)
    t_curr = math.cos(theta) * t_prev + math.sin(theta) * n0
    t_curr = t_curr / max(float(np.linalg.norm(t_curr)), 1e-12)
    p.append(p[-1] + bond * t_curr)

    binormal = b0.copy()
    for _ in range(2, n - 1):
        b_vec = np.cross(t_prev, t_curr)
        b_norm = float(np.linalg.norm(b_vec))
        if b_norm > 1e-12:
            binormal = b_vec / b_norm
        normal = np.cross(binormal, t_curr)
        normal = normal / max(float(np.linalg.norm(normal)), 1e-12)
        t_next = math.cos(theta) * t_curr + math.sin(theta) * (
            math.cos(phi) * normal + math.sin(phi) * binormal
        )
        t_next = t_next / max(float(np.linalg.norm(t_next)), 1e-12)
        p.append(p[-1] + bond * t_next)
        t_prev = t_curr
        t_curr = t_next

    return np.asarray(p, dtype=float)


def _principal_axis(points: np.ndarray) -> np.ndarray:
    centered = points - np.mean(points, axis=0)
    _, _, vh = np.linalg.svd(centered, full_matrices=False)
    axis = vh[0]
    norm = float(np.linalg.norm(axis))
    if norm <= 1e-12:
        return np.array([1.0, 0.0, 0.0], dtype=float)
    return axis / norm


def _axis_basis(axis: np.ndarray, phase_hint: np.ndarray) -> np.ndarray:
    axis = axis / max(float(np.linalg.norm(axis)), 1e-12)
    v = phase_hint - float(np.dot(phase_hint, axis)) * axis
    v_norm = float(np.linalg.norm(v))
    if v_norm <= 1e-12:
        candidates = (
            np.array([1.0, 0.0, 0.0], dtype=float),
            np.array([0.0, 1.0, 0.0], dtype=float),
            np.array([0.0, 0.0, 1.0], dtype=float),
        )
        for candidate in candidates:
            v = candidate - float(np.dot(candidate, axis)) * axis
            v_norm = float(np.linalg.norm(v))
            if v_norm > 1e-12:
                break
    v = v / max(v_norm, 1e-12)
    w = np.cross(axis, v)
    w = w / max(float(np.linalg.norm(w)), 1e-12)
    return np.column_stack([axis, v, w])


def _direction_from_rear_angle(
    rear_dir: np.ndarray,
    radial_unit: np.ndarray,
    angle_deg: float,
) -> np.ndarray:
    rear = rear_dir / max(float(np.linalg.norm(rear_dir)), 1e-12)
    radial = radial_unit / max(float(np.linalg.norm(radial_unit)), 1e-12)
    lateral = radial - float(np.dot(radial, rear)) * rear
    lateral_norm = float(np.linalg.norm(lateral))
    if lateral_norm <= 1e-12:
        lateral = np.cross(rear, np.array([0.0, 0.0, 1.0], dtype=float))
        lateral_norm = float(np.linalg.norm(lateral))
        if lateral_norm <= 1e-12:
            lateral = np.cross(rear, np.array([0.0, 1.0, 0.0], dtype=float))
            lateral_norm = float(np.linalg.norm(lateral))
    lateral = lateral / max(lateral_norm, 1e-12)
    angle = math.radians(float(angle_deg))
    direction = math.cos(angle) * rear + math.sin(angle) * lateral
    return direction / max(float(np.linalg.norm(direction)), 1e-12)


def _rotation_about_axis(axis: np.ndarray, angle_rad: float) -> np.ndarray:
    axis = axis / max(float(np.linalg.norm(axis)), 1e-12)
    x, y, z = axis
    c = math.cos(float(angle_rad))
    s = math.sin(float(angle_rad))
    one_c = 1.0 - c
    return np.array(
        [
            [c + x * x * one_c, x * y * one_c - z * s, x * z * one_c + y * s],
            [y * x * one_c + z * s, c + y * y * one_c, y * z * one_c - x * s],
            [z * x * one_c - y * s, z * y * one_c + x * s, c + z * z * one_c],
        ],
        dtype=float,
    )


def _segment_pairs_without_neighbors(spring_pairs: np.ndarray) -> np.ndarray:
    pairs: list[tuple[int, int]] = []
    m = spring_pairs.shape[0]
    for i in range(m):
        ai, aj = int(spring_pairs[i, 0]), int(spring_pairs[i, 1])
        for j in range(i + 1, m):
            bi, bj = int(spring_pairs[j, 0]), int(spring_pairs[j, 1])
            if len({ai, aj, bi, bj}) < 4:
                continue
            pairs.append((i, j))
    if not pairs:
        return np.zeros((0, 2), dtype=int)
    return np.asarray(pairs, dtype=int)


def _ensure_arr2(values: list[tuple[int, int]]) -> np.ndarray:
    if not values:
        return np.zeros((0, 2), dtype=int)
    return np.asarray(values, dtype=int)


def _ensure_arr3(values: list[tuple[int, int, int]]) -> np.ndarray:
    if not values:
        return np.zeros((0, 3), dtype=int)
    return np.asarray(values, dtype=int)


def _ensure_arr4(values: list[tuple[int, int, int, int]]) -> np.ndarray:
    if not values:
        return np.zeros((0, 4), dtype=int)
    return np.asarray(values, dtype=int)


def _neutralize_initial_hooks_without_bead_overlap(
    body_um: np.ndarray,
    flagella_um: list[np.ndarray],
    attach_ids: np.ndarray,
    hook_length_um: float,
    bead_diameter_um: float,
) -> None:
    """Translate whole flagella to zero-hook-force, outward, bead-clear positions.

    A hook direction must be perpendicular to its basal tangent. The remaining
    one-dimensional freedom is searched deterministically, first against the
    body and then jointly against the other flagella. No internal flagellum
    coordinate or attachment bead is changed.
    """
    if not flagella_um:
        return
    body_center = np.mean(body_um, axis=0)
    candidates: list[np.ndarray] = []
    body_clearance: list[np.ndarray] = []
    angle_offsets = np.deg2rad(np.arange(-88.0, 90.0, 2.0))
    for points, attach_idx in zip(flagella_um, attach_ids):
        attach = body_um[int(attach_idx)]
        tangent = points[1] - points[0]
        tangent /= float(np.linalg.norm(tangent))
        outward = attach - body_center
        outward /= float(np.linalg.norm(outward))
        reference = outward - float(np.dot(outward, tangent)) * tangent
        reference_norm = float(np.linalg.norm(reference))
        if reference_norm <= 1e-12:
            raise ValueError("Cannot find an outward zero-force hook direction")
        reference /= reference_norm
        lateral = np.cross(tangent, reference)
        directions = (
            np.cos(angle_offsets)[:, None] * reference
            + np.sin(angle_offsets)[:, None] * lateral
        )
        # The original first bead is exactly one hook length from attachment.
        shifted = points[None, :, :] + (
            attach[None, None, :]
            + hook_length_um * directions[:, None, :]
            - points[None, :1, :]
        )
        other_body = np.delete(body_um, int(attach_idx), axis=0)
        distances = np.linalg.norm(
            shifted[:, :, None, :] - other_body[None, None, :, :], axis=-1
        )
        candidates.append(shifted)
        body_clearance.append(np.min(distances, axis=(1, 2)))

    # Begin with the body-clear candidate, then resolve flagellum interactions.
    picks = [int(np.argmax(clearance)) for clearance in body_clearance]
    for _ in range(8):
        changed = False
        for flag_id, shifted in enumerate(candidates):
            score = body_clearance[flag_id].copy()
            for other_id, other in enumerate(candidates):
                if other_id == flag_id:
                    continue
                other_points = other[picks[other_id]]
                distances = np.linalg.norm(
                    shifted[:, :, None, :] - other_points[None, None, :, :],
                    axis=-1,
                )
                score = np.minimum(score, np.min(distances, axis=(1, 2)))
            best = int(np.argmax(score))
            if best != picks[flag_id]:
                picks[flag_id] = best
                changed = True
        if not changed:
            break

    min_clearance = min(
        float(body_clearance[flag_id][pick]) for flag_id, pick in enumerate(picks)
    )
    for flag_id, other_id in combinations(range(len(flagella_um)), 2):
        min_clearance = min(
            min_clearance,
            float(
                np.min(
                    np.linalg.norm(
                        candidates[flag_id][picks[flag_id]][:, None, :]
                        - candidates[other_id][picks[other_id]][None, :, :],
                        axis=-1,
                    )
                )
            ),
        )
    if min_clearance < bead_diameter_um - 1e-9:
        raise ValueError(
            "No collision-free initial hook-neutral placement found: "
            f"minimum_distance_to_bead_diameter="
            f"{min_clearance / bead_diameter_um:.6f}"
        )
    for points, shifted, pick in zip(flagella_um, candidates, picks):
        points[:] = shifted[pick]


def _rotate_initial_flagella_for_perpendicular_neutral_hooks(
    body_um: np.ndarray,
    flagella_um: list[np.ndarray],
    attach_ids: np.ndarray,
    body_axis: np.ndarray,
    bead_diameter_um: float,
) -> None:
    """Keep each first bead fixed and rotate whole chains to neutral side hooks.

    The two axial rotations per chain make its basal tangent perpendicular to
    the existing hook, which is already perpendicular to the body axis. Choose
    the collision-clear combination with the largest minimum bead distance.
    """
    if not flagella_um:
        return
    if len(flagella_um) > 6:
        raise ValueError(
            "Perpendicular neutral hook placement supports at most 6 flagella"
        )
    axis = body_axis / float(np.linalg.norm(body_axis))
    candidates: list[tuple[np.ndarray, np.ndarray]] = []
    body_clearances: list[tuple[float, float]] = []
    for points, attach_idx in zip(flagella_um, attach_ids):
        hook = points[0] - body_um[int(attach_idx)]
        hook_unit = hook / float(np.linalg.norm(hook))
        if abs(float(np.dot(hook_unit, axis))) > 1e-10:
            raise ValueError("Initial hook is not perpendicular to the body axis")
        tangent = points[1] - points[0]
        transverse = tangent - float(np.dot(tangent, axis)) * axis
        transverse_norm = float(np.linalg.norm(transverse))
        if transverse_norm <= 1e-12:
            raise ValueError("Basal tangent has no transverse component")
        transverse /= transverse_norm
        alternatives = []
        clearances = []
        other_body = np.delete(body_um, int(attach_idx), axis=0)
        for sign in (1.0, -1.0):
            target = sign * np.cross(axis, hook_unit)
            angle = math.atan2(
                float(np.dot(axis, np.cross(transverse, target))),
                float(np.dot(transverse, target)),
            )
            rotated = (
                points[0] + (points - points[0]) @ _rotation_about_axis(axis, angle).T
            )
            alternatives.append(rotated)
            own_attach_clearance = float(
                np.min(np.linalg.norm(rotated - body_um[int(attach_idx)], axis=1))
            )
            clearances.append(
                -math.inf
                if own_attach_clearance < bead_diameter_um - 1e-9
                else float(
                    np.min(
                        np.linalg.norm(
                            rotated[:, None, :] - other_body[None, :, :], axis=-1
                        )
                    )
                )
            )
        candidates.append((alternatives[0], alternatives[1]))
        body_clearances.append((clearances[0], clearances[1]))

    best_clearance = -math.inf
    best_choice: tuple[int, ...] | None = None
    for choice in product((0, 1), repeat=len(candidates)):
        clearance = min(body_clearances[i][pick] for i, pick in enumerate(choice))
        for i, j in combinations(range(len(candidates)), 2):
            if clearance <= best_clearance:
                break
            first = candidates[i][choice[i]]
            second = candidates[j][choice[j]]
            clearance = min(
                clearance,
                float(
                    np.min(
                        np.linalg.norm(first[:, None, :] - second[None, :, :], axis=-1)
                    )
                ),
            )
        if clearance > best_clearance:
            best_clearance, best_choice = clearance, choice
    if best_choice is None or best_clearance < bead_diameter_um - 1e-9:
        raise ValueError(
            "No bead-clear perpendicular neutral hook placement found: "
            f"minimum_distance_to_bead_diameter={best_clearance / bead_diameter_um:.6f}"
        )
    for points, alternatives, pick in zip(flagella_um, candidates, best_choice):
        points[:] = alternatives[pick]


def _place_initial_rear_bundle(
    body_um: np.ndarray,
    flagella_um: list[np.ndarray],
    attach_ids: np.ndarray,
    body_axis: np.ndarray,
    hook_length_um: float,
    bead_diameter_um: float,
    phase_offsets_deg: tuple[float, ...],
    hook_kb_Nm: float,
    hook_threshold_deg: float,
    segment_topology=None,
) -> dict | None:
    """Move rigid filaments toward the rear axis without changing their shape.

    A small, fixed hook-direction grid makes the selected initial state
    reproducible.  ``phase_offsets_deg`` rotates a whole filament rigidly
    about the rear body axis with its first bead fixed; it does not change
    motor phase or intrinsic helical phase. Hook force is ranked before bundle
    width; geometry that overlaps another non-bonded bead is never accepted.
    """
    from sim_swim.dynamics.forces import compute_hook_forces

    if len(phase_offsets_deg) != len(flagella_um):
        raise ValueError("initial_phase_offsets_deg length must equal n_flagella")
    if not np.isfinite(phase_offsets_deg).all():
        raise ValueError("initial_phase_offsets_deg must be finite")
    rear = -body_axis / float(np.linalg.norm(body_axis))
    center = np.mean(body_um, axis=0)
    body_axial = (body_um - center) @ body_axis
    body_transverse = (body_um - center) - np.outer(body_axial, body_axis)
    body_outer_radius = float(np.max(np.linalg.norm(body_transverse, axis=1)))
    originals = [points.copy() for points in flagella_um]
    for points, offset in zip(originals, phase_offsets_deg):
        if offset:
            points[:] = (
                points[0]
                + (points - points[0])
                @ _rotation_about_axis(rear, math.radians(offset)).T
            )

    best: tuple[tuple[float, float, float], list[np.ndarray]] | None = None

    def transverse_width(chains: list[np.ndarray]) -> float:
        return float(
            np.mean(
                [
                    np.linalg.norm(
                        (points - center)
                        - np.outer((points - center) @ body_axis, body_axis),
                        axis=1,
                    ).mean()
                    for points in chains
                ]
            )
        )

    baseline_width = transverse_width(originals)
    angles = (
        tuple(reversed(range(0, 91, 5)))
        if segment_topology is not None
        else (60.0, 70.0, 80.0, 90.0)
    )
    for angle_deg in angles:
        angle = math.radians(angle_deg)
        trial = []
        for points, attach_idx in zip(originals, attach_ids):
            attach = body_um[int(attach_idx)]
            radial = attach - center
            radial -= np.dot(radial, body_axis) * body_axis
            radial /= np.linalg.norm(radial)
            target = attach + hook_length_um * (
                math.cos(angle) * radial + math.sin(angle) * rear
            )
            if float(np.dot(target - attach, radial)) < -1e-9:
                raise ValueError("Initial bundle hook points into the body")
            trial.append(points + target - points[0])
        clearance = math.inf
        for points, attach_idx in zip(trial, attach_ids):
            other_body = np.delete(body_um, int(attach_idx), axis=0)
            clearance = min(
                clearance,
                float(
                    np.min(
                        np.linalg.norm(
                            points[:, None, :] - other_body[None, :, :], axis=-1
                        )
                    )
                ),
            )
            axial = (points - center) @ body_axis
            inside_body_length = (axial >= body_axial.min()) & (
                axial <= body_axial.max()
            )
            transverse = (points - center) - np.outer(axial, body_axis)
            if np.any(
                np.linalg.norm(transverse[inside_body_length], axis=1)
                < body_outer_radius - 1e-9
            ):
                clearance = -math.inf
        for i, j in combinations(range(len(trial)), 2):
            clearance = min(
                clearance,
                float(
                    np.min(
                        np.linalg.norm(
                            trial[i][:, None, :] - trial[j][None, :, :], axis=-1
                        )
                    )
                ),
            )
        if clearance < bead_diameter_um - 1e-9:
            continue
        width = transverse_width(trial)
        if width >= baseline_width - 1e-9:
            continue
        positions = np.concatenate([body_um, *trial]) * UM_TO_M
        if segment_topology is not None:
            from sim_swim.model.segment_contacts import initial_body_cylinder_clearance

            bound = initial_body_cylinder_clearance(body_um, trial, body_axis)
            if bound is not None and bound < bead_diameter_um:
                continue
        start = len(body_um)
        triplets = []
        for attach_idx, points in zip(attach_ids, trial):
            triplets.append((int(attach_idx), start, start + 1))
            start += len(points)
        force = float(
            np.linalg.norm(
                compute_hook_forces(
                    positions,
                    np.asarray(triplets, dtype=int),
                    hook_kb_Nm,
                    hook_threshold_deg,
                )
            )
        )
        score = (force, width, angle_deg)
        if best is not None and score >= best[0]:
            continue
        if segment_topology is not None:
            from sim_swim.model.segment_contacts import segment_clearance_metrics

            springs, pairs, body_mask = segment_topology
            contact = segment_clearance_metrics(
                positions, springs, pairs, body_mask, bead_diameter_um * UM_TO_M
            )
            if contact["status"] != "PASS":
                continue
        best = (score, trial)
    if best is None:
        raise ValueError("No non-overlapping, narrower rear bundle placement found")
    for points, selected in zip(flagella_um, best[1]):
        points[:] = selected

    if segment_topology is not None:
        return {
            "method": "compact_clearance_rear_v1",
            "hook_from_outward_deg": best[0][2],
            "candidate_angles_from_outward_deg": list(angles),
            "natural_geometry_changed": False,
            "placement_only": "rigid translation of each existing filament",
            "initial_body_cylinder_clearance_lower_bound_um": initial_body_cylinder_clearance(
                body_um, flagella_um, body_axis
            ),
        }
    return None


def _relocate_compact_roots(
    body_um,
    chains_um,
    attach_ids,
    body_axis,
    hook_length_um,
    angle_deg,
    hook_threshold_deg,
):
    """Translate rigid helices; define each hook in the rear/tangent plane.

    The signed angle is measured from the rear axis toward axis x outward.
    No rotation, equilibrium change or extra restoring force is introduced.
    Reject inward links, compressive hook bending and reduced bead clearance.
    """
    axis = body_axis / np.linalg.norm(body_axis)
    center = body_um.mean(axis=0)
    psi = math.radians(angle_deg)
    originals = [points.copy() for points in chains_um]
    proposed = []
    records = []
    for points, attach in zip(originals, attach_ids):
        radial = body_um[int(attach)] - center
        radial -= (radial @ axis) * axis
        if np.linalg.norm(radial) <= 1e-12:
            raise ValueError("Root relocation requires an off-axis attachment")
        radial /= np.linalg.norm(radial)
        tangent = np.cross(axis, radial)
        hook = hook_length_um * (-math.cos(psi) * axis + math.sin(psi) * tangent)
        bond = points[1] - points[0]
        bend_angle = math.degrees(
            math.acos(
                float(
                    np.clip(
                        -hook @ bond / (hook_length_um * np.linalg.norm(bond)),
                        -1.0,
                        1.0,
                    )
                )
            )
        )
        if bend_angle < hook_threshold_deg - 1e-9:
            raise ValueError(
                "Root relocation would introduce initial hook bending stress"
            )
        shift = body_um[int(attach)] + hook - points[0]
        changed = points + shift
        proposed.append(changed)

        def axis_offset(chain):
            midpoint = chain.mean(axis=0)
            direction = np.linalg.svd(chain - midpoint)[2][0]
            arm = body_um[int(attach)] - midpoint
            return float(np.linalg.norm(arm - (arm @ direction) * direction))

        records.append(
            {
                "translation_um": shift.tolist(),
                "attachment_motor_axis_distance_before_um": axis_offset(points),
                "attachment_motor_axis_distance_after_um": axis_offset(changed),
            }
        )

    def clearance(chains):
        all_points = np.concatenate([body_um, *chains])
        distances = np.linalg.norm(all_points[:, None] - all_points[None], axis=-1)
        np.fill_diagonal(distances, np.inf)
        return float(distances.min())

    if clearance(proposed) < clearance(originals) - 1e-9:
        raise ValueError("Root relocation reduces the original bead clearance")
    for points, selected in zip(chains_um, proposed):
        points[:] = selected
    return {
        "method": "compact_rigid_root_translation",
        "root_tangent_angle_deg": angle_deg,
        "filaments": records,
        "minimum_bead_distance_um": clearance(proposed),
        "body_segment_nonpenetration_guaranteed": False,
    }


class ModelBuilder:
    """設定から bead-spring モデルを構築する。"""

    def __init__(self, cfg: SimulationConfig):
        self.cfg = cfg
        self.rng = np.random.default_rng(cfg.seed.global_seed)
        self.attach_seed = int(
            cfg.seed.attach_seed
            if cfg.seed.attach_seed is not None
            else cfg.seed.global_seed
        )
        phase_seed = (
            cfg.seed.phase_seed
            if cfg.seed.phase_seed is not None
            else cfg.seed.global_seed
        )
        self.phase_rng = np.random.default_rng(int(phase_seed))

    def _body_prism_um(
        self,
    ) -> tuple[np.ndarray, list[np.ndarray], np.ndarray, np.ndarray]:
        cfg = self.cfg
        prism = cfg.body.prism

        n_prism = prism.n_prism
        n_layers = max(2, cfg.compute_body_n_layers())
        dz_um = prism.dz_over_b * cfg.scale.b_um
        radius_um = prism.radius_over_b * cfg.scale.b_um

        x0 = -0.5 * (n_layers - 1) * dz_um

        body_points: list[np.ndarray] = []
        layer_indices: list[np.ndarray] = []
        ring_edges: list[tuple[int, int]] = []
        vertical_edges: list[tuple[int, int]] = []

        for layer_idx in range(n_layers):
            layer_start = len(body_points)
            if prism.axis != "x":
                raise ValueError(
                    f"Unsupported body.prism.axis='{prism.axis}'. v1は'x'のみ対応。"
                )

            x = x0 + layer_idx * dz_um
            for k in range(n_prism):
                angle = 2.0 * math.pi * k / n_prism
                y = radius_um * math.cos(angle)
                z = radius_um * math.sin(angle)
                body_points.append(np.array([x, y, z], dtype=float))

            idx = np.arange(layer_start, layer_start + n_prism, dtype=int)
            layer_indices.append(idx)

            for k in range(n_prism):
                i = int(idx[k])
                j = int(idx[(k + 1) % n_prism])
                ring_edges.append((i, j))

            if layer_idx > 0:
                prev = layer_indices[layer_idx - 1]
                for k in range(n_prism):
                    vertical_edges.append((int(prev[k]), int(idx[k])))

        return (
            np.asarray(body_points, dtype=float),
            layer_indices,
            _ensure_arr2(ring_edges),
            _ensure_arr2(vertical_edges),
        )

    def _flag_attach_indices(
        self, terminal_layer: np.ndarray, n_flagella: int
    ) -> np.ndarray:
        n_terminal = terminal_layer.shape[0]
        if n_flagella <= 0:
            return np.zeros((0,), dtype=int)
        slots = np.linspace(0.0, float(n_terminal), num=n_flagella, endpoint=False)
        picks = np.floor(slots).astype(int) % max(n_terminal, 1)
        return terminal_layer[picks]

    def _collect_attach_candidates(self, body_layers: list[np.ndarray]) -> np.ndarray:
        """中心層とその前後層から候補点を集める。"""

        if not body_layers:
            return np.zeros((0,), dtype=int)

        center_idx = len(body_layers) // 2
        candidates: list[int] = []
        for layer_idx in (center_idx - 1, center_idx, center_idx + 1):
            if 0 <= layer_idx < len(body_layers):
                candidates.extend(int(i) for i in body_layers[layer_idx])
        return np.asarray(candidates, dtype=int)

    def _seeded_attach_indices(
        self,
        body_layers: list[np.ndarray],
        n_flagella: int,
    ) -> np.ndarray:
        if n_flagella <= 0:
            return np.zeros((0,), dtype=int)
        sequences = self._seeded_attach_sequences(body_layers, n_flagella)
        if not sequences:
            raise ValueError(
                "Not enough unique attach candidates for requested "
                "flagella count:"
                f" requested={n_flagella}, available=0"
            )
        return np.asarray(
            sequences[self.attach_seed % len(sequences)],
            dtype=int,
        )

    def _seeded_attach_sequences(
        self,
        body_layers: list[np.ndarray],
        n_flagella: int,
    ) -> list[tuple[int, ...]]:
        candidates = self._layered_attach_candidates(body_layers)
        if len(candidates) < n_flagella:
            raise ValueError(
                "Not enough unique attach candidates for requested "
                "flagella count:"
                f" requested={n_flagella}, available={len(candidates)}"
            )

        prefix = self._center_priority_attach_sequences(body_layers, n_flagella)
        prefix_keys = {tuple(sorted(seq)) for seq in prefix}
        unrestricted = [
            tuple(int(i) for i in seq)
            for seq in combinations(candidates, n_flagella)
            if tuple(sorted(int(i) for i in seq)) not in prefix_keys
        ]
        return prefix + unrestricted

    def _layered_attach_candidates(
        self,
        body_layers: list[np.ndarray],
    ) -> list[int]:
        if not body_layers:
            return []

        center_idx = len(body_layers) // 2
        layer_order = [center_idx, center_idx - 1, center_idx + 1]
        candidates: list[int] = []
        seen: set[int] = set()
        for layer_idx in layer_order:
            if not (0 <= layer_idx < len(body_layers)):
                continue
            for bead_idx in body_layers[layer_idx].astype(int, copy=False).tolist():
                if int(bead_idx) in seen:
                    continue
                candidates.append(int(bead_idx))
                seen.add(int(bead_idx))
        return candidates

    def _center_priority_attach_sequences(
        self,
        body_layers: list[np.ndarray],
        n_flagella: int,
    ) -> list[tuple[int, ...]]:
        if n_flagella <= 0:
            return [()]
        if not body_layers:
            return []

        center_idx = len(body_layers) // 2
        center = [
            int(i) for i in body_layers[center_idx].astype(int, copy=False).tolist()
        ]
        if n_flagella <= len(center):
            return self._rotating_prefix_sequences(center, n_flagella)

        outer = self._outer_attach_candidates_for_center_priority(body_layers)
        n_outer = n_flagella - len(center)
        if n_outer > len(outer):
            return []
        ordered_outer = self._rank_outer_attach_combinations(outer, n_outer)
        center_tuple = tuple(center)
        return [
            center_tuple + tuple(candidate["bead_idx"] for candidate in combo)
            for combo in ordered_outer
        ]

    def _rotating_prefix_sequences(
        self,
        beads: list[int],
        n_pick: int,
    ) -> list[tuple[int, ...]]:
        if n_pick <= 0:
            return [()]
        if n_pick == len(beads):
            return [tuple(beads)]
        return [
            tuple(beads[(start + offset) % len(beads)] for offset in range(n_pick))
            for start in range(len(beads))
        ]

    def _outer_attach_candidates_for_center_priority(
        self,
        body_layers: list[np.ndarray],
    ) -> list[dict[str, int]]:
        center_idx = len(body_layers) // 2
        out: list[dict[str, int]] = []
        # Body layers are generated from rear to front along the x-axis.
        for layer_priority, layer_idx in enumerate((center_idx - 1, center_idx + 1)):
            if not (0 <= layer_idx < len(body_layers)):
                continue
            for slot_idx, bead_idx in enumerate(
                body_layers[layer_idx].astype(int, copy=False).tolist()
            ):
                out.append(
                    {
                        "bead_idx": int(bead_idx),
                        "layer_priority": int(layer_priority),
                        "slot_idx": int(slot_idx),
                    }
                )
        return out

    def _rank_outer_attach_combinations(
        self,
        outer: list[dict[str, int]],
        n_pick: int,
    ) -> list[tuple[dict[str, int], ...]]:
        combos = list(combinations(outer, n_pick))

        def sort_key(combo: tuple[dict[str, int], ...]) -> tuple[object, ...]:
            slot_counts = {int(candidate["slot_idx"]) for candidate in combo}
            max_per_slot = max(
                sum(1 for candidate in combo if int(candidate["slot_idx"]) == slot_idx)
                for slot_idx in range(3)
            )
            rear_count = sum(
                1 for candidate in combo if int(candidate["layer_priority"]) == 0
            )
            layer_slot_order = tuple(
                (
                    int(candidate["layer_priority"]),
                    int(candidate["slot_idx"]),
                    int(candidate["bead_idx"]),
                )
                for candidate in combo
            )
            return (
                -len(slot_counts),
                max_per_slot,
                -rear_count,
                layer_slot_order,
            )

        return sorted(combos, key=sort_key)

    def build(self) -> SimModel:
        """シミュレーションモデルを構築して返す。"""

        cfg = self.cfg
        b_um = cfg.scale.b_um
        if cfg.body.prism.n_prism < 3:
            raise ValueError("body.prism.n_prism must be at least 3")
        if not (0 <= cfg.flagella.n_flagella <= 9):
            raise ValueError("MVP: flagella.n_flagella must be in [0,9]")
        if cfg.flagella.stub_mode not in (
            "minimal_basal_stub",
            "extended_basal_stub_5",
            "full_flagella",
        ):
            raise ValueError(
                "flagella.stub_mode must be "
                "'minimal_basal_stub', "
                "'extended_basal_stub_5' or 'full_flagella', "
                f"got: {cfg.flagella.stub_mode}"
            )

        body_um, body_layers, ring_edges, vertical_edges = self._body_prism_um()
        n_body = body_um.shape[0]

        n_flagella = cfg.flagella.n_flagella
        bond_len_um = max(cfg.flagella.bond_L_over_b * b_um, 1e-6)
        n_flag = max(2, int(cfg.flagella.n_beads_per_flagellum))

        # minimal_basal_stub モード: attach, first, second のみ (3 beads)
        if cfg.flagella.stub_mode == "minimal_basal_stub":
            n_flag = 3
        # 比較実験用: attach + 4-chain の 5 beads stub
        elif cfg.flagella.stub_mode == "extended_basal_stub_5":
            n_flag = 5

        placement_mode = str(cfg.flagella.placement_mode)
        center_layer = body_layers[len(body_layers) // 2]
        if placement_mode == "uniform" and n_flagella <= 3:
            attach_ids = self._flag_attach_indices(center_layer, n_flagella)
        elif placement_mode == "explicit_center_layer_slots":
            n_prism = int(center_layer.shape[0])
            slots = cfg.flagella.attachment_slots
            if n_prism != 6:
                raise ValueError(
                    f"explicit_center_layer_slots requires n_prism=6: n_prism={n_prism}"
                )
            if slots is None:
                raise ValueError(
                    "explicit_center_layer_slots requires flagella.attachment_slots"
                )
            if len(slots) != n_flagella:
                raise ValueError(
                    "flagella.attachment_slots length must equal n_flagella: "
                    f"slots={len(slots)}, n_flagella={n_flagella}"
                )
            if len(set(slots)) != len(slots):
                raise ValueError("flagella.attachment_slots must be unique")
            if any(slot < 0 or slot >= n_prism for slot in slots):
                raise ValueError(
                    f"flagella.attachment_slots must be in [0, 5]: slots={slots}"
                )
            attach_ids = center_layer[np.asarray(slots, dtype=int)]
        elif placement_mode == "seeded_balanced_center_layer":
            n_prism = int(center_layer.shape[0])
            if n_prism != 6:
                raise ValueError(
                    "seeded_balanced_center_layer requires n_prism=6: "
                    f"n_prism={n_prism}"
                )
            balanced_slots = {
                1: (0,),
                2: (0, 3),
                3: (0, 2, 4),
                4: (0, 1, 3, 4),
                5: (0, 1, 2, 3, 4),
                6: (0, 1, 2, 3, 4, 5),
            }
            if n_flagella not in balanced_slots:
                raise ValueError(
                    "seeded_balanced_center_layer supports n_flagella=1..6: "
                    f"n_flagella={n_flagella}"
                )
            start_slot = self.attach_seed % n_prism
            attach_ids = center_layer[
                (start_slot + np.asarray(balanced_slots[n_flagella], dtype=int))
                % n_prism
            ]
        elif placement_mode == "seeded_center_layer":
            if n_flagella == 0:
                attach_ids = np.zeros((0,), dtype=int)
            elif n_prism := int(center_layer.shape[0]):
                if n_prism % n_flagella != 0:
                    raise ValueError(
                        "seeded_center_layer requires n_prism to be divisible by "
                        f"n_flagella: n_prism={n_prism}, n_flagella={n_flagella}"
                    )
                start_slot = self.attach_seed % n_prism
                slot_step = n_prism // n_flagella
                attach_ids = center_layer[
                    (start_slot + slot_step * np.arange(n_flagella, dtype=int))
                    % n_prism
                ]
        elif placement_mode in ("uniform", "seeded_surface"):
            candidates = self._collect_attach_candidates(body_layers)
            unique_candidates = np.unique(candidates)
            if unique_candidates.shape[0] < n_flagella:
                raise ValueError(
                    "Not enough unique attach candidates for requested "
                    "flagella count:"
                    f" requested={n_flagella}, "
                    f"available={unique_candidates.shape[0]}"
                )
            if placement_mode == "uniform":
                attach_ids = self.rng.choice(
                    unique_candidates,
                    size=n_flagella,
                    replace=False,
                )
            else:
                attach_ids = self._seeded_attach_indices(
                    body_layers,
                    n_flagella,
                )
        else:
            raise ValueError(
                "Unsupported flagella.placement_mode:"
                f" {placement_mode}. Use 'uniform', 'seeded_surface', "
                "'seeded_center_layer', 'seeded_balanced_center_layer', or "
                "'explicit_center_layer_slots'."
            )
        initial_phase_mode = str(cfg.flagella.initial_phase_mode)
        if initial_phase_mode == "uniform":
            initial_phases = np.asarray(
                [
                    2.0 * math.pi * (f_id / max(n_flagella, 1))
                    for f_id in range(n_flagella)
                ],
                dtype=float,
            )
        elif initial_phase_mode == "seeded":
            initial_phases = self.phase_rng.uniform(
                0.0,
                2.0 * math.pi,
                size=n_flagella,
            )
        else:
            raise ValueError(
                "Unsupported flagella.initial_phase_mode:"
                f" {initial_phase_mode}. Use 'uniform' or 'seeded'."
            )
        hook_length_um = cfg.hook.length_over_b * b_um
        body_axis = _principal_axis(body_um)
        rear_dir = -body_axis
        body_bead_to_layer = np.full((n_body,), -1, dtype=int)
        for layer_idx, layer in enumerate(body_layers):
            body_bead_to_layer[layer.astype(int, copy=False)] = int(layer_idx)

        points_all = [body_um]
        flagella_indices: list[np.ndarray] = []
        spring_pairs: list[tuple[int, int]] = []
        bending_triplets: list[tuple[int, int, int]] = []
        bending_flag_ids: list[int] = []
        torsion_quads: list[tuple[int, int, int, int]] = []
        torsion_flag_ids: list[int] = []
        hook_triplets: list[tuple[int, int, int]] = []
        n_prism = body_layers[0].shape[0]
        n_layers = len(body_layers)

        # Body edges as springs (ring + vertical)
        for i, j in ring_edges:
            spring_pairs.append((int(i), int(j)))
        for i, j in vertical_edges:
            spring_pairs.append((int(i), int(j)))
        diagonal_edges: list[tuple[int, int]] = []
        if cfg.body.prism.diagonal_braces_enabled:
            for layer_idx in range(n_layers - 1):
                prev_layer = body_layers[layer_idx]
                curr_layer = body_layers[layer_idx + 1]
                for k in range(n_prism):
                    i = int(prev_layer[k])
                    j = int(curr_layer[(k + 1) % n_prism])
                    diagonal_edges.append((i, j))
                    i2 = int(prev_layer[(k + 1) % n_prism])
                    j2 = int(curr_layer[k])
                    diagonal_edges.append((i2, j2))
        spring_pairs.extend(diagonal_edges)

        # Preserve each regular-polygon cross section at every vertex.
        for layer in body_layers:
            for k in range(n_prism):
                bending_triplets.append(
                    (
                        int(layer[(k - 1) % n_prism]),
                        int(layer[k]),
                        int(layer[(k + 1) % n_prism]),
                    )
                )
                bending_flag_ids.append(-1)

        for k in range(n_prism):
            chain = [int(body_layers[layer_idx][k]) for layer_idx in range(n_layers)]
            for t in range(len(chain) - 2):
                bending_triplets.append((chain[t], chain[t + 1], chain[t + 2]))
                bending_flag_ids.append(-1)

        # Flagella
        start_index = n_body
        for f_id, attach_idx in enumerate(attach_ids):
            phase = float(initial_phases[f_id])
            initial_helix_axis_from_rear_deg = (
                cfg.flagella.initial_helix_axis_from_rear_deg
            )
            # Posterior axis alignment derives a local-to-world basis from the
            # unphased shape, then applies phase in world space to avoid
            # canceling the seeded phase during alignment.
            shape_phase = 0.0 if initial_helix_axis_from_rear_deg is not None else phase
            init_mode = str(cfg.flagella.init_mode)
            if init_mode == "legacy_radius_pitch":
                pitch_um = max(cfg.flagella.helix_init.pitch_over_b * b_um, 1e-6)
                r_um = max(cfg.flagella.helix_init.radius_over_b * b_um, 0.0)
                dx_um = _solve_helix_dx_um(
                    radius_um=r_um,
                    pitch_um=pitch_um,
                    bond_len_um=bond_len_um,
                )
                s = dx_um * np.arange(n_flag, dtype=float)
                theta = 2.0 * math.pi * s / pitch_um + shape_phase

                x = s
                y = r_um * np.cos(theta) - r_um * math.cos(shape_phase)
                z = -r_um * np.sin(theta) + r_um * math.sin(shape_phase)
                local_points = np.column_stack([x, y, z])
            elif init_mode == "paper_table1":
                theta0_normal = float(cfg.potentials.bend.theta0_deg["normal"])
                phi0_normal = float(cfg.potentials.torsion.phi0_deg["normal"])
                local_points = _generate_chain_from_bend_torsion(
                    n_beads=n_flag,
                    bond_len_um=bond_len_um,
                    theta_deg=theta0_normal,
                    phi_deg=phi0_normal,
                )
                # 複数本で初期形状が完全一致しないよう、軸回り位相だけ回す。
                c = math.cos(shape_phase)
                s = math.sin(shape_phase)
                rot = np.array(
                    [
                        [1.0, 0.0, 0.0],
                        [0.0, c, -s],
                        [0.0, s, c],
                    ],
                    dtype=float,
                )
                local_points = local_points @ rot.T
            else:
                raise ValueError(
                    "Unsupported flagella.init_mode:"
                    f" {init_mode}. Use 'legacy_radius_pitch' or 'paper_table1'."
                )
            attach_point = body_um[int(attach_idx)]
            attach_layer_idx = int(body_bead_to_layer[int(attach_idx)])
            if attach_layer_idx < 0:
                raise ValueError(
                    "Failed to locate body layer for attach bead:"
                    f" attach_idx={int(attach_idx)}"
                )
            layer_centroid = np.mean(body_um[body_layers[attach_layer_idx]], axis=0)
            radial = attach_point - layer_centroid
            radial_norm = float(np.linalg.norm(radial))
            if radial_norm <= 1e-12:
                radial_unit = rear_dir
            else:
                radial_unit = radial / radial_norm
            hook_offset_um = hook_length_um * radial_unit
            if initial_helix_axis_from_rear_deg is None:
                axis_u = radial_unit

                ref = np.array([1.0, 0.0, 0.0], dtype=float)
                if abs(float(np.dot(axis_u, ref))) > 0.9:
                    ref = np.array([0.0, 0.0, 1.0], dtype=float)
                axis_v = np.cross(axis_u, ref)
                axis_v_norm = float(np.linalg.norm(axis_v))
                if axis_v_norm <= 1e-12:
                    ref = np.array([0.0, 1.0, 0.0], dtype=float)
                    axis_v = np.cross(axis_u, ref)
                    axis_v_norm = float(np.linalg.norm(axis_v))
                axis_v /= max(axis_v_norm, 1e-12)
                axis_w = np.cross(axis_u, axis_v)

                local_tangent0 = local_points[1] - local_points[0]
                local_tangent_norm = max(float(np.linalg.norm(local_tangent0)), 1e-12)
                local_u = local_tangent0 / local_tangent_norm
                local_ref = np.array([0.0, 0.0, 1.0], dtype=float)
                if abs(float(np.dot(local_u, local_ref))) > 0.9:
                    local_ref = np.array([0.0, 1.0, 0.0], dtype=float)
                local_v = np.cross(local_ref, local_u)
                local_v /= max(float(np.linalg.norm(local_v)), 1e-12)
                local_w = np.cross(local_u, local_v)

                local_rot = np.column_stack([local_u, local_v, local_w])
                world_rot = np.column_stack([axis_u, axis_v, axis_w])
                rot = world_rot @ local_rot.T
            else:
                local_helix_points = local_points[1:]
                local_axis = _principal_axis(local_helix_points)
                if (
                    float(
                        np.dot(
                            local_axis,
                            local_helix_points[-1] - local_helix_points[0],
                        )
                    )
                    < 0.0
                ):
                    local_axis = -local_axis
                local_phase_hint = local_helix_points[0] - np.mean(
                    local_helix_points,
                    axis=0,
                )
                target_axis = _direction_from_rear_angle(
                    rear_dir,
                    radial_unit,
                    initial_helix_axis_from_rear_deg,
                )
                local_rot = _axis_basis(local_axis, local_phase_hint)
                world_rot = _axis_basis(target_axis, radial_unit)
                rot = world_rot @ local_rot.T

            aligned_local_points = local_points @ rot.T
            if initial_helix_axis_from_rear_deg is not None:
                phase_rot = _rotation_about_axis(target_axis, phase)
                aligned_local_points = aligned_local_points @ phase_rot.T
            flag_points = attach_point + hook_offset_um + aligned_local_points
            tangent0 = flag_points[1] - flag_points[0]
            tangent0 /= max(float(np.linalg.norm(tangent0)), 1e-12)
            angle_deg = math.degrees(
                math.acos(float(np.clip(np.dot(tangent0, rear_dir), -1.0, 1.0)))
            )
            target_angle_deg = 90.0
            if (
                initial_helix_axis_from_rear_deg is None
                and abs(angle_deg - target_angle_deg) > 10.0 + 1e-8
            ):
                raise ValueError(
                    "Flagellum base tangent is not aligned to expected direction:"
                    f" angle_deg={angle_deg:.6f}, target_angle_deg={target_angle_deg:.6f}"
                )

            points_all.append(flag_points)
            idx = np.arange(start_index, start_index + n_flag, dtype=int)
            flagella_indices.append(idx)
            start_index += n_flag

            spring_pairs.append((int(attach_idx), int(idx[0])))

            for j in range(idx.shape[0] - 1):
                spring_pairs.append((int(idx[j]), int(idx[j + 1])))
            for j in range(idx.shape[0] - 2):
                bending_triplets.append((int(idx[j]), int(idx[j + 1]), int(idx[j + 2])))
                bending_flag_ids.append(f_id)
            first_torsion = (
                3 if cfg.potentials.torsion.root_response == "omit_positional" else 0
            )
            for j in range(first_torsion, idx.shape[0] - 3):
                torsion_quads.append(
                    (int(idx[j]), int(idx[j + 1]), int(idx[j + 2]), int(idx[j + 3]))
                )
                torsion_flag_ids.append(f_id)

            hook_triplets.append((int(attach_idx), int(idx[0]), int(idx[1])))

        if cfg.flagella.initial_hook_body_axis_perpendicular:
            if not cfg.flagella.initial_hook_force_neutral:
                raise ValueError(
                    "flagella.initial_hook_body_axis_perpendicular requires "
                    "flagella.initial_hook_force_neutral=true"
                )
            _rotate_initial_flagella_for_perpendicular_neutral_hooks(
                body_um,
                points_all[1:],
                attach_ids,
                body_axis,
                2.0 * cfg.bead_radius_m / UM_TO_M,
            )
        elif cfg.flagella.initial_hook_force_neutral:
            _neutralize_initial_hooks_without_bead_overlap(
                body_um,
                points_all[1:],
                attach_ids,
                hook_length_um,
                2.0 * cfg.bead_radius_m / UM_TO_M,
            )
        bundle_mode = cfg.flagella.initial_bundle_mode
        initial_geometry_metadata = {}
        reference_positions_um = None
        root_reference_chains_um = None
        offsets = cfg.flagella.initial_phase_offsets_deg
        if offsets is not None and (
            len(offsets) != n_flagella or not np.isfinite(offsets).all()
        ):
            raise ValueError(
                "initial_phase_offsets_deg must contain one finite value per flagellum"
            )
        if (
            bundle_mode == "axis_transition_rear"
            and cfg.flagella.initial_bundle_state_path is None
        ):
            if cfg.flagella.initial_bundle_state_sha256 is not None:
                raise ValueError(
                    "initial_bundle_state_sha256 requires initial_bundle_state_path"
                )
            from sim_swim.model.root_transition import place_axis_transition

            initial_geometry_metadata = place_axis_transition(
                body_um,
                points_all[1:],
                np.asarray(attach_ids),
                body_axis,
                hook_length_um,
                cfg.scale.b_um,
                offsets or (0.0,) * n_flagella,
                2.0 * cfg.bead_radius_m / UM_TO_M,
            )
        elif bundle_mode in {"phase_aligned_rear", "axis_transition_rear"}:
            from sim_swim.model.initial_bundle import load_initial_bundle

            if (
                cfg.flagella.initial_hook_force_neutral
                or cfg.flagella.initial_hook_body_axis_perpendicular
            ):
                raise ValueError(f"{bundle_mode} requires hook preprocessing disabled")
            if bundle_mode == "phase_aligned_rear" and any(offsets or ()):
                raise ValueError(
                    f"{bundle_mode} state already defines its physical phase"
                )
            reference_positions_um = np.concatenate(points_all, axis=0)
            selected, initial_geometry_metadata, root_reference_chains_um = (
                load_initial_bundle(
                    cfg,
                    body_um,
                    points_all[1:],
                    np.asarray(attach_ids),
                    np.asarray([pair for pair in spring_pairs if max(pair) < n_body]),
                )
            )
            if bundle_mode == "axis_transition_rear":
                initial_geometry_metadata.update(
                    method="file_axis_transition_rear_v1",
                    natural_geometry_changed=True,
                    root_torsion_response=cfg.potentials.torsion.root_response,
                )
            for points, target in zip(points_all[1:], selected):
                points[:] = target
            if any(offsets or ()):
                initial_phases = np.deg2rad(
                    initial_geometry_metadata["filament_phases_deg"]
                )
            else:
                initial_phases = np.full(
                    n_flagella,
                    math.radians(initial_geometry_metadata["common_phase_deg"]),
                )
        elif (
            cfg.flagella.initial_bundle_state_path is not None
            or cfg.flagella.initial_bundle_state_sha256 is not None
        ):
            raise ValueError(
                "initial_bundle_state_path requires phase_aligned_rear or axis_transition_rear"
            )
        elif bundle_mode in {"compact_rear", "compact_clearance_rear"}:
            if not cfg.flagella.initial_hook_body_axis_perpendicular:
                raise ValueError(
                    "compact_rear requires initial_hook_body_axis_perpendicular=true"
                )
            segment_topology = None
            if bundle_mode == "compact_clearance_rear":
                from sim_swim.model.segment_contacts import (
                    select_repulsion_segment_pairs,
                )

                springs = np.asarray(spring_pairs, dtype=int)
                body_mask = np.all(springs < n_body, axis=1)
                pairs, _ = select_repulsion_segment_pairs(
                    _segment_pairs_without_neighbors(springs),
                    body_mask,
                    # Use a common initial geometry for all interaction controls.
                    body_flagella_enabled=True,
                    flagella_flagella_enabled=True,
                )
                segment_topology = (springs, pairs, body_mask)
            placement_metadata = _place_initial_rear_bundle(
                body_um,
                points_all[1:],
                attach_ids,
                body_axis,
                hook_length_um,
                2.0 * cfg.bead_radius_m / UM_TO_M,
                offsets or (0.0,) * n_flagella,
                cfg.hook.kb_over_T * abs(cfg.motor.torque_Nm),
                cfg.hook.threshold_deg,
                segment_topology,
            )
            initial_geometry_metadata.update(placement_metadata or {})
        elif bundle_mode != "none" or any(offsets or ()):
            raise ValueError(
                "nonzero phase offsets require initial_bundle_mode=compact_rear"
            )
        if cfg.flagella.initial_root_tangent_angle_deg != 0.0:
            initial_geometry_metadata = _relocate_compact_roots(
                body_um,
                points_all[1:],
                attach_ids,
                body_axis,
                hook_length_um,
                cfg.flagella.initial_root_tangent_angle_deg,
                cfg.hook.threshold_deg,
            )
        positions_um = np.concatenate(points_all, axis=0)
        positions_m = positions_um * UM_TO_M

        spring_pairs_arr = _ensure_arr2(spring_pairs)
        if spring_pairs_arr.size == 0:
            spring_rest_arr = np.zeros((0,), dtype=float)
        else:
            spring_rest_arr = np.linalg.norm(
                (
                    positions_m
                    if reference_positions_um is None
                    else reference_positions_um * UM_TO_M
                )[spring_pairs_arr[:, 1]]
                - (
                    positions_m
                    if reference_positions_um is None
                    else reference_positions_um * UM_TO_M
                )[spring_pairs_arr[:, 0]],
                axis=1,
            )
        bending_triplets_arr = _ensure_arr3(bending_triplets)
        bending_flag_ids_arr = np.asarray(bending_flag_ids, dtype=int)
        torsion_quads_arr = _ensure_arr4(torsion_quads)
        torsion_flag_ids_arr = np.asarray(torsion_flag_ids, dtype=int)
        hook_triplets_arr = _ensure_arr3(hook_triplets)

        root_bending_rest_rad = {}
        root_torsion_rest_rad = {}
        if bundle_mode == "axis_transition_rear":
            from sim_swim.dynamics.forces import _dihedral_angle

            root_positions_m = positions_m
            if root_reference_chains_um is not None:
                root_positions_m = (
                    np.concatenate((body_um, *root_reference_chains_um)) * UM_TO_M
                )
            for row, (triplet, f_id) in enumerate(
                zip(bending_triplets_arr, bending_flag_ids_arr)
            ):
                if f_id >= 0 and triplet[0] < flagella_indices[f_id][3]:
                    a, b, c = root_positions_m[triplet]
                    u, v = a - b, c - b
                    root_bending_rest_rad[row] = float(
                        np.arccos(
                            np.clip(
                                u @ v / np.linalg.norm(u) / np.linalg.norm(v),
                                -1,
                                1,
                            )
                        )
                    )
            for row, (quad, f_id) in enumerate(
                zip(torsion_quads_arr, torsion_flag_ids_arr)
            ):
                if f_id >= 0 and quad[0] < flagella_indices[f_id][3]:
                    root_torsion_rest_rad[row] = float(
                        _dihedral_angle(*root_positions_m[quad])
                    )
            initial_geometry_metadata["root_bending_rest_rad"] = root_bending_rest_rad
            initial_geometry_metadata["root_torsion_rest_rad"] = root_torsion_rest_rad

        segment_pair_indices = _segment_pairs_without_neighbors(spring_pairs_arr)

        reverse_n = int(np.clip(cfg.motor.reverse_n_flagella, 0, n_flagella))
        if reverse_n > 0:
            reverse_flagella = np.sort(
                self.rng.choice(np.arange(n_flagella), size=reverse_n, replace=False)
            )
        else:
            reverse_flagella = np.zeros((0,), dtype=int)

        n_beads = positions_m.shape[0]
        bead_is_body = np.zeros((n_beads,), dtype=bool)
        bead_is_body[:n_body] = True
        bead_flag_ids = np.full((n_beads,), -1, dtype=int)
        for f_id, idxs in enumerate(flagella_indices):
            bead_flag_ids[idxs] = int(f_id)

        return SimModel(
            positions_m=positions_m,
            body_indices=np.arange(n_body, dtype=int),
            body_layer_indices=[arr.copy() for arr in body_layers],
            body_ring_edges=ring_edges,
            body_vertical_edges=vertical_edges,
            body_diagonal_edges=_ensure_arr2(diagonal_edges),
            flagella_indices=flagella_indices,
            flagella_attach_body_indices=np.asarray(attach_ids, dtype=int),
            flagella_initial_phases_rad=np.asarray(initial_phases, dtype=float),
            spring_pairs=spring_pairs_arr,
            spring_rest_lengths_m=spring_rest_arr,
            bending_triplets=bending_triplets_arr,
            bending_flag_ids=bending_flag_ids_arr,
            torsion_quads=torsion_quads_arr,
            torsion_flag_ids=torsion_flag_ids_arr,
            hook_triplets=hook_triplets_arr,
            motor_triplets=hook_triplets_arr.copy(),
            segment_pair_indices=segment_pair_indices,
            bead_radius_m=cfg.bead_radius_m,
            b_m=cfg.b_m,
            reverse_flagella=reverse_flagella,
            flag_states=np.full((n_flagella,), int(PolymorphState.NORMAL), dtype=int),
            torque_signs=np.ones((n_flagella,), dtype=float),
            bead_is_body=bead_is_body,
            bead_flag_ids=bead_flag_ids,
            initial_geometry_metadata=initial_geometry_metadata,
            root_bending_rest_rad=root_bending_rest_rad,
            root_torsion_rest_rad=root_torsion_rest_rad,
        )
