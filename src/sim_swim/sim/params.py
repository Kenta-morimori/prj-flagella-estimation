"""Phase2 シミュレーション設定の定義。"""

from __future__ import annotations

import math
import warnings
from dataclasses import asdict, dataclass, field
from enum import Enum
from typing import Any

from sim_swim.dynamics.forces import ROOT_MOTOR_SUPPORT_COUNTS

K_B = 1.380649e-23
DT_STAR_TARGET = 1.0e-3
MOTOR_LOCAL_SCALE_DEFAULT = 1.0
MOTOR_FORCE_DISTRIBUTION_DEFAULT = "root_torque_segment_couples"
MOTOR_FORCE_DISTRIBUTIONS = frozenset(
    {
        "triplet",
        "hook_coupled_body_reaction",
        "effective_vector_torque",
        "relative_phase_work",
        "root_torque_segment_couples",
        "root_torque_axis_projection",
    }
)
MOTOR_FORCE_DISTRIBUTION_ALIASES = {
    "material_twist_local_couple": "root_torque_segment_couples",
    "distributed_flagellum": "root_torque_axis_projection",
}
MOTOR_TORQUE_DISTRIBUTION_PROFILE_DEFAULT = "diffusive"
MOTOR_TORQUE_DISTRIBUTION_PROFILES = frozenset(
    {
        "diffusive",
        "diffusive_floor_0p2",
        "diffusive_floor_0p4",
        "diffusive_sqrt",
        "uniform",
    }
)
MOTOR_TORQUE_DISTRIBUTION_PROFILE_ALIASES = {
    "local_twist_activity": "diffusive",
    "activity_sqrt": "diffusive_sqrt",
    "activity_floor_0p2": "diffusive_floor_0p2",
    "activity_floor_0p4": "diffusive_floor_0p4",
}
MOTOR_ATTACH_FRAME_TANGENT_MODE_DEFAULT = "vector"
MOTOR_ATTACH_FRAME_TANGENT_MODES = frozenset({"vector", "basal_bearing"})
SPRING_FORMULATION_DEFAULT = "legacy"
SPRING_FORMULATIONS = frozenset({"legacy", "fene_fraenkel"})
MODEL_PROFILE_YEARS = frozenset({2010, 2015})
MODEL_PROFILE_VARIANTS = frozenset({"project", "paper", "hex_project"})
MODEL_PROFILE_RESOLUTIONS = frozenset({"legacy_project", "coarse", "refined", "hybrid"})
MODEL_PROFILE_IMPLEMENTATION_STATUSES = frozenset({"supported", "pending"})
TIME_DURATION_UNITS = frozenset({"s", "tau"})
TIME_SCHEMA_SOURCES = frozenset(
    {
        "canonical",
        "legacy_duration_s",
        "legacy_dt_star",
        "cli_shorthand",
        "mixed_equivalent",
    }
)
TIME_SCALE_POLICY_LEGACY_FIXED_TAU = "legacy_fixed_tau_s_1"
TIME_SCALE_POLICY_REFERENCE_TORQUE = "reference_torque"
TIME_SCALE_POLICY_PROFILE_DEFAULT = "profile_default"
TIME_SCALE_POLICIES = frozenset(
    {
        TIME_SCALE_POLICY_PROFILE_DEFAULT,
        TIME_SCALE_POLICY_REFERENCE_TORQUE,
        TIME_SCALE_POLICY_LEGACY_FIXED_TAU,
    }
)
MOTOR_LOCAL_SCALE_KEYS = (
    "local_hook_scale",
    "local_spring_scale",
    "local_attach_first_spring_scale",
    "local_attach_first_body_axis_angle_scale",
    "local_first_second_spring_scale",
    "local_attach_frame_position_scale",
    "local_attach_frame_tangent_scale",
    "local_bend_scale",
    "local_torsion_scale",
)


def _get(raw: dict[str, Any], key: str, default: Any) -> Any:
    """辞書から値を取得し、None/空文字はデフォルトへ置換する。"""
    val = raw.get(key, default)
    return default if val in (None, "") else val


def _ordered_time_changes(
    raw: object, key: str, value_keys: tuple[str, ...]
) -> tuple[tuple[float, dict[str, Any]], ...]:
    if raw is None:
        return ()
    if not isinstance(raw, (list, tuple)):
        raise ValueError(f"{key} requires a sequence of time changes")
    changes = []
    previous_time = 0.0
    for entry in raw:
        if not isinstance(entry, dict) or set(entry) - {"time_s", *value_keys}:
            raise ValueError(f"{key} contains an invalid change")
        time_s = entry.get("time_s")
        if (
            not isinstance(time_s, (int, float))
            or isinstance(time_s, bool)
            or not math.isfinite(time_s)
            or time_s <= previous_time
        ):
            raise ValueError(
                f"{key} times must be positive, finite and strictly increasing"
            )
        changes.append((float(time_s), entry))
        previous_time = time_s
    return tuple(changes)


def _state_angles(
    raw: dict[str, Any] | None, default: dict[str, float]
) -> dict[str, float]:
    src = raw or {}
    return {
        "normal": float(_get(src, "normal", default["normal"])),
        "semicoiled": float(_get(src, "semicoiled", default["semicoiled"])),
        "curly1": float(_get(src, "curly1", default["curly1"])),
    }


def _isclose(
    a: float, b: float, rel_tol: float = 1.0e-12, abs_tol: float = 1.0e-12
) -> bool:
    return math.isclose(float(a), float(b), rel_tol=rel_tol, abs_tol=abs_tol)


def normalize_motor_force_distribution(value: Any) -> str:
    """motor.force_distribution の旧名 alias を正式名へ正規化する。"""
    mode = str(value)
    if mode in MOTOR_FORCE_DISTRIBUTION_ALIASES:
        normalized = MOTOR_FORCE_DISTRIBUTION_ALIASES[mode]
        warnings.warn(
            "motor.force_distribution="
            f"{mode!r} is deprecated; use {normalized!r} instead.",
            FutureWarning,
            stacklevel=2,
        )
        return normalized
    if mode not in MOTOR_FORCE_DISTRIBUTIONS:
        supported = ", ".join(sorted(MOTOR_FORCE_DISTRIBUTIONS))
        aliases = ", ".join(sorted(MOTOR_FORCE_DISTRIBUTION_ALIASES))
        raise ValueError(
            "Unsupported motor.force_distribution: "
            f"{mode!r}. Use one of: {supported}. "
            f"Deprecated aliases accepted: {aliases}."
        )
    return mode


def normalize_motor_torque_distribution_profile(value: Any) -> str:
    """Normalize deprecated aliases and validate torque distribution mode."""

    profile = str(value)
    if profile in MOTOR_TORQUE_DISTRIBUTION_PROFILE_ALIASES:
        normalized = MOTOR_TORQUE_DISTRIBUTION_PROFILE_ALIASES[profile]
        warnings.warn(
            "motor.torque_distribution_profile="
            f"{profile!r} is deprecated; use {normalized!r} instead.",
            FutureWarning,
            stacklevel=2,
        )
        return normalized
    if profile not in MOTOR_TORQUE_DISTRIBUTION_PROFILES:
        supported = ", ".join(sorted(MOTOR_TORQUE_DISTRIBUTION_PROFILES))
        aliases = ", ".join(sorted(MOTOR_TORQUE_DISTRIBUTION_PROFILE_ALIASES))
        raise ValueError(
            "Unsupported motor.torque_distribution_profile: "
            f"{profile!r}. Use one of: {supported}. "
            f"Deprecated aliases accepted: {aliases}."
        )
    return profile


def normalize_motor_attach_frame_tangent_mode(value: Any) -> str:
    """Validate attach-frame tangent stabilization mode."""

    mode = str(value)
    if mode not in MOTOR_ATTACH_FRAME_TANGENT_MODES:
        supported = ", ".join(sorted(MOTOR_ATTACH_FRAME_TANGENT_MODES))
        raise ValueError(
            "Unsupported motor.local_attach_frame_tangent_mode: "
            f"{mode!r}. Use one of: {supported}."
        )
    return mode


def normalize_spring_formulation(value: Any) -> str:
    """Validate the spring force formulation selector."""

    formulation = str(value)
    if formulation not in SPRING_FORMULATIONS:
        supported = ", ".join(sorted(SPRING_FORMULATIONS))
        raise ValueError(
            "Unsupported potentials.spring.formulation: "
            f"{formulation!r}. Use one of: {supported}."
        )
    return formulation


class DynamicsMode(Enum):
    """力学シミュレーションの構造モード。

    定義:
    - BODY_ONLY: 菌体のみ（べん毛なし）
      Condition: n_flagella=0

    - BODY_HOOK: 菌体 + hook + minimal basal stub（最小3ビーズ）
      Condition: n_flagella >= 1, stub_mode='minimal_basal_stub'

    - BODY_HOOK_FLAGELLA: 菌体 + hook + full flagellum
      Condition: n_flagella >= 1, stub_mode='full_flagella'
    """

    BODY_ONLY = "body_only"
    BODY_HOOK = "body_hook"
    BODY_HOOK_FLAGELLA = "body_hook_flagella"


def infer_dynamics_mode(n_flagella: int, stub_mode: str) -> DynamicsMode:
    """設定から dynamics_mode を推論する。

    Args:
        n_flagella: フラジェラ本数
        stub_mode: 'minimal_basal_stub' or 'full_flagella'

    Returns:
        DynamicsMode enum value

    Raises:
        ValueError: 不整合な設定の場合
    """
    if n_flagella == 0:
        return DynamicsMode.BODY_ONLY
    if n_flagella >= 1:
        if stub_mode == "minimal_basal_stub":
            return DynamicsMode.BODY_HOOK
        elif stub_mode == "full_flagella":
            return DynamicsMode.BODY_HOOK_FLAGELLA
        else:
            raise ValueError(
                f"Invalid stub_mode: {stub_mode}. "
                "Must be 'minimal_basal_stub' or 'full_flagella'."
            )
    raise ValueError(f"Invalid n_flagella: {n_flagella}. Must be >= 0.")


def validate_dynamics_mode_consistency(
    mode: DynamicsMode, n_flagella: int, stub_mode: str
) -> None:
    """dynamics_mode と設定の一貫性を検証する。

    Args:
        mode: DynamicsMode enum
        n_flagella: フラジェラ本数
        stub_mode: 'minimal_basal_stub' or 'full_flagella'

    Raises:
        ValueError: 不整合が検出された場合
    """
    inferred = infer_dynamics_mode(n_flagella, stub_mode)
    if mode != inferred:
        raise ValueError(
            f"Dynamics mode mismatch: specified={mode}, "
            f"inferred from config={inferred}. "
            f"n_flagella={n_flagella}, stub_mode={stub_mode}"
        )


@dataclass(frozen=True)
class ModelProfileParams:
    """Canonical model identity and its nominal bead resolution."""

    year: int
    variant: str
    resolution: str
    implementation_status: str
    body_beads: int
    flagellum_beads_per_filament: int
    nominal_flagella_count: int
    nominal_total_beads: int

    def __post_init__(self) -> None:
        integer_values = {
            "year": self.year,
            "body_beads": self.body_beads,
            "flagellum_beads_per_filament": self.flagellum_beads_per_filament,
            "nominal_flagella_count": self.nominal_flagella_count,
            "nominal_total_beads": self.nominal_total_beads,
        }
        for name, value in integer_values.items():
            if isinstance(value, bool) or not isinstance(value, int):
                raise ValueError(f"model_profile.{name} must be an integer: {value!r}")

        allowed: tuple[tuple[str, Any, frozenset[Any]], ...] = (
            ("year", self.year, MODEL_PROFILE_YEARS),
            ("variant", self.variant, MODEL_PROFILE_VARIANTS),
            ("resolution", self.resolution, MODEL_PROFILE_RESOLUTIONS),
            (
                "implementation_status",
                self.implementation_status,
                MODEL_PROFILE_IMPLEMENTATION_STATUSES,
            ),
        )
        for name, value, choices in allowed:
            if value not in choices:
                supported = ", ".join(str(item) for item in sorted(choices))
                raise ValueError(
                    f"Unsupported model_profile.{name}: {value!r}. "
                    f"Use one of: {supported}."
                )

        bead_counts = {
            "body_beads": self.body_beads,
            "flagellum_beads_per_filament": self.flagellum_beads_per_filament,
            "nominal_flagella_count": self.nominal_flagella_count,
            "nominal_total_beads": self.nominal_total_beads,
        }
        for name, value in bead_counts.items():
            if value <= 0:
                raise ValueError(f"model_profile.{name} must be positive: {value}")

        expected_total = self.body_beads + (
            self.flagellum_beads_per_filament * self.nominal_flagella_count
        )
        if self.nominal_total_beads != expected_total:
            raise ValueError(
                "model_profile.nominal_total_beads is inconsistent: "
                f"expected {expected_total}, got {self.nominal_total_beads}"
            )


@dataclass(frozen=True)
class ScaleParams:
    """スケール設定。"""

    b_um: float = 1.0
    bead_radius_a_over_b: float = 0.1


@dataclass(frozen=True)
class BodyPrismParams:
    """菌体のn角柱離散化設定。"""

    n_prism: int = 3
    dz_over_b: float = 0.5
    radius_over_b: float = 0.5
    axis: str = "x"
    diagonal_braces_enabled: bool = True


@dataclass(frozen=True)
class BodyParams:
    """菌体設定。"""

    prism: BodyPrismParams
    length_total_um: float = 2.0


@dataclass(frozen=True)
class FlagellaDiscretizationParams:
    """べん毛離散化設定。"""

    ds_over_b: float = 0.58


@dataclass(frozen=True)
class FlagellaHelixInitParams:
    """べん毛の初期ヘリックス形状設定。"""

    radius_over_b: float = 0.25
    pitch_over_b: float = 2.5


@dataclass(frozen=True)
class FlagellumParams:
    """べん毛設定。

    フェーズ定義との対応:
    - Phase0a: n_flagella=0 (no flagella, body only)
    - Phase0b: n_flagella=1, stub_mode='minimal_basal_stub', motor.torque_Nm=0
               (body + hook + 3-bead minimal flagellar stub, motor off)
    - Phase1: n_flagella=0, body_equiv_load.mode='pure_couple'
              (body only with surrogate torque input, no flagella)
    - Phase2: n_flagella=1, stub_mode='minimal_basal_stub', motor.torque_Nm!=0
              (minimal stub with actual motor torque)
    - Phase3: n_flagella=1, stub_mode='full_flagella', motor.torque_Nm!=0
              (full flagella with actual motor torque)
    """

    n_flagella: int = 3
    placement_mode: str = "seeded_surface"
    attachment_slots: tuple[int, ...] | None = None
    initial_phase_mode: str = "seeded"
    init_mode: str = "legacy_radius_pitch"
    stub_mode: str = (
        "full_flagella"  # minimal_basal_stub | extended_basal_stub_5 |
        # full_flagella
    )
    # stub_mode='minimal_basal_stub':
    #   body + hook + 3 beads (attach, first, second)
    # stub_mode='extended_basal_stub_5':
    #   body + hook + 5 beads (attach + 4-chain)
    # stub_mode='full_flagella':
    #   full flagellum (body attach + n_beads_per_flagellum)
    discretization: FlagellaDiscretizationParams = field(
        default_factory=FlagellaDiscretizationParams
    )
    n_beads_per_flagellum: int = 11
    bond_L_over_b: float = 0.58
    length_over_b: float = 5.8
    helix_init: FlagellaHelixInitParams = field(default_factory=FlagellaHelixInitParams)
    initial_helix_axis_from_rear_deg: float | None = None
    initial_hook_force_neutral: bool = False
    initial_hook_body_axis_perpendicular: bool = False
    initial_bundle_mode: str = "none"
    initial_bundle_state_path: str | None = None
    initial_bundle_state_sha256: str | None = None
    initial_phase_offsets_deg: tuple[float, ...] | None = None
    initial_root_tangent_angle_deg: float = 0.0


@dataclass(frozen=True)
class FluidParams:
    """流体設定。"""

    viscosity_Pa_s: float = 1.0e-3


@dataclass(frozen=True)
class MotorPlacementChange:
    time_s: float
    placement: str


@dataclass(frozen=True)
class MotorParams:
    """モータ設定。"""

    enabled: bool = True
    torque_Nm: float = 4.0e-18
    reference_torque_Nm: float | None = None
    allow_reference_torque_mismatch: bool = False
    force_distribution: str = MOTOR_FORCE_DISTRIBUTION_DEFAULT
    body_reaction_full_vector: bool = False
    body_reaction_support: str = "all_body"
    attach_frame_reaction: str = "legacy"
    segment_torque_correction: str = "none"
    segment_torque_distribution: str = "fixed_weights"
    segment_torque_lever_guard_m: float = 0.0
    segment_force_placement: str = "distributed"
    segment_force_placement_after: str | None = None
    segment_force_placement_switch_s: float | None = None
    segment_force_placement_schedule: tuple[MotorPlacementChange, ...] = ()
    root_three_distributed_fraction: float = 0.0
    root_three_proximal_five_fraction: float = 0.0
    torque_distribution_profile: str = MOTOR_TORQUE_DISTRIBUTION_PROFILE_DEFAULT
    reverse_n_flagella: int = 1
    enable_switching: bool = False
    torque_ramp_enabled: bool = False
    torque_ramp_duration_s: float = 0.0
    torque_for_forces_override_Nm: float = 0.0
    local_hook_scale: float = 1.0
    local_spring_scale: float = 1.0
    local_attach_first_spring_scale: float = 1.0
    local_attach_first_body_axis_angle_scale: float = 1.0
    local_first_second_spring_scale: float = 1.0
    local_attach_frame_position_scale: float = 1.0
    local_attach_frame_tangent_scale: float = 1.0
    local_attach_frame_tangent_mode: str = MOTOR_ATTACH_FRAME_TANGENT_MODE_DEFAULT
    local_bend_scale: float = 1.0
    local_torsion_scale: float = 1.0


@dataclass(frozen=True)
class SpringPotentialParams:
    """springポテンシャル設定。"""

    formulation: str = SPRING_FORMULATION_DEFAULT
    H_over_T_over_b: float = 10.0
    s: float = 0.1


@dataclass(frozen=True)
class BendStiffnessChange:
    time_s: float
    root_triplet_stiffness_scales: tuple[float, ...] | None = None
    flag_triplet_stiffness_scales: tuple[float, ...] | None = None


@dataclass(frozen=True)
class BendPotentialParams:
    """bendingポテンシャル設定。"""

    kb_over_T: float = 20.0
    theta0_deg: dict[str, float] | None = None
    root_response: str = "cosine"
    root_stiffness_scale: float = 1.0
    root_triplet_stiffness_scales: tuple[float, ...] | None = None
    root_triplet_stiffness_scales_after: tuple[float, ...] | None = None
    root_triplet_stiffness_switch_s: float | None = None
    flag_triplet_stiffness_scales: tuple[float, ...] | None = None
    stiffness_schedule: tuple[BendStiffnessChange, ...] = ()
    near_straight_bend_gain: float = 0.0

    def __post_init__(self) -> None:
        gain = self.near_straight_bend_gain
        if not math.isfinite(gain) or gain < 0:
            raise ValueError(
                "potentials.bend.near_straight_bend_gain must be finite and nonnegative"
            )


@dataclass(frozen=True)
class TorsionPotentialParams:
    """torsionポテンシャル設定。"""

    kt_over_T: float = 10.0
    phi0_deg: dict[str, float] | None = None
    fd_eps_over_b: float = 0.1
    force_method: str = "finite_difference"
    root_response: str = "positional"


@dataclass(frozen=True)
class SpringSpringRepulsionParams:
    """spring-spring反発ポテンシャル設定。"""

    A_ss_over_T: float = 1.0
    a_ss_over_b: float = 0.2
    cutoff_over_b: float = 0.2
    # Preserve historical interactions by default; diagnostics may disable
    # body--flagella and flagella--flagella pairs independently.
    body_flagella_enabled: bool = True
    flagella_flagella_enabled: bool = True
    force_curve: str = "exponential_cutoff"
    near_contact_radius_over_b: float = 0.0
    near_contact_force_scale: float = 0.0

    def __post_init__(self) -> None:
        radius = self.near_contact_radius_over_b
        scale = self.near_contact_force_scale
        if not all(math.isfinite(value) and value >= 0.0 for value in (radius, scale)):
            raise ValueError(
                "Near-contact radius and force scale must be finite and nonnegative"
            )
        if (radius == 0.0) != (scale == 0.0):
            raise ValueError(
                "Near-contact radius and force scale must be enabled together"
            )
        if radius > 0.0 and not (
            self.force_curve == "continuous_cutoff"
            and self.flagella_flagella_enabled
            and 0.0 < radius < self.cutoff_over_b
            and math.isfinite(self.A_ss_over_T)
            and self.A_ss_over_T > 0.0
        ):
            raise ValueError(
                "Near-contact repulsion requires continuous inter-flagellum repulsion "
                "and an activation radius inside the cutoff"
            )


@dataclass(frozen=True)
class PotentialsParams:
    """ポテンシャル設定。"""

    spring: SpringPotentialParams
    bend: BendPotentialParams
    torsion: TorsionPotentialParams
    spring_spring_repulsion: SpringSpringRepulsionParams


@dataclass(frozen=True)
class HookParams:
    """hook設定。"""

    enabled: bool = True
    threshold_deg: float = 90.0
    kb_over_T: float = 20.0
    length_over_b: float = 0.25


@dataclass(frozen=True)
class BodyEquivalentLoadParams:
    """body-only切り分け用の等価荷重設定。

    Phase1の主目的は、actual motor torque を導入する前に、
    body が純回転入力（surrogate torque）に耐えるかを切り分けること。
    enable=True, mode='pure_couple' として使用。

    - enable=False: body_equiv_load 無効（Phase0a, 0b, 2, 3）
    - enable=True, mode='pure_couple': body-only surrogate torque 投入（Phase1）
    - 現実装は magnitude-only 運用（符号は無視）
    """

    enabled: bool = False
    mode: str = "none"
    target_torque_Nm: float = 0.0
    target_force_N: float = 0.0
    attach_region_id: int = 0


@dataclass(frozen=True)
class RunTumbleParams:
    """run-and-tumble設定。"""

    run_tau: float = 1200.0
    tumble_tau: float = 800.0
    semicoiled_tau: float = 400.0
    curly1_tau: float = 400.0


@dataclass(frozen=True)
class BrownianParams:
    """Brownian項設定。"""

    enabled: bool = False
    temperature_K: float = 298.0
    method: str = "cholesky"
    jitter: float = 1.0e-20


@dataclass(frozen=True)
class TimeParams:
    """時間設定。"""

    duration_s: float = 0.1
    dt_s: float = 1.0e-3
    dt_star: float | None = None
    duration_value: float = 0.1
    duration_unit: str = "s"
    integration_dt_star: float | None = None
    schema_source: str = "legacy_duration_s"
    legacy_keys_used: tuple[str, ...] = ()
    legacy_duration_s: float | None = None
    legacy_dt_star: float | None = None
    scale_policy: str = TIME_SCALE_POLICY_PROFILE_DEFAULT
    integration_method: str = "euler"
    spring_tangent_activation_fraction: float | None = None
    near_contact_tangent: bool = False

    def __post_init__(self) -> None:
        if self.integration_method not in (
            "euler",
            "torsion_exponential",
            "torsion_exponential_discrete_contact",
            "torsion_event_contact",
        ):
            raise ValueError(
                f"Unsupported time.integration.method: {self.integration_method!r}"
            )
        threshold = self.spring_tangent_activation_fraction
        if threshold is not None and (
            self.integration_method
            not in ("torsion_event_contact", "torsion_exponential")
            or not 0.0 <= threshold < 1.0
        ):
            raise ValueError(
                "time.integration.spring_tangent_activation_fraction must be in "
                "[0, 1) and requires torsion_event_contact or torsion_exponential"
            )
        if not isinstance(self.near_contact_tangent, bool):
            raise ValueError("time.integration.near_contact_tangent must be a boolean")
        if (
            self.near_contact_tangent
            and self.integration_method != "torsion_exponential"
        ):
            raise ValueError(
                "time.integration.near_contact_tangent requires torsion_exponential"
            )

    @property
    def uses_contact_integration(self) -> bool:
        return self.integration_method in (
            "torsion_exponential_discrete_contact",
            "torsion_event_contact",
        )


@dataclass(frozen=True)
class OutputSamplingParams:
    """出力サンプリング設定。"""

    out_all_steps_3d: bool = False
    fps_out_3d: float = 25.0
    fps_out_2d: float = 25.0


@dataclass(frozen=True)
class RenderParams:
    """描画設定。"""

    image_size_px: int = 256
    pixel_size_um: float = 0.203
    flagella_linewidth_px: float = 2.0
    render_flagella: bool = True
    render_flagella_2d: bool = False

    save_frames_3d: bool = False
    follow_camera_3d: bool = False
    view_range_um: float = 5.0
    timestamp_3d: bool = True
    timestamp_fmt: str = "t = {t:.3f} s"
    label_flagella: bool = True
    show_flagella_helix_axis_3d: bool = False

    follow_camera_2d: bool = False
    center_body_in_2d: bool = True
    projection_mode_2d: str = "bead_projection"
    save_frames_2d: bool = False


@dataclass(frozen=True)
class SeedParams:
    """乱数seed設定。"""

    global_seed: int = 0
    attach_seed: int | None = None
    phase_seed: int | None = None


@dataclass(frozen=True)
class OutputParams:
    """出力設定。"""

    base_dir: str = "outputs"
    timestamp_subdir: bool = True
    # ``debug`` is the legacy-compatible policy.  ``compact`` keeps only a
    # uniformly sampled replay archive while still evaluating every-step QC.
    policy: str = "debug"
    archive_interval_s: float = 0.001
    checkpoint_interval_steps: int = 2500
    rotation_diagnostics: bool = False
    segment_contact_diagnostics: bool = False


@dataclass(frozen=True)
class HydrodynamicsParams:
    """Opt-in compact data needed for post-hoc free-space RPY analysis."""

    enabled: bool = False


@dataclass(frozen=True)
class StiffnessScaleParams:
    """補助的な剛性スケール設定。論文再現性のためデフォルトは 1.0 とする。"""

    body: float = 1.0
    flag_spring: float = 1.0
    proximal_flag_spring: float = 1.0
    flag_bend: float = 1.0
    flag_torsion: float = 1.0


def _is_2010_project_profile(profile: ModelProfileParams | None) -> bool:
    return profile is None or (
        profile.year == 2010
        and profile.variant == "project"
        and profile.resolution == "legacy_project"
    )


def _is_2010_paper_profile(profile: ModelProfileParams | None) -> bool:
    return (
        profile is not None
        and profile.year == 2010
        and profile.variant == "paper"
        and profile.resolution == "coarse"
    )


def _time_scale_policy(
    profile: ModelProfileParams | None,
    requested_policy: str = TIME_SCALE_POLICY_PROFILE_DEFAULT,
) -> str:
    if requested_policy == TIME_SCALE_POLICY_LEGACY_FIXED_TAU:
        return TIME_SCALE_POLICY_LEGACY_FIXED_TAU
    if requested_policy == TIME_SCALE_POLICY_REFERENCE_TORQUE:
        return TIME_SCALE_POLICY_REFERENCE_TORQUE
    return TIME_SCALE_POLICY_REFERENCE_TORQUE


def _equivalent_time_seconds(a: float, b: float) -> bool:
    return math.isclose(float(a), float(b), rel_tol=1.0e-12, abs_tol=1.0e-15)


def _normalize_duration_unit(value: Any) -> str:
    unit = str(value).strip()
    if unit not in TIME_DURATION_UNITS:
        supported = ", ".join(sorted(TIME_DURATION_UNITS))
        raise ValueError(
            f"Unsupported time.duration.unit: {unit!r}. Use one of: {supported}."
        )
    return unit


def _parse_time_params(raw: dict[str, Any]) -> TimeParams:
    time_raw = raw.get("time", {}) or {}
    if "dt_over_tau" in time_raw:
        raise ValueError(
            "time.dt_over_tau は入力キーとして廃止。time.dt_s を使用してください。"
        )

    legacy_keys_used: list[str] = []
    duration_raw = time_raw.get("duration")
    has_canonical_duration = duration_raw not in (None, "")
    if has_canonical_duration and not isinstance(duration_raw, dict):
        raise ValueError("time.duration must be a mapping with value and unit")

    legacy_duration_present = time_raw.get("duration_s") not in (None, "")
    if legacy_duration_present:
        legacy_keys_used.append("time.duration_s")

    if has_canonical_duration:
        duration_value = float(_get(duration_raw, "value", 0.1))
        duration_unit = _normalize_duration_unit(_get(duration_raw, "unit", "s"))
    elif legacy_duration_present:
        duration_value = float(time_raw["duration_s"])
        duration_unit = "s"
    else:
        duration_value = 0.1
        duration_unit = "s"

    dt_s = time_raw.get("dt_s")
    if dt_s is None:
        raise ValueError("time.dt_s は必須です。出力・記録間隔として設定してください。")
    legacy_keys_used.append("time.dt_s")

    integration_raw = time_raw.get("integration")
    has_canonical_integration = integration_raw not in (None, "")
    if has_canonical_integration and not isinstance(integration_raw, dict):
        raise ValueError("time.integration must be a mapping with dt_star")
    integration_method = (integration_raw or {}).get(
        "method", time_raw.get("integration_method", "euler")
    )
    spring_tangent_activation_fraction = (integration_raw or {}).get(
        "spring_tangent_activation_fraction",
        time_raw.get("spring_tangent_activation_fraction"),
    )
    near_contact_tangent = (integration_raw or {}).get(
        "near_contact_tangent", time_raw.get("near_contact_tangent", False)
    )

    legacy_dt_star_present = time_raw.get("dt_star") not in (None, "")
    if legacy_dt_star_present:
        legacy_keys_used.append("time.dt_star")

    if has_canonical_integration and "dt_star" in integration_raw:
        canonical_dt = integration_raw.get("dt_star")
        integration_dt_star = (
            float(canonical_dt) if canonical_dt not in (None, "") else None
        )
    elif legacy_dt_star_present:
        integration_dt_star = float(time_raw["dt_star"])
    else:
        integration_dt_star = None

    if (
        has_canonical_integration
        and legacy_dt_star_present
        and integration_dt_star is not None
        and not math.isclose(
            float(integration_dt_star),
            float(time_raw["dt_star"]),
            rel_tol=1.0e-12,
            abs_tol=1.0e-15,
        )
    ):
        raise ValueError(
            "Conflicting time integration settings: "
            "time.integration.dt_star and legacy time.dt_star differ."
        )

    if has_canonical_duration and legacy_duration_present:
        canonical_duration_s = duration_value if duration_unit == "s" else None
        if canonical_duration_s is not None and not _equivalent_time_seconds(
            canonical_duration_s,
            float(time_raw["duration_s"]),
        ):
            raise ValueError(
                "Conflicting time duration settings: "
                "time.duration and legacy time.duration_s differ."
            )

    if has_canonical_duration or has_canonical_integration:
        schema_source = (
            "mixed_equivalent"
            if legacy_duration_present or legacy_dt_star_present
            else "canonical"
        )
    elif legacy_duration_present:
        schema_source = "legacy_duration_s"
    elif legacy_dt_star_present:
        schema_source = "legacy_dt_star"
    else:
        schema_source = "legacy_duration_s"

    explicit_schema_source = time_raw.get("_schema_source")
    if explicit_schema_source not in (None, ""):
        schema_source = str(explicit_schema_source)

    if schema_source not in TIME_SCHEMA_SOURCES:
        raise ValueError(f"Unsupported time schema source: {schema_source}")
    scale_policy = str(time_raw.get("scale_policy", TIME_SCALE_POLICY_PROFILE_DEFAULT))
    if scale_policy not in TIME_SCALE_POLICIES:
        raise ValueError(
            "time.scale_policy must be 'profile_default', 'reference_torque', or "
            "'legacy_fixed_tau_s_1'"
        )

    legacy_keys = tuple(dict.fromkeys(legacy_keys_used))
    return TimeParams(
        duration_s=float(duration_value),
        dt_s=float(dt_s),
        dt_star=integration_dt_star,
        duration_value=float(duration_value),
        duration_unit=duration_unit,
        integration_dt_star=integration_dt_star,
        schema_source=schema_source,
        legacy_keys_used=legacy_keys,
        legacy_duration_s=(
            float(time_raw["duration_s"]) if legacy_duration_present else None
        ),
        legacy_dt_star=(float(time_raw["dt_star"]) if legacy_dt_star_present else None),
        scale_policy=scale_policy,
        integration_method=integration_method,
        spring_tangent_activation_fraction=(
            None
            if spring_tangent_activation_fraction is None
            else float(spring_tangent_activation_fraction)
        ),
        near_contact_tangent=near_contact_tangent,
    )


@dataclass(frozen=True)
class SimulationConfig:
    """Phase2シミュレーション設定。"""

    scale: ScaleParams
    body: BodyParams
    flagella: FlagellumParams
    fluid: FluidParams
    motor: MotorParams
    potentials: PotentialsParams
    hook: HookParams
    body_equiv_load: BodyEquivalentLoadParams
    run_tumble: RunTumbleParams
    time: TimeParams
    output_sampling: OutputSamplingParams
    brownian: BrownianParams
    render: RenderParams
    seed: SeedParams
    output: OutputParams
    hydrodynamics: HydrodynamicsParams
    stiffness_scales: StiffnessScaleParams
    model_profile: ModelProfileParams | None = None

    def __post_init__(self) -> None:
        tau_s = self._compute_tau_s()
        duration_s = (
            float(self.time.duration_value) * tau_s
            if self.time.duration_unit == "tau"
            else float(self.time.duration_value)
        )
        if self.time.legacy_duration_s is not None and not _equivalent_time_seconds(
            duration_s,
            self.time.legacy_duration_s,
        ):
            raise ValueError(
                "Conflicting time duration settings: "
                "time.duration and legacy time.duration_s differ after tau_s "
                "normalization."
            )
        resolved_time = TimeParams(
            duration_s=duration_s,
            dt_s=self.time.dt_s,
            dt_star=self.time.integration_dt_star,
            duration_value=self.time.duration_value,
            duration_unit=self.time.duration_unit,
            integration_dt_star=self.time.integration_dt_star,
            schema_source=self.time.schema_source,
            legacy_keys_used=self.time.legacy_keys_used,
            legacy_duration_s=self.time.legacy_duration_s,
            legacy_dt_star=self.time.legacy_dt_star,
            scale_policy=self.time.scale_policy,
            integration_method=self.time.integration_method,
            spring_tangent_activation_fraction=self.time.spring_tangent_activation_fraction,
            near_contact_tangent=self.time.near_contact_tangent,
        )
        object.__setattr__(self, "time", resolved_time)
        if self.time.integration_method != "euler" and self.brownian.enabled:
            raise ValueError(
                f"{self.time.integration_method} requires deterministic dynamics (Brownian off)"
            )
        if (
            self.time.spring_tangent_activation_fraction is not None
            and self.potentials.spring.formulation != "fene_fraenkel"
        ):
            raise ValueError(
                "Spring tangent integration requires fene_fraenkel springs"
            )
        if (
            self.time.near_contact_tangent
            and self.potentials.spring_spring_repulsion.near_contact_radius_over_b
            == 0.0
        ):
            raise ValueError(
                "Near-contact tangent integration requires near-contact repulsion"
            )
        if (
            self.time.uses_contact_integration
            and self.potentials.spring_spring_repulsion.force_curve
            != "exponential_cutoff"
        ):
            raise ValueError(
                "Discrete contact requires the exponential_cutoff potential"
            )

    def validate_execution_supported(self) -> None:
        """Reject profiles that are not ready even for evaluation runs."""

        profile = self.model_profile
        if (
            profile is None
            or profile.implementation_status == "supported"
            or self.is_pending_evaluation_candidate()
        ):
            return
        raise ValueError(
            "Simulation execution is unavailable for pending model profile: "
            f"year={profile.year}, variant={profile.variant}, "
            f"resolution={profile.resolution}. Complete the geometry and dynamics "
            "implementation before running this profile."
        )

    def is_pending_evaluation_candidate(self) -> bool:
        """Return whether a pending profile is explicitly scoped for evaluation."""

        profile = self.model_profile
        if profile is None or profile.implementation_status != "pending":
            return False
        return (profile.year, profile.variant, profile.resolution) in {
            (2015, "project", "refined"),
            (2015, "paper", "refined"),
            (2010, "hex_project", "hybrid"),
        }

    def model_profile_manifest(self) -> dict[str, Any] | None:
        """Return JSON-serializable profile provenance when it is available."""

        return asdict(self.model_profile) if self.model_profile is not None else None

    def paper_reference_manifest(self) -> dict[str, Any] | None:
        """Return item-level 2015 paper, inference, and assumption provenance."""

        profile = self.model_profile
        if profile is None or profile.year != 2015:
            return None
        motor_source = (
            "paper_inspired_approximation"
            if profile.variant == "paper"
            else "project_comparison_model"
        )
        return {
            "reference": "Kong et al. (2015), DOI 10.1039/C4SM02437K",
            "parameters": {
                "scale.bead_radius_a_over_b": {
                    "value": float(self.scale.bead_radius_a_over_b),
                    "source": "paper_table_1",
                },
                "body.width_over_b": {
                    "value": float(2.0 * self.body.prism.radius_over_b),
                    "source": "paper_default",
                    "comparison_override": 0.7,
                },
                "body.prism.n_prism": {
                    "value": int(self.body.prism.n_prism),
                    "source": "figure_and_bead_count_inference",
                },
                "flagella.bond_L_over_b": {
                    "value": float(self.flagella.bond_L_over_b),
                    "source": "paper_table_1",
                },
                "potentials.spring.H_over_T_over_b": {
                    "value": float(self.potentials.spring.H_over_T_over_b),
                    "source": "paper_table_1",
                },
                "potentials.bend.kb_over_T": {
                    "value": float(self.potentials.bend.kb_over_T),
                    "source": "paper_table_1",
                },
                "potentials.torsion.kt_over_T": {
                    "value": float(self.potentials.torsion.kt_over_T),
                    "source": "paper_table_1",
                },
                "potentials.bend.theta0_deg": {
                    "value": dict(self.potentials.bend.theta0_deg),
                    "source": "paper_table_1",
                },
                "potentials.torsion.phi0_deg": {
                    "value": dict(self.potentials.torsion.phi0_deg),
                    "source": "paper_table_1",
                },
                "motor.torque_Nm": {
                    "value": float(self.motor.torque_Nm),
                    "source": "paper_reference_torque",
                },
                "motor.force_distribution": {
                    "value": str(self.motor.force_distribution),
                    "source": motor_source,
                },
                "time.integration.dt_star": {
                    "value": float(self.dt_star),
                    "source": "paper_integration_step",
                },
                "brownian.enabled": {
                    "value": bool(self.brownian.enabled),
                    "source": "paper_condition",
                },
                "hook.length_over_b": {
                    "value": float(self.hook.length_over_b),
                    "source": "implementation_assumption",
                    "implementation_status": "implemented",
                },
                "body.diagonal_brace": {
                    "value": bool(self.body.prism.diagonal_braces_enabled),
                    "source": "paper_condition",
                    "implementation_status": "implemented",
                },
            },
        }

    def implementation_manifest(
        self,
        *,
        reaction_support_bead_counts: list[int] | tuple[int, ...] | None = None,
        reaction_fallback_used: bool | None = None,
    ) -> dict[str, Any]:
        """Return implementation state and motor-dynamics provenance."""

        profile_pending = bool(
            self.model_profile is not None
            and self.model_profile.implementation_status == "pending"
        )
        evaluation_ready = profile_pending and self.is_pending_evaluation_candidate()
        force_distribution = str(self.motor.force_distribution)
        dynamics: dict[str, Any] = {
            "implementation_status": "implemented",
            "force_distribution": force_distribution,
            "provenance": (
                "paper_inspired_approximation"
                if force_distribution == "hook_coupled_body_reaction"
                else "project_implementation"
            ),
        }
        if self.motor.attach_frame_reaction != "legacy":
            dynamics["attach_frame_reaction"] = self.motor.attach_frame_reaction
        if self.motor.segment_torque_correction != "none":
            dynamics["segment_torque_correction"] = self.motor.segment_torque_correction
        if self.motor.segment_torque_distribution != "fixed_weights":
            dynamics["segment_torque_distribution"] = (
                self.motor.segment_torque_distribution
            )
        if self.motor.segment_torque_lever_guard_m:
            dynamics["segment_torque_lever_guard_m"] = (
                self.motor.segment_torque_lever_guard_m
            )
        if self.motor.segment_force_placement != "distributed":
            dynamics["segment_force_placement"] = self.motor.segment_force_placement
        if self.motor.segment_force_placement_after is not None:
            dynamics["segment_force_placement_after"] = (
                self.motor.segment_force_placement_after
            )
            dynamics["segment_force_placement_switch_s"] = (
                self.motor.segment_force_placement_switch_s
            )
        if self.motor.segment_force_placement_schedule:
            dynamics["segment_force_placement_schedule"] = [
                asdict(change) for change in self.motor.segment_force_placement_schedule
            ]
        if self.motor.root_three_distributed_fraction:
            dynamics["root_three_distributed_fraction"] = (
                self.motor.root_three_distributed_fraction
            )
        if self.motor.root_three_proximal_five_fraction:
            dynamics["root_three_proximal_five_fraction"] = (
                self.motor.root_three_proximal_five_fraction
            )
        if self.potentials.spring_spring_repulsion.force_curve != "exponential_cutoff":
            dynamics["repulsion_force_curve"] = (
                self.potentials.spring_spring_repulsion.force_curve
            )
        repulsion = self.potentials.spring_spring_repulsion
        if repulsion.near_contact_radius_over_b:
            dynamics["inter_flagellum_near_contact"] = {
                "radius_m": repulsion.near_contact_radius_over_b * self.b_m,
                "scale_over_base_contact_force": repulsion.near_contact_force_scale,
            }
        if self.potentials.torsion.root_response != "positional":
            dynamics["root_torsion_response"] = self.potentials.torsion.root_response
        if self.potentials.torsion.force_method != "finite_difference":
            dynamics["torsion_force_method"] = self.potentials.torsion.force_method
        if force_distribution == "hook_coupled_body_reaction":
            dynamics.update(
                {
                    "motor_axis_model": "hook_basal_tangent",
                    "body_reaction_model": (
                        "local_attach_neighborhood_zero_net_force_torque_couple"
                    ),
                    "body_reaction_fallback_model": (
                        "all_body_beads_zero_net_force_torque_couple"
                    ),
                }
            )
            if reaction_support_bead_counts is not None:
                dynamics["reaction_support_bead_counts"] = sorted(
                    {int(value) for value in reaction_support_bead_counts}
                )
            if reaction_fallback_used is not None:
                dynamics["reaction_fallback_used"] = bool(reaction_fallback_used)
        elif (
            force_distribution
            in {
                "root_torque_segment_couples",
                "effective_vector_torque",
                "relative_phase_work",
            }
            and self.motor.body_reaction_full_vector
        ):
            dynamics["body_reaction_model"] = (
                "local_attach_one_ring_zero_net_force_full_vector_torque_couple"
                if self.motor.body_reaction_support == "attach_one_ring"
                else "all_body_beads_zero_net_force_full_vector_torque_couple"
            )
            dynamics["body_reaction_support"] = self.motor.body_reaction_support
            if self.motor.body_reaction_support == "attach_one_ring":
                dynamics["body_reaction_fallback_model"] = "none"
                if reaction_support_bead_counts is not None:
                    dynamics["reaction_support_bead_counts"] = sorted(
                        {int(value) for value in reaction_support_bead_counts}
                    )
                if reaction_fallback_used is not None:
                    dynamics["reaction_fallback_used"] = bool(reaction_fallback_used)

        if force_distribution == "effective_vector_torque":
            dynamics.update(
                {
                    "motor_axis_model": "whole_filament_svd",
                    "drive_contract_version": 1,
                    "drive_construction": "pure_vector_minimum_norm_from_zero",
                    "torque_transmission": "effective_output_torque_not_material_twist",
                    "diffusive_activity_used": False,
                }
            )
        if force_distribution == "relative_phase_work":
            dynamics.update(
                {
                    "motor_axis_model": "oriented_pca_with_labelled_material_frames",
                    "drive_construction": "analytic_gradient_of_relative_swing_twist_phase",
                    "torque_transmission": "effective_joint_not_material_twist",
                    "specified_torque": "output_axis_projection; full_vector_and_work_vary",
                    "drive_contract_version": 2,
                    "not_applicable_diagnostics": ["motor_drive_axial_error_ratio_max"],
                    "phase_numerical_condition_guard": 1e-8,
                    "max_resolved_phase_increment_rad": 0.25,
                    "phase_work": "sum T*dchi at internal steps; not labelled-chain spin",
                    "diffusive_activity_used": False,
                }
            )
        if self.potentials.bend.root_response != "cosine":
            dynamics["root_bend_response"] = self.potentials.bend.root_response
            dynamics["root_bend_tangent_reference"] = (
                "kb*sin(normal_rest_angle)^2; fixed root natural angles"
            )
        if self.potentials.bend.near_straight_bend_gain > 0.0:
            dynamics["near_straight_bend_gain"] = (
                self.potentials.bend.near_straight_bend_gain
            )
        if self.potentials.bend.root_stiffness_scale != 1.0:
            dynamics["root_bend_stiffness_scale"] = (
                self.potentials.bend.root_stiffness_scale
            )
        if self.potentials.bend.root_triplet_stiffness_scales is not None:
            dynamics["root_bend_triplet_stiffness_scales"] = list(
                self.potentials.bend.root_triplet_stiffness_scales
            )
        if self.potentials.bend.root_triplet_stiffness_scales_after is not None:
            dynamics["root_bend_triplet_stiffness_scales_after"] = list(
                self.potentials.bend.root_triplet_stiffness_scales_after
            )
            dynamics["root_bend_triplet_stiffness_switch_s"] = (
                self.potentials.bend.root_triplet_stiffness_switch_s
            )
        if self.potentials.bend.flag_triplet_stiffness_scales is not None:
            dynamics["flag_bend_triplet_stiffness_scales"] = list(
                self.potentials.bend.flag_triplet_stiffness_scales
            )
        if self.potentials.bend.stiffness_schedule:
            dynamics["bend_stiffness_schedule"] = [
                asdict(change) for change in self.potentials.bend.stiffness_schedule
            ]
        manifest = {
            "dynamics": dynamics,
            "geometry": {"implementation_status": "implemented"},
            "simulation": {
                "implementation_status": (
                    "evaluation_ready"
                    if evaluation_ready
                    else "blocked"
                    if profile_pending
                    else "executable"
                ),
                "blocked_by": (
                    [244]
                    if evaluation_ready
                    and self.model_profile is not None
                    and (
                        self.model_profile.year,
                        self.model_profile.variant,
                        self.model_profile.resolution,
                    )
                    == (2010, "hex_project", "hybrid")
                    else [168]
                    if evaluation_ready
                    else []
                ),
            },
        }
        paper_reference = self.paper_reference_manifest()
        if paper_reference is not None:
            manifest["paper_reference"] = paper_reference
        return manifest

    @property
    def b_m(self) -> float:
        return max(self.scale.b_um, 1e-9) * 1e-6

    @property
    def viscosity_Pa_s(self) -> float:
        return max(self.fluid.viscosity_Pa_s, 1e-12)

    @property
    def input_torque_Nm(self) -> float:
        return float(self.motor.torque_Nm)

    @property
    def use_eta_b3_torque(self) -> bool:
        return (
            self.model_profile is None or _is_2010_paper_profile(self.model_profile)
        ) and math.isclose(self.input_torque_Nm, -1.0, rel_tol=0.0, abs_tol=1e-12)

    @property
    def is_motor_off_torque(self) -> bool:
        return (not bool(self.motor.enabled)) or math.isclose(
            self.input_torque_Nm, 0.0, rel_tol=0.0, abs_tol=1e-30
        )

    @property
    def torque_eta_b3_Nm(self) -> float:
        return self.viscosity_Pa_s * (self.b_m**3)

    @property
    def torque_scale_Nm(self) -> float:
        """τ計算に使うスケールトルク絶対値。"""
        return abs(self.reference_torque_Nm)

    @property
    def torque_for_forces_Nm(self) -> float:
        """力学パラメータ（剛性/反発）のスケーリングに使うトルク絶対値。"""
        if float(self.motor.torque_for_forces_override_Nm) > 0.0:
            return float(self.motor.torque_for_forces_override_Nm)
        return abs(self.reference_torque_Nm)

    @property
    def motor_enabled(self) -> bool:
        return not self.is_motor_off_torque

    @property
    def time_scale_policy(self) -> str:
        return _time_scale_policy(self.model_profile, self.time.scale_policy)

    @property
    def reference_torque_Nm(self) -> float:
        if self.use_eta_b3_torque:
            return self.torque_eta_b3_Nm
        if self.is_motor_off_torque:
            return self.torque_eta_b3_Nm
        if self.motor.reference_torque_Nm is not None:
            return float(self.motor.reference_torque_Nm)
        if self.time_scale_policy == TIME_SCALE_POLICY_REFERENCE_TORQUE:
            return abs(self.input_torque_Nm)
        return abs(self.input_torque_Nm)

    @property
    def motor_torque_Nm(self) -> float:
        """モータ力計算で使う符号付きトルク。"""
        if self.is_motor_off_torque:
            return 0.0
        if self.use_eta_b3_torque:
            return self.torque_eta_b3_Nm
        return self.input_torque_Nm

    @property
    def torque_Nm(self) -> float:
        """後方互換: モータ力計算で使う符号付きトルク。"""
        return self.motor_torque_Nm

    @property
    def bead_radius_m(self) -> float:
        return self.scale.bead_radius_a_over_b * self.b_m

    @property
    def tau_s(self) -> float:
        """内部計算で使う時間スケールτ[s]。"""
        return self._compute_tau_s()

    def _compute_tau_s(self) -> float:
        if self.time_scale_policy == TIME_SCALE_POLICY_LEGACY_FIXED_TAU:
            return 1.0
        reference = abs(float(self.reference_torque_Nm))
        return self.viscosity_Pa_s * (self.b_m**3) / max(reference, 1e-300)

    @property
    def output_dt_s(self) -> float:
        """設定上の出力間隔[s]。"""
        return max(self.time.dt_s, 0.0)

    @property
    def dt_s(self) -> float:
        """内部計算ステップ幅Δt[s]。"""
        dt_star = self.time.dt_star
        if dt_star is None:
            return DT_STAR_TARGET
        return max(float(dt_star), 0.0) * self.tau_s

    @property
    def dt_star(self) -> float:
        return self.dt_s / max(self.tau_s, 1e-30)

    @property
    def duration_star(self) -> float:
        return max(self.time.duration_s, 0.0) / max(self.tau_s, 1e-30)

    @property
    def total_steps(self) -> int:
        return max(0, int(math.ceil(self.duration_star / max(self.dt_star, 1e-30))))

    def validate_time_scaling(
        self,
    ) -> None:
        """内部計算刻みが有効な値かを検証する。"""

        if (
            not math.isfinite(self.reference_torque_Nm)
            or abs(self.reference_torque_Nm) <= 0.0
        ):
            raise ValueError("motor.reference_torque_Nm must be finite and non-zero.")
        if (
            not self.is_motor_off_torque
            and not self.use_eta_b3_torque
            and not self.motor.allow_reference_torque_mismatch
            and not math.isclose(
                abs(self.input_torque_Nm),
                abs(self.reference_torque_Nm),
                rel_tol=1.0e-12,
                abs_tol=1.0e-30,
            )
        ):
            raise ValueError(
                "motor.torque_Nm and motor.reference_torque_Nm must match for "
                "a standard configuration; set "
                "motor.allow_reference_torque_mismatch=true only for an "
                "explicit comparison experiment."
            )
        if (
            float(self.motor.torque_for_forces_override_Nm) > 0.0
            and not self.motor.allow_reference_torque_mismatch
        ):
            raise ValueError(
                "motor.torque_for_forces_override_Nm requires "
                "motor.allow_reference_torque_mismatch=true."
            )
        if (
            math.isclose(self.input_torque_Nm, -1.0, rel_tol=0.0, abs_tol=1.0e-12)
            and not self.use_eta_b3_torque
        ):
            raise ValueError(
                "motor.torque_Nm=-1 is a deprecated 2010 paper profile sentinel "
                "and cannot be used for this profile."
            )
        if not math.isfinite(self.dt_star) or self.dt_star <= 0.0:
            raise ValueError(
                "内部時間刻みが不正です。"
                f" dt_s={self.dt_s:.12e}, tau_s={self.tau_s:.12e},"
                f" dt_star={self.dt_star:.12e}"
            )
        if not math.isfinite(self.time.duration_s) or self.time.duration_s < 0.0:
            raise ValueError("time.duration must resolve to a non-negative duration.")

    @property
    def final_state_t_s(self) -> float:
        return self.total_steps * self.dt_star * self.tau_s

    @property
    def final_step_summary_t_s(self) -> float:
        """Return the post-step time recorded by debug step summaries."""

        return self.final_state_t_s

    def time_manifest(self) -> dict[str, Any]:
        return {
            "duration_value": float(self.time.duration_value),
            "duration_unit": str(self.time.duration_unit),
            "duration_tau": float(self.duration_star),
            "duration_s": float(self.time.duration_s),
            "dt_star": float(self.dt_star),
            "tau_s": float(self.tau_s),
            "dt_internal_s": float(self.dt_s),
            **(
                {"integration_method": self.time.integration_method}
                if self.time.integration_method != "euler"
                else {}
            ),
            **(
                {
                    "spring_tangent_activation_fraction": self.time.spring_tangent_activation_fraction
                }
                if self.time.spring_tangent_activation_fraction is not None
                else {}
            ),
            **(
                {"near_contact_tangent": True} if self.time.near_contact_tangent else {}
            ),
            "total_steps": int(self.total_steps),
            "final_state_t_s": float(self.final_state_t_s),
            "final_step_summary_t_s": float(self.final_step_summary_t_s),
            "time_scale_policy": str(self.time_scale_policy),
            "reference_torque_Nm": float(self.reference_torque_Nm),
            "motor_enabled": bool(self.motor_enabled),
            "motor_torque_Nm": float(self.motor_torque_Nm),
            "torque_for_forces_Nm": float(self.torque_for_forces_Nm),
            "torque_for_forces_source": (
                "motor.torque_for_forces_override_Nm"
                if float(self.motor.torque_for_forces_override_Nm) > 0.0
                else "motor.reference_torque_Nm"
            ),
            "material_coefficients": self.material_coefficients_manifest(),
            "paper_notation": {
                "t": {
                    "requested_s": float(self.time.duration_s),
                    "final_state_s": float(self.final_state_t_s),
                },
                "tau": {"s": float(self.tau_s)},
                "delta_t": {"s": float(self.dt_s)},
                "t_over_tau": {
                    "requested": float(self.duration_star),
                },
                "delta_t_over_tau": {"value": float(self.dt_star)},
            },
            "time_schema_source": str(self.time.schema_source),
            "legacy_time_keys_used": list(self.time.legacy_keys_used),
        }

    def material_coefficients_manifest(self) -> dict[str, float]:
        """Return dimensional coefficients derived from the force-scale torque.

        These are the unmultiplied coefficients used by ``DynamicsEngine``;
        profile-specific stiffness and motor-local multipliers remain separate.
        Keeping them in the manifest makes fixed- and tracking-reference runs
        distinguishable without inspecting implementation code.
        """

        torque = float(self.torque_for_forces_Nm)
        return {
            "spring_H_N_per_m": float(
                self.potentials.spring.H_over_T_over_b * torque / self.b_m
            ),
            "bend_k_Nm": float(self.potentials.bend.kb_over_T * torque),
            "torsion_k_Nm": float(self.potentials.torsion.kt_over_T * torque),
            "hook_bend_k_Nm": float(self.hook.kb_over_T * torque),
            "repulsion_A_Nm": float(
                self.potentials.spring_spring_repulsion.A_ss_over_T * torque
            ),
        }

    def motor_local_scale_deviations(self) -> dict[str, float]:
        """Return motor local scales that differ from the paper-aligned default."""

        values = {key: getattr(self.motor, key) for key in MOTOR_LOCAL_SCALE_KEYS}
        return {
            key: float(value)
            for key, value in values.items()
            if not _isclose(float(value), MOTOR_LOCAL_SCALE_DEFAULT)
        }

    def compute_body_n_layers(
        self,
        rel_tol: float = 1e-12,
        abs_tol: float = 1e-12,
    ) -> int:
        """`length_total_um` と `dz_over_b` から n_layers を算出する。"""

        dz_over_b = float(self.body.prism.dz_over_b)
        if dz_over_b <= 0.0:
            raise ValueError("body.prism.dz_over_b は正である必要がある。")

        l_over_b = float(self.body.length_total_um) / max(self.scale.b_um, 1e-12)
        if l_over_b <= 0.0:
            raise ValueError("body.length_total_um は正である必要がある。")

        ratio = l_over_b / dz_over_b
        n_intervals = int(round(ratio))
        if n_intervals < 1 or not math.isclose(
            ratio, float(n_intervals), rel_tol=rel_tol, abs_tol=abs_tol
        ):
            raise ValueError(
                "body.length_total_um / scale.b_um は body.prism.dz_over_b の整数倍である必要がある。"
                f" L_over_b={l_over_b:.12e}, dz_over_b={dz_over_b:.12e}, ratio={ratio:.12e}"
            )

        return n_intervals + 1

    def paper_reference_checks(self) -> list[tuple[str, bool, str, str]]:
        """論文条件との一致チェックを返す。"""

        checks: list[tuple[str, bool, str, str]] = []

        def add(name: str, actual: Any, expected: Any) -> None:
            if isinstance(actual, (int, float)) and isinstance(expected, (int, float)):
                ok = _isclose(float(actual), float(expected))
            elif isinstance(actual, dict) and isinstance(expected, dict):
                ok = set(actual.keys()) == set(expected.keys()) and all(
                    _isclose(float(actual[k]), float(expected[k])) for k in expected
                )
            else:
                ok = actual == expected
            checks.append((name, ok, repr(actual), repr(expected)))

        is_2015 = bool(
            self.model_profile is not None and self.model_profile.year == 2015
        )
        is_2015_paper = bool(
            is_2015
            and self.model_profile is not None
            and self.model_profile.variant == "paper"
        )
        is_2010_paper = bool(
            self.model_profile is not None
            and self.model_profile.year == 2010
            and self.model_profile.variant == "paper"
        )
        add("flagella.n_flagella", self.flagella.n_flagella, 3)
        add(
            "scale.bead_radius_a_over_b",
            self.scale.bead_radius_a_over_b,
            0.06 if is_2015 else 0.1,
        )
        add(
            "potentials.spring.formulation",
            self.potentials.spring.formulation,
            "fene_fraenkel",
        )
        add(
            "potentials.spring.H_over_T_over_b",
            self.potentials.spring.H_over_T_over_b,
            1000.0 if is_2015 else 10.0,
        )
        add("potentials.spring.s", self.potentials.spring.s, 0.1)
        add(
            "potentials.bend.kb_over_T",
            self.potentials.bend.kb_over_T,
            30.0 if is_2015 else 20.0,
        )
        add(
            "potentials.torsion.kt_over_T",
            self.potentials.torsion.kt_over_T,
            5.0 if is_2015 else 10.0,
        )
        expected_bend = (
            {"normal": 161.0, "semicoiled": 138.0, "curly1": 142.0}
            if is_2015
            else {"normal": 142.0, "semicoiled": 90.0, "curly1": 105.0}
        )
        add(
            "potentials.bend.theta0_deg",
            self.potentials.bend.theta0_deg or expected_bend,
            expected_bend,
        )
        add(
            "potentials.bend.root_response",
            self.potentials.bend.root_response,
            "cosine",
        )
        add(
            "potentials.bend.near_straight_bend_gain",
            self.potentials.bend.near_straight_bend_gain,
            0.0,
        )
        add(
            "potentials.bend.root_stiffness_scale",
            self.potentials.bend.root_stiffness_scale,
            1.0,
        )
        add(
            "potentials.bend.root_triplet_stiffness_scales",
            self.potentials.bend.root_triplet_stiffness_scales,
            None,
        )
        add(
            "potentials.bend.root_triplet_stiffness_scales_after",
            self.potentials.bend.root_triplet_stiffness_scales_after,
            None,
        )
        add(
            "potentials.bend.root_triplet_stiffness_switch_s",
            self.potentials.bend.root_triplet_stiffness_switch_s,
            None,
        )
        add(
            "potentials.bend.flag_triplet_stiffness_scales",
            self.potentials.bend.flag_triplet_stiffness_scales,
            None,
        )
        add(
            "potentials.bend.stiffness_schedule",
            self.potentials.bend.stiffness_schedule,
            (),
        )
        add(
            "potentials.torsion.root_response",
            self.potentials.torsion.root_response,
            "positional",
        )
        expected_torsion = (
            {"normal": -30.0, "semicoiled": 32.5, "curly1": 60.0}
            if is_2015
            else {"normal": -60.0, "semicoiled": 65.0, "curly1": 120.0}
        )
        add(
            "potentials.torsion.phi0_deg",
            self.potentials.torsion.phi0_deg or expected_torsion,
            expected_torsion,
        )
        if is_2015:
            add("body.prism.n_prism", self.body.prism.n_prism, 6)
            add(
                "body.prism.diagonal_braces_enabled",
                self.body.prism.diagonal_braces_enabled,
                False,
            )
            add(
                "flagella.placement_mode",
                self.flagella.placement_mode,
                "seeded_center_layer",
            )
            add("flagella.bond_L_over_b", self.flagella.bond_L_over_b, 0.29)
            add("hook.length_over_b", self.hook.length_over_b, 0.25)
            add("motor.enabled", self.motor.enabled, True)
            add("motor.torque_Nm", self.motor.torque_Nm, 1.2e-18)
            add("motor.reference_torque_Nm", self.reference_torque_Nm, 1.2e-18)
            add(
                "motor.force_distribution",
                self.motor.force_distribution,
                (
                    "hook_coupled_body_reaction"
                    if is_2015_paper
                    else "root_torque_segment_couples"
                ),
            )
            add("time.integration.dt_star", self.dt_star, 1.0e-5)
            add("brownian.enabled", self.brownian.enabled, False)
        if is_2010_paper:
            add("motor.enabled", self.motor.enabled, True)
            add("motor.torque_Nm", self.motor.torque_Nm, 1.2e-18)
            add("motor.reference_torque_Nm", self.reference_torque_Nm, 1.2e-18)
            add("time.integration.dt_star", self.dt_star, 1.0e-3)
        add("run_tumble.run_tau", self.run_tumble.run_tau, 1200.0)
        add("run_tumble.tumble_tau", self.run_tumble.tumble_tau, 800.0)
        add("run_tumble.semicoiled_tau", self.run_tumble.semicoiled_tau, 400.0)
        add("run_tumble.curly1_tau", self.run_tumble.curly1_tau, 400.0)

        return checks

    @staticmethod
    def from_dict(raw: dict[str, Any]) -> "SimulationConfig":
        """辞書（YAML読込後）から設定を構築する。"""

        model_profile_raw = raw.get("model_profile")
        model_profile = None
        if model_profile_raw is not None:
            if not isinstance(model_profile_raw, dict):
                raise ValueError("model_profile must be a mapping")
            required = (
                "year",
                "variant",
                "resolution",
                "implementation_status",
                "body_beads",
                "flagellum_beads_per_filament",
                "nominal_flagella_count",
                "nominal_total_beads",
            )
            missing = [key for key in required if key not in model_profile_raw]
            if missing:
                raise ValueError(
                    "model_profile is missing required keys: " + ", ".join(missing)
                )
            model_profile = ModelProfileParams(
                year=model_profile_raw["year"],
                variant=str(model_profile_raw["variant"]),
                resolution=str(model_profile_raw["resolution"]),
                implementation_status=str(model_profile_raw["implementation_status"]),
                body_beads=model_profile_raw["body_beads"],
                flagellum_beads_per_filament=model_profile_raw[
                    "flagellum_beads_per_filament"
                ],
                nominal_flagella_count=model_profile_raw["nominal_flagella_count"],
                nominal_total_beads=model_profile_raw["nominal_total_beads"],
            )

        brown_raw = raw.get("brownian", {}) or {}
        brownian = BrownianParams(
            enabled=bool(_get(brown_raw, "enabled", False)),
            temperature_K=float(_get(brown_raw, "temperature_K", 298.0)),
            method=str(_get(brown_raw, "method", "cholesky")),
            jitter=float(_get(brown_raw, "jitter", 1e-20)),
        )

        scale_raw = raw.get("scale", {}) or {}
        b_um = float(_get(scale_raw, "b_um", 1.0))
        bead_radius_a_over_b = scale_raw.get("bead_radius_a_over_b")
        if bead_radius_a_over_b is None:
            bead_radius_um = scale_raw.get("bead_radius_a_um")
            if bead_radius_um is not None:
                bead_radius_a_over_b = float(bead_radius_um) / max(b_um, 1e-12)
            else:
                bead_radius_a_over_b = 0.1
        scale = ScaleParams(
            b_um=b_um,
            bead_radius_a_over_b=float(bead_radius_a_over_b),
        )

        body_raw = raw.get("body", {}) or {}
        prism_raw = body_raw.get("prism", {}) or {}
        diameter_um = body_raw.get("diameter_um", None)
        radius_over_b = prism_raw.get("radius_over_b", None)
        if radius_over_b is None and diameter_um is not None:
            radius_over_b = (float(diameter_um) * 0.5) / max(scale.b_um, 1e-12)

        n_prism = int(_get(prism_raw, "n_prism", 3))
        if n_prism < 3:
            raise ValueError("body.prism.n_prism must be at least 3")
        prism = BodyPrismParams(
            n_prism=n_prism,
            dz_over_b=float(_get(prism_raw, "dz_over_b", 0.5)),
            radius_over_b=float(radius_over_b if radius_over_b is not None else 0.5),
            axis=str(_get(prism_raw, "axis", "x")),
            diagonal_braces_enabled=bool(
                _get(prism_raw, "diagonal_braces_enabled", True)
            ),
        )

        body = BodyParams(
            prism=prism,
            length_total_um=float(_get(body_raw, "length_total_um", 2.0 * scale.b_um)),
        )

        flag_raw = raw.get("flagella", {}) or {}
        flag_dis_raw = flag_raw.get("discretization", {}) or {}
        ds_over_b = flag_dis_raw.get("ds_over_b")
        if ds_over_b is None:
            ds_um = flag_dis_raw.get(
                "ds_um", raw.get("discretization", {}).get("ds_um")
            )
            if ds_um is not None:
                ds_over_b = float(ds_um) / max(scale.b_um, 1e-12)
            else:
                ds_over_b = 0.58

        bond_L_over_b = flag_raw.get("bond_L_over_b")
        if bond_L_over_b is None:
            bond_um = flag_raw.get("bond_L_um")
            if bond_um is not None:
                bond_L_over_b = float(bond_um) / max(scale.b_um, 1e-12)
            else:
                bond_L_over_b = float(ds_over_b)

        length_over_b = flag_raw.get("length_over_b")
        if length_over_b is None:
            length_um = flag_raw.get("length_um")
            if length_um is not None:
                length_over_b = float(length_um) / max(scale.b_um, 1e-12)
            else:
                length_over_b = 5.8

        n_beads_per_flagellum = flag_raw.get("n_beads_per_flagellum")
        if n_beads_per_flagellum is None:
            n_beads_per_flagellum = max(
                2,
                int(math.floor(float(length_over_b) / max(float(bond_L_over_b), 1e-12)))
                + 1,
            )

        helix_raw = flag_raw.get("helix_init", {}) or {}
        radius_over_b_h = helix_raw.get("radius_over_b")
        if radius_over_b_h is None:
            old_r_um = flag_raw.get("radius_um")
            radius_over_b_h = (
                float(old_r_um) / max(scale.b_um, 1e-12)
                if old_r_um is not None
                else 0.25
            )
        pitch_over_b_h = helix_raw.get("pitch_over_b")
        if pitch_over_b_h is None:
            old_pitch_um = flag_raw.get("pitch_um")
            pitch_over_b_h = (
                float(old_pitch_um) / max(scale.b_um, 1e-12)
                if old_pitch_um is not None
                else 2.5
            )

        flagella = FlagellumParams(
            n_flagella=int(_get(flag_raw, "n_flagella", 3)),
            placement_mode=str(_get(flag_raw, "placement_mode", "seeded_surface")),
            attachment_slots=(
                tuple(int(slot) for slot in flag_raw["attachment_slots"])
                if flag_raw.get("attachment_slots") is not None
                else None
            ),
            initial_phase_mode=str(_get(flag_raw, "initial_phase_mode", "seeded")),
            init_mode=str(_get(flag_raw, "init_mode", "legacy_radius_pitch")),
            stub_mode=str(_get(flag_raw, "stub_mode", "full_flagella")),
            discretization=FlagellaDiscretizationParams(ds_over_b=float(ds_over_b)),
            n_beads_per_flagellum=max(2, int(n_beads_per_flagellum)),
            bond_L_over_b=float(bond_L_over_b),
            length_over_b=float(length_over_b),
            helix_init=FlagellaHelixInitParams(
                radius_over_b=float(radius_over_b_h),
                pitch_over_b=float(pitch_over_b_h),
            ),
            initial_helix_axis_from_rear_deg=(
                float(flag_raw["initial_helix_axis_from_rear_deg"])
                if flag_raw.get("initial_helix_axis_from_rear_deg") not in (None, "")
                else None
            ),
            initial_hook_force_neutral=bool(
                _get(flag_raw, "initial_hook_force_neutral", False)
            ),
            initial_hook_body_axis_perpendicular=bool(
                _get(flag_raw, "initial_hook_body_axis_perpendicular", False)
            ),
            initial_bundle_mode=str(_get(flag_raw, "initial_bundle_mode", "none")),
            initial_bundle_state_path=(
                str(flag_raw["initial_bundle_state_path"])
                if flag_raw.get("initial_bundle_state_path") not in (None, "")
                else None
            ),
            initial_bundle_state_sha256=(
                str(flag_raw["initial_bundle_state_sha256"])
                if flag_raw.get("initial_bundle_state_sha256") not in (None, "")
                else None
            ),
            initial_phase_offsets_deg=(
                tuple(float(value) for value in flag_raw["initial_phase_offsets_deg"])
                if flag_raw.get("initial_phase_offsets_deg") is not None
                else None
            ),
            initial_root_tangent_angle_deg=float(
                _get(flag_raw, "initial_root_tangent_angle_deg", 0.0)
            ),
        )
        root_angle = flagella.initial_root_tangent_angle_deg
        if root_angle != 0.0 and (
            not math.isfinite(root_angle)
            or not -90.0 < root_angle < 90.0
            or flagella.initial_bundle_mode != "compact_rear"
        ):
            raise ValueError(
                "initial_root_tangent_angle_deg requires compact_rear and a finite "
                "angle strictly between -90 and 90 degrees"
            )

        fluid_raw = raw.get("fluid", {}) or {}
        fluid = FluidParams(
            viscosity_Pa_s=float(_get(fluid_raw, "viscosity_Pa_s", 1e-3))
        )

        motor_raw = raw.get("motor", {}) or {}
        profile_raw = motor_raw.get("torque_distribution_profile")
        if profile_raw in (None, "") and motor_raw.get(
            "torque_segment_weight_profile"
        ) not in (None, ""):
            profile_raw = motor_raw["torque_segment_weight_profile"]
            warnings.warn(
                "motor.torque_segment_weight_profile is deprecated; use "
                "motor.torque_distribution_profile instead.",
                FutureWarning,
                stacklevel=2,
            )
        placement_after_raw = motor_raw.get("segment_force_placement_after")
        switch_s_raw = motor_raw.get("segment_force_placement_switch_s")
        placement_schedule = []
        for time_s, change in _ordered_time_changes(
            motor_raw.get("segment_force_placement_schedule"),
            "motor.segment_force_placement_schedule",
            ("placement",),
        ):
            placement = change.get("placement")
            if (
                not isinstance(placement, str)
                or placement not in ROOT_MOTOR_SUPPORT_COUNTS
            ):
                raise ValueError(
                    "motor.segment_force_placement_schedule requires root placements"
                )
            placement_schedule.append(MotorPlacementChange(time_s, placement))
        motor = MotorParams(
            enabled=bool(_get(motor_raw, "enabled", True)),
            torque_Nm=float(_get(motor_raw, "torque_Nm", 2.5e-20)),
            reference_torque_Nm=(
                float(motor_raw["reference_torque_Nm"])
                if motor_raw.get("reference_torque_Nm") not in (None, "")
                else None
            ),
            allow_reference_torque_mismatch=bool(
                _get(motor_raw, "allow_reference_torque_mismatch", False)
            ),
            force_distribution=normalize_motor_force_distribution(
                _get(
                    motor_raw,
                    "force_distribution",
                    MOTOR_FORCE_DISTRIBUTION_DEFAULT,
                )
            ),
            body_reaction_full_vector=bool(
                _get(motor_raw, "body_reaction_full_vector", False)
            ),
            body_reaction_support=str(
                _get(motor_raw, "body_reaction_support", "all_body")
            ),
            attach_frame_reaction=str(
                _get(motor_raw, "attach_frame_reaction", "legacy")
            ),
            segment_torque_correction=str(
                _get(motor_raw, "segment_torque_correction", "none")
            ),
            segment_torque_distribution=str(
                _get(motor_raw, "segment_torque_distribution", "fixed_weights")
            ),
            segment_torque_lever_guard_m=float(
                _get(motor_raw, "segment_torque_lever_guard_m", 0.0)
            ),
            segment_force_placement=str(
                _get(motor_raw, "segment_force_placement", "distributed")
            ),
            segment_force_placement_after=(
                str(placement_after_raw) if placement_after_raw is not None else None
            ),
            segment_force_placement_switch_s=(
                float(switch_s_raw) if switch_s_raw is not None else None
            ),
            segment_force_placement_schedule=tuple(placement_schedule),
            root_three_distributed_fraction=float(
                _get(motor_raw, "root_three_distributed_fraction", 0.0)
            ),
            root_three_proximal_five_fraction=float(
                _get(motor_raw, "root_three_proximal_five_fraction", 0.0)
            ),
            torque_distribution_profile=normalize_motor_torque_distribution_profile(
                profile_raw
                if profile_raw not in (None, "")
                else MOTOR_TORQUE_DISTRIBUTION_PROFILE_DEFAULT
            ),
            reverse_n_flagella=int(_get(motor_raw, "reverse_n_flagella", 1)),
            enable_switching=bool(_get(motor_raw, "enable_switching", False)),
            torque_ramp_enabled=bool(_get(motor_raw, "torque_ramp_enabled", False)),
            torque_ramp_duration_s=float(
                _get(motor_raw, "torque_ramp_duration_s", 0.0)
            ),
            torque_for_forces_override_Nm=float(
                _get(motor_raw, "torque_for_forces_override_Nm", 0.0)
            ),
            local_hook_scale=float(
                _get(motor_raw, "local_hook_scale", MOTOR_LOCAL_SCALE_DEFAULT)
            ),
            local_spring_scale=float(
                _get(motor_raw, "local_spring_scale", MOTOR_LOCAL_SCALE_DEFAULT)
            ),
            local_attach_first_spring_scale=float(
                _get(
                    motor_raw,
                    "local_attach_first_spring_scale",
                    MOTOR_LOCAL_SCALE_DEFAULT,
                )
            ),
            local_attach_first_body_axis_angle_scale=float(
                _get(
                    motor_raw,
                    "local_attach_first_body_axis_angle_scale",
                    MOTOR_LOCAL_SCALE_DEFAULT,
                )
            ),
            local_first_second_spring_scale=float(
                _get(
                    motor_raw,
                    "local_first_second_spring_scale",
                    MOTOR_LOCAL_SCALE_DEFAULT,
                )
            ),
            local_attach_frame_position_scale=float(
                _get(
                    motor_raw,
                    "local_attach_frame_position_scale",
                    MOTOR_LOCAL_SCALE_DEFAULT,
                )
            ),
            local_attach_frame_tangent_scale=float(
                _get(
                    motor_raw,
                    "local_attach_frame_tangent_scale",
                    MOTOR_LOCAL_SCALE_DEFAULT,
                )
            ),
            local_attach_frame_tangent_mode=normalize_motor_attach_frame_tangent_mode(
                _get(
                    motor_raw,
                    "local_attach_frame_tangent_mode",
                    MOTOR_ATTACH_FRAME_TANGENT_MODE_DEFAULT,
                )
            ),
            local_bend_scale=float(
                _get(motor_raw, "local_bend_scale", MOTOR_LOCAL_SCALE_DEFAULT)
            ),
            local_torsion_scale=float(
                _get(motor_raw, "local_torsion_scale", MOTOR_LOCAL_SCALE_DEFAULT)
            ),
        )
        if motor.attach_frame_reaction not in {"legacy", "energy_gradient"}:
            raise ValueError(
                "motor.attach_frame_reaction must be legacy or energy_gradient"
            )
        if motor.segment_torque_correction not in {"none", "minimum_norm"}:
            raise ValueError(
                "motor.segment_torque_correction must be none or minimum_norm"
            )
        if motor.segment_force_placement not in {
            "distributed",
            *ROOT_MOTOR_SUPPORT_COUNTS,
        }:
            raise ValueError(
                "motor.segment_force_placement must be distributed or one of "
                + ", ".join(ROOT_MOTOR_SUPPORT_COUNTS)
            )
        if not 0.0 <= motor.root_three_distributed_fraction <= 1.0 or (
            motor.root_three_distributed_fraction
            and motor.segment_force_placement != "root_three"
        ):
            raise ValueError(
                "motor.root_three_distributed_fraction must be in [0, 1] "
                "and requires root_three placement when nonzero"
            )
        five_fraction = motor.root_three_proximal_five_fraction
        if not 0.0 <= five_fraction <= 1.0 or (
            five_fraction
            and (
                motor.segment_force_placement != "root_three"
                or motor.root_three_distributed_fraction
            )
        ):
            raise ValueError(
                "motor.root_three_proximal_five_fraction must be in [0, 1] "
                "and requires root_three without distributed blending when nonzero"
            )
        if motor.segment_force_placement != "distributed" and (
            motor.force_distribution != "root_torque_segment_couples"
            or not motor.body_reaction_full_vector
            or motor.segment_torque_correction != "none"
        ):
            raise ValueError(
                f"{motor.segment_force_placement} requires uncorrected segment couples "
                "and full-vector body reaction"
            )
        placement_after = motor.segment_force_placement_after
        switch_s = motor.segment_force_placement_switch_s
        if motor.segment_force_placement_schedule:
            if placement_after is not None or switch_s is not None:
                raise ValueError("Use either motor placement schedule or single switch")
            placements = (
                motor.segment_force_placement,
                *(
                    change.placement
                    for change in motor.segment_force_placement_schedule
                ),
            )
            if (
                placements[0] not in ROOT_MOTOR_SUPPORT_COUNTS
                or any(
                    a == b for a, b in zip(placements[:-1], placements[1:], strict=True)
                )
                or motor.root_three_distributed_fraction
                or five_fraction
            ):
                raise ValueError(
                    "A motor placement schedule requires distinct consecutive root supports without blending"
                )
        if placement_after is not None or switch_s is not None:
            if switch_s is None or not math.isfinite(switch_s) or switch_s <= 0.0:
                raise ValueError(
                    "segment_force_placement_switch_s must be finite and positive"
                )
            if (
                motor.segment_force_placement not in ROOT_MOTOR_SUPPORT_COUNTS
                or placement_after not in ROOT_MOTOR_SUPPORT_COUNTS
                or placement_after == motor.segment_force_placement
                or motor.root_three_distributed_fraction
                or five_fraction
            ):
                raise ValueError(
                    "A motor placement switch requires two distinct root supports without blending"
                )
        if motor.segment_torque_distribution not in {
            "fixed_weights",
            "arm_weighted_minimum_norm",
        }:
            raise ValueError(
                "motor.segment_torque_distribution must be fixed_weights or "
                "arm_weighted_minimum_norm"
            )
        guard_m = motor.segment_torque_lever_guard_m
        if not math.isfinite(guard_m) or guard_m < 0.0:
            raise ValueError(
                "motor.segment_torque_lever_guard_m must be finite and nonnegative"
            )
        if guard_m and (
            motor.force_distribution != "root_torque_segment_couples"
            or motor.segment_torque_distribution != "fixed_weights"
        ):
            raise ValueError(
                "motor.segment_torque_lever_guard_m requires fixed-weight segment couples"
            )
        if motor.segment_torque_distribution != "fixed_weights" and (
            motor.force_distribution != "root_torque_segment_couples"
            or not motor.body_reaction_full_vector
        ):
            raise ValueError(
                "arm_weighted_minimum_norm requires segment couples and "
                "full-vector reaction"
            )
        if (
            motor.segment_torque_distribution != "fixed_weights"
            and motor.segment_torque_correction != "none"
        ):
            raise ValueError(
                "arm_weighted_minimum_norm and segment_torque_correction "
                "must be evaluated separately"
            )
        if (
            motor.attach_frame_reaction == "energy_gradient"
            and motor.local_attach_frame_tangent_mode != "vector"
        ):
            raise ValueError("energy_gradient requires vector tangent mode")
        if motor.segment_torque_correction != "none" and (
            motor.force_distribution != "root_torque_segment_couples"
            or not motor.body_reaction_full_vector
        ):
            raise ValueError(
                "minimum_norm requires segment couples and full-vector reaction"
            )
        if motor.body_reaction_support not in {"all_body", "attach_one_ring"}:
            raise ValueError(
                "motor.body_reaction_support must be all_body or attach_one_ring"
            )
        if motor.body_reaction_support == "attach_one_ring" and (
            motor.force_distribution
            not in {
                "root_torque_segment_couples",
                "effective_vector_torque",
                "relative_phase_work",
            }
            or not motor.body_reaction_full_vector
        ):
            raise ValueError(
                "motor.body_reaction_support=attach_one_ring requires "
                "root_torque_segment_couples and body_reaction_full_vector=true"
            )

        if motor.force_distribution in {
            "effective_vector_torque",
            "relative_phase_work",
        } and (
            not motor.body_reaction_full_vector
            or motor.body_reaction_support != "attach_one_ring"
            or motor.segment_torque_correction != "none"
            or motor.segment_torque_distribution != "fixed_weights"
            or motor.segment_force_placement != "distributed"
        ):
            raise ValueError(
                f"{motor.force_distribution} requires pure-vector local reaction without segment modifiers"
            )
        if flagella.initial_bundle_mode == "axis_transition_rear" and (
            motor.enable_switching
            or flagella.n_beads_per_flagellum < 7
            or flagella.initial_root_tangent_angle_deg != 0.0
            or flagella.initial_hook_body_axis_perpendicular
            or flagella.initial_hook_force_neutral
            or flagella.initial_helix_axis_from_rear_deg != 0.0
        ):
            raise ValueError(
                "axis_transition_rear requires full chains, switching/preprocessing/relocation disabled"
            )

        thermal = K_B * max(brownian.temperature_K, 1e-9)
        b_m = max(scale.b_um, 1e-9) * 1e-6

        spring_raw = (raw.get("potentials", {}) or {}).get("spring", {}) or {}
        spring_formulation = normalize_spring_formulation(
            _get(spring_raw, "formulation", SPRING_FORMULATION_DEFAULT)
        )
        h_over = spring_raw.get("H_over_T_over_b")
        if h_over is None and "H" in spring_raw:
            h_over = float(spring_raw["H"]) * b_m / max(thermal, 1e-30)
        s_val = spring_raw.get("s")
        if s_val is None and "s_um" in spring_raw:
            s_val = float(spring_raw["s_um"]) / max(scale.b_um, 1e-12)
        h_over_value = float(h_over if h_over is not None else 10.0)
        s_value = float(s_val if s_val is not None else 0.1)
        if not math.isfinite(h_over_value) or h_over_value <= 0.0:
            raise ValueError("potentials.spring.H_over_T_over_b must be positive.")
        if not math.isfinite(s_value) or s_value <= 0.0:
            raise ValueError("potentials.spring.s must be positive.")
        if spring_formulation == "fene_fraenkel" and s_value >= 1.0:
            raise ValueError(
                "potentials.spring.s must be smaller than 1 for fene_fraenkel."
            )
        spring = SpringPotentialParams(
            formulation=spring_formulation,
            H_over_T_over_b=h_over_value,
            s=s_value,
        )

        bend_raw = (raw.get("potentials", {}) or {}).get("bend", {}) or {}
        kb_over = bend_raw.get("kb_over_T")
        if kb_over is None and "kb" in bend_raw:
            kb_over = float(bend_raw["kb"]) / max(thermal, 1e-30)

        def root_triplet_scales(raw_scales, key: str) -> tuple[float, ...] | None:
            if raw_scales is None:
                return None
            if not isinstance(raw_scales, (list, tuple)) or len(raw_scales) != 3:
                raise ValueError(f"potentials.bend.{key} requires three coefficients")
            scales = tuple(float(value) for value in raw_scales)
            if not all(math.isfinite(value) and value > 0 for value in scales):
                raise ValueError(f"potentials.bend.{key} must be finite and positive")
            return scales

        def flag_triplet_scales(raw_scales) -> tuple[float, ...] | None:
            if raw_scales is None:
                return None
            if not isinstance(raw_scales, (list, tuple)) or not raw_scales:
                raise ValueError(
                    "potentials.bend.flag_triplet_stiffness_scales requires a nonempty sequence"
                )
            scales = tuple(float(value) for value in raw_scales)
            if not all(math.isfinite(value) and value > 0 for value in scales):
                raise ValueError(
                    "potentials.bend.flag_triplet_stiffness_scales must be finite and positive"
                )
            return scales

        root_key = "root_triplet_stiffness_scales"
        flag_key = "flag_triplet_stiffness_scales"
        root_triplet_switch_s = bend_raw.get("root_triplet_stiffness_switch_s")
        stiffness_schedule = []
        for time_s, change in _ordered_time_changes(
            bend_raw.get("stiffness_schedule"),
            "potentials.bend.stiffness_schedule",
            (root_key, flag_key),
        ):
            root_scales = root_triplet_scales(change.get(root_key), root_key)
            flag_scales = flag_triplet_scales(change.get(flag_key))
            if root_scales is None and flag_scales is None:
                raise ValueError(
                    "Each bend stiffness change requires root or flag triplet scales"
                )
            stiffness_schedule.append(
                BendStiffnessChange(time_s, root_scales, flag_scales)
            )
        bend = BendPotentialParams(
            kb_over_T=float(kb_over if kb_over is not None else 20.0),
            theta0_deg=_state_angles(
                bend_raw.get("theta0_deg"),
                {"normal": 142.0, "semicoiled": 90.0, "curly1": 105.0},
            ),
            root_response=str(bend_raw.get("root_response", "cosine")),
            root_stiffness_scale=float(bend_raw.get("root_stiffness_scale", 1.0)),
            root_triplet_stiffness_scales=root_triplet_scales(
                bend_raw.get(root_key), root_key
            ),
            root_triplet_stiffness_scales_after=root_triplet_scales(
                bend_raw.get("root_triplet_stiffness_scales_after"),
                "root_triplet_stiffness_scales_after",
            ),
            root_triplet_stiffness_switch_s=(
                float(root_triplet_switch_s)
                if root_triplet_switch_s is not None
                else None
            ),
            flag_triplet_stiffness_scales=flag_triplet_scales(bend_raw.get(flag_key)),
            stiffness_schedule=tuple(stiffness_schedule),
            near_straight_bend_gain=float(bend_raw.get("near_straight_bend_gain", 0.0)),
        )
        if bend.root_response not in {"cosine", "normalized_tangent"}:
            raise ValueError(
                "potentials.bend.root_response must be cosine or normalized_tangent"
            )
        if (
            bend.root_response == "normalized_tangent"
            and flagella.initial_bundle_mode != "axis_transition_rear"
        ):
            raise ValueError(
                "normalized_tangent requires fixed axis_transition_rear root references"
            )
        if (
            not math.isfinite(bend.root_stiffness_scale)
            or bend.root_stiffness_scale <= 0.0
        ):
            raise ValueError(
                "potentials.bend.root_stiffness_scale must be finite and positive"
            )
        if (
            bend.root_stiffness_scale != 1.0
            or bend.root_triplet_stiffness_scales is not None
            or bend.root_triplet_stiffness_scales_after is not None
            or any(
                change.root_triplet_stiffness_scales is not None
                for change in bend.stiffness_schedule
            )
        ) and flagella.initial_bundle_mode != "axis_transition_rear":
            raise ValueError(
                "Root bending stiffness scales require fixed axis_transition_rear "
                "root references"
            )
        switch_s = bend.root_triplet_stiffness_switch_s
        after = bend.root_triplet_stiffness_scales_after
        if bend.stiffness_schedule and (switch_s is not None or after is not None):
            raise ValueError(
                "Use either bend stiffness schedule or single root stiffness switch"
            )
        if (switch_s is None) != (after is None):
            raise ValueError(
                "root_triplet_stiffness_scales_after and root_triplet_stiffness_switch_s "
                "must be set together"
            )
        if switch_s is not None and (not math.isfinite(switch_s) or switch_s <= 0):
            raise ValueError(
                "root_triplet_stiffness_switch_s must be finite and positive"
            )

        torsion_raw = (raw.get("potentials", {}) or {}).get("torsion", {}) or {}
        kt_over = torsion_raw.get("kt_over_T")
        if kt_over is None and "kt" in torsion_raw:
            kt_over = float(torsion_raw["kt"]) / max(thermal, 1e-30)
        fd_eps_over_b = torsion_raw.get("fd_eps_over_b")
        if fd_eps_over_b is None and "fd_eps_m" in torsion_raw:
            fd_eps_over_b = float(torsion_raw["fd_eps_m"]) / max(
                scale.b_um * 1e-6, 1e-18
            )
        torsion = TorsionPotentialParams(
            kt_over_T=float(kt_over if kt_over is not None else 10.0),
            phi0_deg=_state_angles(
                torsion_raw.get("phi0_deg"),
                {"normal": -60.0, "semicoiled": 65.0, "curly1": 120.0},
            ),
            fd_eps_over_b=float(fd_eps_over_b if fd_eps_over_b is not None else 0.1),
            force_method=str(torsion_raw.get("force_method", "finite_difference")),
            root_response=str(torsion_raw.get("root_response", "positional")),
        )
        if torsion.root_response not in {"positional", "omit_positional"}:
            raise ValueError(
                "potentials.torsion.root_response must be positional or omit_positional"
            )
        if (
            torsion.root_response == "omit_positional"
            and flagella.initial_bundle_mode != "axis_transition_rear"
        ):
            raise ValueError(
                "omit_positional requires axis_transition_rear proximal reference rows"
            )
        if torsion.force_method not in {"finite_difference", "analytic"}:
            raise ValueError(
                "potentials.torsion.force_method must be finite_difference or analytic"
            )

        rep_raw = (raw.get("potentials", {}) or {}).get(
            "spring_spring_repulsion", {}
        ) or {}
        a_over = rep_raw.get("A_ss_over_T")
        if a_over is None and "A_ss" in rep_raw:
            a_over = float(rep_raw["A_ss"]) / max(thermal, 1e-30)
        a_len = rep_raw.get("a_ss_over_b")
        if a_len is None and "a_ss_um" in rep_raw:
            a_len = float(rep_raw["a_ss_um"]) / max(scale.b_um, 1e-12)
        cutoff = rep_raw.get("cutoff_over_b")
        if cutoff is None and "cutoff_um" in rep_raw:
            cutoff = float(rep_raw["cutoff_um"]) / max(scale.b_um, 1e-12)

        body_flagella_enabled = rep_raw.get("body_flagella_enabled", True)
        if not isinstance(body_flagella_enabled, bool):
            raise ValueError(
                "potentials.spring_spring_repulsion.body_flagella_enabled "
                "must be a boolean"
            )
        flagella_flagella_enabled = rep_raw.get("flagella_flagella_enabled", True)
        if not isinstance(flagella_flagella_enabled, bool):
            raise ValueError(
                "potentials.spring_spring_repulsion.flagella_flagella_enabled "
                "must be a boolean"
            )
        repulsion = SpringSpringRepulsionParams(
            A_ss_over_T=float(a_over if a_over is not None else 1.0),
            a_ss_over_b=float(a_len if a_len is not None else 0.2),
            cutoff_over_b=float(cutoff if cutoff is not None else 0.2),
            body_flagella_enabled=body_flagella_enabled,
            flagella_flagella_enabled=flagella_flagella_enabled,
            force_curve=str(rep_raw.get("force_curve", "exponential_cutoff")),
            near_contact_radius_over_b=float(
                rep_raw.get("near_contact_radius_over_b", 0.0)
            ),
            near_contact_force_scale=float(
                rep_raw.get("near_contact_force_scale", 0.0)
            ),
        )
        if repulsion.force_curve not in {"exponential_cutoff", "continuous_cutoff"}:
            raise ValueError("Unsupported spring_spring_repulsion.force_curve")
        if repulsion.force_curve == "continuous_cutoff" and (
            not math.isfinite(repulsion.a_ss_over_b)
            or not math.isfinite(repulsion.cutoff_over_b)
            or repulsion.a_ss_over_b <= 0
            or repulsion.cutoff_over_b <= 0
        ):
            raise ValueError(
                "continuous_cutoff requires positive finite decay and cutoff"
            )

        potentials = PotentialsParams(
            spring=spring,
            bend=bend,
            torsion=torsion,
            spring_spring_repulsion=repulsion,
        )

        hook_raw = raw.get("hook", {}) or {}
        kb_hook_over = hook_raw.get("kb_over_T")
        if kb_hook_over is None and "kb" in hook_raw:
            kb_hook_over = float(hook_raw["kb"]) / max(thermal, 1e-30)
        hook_length_over_b = float(_get(hook_raw, "length_over_b", 0.25))
        if not math.isfinite(hook_length_over_b) or hook_length_over_b <= 0.0:
            raise ValueError("hook.length_over_b must be finite and positive")
        hook = HookParams(
            enabled=bool(_get(hook_raw, "enabled", True)),
            threshold_deg=float(_get(hook_raw, "threshold_deg", 90.0)),
            kb_over_T=float(kb_hook_over if kb_hook_over is not None else 20.0),
            length_over_b=hook_length_over_b,
        )

        body_equiv_raw = raw.get("body_equiv_load", {}) or {}
        body_equiv_load = BodyEquivalentLoadParams(
            enabled=bool(_get(body_equiv_raw, "enabled", False)),
            mode=str(_get(body_equiv_raw, "mode", "none")),
            target_torque_Nm=float(_get(body_equiv_raw, "target_torque_Nm", 0.0)),
            target_force_N=float(_get(body_equiv_raw, "target_force_N", 0.0)),
            attach_region_id=int(_get(body_equiv_raw, "attach_region_id", 0)),
        )

        rt_raw = raw.get("run_tumble", {}) or {}
        run_tumble = RunTumbleParams(
            run_tau=float(_get(rt_raw, "run_tau", 1200.0)),
            tumble_tau=float(_get(rt_raw, "tumble_tau", 800.0)),
            semicoiled_tau=float(_get(rt_raw, "semicoiled_tau", 400.0)),
            curly1_tau=float(_get(rt_raw, "curly1_tau", 400.0)),
        )

        time = _parse_time_params(raw)

        out_sample_raw = raw.get("output_sampling", {}) or {}
        old_fps = (raw.get("time", {}) or {}).get("fps_out")
        fps_out_3d_raw = out_sample_raw.get(
            "fps_out_3d", out_sample_raw.get("fps_3d_out", old_fps or 25.0)
        )
        output_sampling = OutputSamplingParams(
            out_all_steps_3d=bool(_get(out_sample_raw, "out_all_steps_3d", False)),
            fps_out_3d=float(fps_out_3d_raw),
            fps_out_2d=float(_get(out_sample_raw, "fps_out_2d", old_fps or 25.0)),
        )

        render_raw = raw.get("render", {}) or {}
        render = RenderParams(
            image_size_px=int(_get(render_raw, "image_size_px", 256)),
            pixel_size_um=float(_get(render_raw, "pixel_size_um", 0.203)),
            flagella_linewidth_px=float(_get(render_raw, "flagella_linewidth_px", 2.0)),
            render_flagella=bool(_get(render_raw, "render_flagella", True)),
            render_flagella_2d=bool(_get(render_raw, "render_flagella_2d", False)),
            save_frames_3d=bool(_get(render_raw, "save_frames_3d", False)),
            follow_camera_3d=bool(_get(render_raw, "follow_camera_3d", False)),
            view_range_um=float(_get(render_raw, "view_range_um", 5.0)),
            timestamp_3d=bool(_get(render_raw, "timestamp_3d", True)),
            timestamp_fmt=str(_get(render_raw, "timestamp_fmt", "t = {t:.3f} s")),
            label_flagella=bool(_get(render_raw, "label_flagella", True)),
            show_flagella_helix_axis_3d=bool(
                _get(render_raw, "show_flagella_helix_axis_3d", False)
            ),
            follow_camera_2d=bool(_get(render_raw, "follow_camera_2d", False)),
            center_body_in_2d=bool(_get(render_raw, "center_body_in_2d", True)),
            projection_mode_2d=str(
                _get(render_raw, "projection_mode_2d", "bead_projection")
            ),
            save_frames_2d=bool(_get(render_raw, "save_frames_2d", False)),
        )
        if render.projection_mode_2d not in {
            "bead_projection",
            "body_capsule_orthographic_v1",
        }:
            raise ValueError(
                "render.projection_mode_2d must be 'bead_projection' or "
                "'body_capsule_orthographic_v1'"
            )

        seed_raw = raw.get("seed", {}) or {}
        seed = SeedParams(
            global_seed=int(_get(seed_raw, "global_seed", 0)),
            attach_seed=(
                int(seed_raw["attach_seed"])
                if seed_raw.get("attach_seed") not in (None, "")
                else None
            ),
            phase_seed=(
                int(seed_raw["phase_seed"])
                if seed_raw.get("phase_seed") not in (None, "")
                else None
            ),
        )

        output_raw = raw.get("output", {}) or {}
        if not isinstance(output_raw.get("segment_contact_diagnostics", False), bool):
            raise ValueError("output.segment_contact_diagnostics must be boolean")
        if not isinstance(output_raw.get("rotation_diagnostics", False), bool):
            raise ValueError("output.rotation_diagnostics must be boolean")
        output = OutputParams(
            base_dir=str(_get(output_raw, "base_dir", "outputs")),
            timestamp_subdir=bool(_get(output_raw, "timestamp_subdir", True)),
            policy=str(_get(output_raw, "policy", "debug")),
            archive_interval_s=float(_get(output_raw, "archive_interval_s", 0.001)),
            rotation_diagnostics=output_raw.get("rotation_diagnostics", False),
            segment_contact_diagnostics=output_raw.get(
                "segment_contact_diagnostics", False
            ),
            checkpoint_interval_steps=int(
                _get(output_raw, "checkpoint_interval_steps", 2500)
            ),
        )
        if output.policy not in {"debug", "compact"}:
            raise ValueError("output.policy must be 'debug' or 'compact'")
        if output.archive_interval_s <= 0.0:
            raise ValueError("output.archive_interval_s must be positive")
        if output.checkpoint_interval_steps <= 0:
            raise ValueError("output.checkpoint_interval_steps must be positive")

        hydrodynamics_raw = raw.get("hydrodynamics", {}) or {}
        hydrodynamics = HydrodynamicsParams(
            enabled=bool(_get(hydrodynamics_raw, "enabled", False)),
        )

        stiffness_raw = raw.get("stiffness_scales", {}) or {}
        stiffness = StiffnessScaleParams(
            body=float(_get(stiffness_raw, "body", 1.0)),
            flag_spring=float(_get(stiffness_raw, "flag_spring", 1.0)),
            proximal_flag_spring=float(
                _get(stiffness_raw, "proximal_flag_spring", 1.0)
            ),
            flag_bend=float(_get(stiffness_raw, "flag_bend", 1.0)),
            flag_torsion=float(_get(stiffness_raw, "flag_torsion", 1.0)),
        )

        return SimulationConfig(
            scale=scale,
            body=body,
            flagella=flagella,
            fluid=fluid,
            motor=motor,
            potentials=potentials,
            hook=hook,
            body_equiv_load=body_equiv_load,
            run_tumble=run_tumble,
            time=time,
            output_sampling=output_sampling,
            brownian=brownian,
            render=render,
            seed=seed,
            output=output,
            hydrodynamics=hydrodynamics,
            stiffness_scales=stiffness,
            model_profile=model_profile,
        )

    def with_overrides(self, overrides: dict[str, Any]) -> "SimulationConfig":
        """ネスト辞書の上書きから新しい設定を生成する。"""

        if "model_profile" in overrides:
            raise ValueError(
                "model_profile is source-config provenance and cannot be overridden"
            )

        merged = asdict(self)
        time_overrides = (
            overrides.get("time", {}) if isinstance(overrides, dict) else {}
        )
        merged_time = merged.get("time")
        if isinstance(merged_time, dict):
            if self.time.schema_source == "canonical":
                override_has_duration = isinstance(time_overrides, dict) and (
                    "duration" in time_overrides or "duration_s" in time_overrides
                )
                override_has_integration = isinstance(time_overrides, dict) and (
                    "integration" in time_overrides or "dt_star" in time_overrides
                )
                if not override_has_duration:
                    merged_time["duration"] = {
                        "value": self.time.duration_value,
                        "unit": self.time.duration_unit,
                    }
                    merged_time.pop("duration_s", None)
                    merged_time.pop("legacy_duration_s", None)
                if not override_has_integration:
                    merged_time["integration"] = {
                        "dt_star": self.time.integration_dt_star
                    }
                    merged_time.pop("dt_star", None)
                    merged_time.pop("legacy_dt_star", None)
            for derived_key in (
                "duration_value",
                "duration_unit",
                "integration_dt_star",
                "schema_source",
                "legacy_keys_used",
            ):
                merged_time.pop(derived_key, None)
        if isinstance(time_overrides, dict):
            if isinstance(merged_time, dict):
                if "duration" in time_overrides:
                    merged_time.pop("duration_s", None)
                    merged_time.pop("legacy_duration_s", None)
                if "duration_s" in time_overrides:
                    merged_time.pop("duration", None)
                if "integration" in time_overrides:
                    # A method-only override must retain the physical integration step.
                    if isinstance(time_overrides["integration"], dict) and (
                        "dt_star" not in time_overrides["integration"]
                        and "dt_star" not in time_overrides
                    ):
                        merged_time["integration"] = {
                            "dt_star": self.time.integration_dt_star
                        }
                    merged_time.pop("dt_star", None)
                    merged_time.pop("integration_dt_star", None)
                    merged_time.pop("legacy_dt_star", None)
                if "dt_star" in time_overrides:
                    merged_time.pop("integration", None)
                    merged_time.pop("integration_dt_star", None)
                for derived_key in (
                    "duration_value",
                    "duration_unit",
                    "integration_dt_star",
                    "schema_source",
                    "legacy_keys_used",
                ):
                    merged_time.pop(derived_key, None)

        def _merge(dst: dict[str, Any], src: dict[str, Any]) -> None:
            for key, value in src.items():
                if isinstance(value, dict) and isinstance(dst.get(key), dict):
                    _merge(dst[key], value)
                else:
                    dst[key] = value

        _merge(merged, overrides)
        return SimulationConfig.from_dict(merged)


def _coerce_value(text: str) -> Any:
    """CLI override 文字列を bool/int/float/None へ変換する。"""

    val = text.strip()
    low = val.lower()
    if low in {"null", "none"}:
        return None
    if low in {"true", "false"}:
        return low == "true"

    try:
        if any(ch in val for ch in (".", "e", "E")):
            return float(val)
        return int(val)
    except ValueError:
        return val


def merge_overrides(
    overrides: dict[str, Any], items: list[str] | None
) -> dict[str, Any]:
    """`a.b.c=val` 形式をネスト辞書へ畳み込む。"""

    if not items:
        return overrides
    merged = {**overrides}
    for raw in items:
        if "=" not in raw:
            continue
        key, value = raw.split("=", 1)
        parts = key.split(".")
        node = merged
        for p in parts[:-1]:
            node = node.setdefault(p, {})  # type: ignore[assignment]
        node[parts[-1]] = _coerce_value(value)
    return merged
