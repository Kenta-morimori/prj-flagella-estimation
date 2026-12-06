"""Independent physical hypotheses: preserve controls and fail closed."""

from copy import deepcopy
from dataclasses import asdict
from pathlib import Path

import numpy as np
import pytest

from sim_swim.analysis.multi_run_campaign import (
    build_campaign_conditions,
    geometry_preflight,
    load_yaml,
    normalize_campaign_config,
)
from sim_swim.analysis.parallel_job import load_parallel_job, resolve_execution
from sim_swim.dynamics.engine import DynamicsEngine
from sim_swim.dynamics.forces import (
    NearContactRepulsion,
    _principal_axis_or_none,
    compute_root_torque_segment_couples_forces,
    compute_segment_repulsion_forces,
    continuous_segment_repulsion_potential,
)
from sim_swim.model.builder import ModelBuilder
from sim_swim.sim.params import SimulationConfig

ROOT = Path(__file__).resolve().parents[1]
SHORT = ROOT / "conf/phase2_multi_run/2010_hex_nf3_physics_1tau_issue263.yaml"
LONG = ROOT / "conf/phase2_multi_run/2010_hex_nf3_physics_1p5s_issue263.yaml"


def configs(path=SHORT):
    campaign = normalize_campaign_config(load_yaml(path))
    rows = build_campaign_conditions(campaign)
    base = SimulationConfig.from_dict(load_yaml(ROOT / campaign["base_config"]))
    return campaign, rows, [base.with_overrides(r["config_overrides"]) for r in rows]


def test_five_independent_controls_and_duration_only_extension():
    short, rows, cfgs = configs()
    long, longrows, longcfgs = configs(LONG)
    assert [r["condition_id"] for r in rows] == [r["condition_id"] for r in longrows]
    assert len(rows) == 5
    baseline = asdict(cfgs[0])
    for cfg, (section, key, value) in zip(
        cfgs[1:],
        [
            ("motor", "segment_force_placement", "root_three"),
            ("potentials", "spring_spring_repulsion", None),
            ("flagella", "initial_root_tangent_angle_deg", 39.276),
            ("potentials", "spring_spring_repulsion", None),
        ],
    ):
        expected = deepcopy(baseline)
        if cfg is cfgs[2]:
            expected["potentials"][key]["force_curve"] = "continuous_cutoff"
        elif cfg is cfgs[4]:
            expected["potentials"][key]["body_flagella_enabled"] = True
        else:
            expected[section][key] = value
        assert asdict(cfg) == expected
    for left, right in zip(cfgs, longcfgs):
        a, b = asdict(left), asdict(right)
        a.pop("time")
        b.pop("time")
        assert a == b
        assert left.time.duration_s == pytest.approx(0.04)
        assert right.time.duration_s == pytest.approx(1.5)
        assert right.tau_s * right.dt_star == pytest.approx(4e-6)
    assert short["development_evaluation"]["stage"] == "short_screen"
    assert long["development_evaluation"]["stage"] == "long_duration"
    for suffix in ["1tau", "1p5s"]:
        job = load_parallel_job(
            ROOT
            / f"conf/phase2_parallel/issue263_initial_bundle/nf3_physics_{suffix}_job.yaml"
        )
        assert resolve_execution(job, None).max_workers == 5
        assert job.condition_ids == tuple(r["condition_id"] for r in rows)
    assert len(geometry_preflight(short, rows)) == 5


@pytest.mark.parametrize("deformed", [False, True])
@pytest.mark.parametrize(
    ("distribution", "guard_m"),
    [
        ("fixed_weights", 0.0),
        ("arm_weighted_minimum_norm", 0.0),
        ("fixed_weights", 1e-8),
    ],
)
def test_local_motor_preserves_full_torque_body_reaction_and_zero_net_force(
    deformed, distribution, guard_m
):
    _, _, cfgs = configs()
    cfg = cfgs[0].with_overrides(
        {
            "motor": {
                "segment_force_placement": "root_three",
                "segment_torque_distribution": distribution,
                "segment_torque_lever_guard_m": guard_m,
            }
        }
    )
    m = ModelBuilder(cfg).build()
    p = m.positions_m.copy()
    if deformed:
        p[m.flagella_indices[0][1:4]] += (
            np.array([[0.01, 0.02, -0.01], [-0.02, 0.01, 0.02], [0.01, -0.02, 0.01]])
            * cfg.b_m
        )
    kwargs = dict(
        positions_m=p,
        flagella_indices=m.flagella_indices,
        body_indices=m.body_indices,
        torque_per_flag=np.full(3, cfg.motor_torque_Nm),
        segment_weights=[np.exp(-np.arange(10) / 3) for _ in range(3)],
        full_vector_body_reaction=True,
        body_reaction_support="attach_one_ring",
        flagella_attach_body_indices=m.flagella_attach_body_indices,
        body_ring_edges=m.body_ring_edges,
        body_vertical_edges=m.body_vertical_edges,
        segment_torque_distribution=cfg.motor.segment_torque_distribution,
        segment_torque_lever_guard_m=cfg.motor.segment_torque_lever_guard_m,
    )
    baseline, _ = compute_root_torque_segment_couples_forces(**kwargs)
    local, diag = compute_root_torque_segment_couples_forces(
        **kwargs, segment_force_placement=cfg.motor.segment_force_placement
    )
    distributed, _ = compute_root_torque_segment_couples_forces(
        **kwargs,
        segment_force_placement="root_three",
        root_three_distributed_fraction=1.0,
    )
    mixed, _ = compute_root_torque_segment_couples_forces(
        **kwargs,
        segment_force_placement="root_three",
        root_three_distributed_fraction=0.25,
    )
    np.testing.assert_array_equal(distributed, baseline)
    np.testing.assert_array_equal(mixed[m.body_indices], baseline[m.body_indices])
    for ids in m.flagella_indices:
        np.testing.assert_array_equal(
            mixed[ids], 0.75 * local[ids] + 0.25 * baseline[ids]
        )
    five_cfg = cfg.with_overrides({"motor": {"segment_force_placement": "root_five"}})
    five, five_diag = compute_root_torque_segment_couples_forces(
        **kwargs, segment_force_placement=five_cfg.motor.segment_force_placement
    )
    blend_cfg = cfg.with_overrides(
        {"motor": {"root_three_proximal_five_fraction": 0.5}}
    )
    blend, _ = compute_root_torque_segment_couples_forces(
        **kwargs,
        segment_force_placement=blend_cfg.motor.segment_force_placement,
        root_three_proximal_five_fraction=blend_cfg.motor.root_three_proximal_five_fraction,
    )
    full, _ = compute_root_torque_segment_couples_forces(
        **kwargs,
        segment_force_placement="root_three",
        root_three_proximal_five_fraction=1.0,
    )
    np.testing.assert_array_equal(full, five)
    np.testing.assert_array_equal(blend[m.body_indices], baseline[m.body_indices])
    for ids in m.flagella_indices:
        np.testing.assert_array_equal(blend[ids], 0.5 * local[ids] + 0.5 * five[ids])
    support_results = [(local, 3, diag), (five, 5, five_diag)]
    for placement, count in (("root_six", 6), ("root_seven", 7)):
        wider = cfg.with_overrides({"motor": {"segment_force_placement": placement}})
        applied, diagnostics = compute_root_torque_segment_couples_forces(
            **kwargs, segment_force_placement=wider.motor.segment_force_placement
        )
        support_results.append((applied, count, diagnostics))
    for applied, support, diagnostics in support_results:
        np.testing.assert_array_equal(applied[m.body_indices], baseline[m.body_indices])
        for ids in m.flagella_indices:
            axis = _principal_axis_or_none(p[ids])
            assert axis is not None
            if axis @ (p[ids[-1]] - p[ids[0]]) < 0:
                axis = -axis
            np.testing.assert_array_equal(applied[ids[support:]], 0.0)
            assert np.linalg.norm(applied[ids[support - 1]]) > 0.0
            local_torque = np.cross(p[ids] - p[ids[0]], applied[ids]).sum(0)
            np.testing.assert_allclose(
                local_torque,
                np.cross(p[ids] - p[ids[0]], baseline[ids]).sum(0),
                rtol=1e-12,
                atol=1e-32,
            )
            assert local_torque @ axis == pytest.approx(
                cfg.motor_torque_Nm, rel=1e-10, abs=0
            )
            assert np.linalg.norm(applied[ids].sum(0)) < 1e-25
        assert np.linalg.norm(np.cross(p, applied).sum(0)) < 1e-31
        assert diagnostics.degenerate_axis_count == 0
        assert (
            dict(diagnostics.drive_metrics)[
                "motor_root_localization_torque_error_ratio_max"
            ]
            < 1e-12
        )


def test_root_motor_placement_switch_follows_accepted_time():
    _, _, cfgs = configs()
    before = cfgs[1].with_overrides({"motor": {"segment_force_placement": "root_five"}})
    after = before.with_overrides({"motor": {"segment_force_placement": "root_six"}})
    switched = before.with_overrides(
        {
            "motor": {
                "segment_force_placement_after": "root_six",
                "segment_force_placement_switch_s": 0.22,
            }
        }
    )
    engine = DynamicsEngine(ModelBuilder(switched).build(), switched)
    # Reproduce the accumulated accepted clock at the switch, including its drift.
    previous_clock = sum([switched.dt_star] * 54999)
    for clock, config in (
        (previous_clock, before),
        (previous_clock + switched.dt_star, after),
    ):
        comparison = DynamicsEngine(ModelBuilder(config).build(), config)
        comparison.t_star = engine.t_star = clock
        engine.model.positions_m = comparison.model.positions_m.copy()
        for destination, source in zip(
            engine.local_twist_orientations,
            comparison.local_twist_orientations,
            strict=True,
        ):
            destination[:] = source
        np.testing.assert_array_equal(
            engine.step(switched.dt_star).motor_forces,
            comparison.step(config.dt_star).motor_forces,
        )
    assert (
        switched.implementation_manifest()["dynamics"][
            "segment_force_placement_switch_s"
        ]
        == 0.22
    )
    with pytest.raises(ValueError, match="distinct root supports"):
        switched.with_overrides(
            {"motor": {"segment_force_placement_after": "distributed"}}
        )


def test_scheduled_root_motor_support_matches_static_forces_at_boundaries():
    _, _, cfgs = configs()
    start = cfgs[1].with_overrides({"motor": {"segment_force_placement": "root_five"}})
    switches = [
        {"time_s": 0.20, "placement": "root_six"},
        {"time_s": 0.558, "placement": "root_seven"},
    ]
    scheduled = start.with_overrides(
        {"motor": {"segment_force_placement_schedule": switches}}
    )
    assert scheduled.with_overrides({}).motor == scheduled.motor
    engine = DynamicsEngine(ModelBuilder(scheduled).build(), scheduled)
    for time_s, placement in (
        (0.20 - start.dt_s, "root_five"),
        (0.20, "root_six"),
        (0.558 - start.dt_s, "root_six"),
        (0.558, "root_seven"),
    ):
        static = start.with_overrides({"motor": {"segment_force_placement": placement}})
        reference = DynamicsEngine(ModelBuilder(static).build(), static)
        engine.t_star = reference.t_star = np.nextafter(time_s / start.tau_s, 0.0)
        engine.model.positions_m = reference.model.positions_m.copy()
        for destination, source in zip(
            engine.local_twist_orientations,
            reference.local_twist_orientations,
            strict=True,
        ):
            destination[:] = source
        np.testing.assert_array_equal(
            engine.step(start.dt_star).motor_forces,
            reference.step(start.dt_star).motor_forces,
        )
    assert (
        scheduled.implementation_manifest()["dynamics"][
            "segment_force_placement_schedule"
        ]
        == switches
    )
    with pytest.raises(
        ValueError, match="either motor placement schedule or single switch"
    ):
        scheduled.with_overrides(
            {
                "motor": {
                    "segment_force_placement_after": "root_six",
                    "segment_force_placement_switch_s": 0.2,
                }
            }
        )


def test_lever_guard_is_opt_in_and_rejects_incompatible_motor_options():
    _, _, cfgs = configs()
    base = cfgs[1]
    field = "segment_torque_lever_guard_m"
    assert base.motor.segment_torque_lever_guard_m == 0.0
    assert field not in base.implementation_manifest()["dynamics"]
    guarded = base.with_overrides({"motor": {field: 1e-8}})
    assert guarded.implementation_manifest()["dynamics"][field] == 1e-8
    with pytest.raises(ValueError, match="requires fixed-weight segment couples"):
        guarded.with_overrides(
            {"motor": {"segment_torque_distribution": "arm_weighted_minimum_norm"}}
        )
    for invalid in (-1e-8, float("nan"), float("inf")):
        with pytest.raises(ValueError, match="finite and nonnegative"):
            base.with_overrides({"motor": {field: invalid}})


def test_degenerate_local_root_fails_instead_of_changing_torque_or_support():
    _, _, cfgs = configs()
    cfg = cfgs[0]
    m = ModelBuilder(cfg).build()
    p = m.positions_m.copy()
    ids = m.flagella_indices[0]
    p[ids[:3]] = p[ids[0]] + np.array([[0, 0, 0], [0.2, 0, 0], [0.4, 0, 0]]) * cfg.b_m
    with pytest.raises(RuntimeError, match="localization failed"):
        compute_root_torque_segment_couples_forces(
            positions_m=p,
            flagella_indices=m.flagella_indices[:1],
            body_indices=m.body_indices,
            torque_per_flag=np.array([cfg.motor_torque_Nm]),
            segment_weights=[np.ones(10)],
            full_vector_body_reaction=True,
            segment_force_placement="root_three",
        )


def repulsion(distance, curve, near_contact=None, near_contact_tangents=None):
    p = (
        np.array([[-0.3, 0, 0], [0.3, 0, 0], [0, distance, -0.3], [0, distance, 0.3]])
        * 1e-6
    )
    f = compute_segment_repulsion_forces(
        p,
        np.array([[0, 1], [2, 3]]),
        np.array([[0, 1]]),
        2.5e-20,
        0.2e-6,
        0.2e-6,
        force_curve=curve,
        near_contact=near_contact,
        near_contact_tangents=near_contact_tangents,
    )
    return p, f


@pytest.mark.parametrize("distance", [0.01, 0.08, 0.15, 0.199])
def test_continuous_repulsion_is_potential_gradient_and_conserves_momentum(distance):
    p, f = repulsion(distance, "continuous_cutoff")
    epsilon = 1e-12

    def u(d):
        return continuous_segment_repulsion_potential(d, 2.5e-20, 0.2e-6, 0.2e-6)

    gradient = -(u(distance * 1e-6 + epsilon) - u(distance * 1e-6 - epsilon)) / (
        2 * epsilon
    )
    assert f[2:, 1].sum() == pytest.approx(gradient, rel=1e-7, abs=1e-23)
    assert np.linalg.norm(f.sum(0)) < 1e-27
    assert np.linalg.norm(np.cross(p, f).sum(0)) < 1e-32


def test_cutoff_continuity_near_contact_scale_and_legacy_default():
    _, near = repulsion(1e-7, "continuous_cutoff")
    assert near[2:, 1].sum() == pytest.approx(0.125e-12, rel=1e-6)
    _, inside = repulsion(0.2 - 1e-9, "continuous_cutoff")
    assert inside[2:, 1].sum() < 1e-20
    for d in [0.2, 0.21]:
        _, f = repulsion(d, "continuous_cutoff")
        np.testing.assert_array_equal(f, 0)
    p, legacy = repulsion(0.1, "exponential_cutoff")
    f = compute_segment_repulsion_forces(
        p, np.array([[0, 1], [2, 3]]), np.array([[0, 1]]), 2.5e-20, 0.2e-6, 0.2e-6
    )
    np.testing.assert_array_equal(f, legacy)
    assert f[2:, 1].sum() == pytest.approx(0.125e-12 * np.exp(-0.5))


def test_near_contact_repulsion_preserves_force_and_torque_balance():
    chosen = NearContactRepulsion(np.array([True]), 10e-9, 0.25)
    omitted = NearContactRepulsion(np.array([False]), 10e-9, 0.25)
    p, base = repulsion(0.005, "continuous_cutoff")
    _, boosted = repulsion(0.005, "continuous_cutoff", chosen)
    _, excluded = repulsion(0.005, "continuous_cutoff", omitted)
    np.testing.assert_array_equal(excluded, base)
    extra = boosted - base
    assert extra[2:, 1].sum() == pytest.approx(
        0.25 * 2.5e-20 / 0.2e-6, rel=1e-12, abs=0.0
    )
    np.testing.assert_allclose(extra.sum(0), 0, atol=1e-27)
    np.testing.assert_allclose(np.cross(p, extra).sum(0), 0, atol=1e-32)
    for distance in (0.01, 0.02):
        _, plain = repulsion(distance, "continuous_cutoff")
        _, near = repulsion(distance, "continuous_cutoff", chosen)
        np.testing.assert_array_equal(plain, near)
    with pytest.raises(RuntimeError, match="Cannot resolve the normal"):
        repulsion(0.0, "continuous_cutoff", chosen)


def test_near_contact_normal_tangent_matches_force_derivative():
    chosen = NearContactRepulsion(np.array([True]), 10e-9, 0.25)
    rows = []
    _, before = repulsion(0.005, "continuous_cutoff", chosen)
    p, observed = repulsion(0.005, "continuous_cutoff", chosen, rows)
    np.testing.assert_array_equal(observed, before)
    assert len(rows) == 1
    gradient_factor = rows[0]
    epsilon = 1e-12

    def extra_force(distance):
        _, near = repulsion(distance, "continuous_cutoff", chosen)
        _, base = repulsion(distance, "continuous_cutoff")
        return near - base

    finite_difference = (
        extra_force(0.005 + epsilon * 1e6) - extra_force(0.005 - epsilon * 1e6)
    ) / (2 * epsilon)
    opening = np.zeros_like(p)
    opening[2:, 1] = 1.0
    response = -gradient_factor * (gradient_factor @ opening.ravel())
    np.testing.assert_allclose(response.reshape(p.shape), finite_difference, rtol=1e-6)
    inactive_rows = []
    repulsion(0.01, "continuous_cutoff", chosen, inactive_rows)
    assert not inactive_rows


def test_near_contact_normal_tangent_is_opt_in_and_reaches_time_manifest():
    _, _, candidates = configs()
    baseline = candidates[2].with_overrides(
        {"time": {"integration": {"method": "torsion_exponential"}}}
    )
    option = {"time": {"integration": {"near_contact_tangent": True}}}
    assert not baseline.time.near_contact_tangent
    assert "near_contact_tangent" not in baseline.time_manifest()
    with pytest.raises(ValueError, match="requires near-contact repulsion"):
        baseline.with_overrides(option)
    candidate = baseline.with_overrides(
        {
            **option,
            "potentials": {
                "spring_spring_repulsion": {
                    "near_contact_radius_over_b": 0.01,
                    "near_contact_force_scale": 0.25,
                }
            },
        }
    )
    assert candidate.dt_s == baseline.dt_s
    assert candidate.with_overrides({}).time_manifest()["near_contact_tangent"] is True
    with pytest.raises(ValueError, match="requires torsion_exponential"):
        candidate.with_overrides({"time": {"integration": {"method": "euler"}}})


def test_near_contact_selection_is_independent_of_contact_telemetry():
    _, _, candidates = configs()
    baseline = candidates[2]
    assert (
        baseline.potentials.spring_spring_repulsion.force_curve == "continuous_cutoff"
    )
    overrides = {
        "potentials": {
            "spring_spring_repulsion": {
                "near_contact_radius_over_b": 0.01,
                "near_contact_force_scale": 0.25,
            }
        },
        "output": {"segment_contact_diagnostics": False},
    }
    cfg = baseline.with_overrides(overrides)
    engine = DynamicsEngine(ModelBuilder(cfg).build(), cfg)
    assert engine.segment_contact_tracker is None
    near_contact = engine.near_contact_repulsion
    assert near_contact is not None
    assert near_contact.radius_m == pytest.approx(1e-8)
    pairs = engine.model.spring_pairs[engine.segment_pair_indices_for_repulsion]
    owners = engine.model.bead_flag_ids[pairs].max(axis=2)
    expected = (owners >= 0).all(axis=1) & (owners[:, 0] != owners[:, 1])
    assert expected.any()
    np.testing.assert_array_equal(near_contact.pair_mask, expected)
    with pytest.raises(ValueError, match="continuous inter-flagellum repulsion"):
        candidates[0].with_overrides(overrides)


def test_near_straight_bend_selects_filament_torsion_planes():
    _, _, candidates = configs()
    base = candidates[2]
    new = base.with_overrides(
        {"potentials": {"bend": {"near_straight_bend_gain": 0.15}}}
    )
    default_engine = DynamicsEngine(ModelBuilder(base).build(), base)
    engine = DynamicsEngine(ModelBuilder(new).build(), new)
    gains = engine.near_straight_bend_gains
    assert default_engine.near_straight_bend_gains is None
    assert gains is not None and np.any(gains == 0.15)
    assert np.all(gains[engine.body_bending_rows] == 0.0)
    quads = engine.model.torsion_quads[engine.flag_torsion_rows]
    for row in np.flatnonzero(gains):
        triplet = engine.model.bending_triplets[row]
        assert np.any(np.all(triplet == quads[:, :3], axis=1)) or np.any(
            np.all(triplet == quads[:, 1:], axis=1)
        )
    with pytest.raises(ValueError, match="near_straight_bend_gain"):
        base.with_overrides(
            {"potentials": {"bend": {"near_straight_bend_gain": -0.15}}}
        )


def test_root_translation_preserves_shape_phase_hook_and_symmetry():
    _, _, cfgs = configs()
    b = ModelBuilder(cfgs[0]).build()
    g = ModelBuilder(cfgs[3]).build()
    np.testing.assert_array_equal(
        b.positions_m[b.body_indices], g.positions_m[g.body_indices]
    )
    np.testing.assert_allclose(
        b.spring_rest_lengths_m, g.spring_rest_lengths_m, rtol=0, atol=1e-21
    )
    np.testing.assert_array_equal(
        b.flagella_initial_phases_rad, g.flagella_initial_phases_rad
    )
    for ids, attach in zip(g.flagella_indices, g.flagella_attach_body_indices):
        delta = g.positions_m[ids] - b.positions_m[ids]
        np.testing.assert_allclose(
            delta, np.broadcast_to(delta[0], delta.shape), rtol=0, atol=1e-21
        )
        assert np.linalg.norm(
            g.positions_m[ids[0]] - g.positions_m[attach]
        ) == pytest.approx(0.25e-6)
    for row in g.initial_geometry_metadata["filaments"]:
        assert row["attachment_motor_axis_distance_after_um"] == pytest.approx(
            0.1568060056
        )
    evaluation = DynamicsEngine(g, cfgs[3]).step(0.0)
    assert (
        np.linalg.norm(
            evaluation.spring_forces
            + evaluation.bend_forces
            + evaluation.torsion_forces
            + evaluation.hook_forces
        )
        < 1e-24
    )
    assert g.initial_geometry_metadata["minimum_bead_distance_um"] == pytest.approx(
        0.25
    )
    angle = 2 * np.pi / 3
    rotation = np.array(
        [
            [1, 0, 0],
            [0, np.cos(angle), -np.sin(angle)],
            [0, np.sin(angle), np.cos(angle)],
        ]
    )
    np.testing.assert_allclose(
        g.positions_m[g.flagella_indices[0]] @ rotation.T,
        g.positions_m[g.flagella_indices[1]],
        atol=1e-20,
    )


@pytest.mark.parametrize("angle", [float("nan"), 90.0, -90.0])
def test_invalid_root_angle_is_rejected(angle):
    _, _, cfgs = configs()
    with pytest.raises(ValueError, match="initial_root_tangent_angle_deg"):
        cfgs[0].with_overrides({"flagella": {"initial_root_tangent_angle_deg": angle}})


@pytest.mark.parametrize("index", [0, 1, 2, 3, 4])
def test_engine_bounded_steps_and_provenance(index):
    _, _, cfgs = configs()
    cfg = cfgs[index]
    model = ModelBuilder(cfg).build()
    engine = DynamicsEngine(model, cfg)
    for _ in range(4):
        d = engine.step(cfg.dt_star)
        assert np.isfinite(model.positions_m).all()
        assert np.isfinite(d.motor_forces).all()
    manifest = cfg.implementation_manifest()
    assert manifest["dynamics"]["implementation_status"] == "implemented"
