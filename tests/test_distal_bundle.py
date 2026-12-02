import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from sim_swim.analysis.distal_bundle import DistalBundleLimits, distal_bundle_geometry

LIMITS = DistalBundleLimits(3, 1.2, 20, 15)


def test_common_planes_use_only_distal_beads_and_preserve_orientation():
    # The different proximal offsets must not affect either fitted line.
    q = (
        np.array(
            [
                [0, 6, 9],
                [0, 7, 8],
                [0, 8, 7],
                [0, -1, 0],
                [2, -1, 0],
                [4, -1, 0],
                [0, -6, -9],
                [0, -7, -8],
                [0, -8, -7],
                [0, 1, 0],
                [2, 1.2, 0],
                [4, 1.4, 0],
            ]
        )
        * 1e-6
    )
    ids = np.arange(12).reshape(2, 6)
    rear = np.array([1.0, 0, 0])
    a = distal_bundle_geometry(q, ids, rear, LIMITS, body_indices=[0])
    assert a["distal_rear_offset_min_um"] == pytest.approx(0)
    assert a["distal_beyond_rear_fraction"] == pytest.approx(4 / 6)
    assert a["distal_geometry_valid"] and a["distal_within_limits"]
    assert a["distal_pair_angle_max_deg"] == pytest.approx(np.degrees(np.arctan(0.1)))
    assert 1.0 <= a["distal_width_proximal_um"] < a["distal_width_tip_um"] < 1.2
    assert a["distal_axis_spread_max_um"] == a["distal_width_tip_um"]
    rot = Rotation.from_rotvec([0.6, 0.4, -0.7])
    b = distal_bundle_geometry(
        rot.apply(q) + 4e-6, ids, rot.apply(rear), LIMITS, body_indices=[0]
    )
    for key in a:
        if key.endswith(("_um", "_deg")):
            assert a[key] == pytest.approx(b[key])
    assert not distal_bundle_geometry(q, ids, -rear, LIMITS, body_indices=[0])[
        "distal_within_limits"
    ]


@pytest.mark.parametrize(
    "second",
    [
        [[4, 0, 0], [5, 0, 0], [6, 0, 0]],  # parallel but disjoint axial spans
        [[0, 1, 0], [0, 1, 0], [0, 1, 0]],  # no distal axis
        [[2, 1, 0], [1, 1, 0], [0, 1, 0]],  # mutually reversed distal axes
    ],
)
def test_invalid_geometry_never_counts_as_concordant(second):
    q = np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0], *second]) * 1e-6
    result = distal_bundle_geometry(
        q,
        np.arange(6).reshape(2, 3),
        [1.0, 0, 0],
        DistalBundleLimits(0, 4, 180, 180, min_overlap_um=1),
        body_indices=[0],
    )
    assert not result["distal_geometry_valid"] and not result["distal_within_limits"]
    assert np.isnan(result["distal_axis_spread_max_um"])
    assert np.isnan(result["distal_pair_0_1_shared_proximal_um"])
    assert np.isnan(result["distal_pair_0_1_shared_distal_um"])


def test_cycle_geometry_interpolates_only_resolved_valid_boundaries():
    from sim_swim.analysis.distal_bundle import add_cycle_geometry

    times = np.array([0.0, 0.5, 1.0])
    rows = [
        dict(
            distal_width_proximal_um=x,
            distal_width_tip_um=x + 1,
            distal_pair_angle_max_deg=x + 2,
            distal_bundle_rear_angle_deg=x + 3,
        )
        for x in [0.0, 1.0, np.nan]
    ]
    cycles = [
        dict(start_s=0.25, end_s=0.75, geometry_phase_resolved=True),
        dict(start_s=0.75, end_s=1.0, geometry_phase_resolved=False),
    ]
    add_cycle_geometry({"flags": [{"cycles": cycles}]}, times, rows)
    assert cycles[0]["distal_start"]["distal_width_proximal_um"] == pytest.approx(0.5)
    assert cycles[0]["distal_end"] is None
    assert "distal_start" not in cycles[1]


@pytest.mark.parametrize(
    "args", [(-1, 0.3, 20, 15), (0, np.nan, 20, 15), (0, 1, 181, 15), (0, 1, 20, -1)]
)
def test_invalid_limits_raise(args):
    with pytest.raises(ValueError):
        DistalBundleLimits(*args)


def test_width_qualified_overlap_can_pass_when_the_full_span_is_too_wide():
    x = np.array([1.0, 3.5, 6.0])
    spread = np.array([0.60, 0.40, 0.20])
    chains = [np.column_stack([x, sign * spread, np.zeros(3)]) for sign in (-1, 0, 1)]
    positions = np.vstack(([[0, 0, 0]], *chains)) * 1e-6
    limits = DistalBundleLimits(0, np.sqrt(2 / 3) * 0.40, 20, 15, 2.49)
    result = distal_bundle_geometry(
        positions, np.arange(1, 10).reshape(3, 3), [1, 0, 0], limits, body_indices=[0]
    )
    assert result["distal_width_qualified_length_um"] == pytest.approx(2.5)
    assert result["distal_rear_bundle_start_um"] == pytest.approx(3.5)
    assert result["distal_rear_bundle_end_um"] == pytest.approx(6.0)
    assert result["distal_pair_0_2_shared_proximal_um"] == pytest.approx(1.2)
    assert result["distal_pair_0_2_shared_distal_um"] == pytest.approx(0.4)
    assert result["distal_pair_0_2_shared_max_um"] == pytest.approx(1.2)
    assert result["distal_pair_0_2_rear_bundle_max_um"] == pytest.approx(0.8)
    assert result["distal_rear_bundle_within_limits"]
    assert not result["distal_within_limits"]


def test_staggered_tips_and_rear_plane_limit_the_posterior_overlap():
    chains = [
        [[x, y, 0] for x in np.linspace(lo, hi, 3)]
        for lo, hi, y in ((1, 6, -0.1), (2, 7, 0), (0, 5, 0.1))
    ]
    positions = np.vstack(([[3, 0, 0]], *chains)) * 1e-6
    result = distal_bundle_geometry(
        positions,
        np.arange(1, 10).reshape(3, 3),
        [1, 0, 0],
        DistalBundleLimits(0, 0.286543, 20, 15, 2.5),
        body_indices=[0],
    )
    assert result["distal_shared_length_um"] == pytest.approx(3)
    assert result["distal_width_qualified_length_um"] == pytest.approx(3)
    assert result["distal_rear_bundle_length_um"] == pytest.approx(2)
    assert result["distal_rear_bundle_start_um"] == pytest.approx(0)
    assert result["distal_rear_bundle_end_um"] == pytest.approx(2)
    assert not result["distal_rear_bundle_within_limits"]
