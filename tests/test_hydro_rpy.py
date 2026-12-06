from __future__ import annotations

from math import pi

import numpy as np

from sim_swim.dynamics.hydro_rpy import compute_rpy_mobility, compute_rpy_pair_mobility


def test_rpy_is_symmetric_and_almost_psd() -> None:
    positions = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.2e-6, 0.0, 0.0],
            [0.0, 1.1e-6, 0.0],
            [0.0, 0.0, 1.3e-6],
        ],
        dtype=float,
    )
    h = compute_rpy_mobility(
        positions_m=positions,
        bead_radius_m=0.15e-6,
        viscosity_Pa_s=1.0e-3,
    )

    assert np.allclose(h, h.T, atol=1e-12)

    evals = np.linalg.eigvalsh(0.5 * (h + h.T))
    assert evals.min() > -1e-12


def _scalar_reference(delta: np.ndarray, a: float, eta: float) -> np.ndarray:
    distance = float(np.linalg.norm(delta))
    eye = np.eye(3)
    if distance < 1e-15:
        return (1 / (6 * pi * eta * a)) * eye
    rr = np.outer(delta / distance, delta / distance)
    if distance >= 2 * a:
        return (1 / (8 * pi * eta * distance)) * (
            (1 + 2 * a * a / (3 * distance * distance)) * eye
            + (1 - 2 * a * a / (distance * distance)) * rr
        )
    return (1 / (6 * pi * eta * a)) * (
        (1 - 9 * distance / (32 * a)) * eye + (3 * distance / (32 * a)) * rr
    )


def test_batched_mobility_matches_scalar_rpy_at_cutoffs_and_overlap() -> None:
    a = 0.1e-6
    eta = 1e-3
    xyz = np.zeros((8, 3))
    xyz[:6, 0] = [0, 0, np.nextafter(1e-15, 0), 1e-15, np.nextafter(2 * a, 0), 2 * a]
    xyz[6:] = [[a, a / 2, a / 4], [3 * a, 4 * a, 5 * a]]
    for positions in (xyz, xyz[::-1].astype(np.float32)):
        mobility = compute_rpy_mobility(positions, a, eta)
        for i, p in enumerate(positions):
            for j, q in enumerate(positions):
                delta = np.asarray(p - q, dtype=float)
                expected = _scalar_reference(delta, a, eta)
                np.testing.assert_array_equal(
                    mobility[3 * i : 3 * i + 3, 3 * j : 3 * j + 3], expected
                )
                np.testing.assert_array_equal(
                    compute_rpy_pair_mobility(delta, a, eta), expected
                )
    assert compute_rpy_mobility(xyz[:0], a, eta).shape == (0, 0)
