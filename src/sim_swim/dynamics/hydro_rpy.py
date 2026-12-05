"""自由空間RPY mobility。"""

from __future__ import annotations

import math

import numpy as np


def compute_rpy_pair_mobility(
    displacement_m: np.ndarray,
    bead_radius_m: float,
    viscosity_Pa_s: float,
) -> np.ndarray:
    """Return the RPY mobility block from a source bead to an observation point.

    ``displacement_m`` is the observation position minus the source position.
    The finite-size branch also makes this well defined at a bead centre.
    """

    return _pair_blocks(
        np.asarray(displacement_m, dtype=float)[None, :], bead_radius_m, viscosity_Pa_s
    )[0]


def _pair_blocks(
    displacements: np.ndarray, bead_radius_m: float, viscosity_Pa_s: float
) -> np.ndarray:
    """Evaluate the free-space RPY formula for a row of bead pairs."""
    a = max(float(bead_radius_m), 1e-12)
    eta = max(float(viscosity_Pa_s), 1e-12)
    # Match the scalar three-vector dot product used by np.linalg.norm(v).
    distance = np.sqrt(np.vecdot(displacements, displacements))
    coincident = distance < 1e-15
    direction = displacements / np.where(coincident, 1.0, distance)[:, None]
    outer = direction[:, :, None] * direction[:, None, :]

    far = distance >= 2.0 * a
    near_distance = np.where(coincident | far, 0.0, distance)
    prefactor = np.full(distance.shape, 1.0 / (6.0 * math.pi * eta * a))
    isotropic = 1.0 - 9.0 * near_distance / (32.0 * a)
    axial = 3.0 * near_distance / (32.0 * a)

    d = distance[far]
    prefactor[far] = 1.0 / (8.0 * math.pi * eta * d)
    isotropic[far] = 1.0 + (2.0 * a * a) / (3.0 * d * d)
    axial[far] = 1.0 - (2.0 * a * a) / (d * d)
    return prefactor[:, None, None] * (
        isotropic[:, None, None] * np.eye(3) + axial[:, None, None] * outer
    )


def compute_rpy_mobility(
    positions_m: np.ndarray,
    bead_radius_m: float,
    viscosity_Pa_s: float,
) -> np.ndarray:
    """RPY mobility tensorを構築する。

    Args:
        positions_m: ビーズ座標 [m]。shape=(N,3)
        bead_radius_m: ビーズ半径 [m]
        viscosity_Pa_s: 粘性係数 [Pa*s]

    Returns:
        mobility行列 H。shape=(3N,3N)
    """

    n = len(positions_m)
    h = np.empty((n, 3, n, 3), dtype=float)
    blocks = h.swapaxes(1, 2)
    # Keep temporary storage linear in bead count and compute each pair once.
    for i in range(n):
        delta = np.asarray(positions_m[i] - positions_m[i:], dtype=float)
        delta[0] = 0.0
        row = _pair_blocks(delta, bead_radius_m, viscosity_Pa_s)
        blocks[i, i:] = row
        blocks[i:, i] = row.swapaxes(1, 2)
    return h.reshape(3 * n, 3 * n)
