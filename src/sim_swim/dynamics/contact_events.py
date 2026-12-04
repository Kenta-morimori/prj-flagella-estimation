"""Frozen-load contact update with localized cutoff events at a fixed outer timestep."""

from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import lsq_linear

from sim_swim.dynamics.contact_event_bounds import (
    UncertifiedSlidingReactions,
    UnresolvedEventPath,
    segment_witnesses,
    verify_event_path,
)
from sim_swim.dynamics.contact_integration import (
    ContactEventRequired,
    _candidate_indices,
    _instantaneous_distance_gradient,
    _Response,
    _unrounded_gap,
    discrete_contact_step,
)
from sim_swim.dynamics.forces import compute_segment_repulsion_forces
from sim_swim.dynamics.time_integration import (
    torsion_exponential_step,
    weighted_dihedral_gradients,
)

_OUTSIDE, _FACE, _INSIDE = 1, 0, -1
_PARTITION_TRIAL_RHS_EVALUATIONS = 2048


class ContactWorkBalanceError(RuntimeError):
    def __init__(self, balance: float, loss: float, tolerance: float, stored: bool):
        super().__init__("Frozen contact work differs from dissipation")
        self.work_evidence = {
            "available_work_J": float(balance),
            "dissipation_J": float(loss),
            "residual_J": float(balance - loss),
            "tolerance_J": float(tolerance),
            "stored_endpoint": stored,
        }


class _ContactPartitionAccepted(Exception):
    """Unwind the adaptive integrator when the full-step partition is valid."""

    def __init__(self, result: tuple[np.ndarray, float]):
        super().__init__()
        self.result = result


class _FrozenContacts:
    def __init__(
        self,
        positions,
        mobility,
        basis,
        force,
        cutoff,
        decay,
        cutoff_force,
        dt,
        pairs,
        travel,
        eps,
    ):
        self.positions = positions
        self.mobility = mobility
        self.mobility_factor = np.linalg.cholesky(mobility)
        self.basis = basis
        self.force = force
        self.cutoff = cutoff
        self.decay = decay
        self.cutoff_force = cutoff_force
        self.dt = dt
        self.pairs = pairs
        self.travel = travel
        self.eps = eps
        # Scale the ODE displacement and work before applying relative/absolute error control.
        self.length_unit = cutoff / 100
        self.energy_unit = cutoff_force * self.length_unit

    def gap(self, displacement, pair):
        return _unrounded_gap(self.positions[pair], displacement[pair], self.cutoff)

    def gradients(self, positions, indices):
        rows = np.zeros((len(indices), *positions.shape))
        pairs = self.pairs[indices]
        # Up to four pairs, scalar evaluation costs less than preparing a batch.
        if len(pairs) < 5:
            for row, pair in zip(rows, pairs, strict=True):
                np.add.at(row, pair, _instantaneous_distance_gradient(positions[pair]))
        else:
            points = positions[pairs]
            _, weights, distances = segment_witnesses(points, force_law=True)
            a, b, c, d = points.transpose(1, 0, 2)
            # Form the actual two witness points before subtraction, as in the
            # scalar force law. Each original pair retains its own reaction row.
            first = a + weights[:, 1, None] * (b - a)
            second = c - weights[:, 3, None] * (d - c)
            normals = (first - second) / distances[:, None]
            np.add.at(
                rows,
                (np.arange(len(pairs))[:, None], pairs),
                weights[:, :, None] * normals[:, None, :],
            )
        return rows.reshape(len(indices), positions.size)

    def displacement(self, state):
        return state[:-1].reshape(self.positions.shape) * self.length_unit

    def fields(self, state, modes, *, bounded=False):
        dx = self.displacement(state)
        positions = self.positions + dx
        force = self.force - self.basis.T @ (self.basis @ dx.ravel())
        magnitudes = np.zeros(len(modes))
        inside = np.flatnonzero(modes == _INSIDE)
        if len(inside):
            gaps = np.array([self.gap(dx, self.pairs[i]) for i in inside])
            magnitudes[inside] = np.exp(-gaps / self.decay)
            force += (
                self.cutoff_force
                * self.gradients(positions, inside).T
                @ magnitudes[inside]
            )

        normal_velocity = np.zeros(len(modes))
        sliding = np.flatnonzero(modes == _FACE)
        if len(sliding):
            gradients = self.gradients(positions, sliding)
            columns = (gradients @ self.mobility_factor).T
            target = -(self.mobility_factor.T @ force) / self.cutoff_force
            # The minimum-norm solution preserves all pair forces at shared vertices.
            reactions = np.linalg.lstsq(columns, target, rcond=1e-12)[0]
            if bounded and (reactions.min() < 0 or reactions.max() > 1):
                scale = np.max(abs(columns))
                if scale == 0:
                    raise RuntimeError("Unresolved contact normal mobility")
                reactions = lsq_linear(
                    columns / scale,
                    target / scale,
                    bounds=(0.0, 1.0),
                    method="bvls",
                    tol=1e-13,
                ).x
            magnitudes[sliding] = reactions
            force += self.cutoff_force * gradients.T @ reactions
        velocity = self.mobility @ force
        if len(sliding):
            normal_velocity[sliding] = gradients @ velocity
        return velocity, magnitudes, normal_velocity, float(force @ velocity)

    def select_faces(self, state, modes):
        """Release or enter the potential when the bounded reaction cannot sustain sliding."""
        modes = modes.copy()
        for _ in range(len(modes) + 1):
            velocity, reactions, normal, _ = self.fields(state, modes, bounded=True)
            tolerance = max(1e-17, 1e-10 * np.linalg.norm(velocity, np.inf))
            release = (modes == _FACE) & (normal > tolerance) & (reactions < 1e-9)
            enter = (modes == _FACE) & (normal < -tolerance) & (reactions > 1 - 1e-9)
            if not np.any(release | enter):
                if np.max(abs(normal), initial=0.0) > tolerance:
                    raise RuntimeError("Unresolved bounded velocity at contact face")
                return modes
            modes[release] = _OUTSIDE
            modes[enter] = _INSIDE
        raise RuntimeError("Cannot resolve simultaneous contact transitions")

    def integrate_arc(
        self, start, initial, modes, max_step, release_gap, *, check_effort=None
    ):
        # SciPy requests both the derivative and several reaction events at the same state.
        cached_state = None
        cached_fields = None

        def fields(state):
            nonlocal cached_state, cached_fields
            if cached_state is None or not np.array_equal(state, cached_state):
                cached_fields = self.fields(state, modes)
                cached_state = state.copy()
            return cached_fields

        def rhs(_, state):
            if check_effort is not None:
                check_effort()
            velocity, _, _, power = fields(state)
            return np.r_[
                velocity * self.dt / self.length_unit,
                power * self.dt / self.energy_unit,
            ]

        stops, transitions = [], []

        def add_stop(func, direction, index, next_mode):
            func.direction = direction
            func.terminal = True
            stops.append(func)
            transitions.append((index, next_mode))

        def face_margin(value):
            # A face at exactly zero or full load may stay there. Trigger its
            # release only when the force moves through that bound.
            return value if value != 0 else np.finfo(float).tiny

        for index, mode in enumerate(modes):
            if mode == _FACE:
                add_stop(
                    lambda t, s, i=index: face_margin(fields(s)[1][i]),
                    -1,
                    index,
                    _OUTSIDE,
                )
                add_stop(
                    lambda t, s, i=index: face_margin(1 - fields(s)[1][i]),
                    -1,
                    index,
                    _INSIDE,
                )
            else:

                def gap_event(t, state, i=index, side=mode):
                    gap = (
                        self.gap(self.displacement(state), self.pairs[i])
                        - release_gap[i]
                    )
                    if gap == 0:
                        return side * np.finfo(float).tiny
                    if t == start and side * gap <= 0 and abs(gap) <= self.eps:
                        return side * np.finfo(float).tiny
                    return gap / self.length_unit

                add_stop(gap_event, -mode, index, _FACE)

        sol = solve_ivp(
            rhs,
            (start, 1.0),
            initial,
            method="DOP853",
            rtol=1e-10,
            atol=1e-13,
            dense_output=True,
            max_step=max_step,
            events=stops,
        )
        if not sol.success or sol.t[-1] < start:
            raise RuntimeError(f"Frozen contact integration failed: {sol.message}")
        transition = next(
            (
                x
                for x, times in zip(transitions, sol.t_events, strict=True)
                if len(times)
            ),
            None,
        )
        return sol, transition

    def transition(self, state, modes, index, new_mode):
        new = modes.copy()
        if new_mode == _FACE:
            dx = self.displacement(state)
            inactive = np.flatnonzero(modes != _FACE)
            gradients = self.gradients(self.positions + dx, inactive)
            normal = gradients[np.flatnonzero(inactive == index)[0]]
            # Several springs can touch the very same vertex. Only join coincident
            # gradients whose measured distances are also at the cutoff.
            for other, gradient in zip(inactive, gradients, strict=True):
                if (
                    np.linalg.norm(gradient - normal) < 1e-11
                    and abs(self.gap(dx, self.pairs[other])) <= self.eps
                ):
                    new[other] = _FACE
        else:
            _, reactions, _, _ = self.fields(state, modes)
            limit = 0 if new_mode == _OUTSIDE else 1
            new[(modes == _FACE) & (abs(reactions - limit) < 1e-10)] = new_mode
            # At a change of the closest material point, coincident constraints
            # can separate and a pair's individual reaction can jump. The event
            # brackets the crossing even if its value at the root is one-sided.
            new[index] = new_mode
        new = self.select_faces(state, new)
        if np.array_equal(modes, new):
            raise RuntimeError("Unresolved contact transition")
        return new

    def solve(self, initial_potential, max_step, *, try_partition=None):
        state = np.zeros(self.positions.size + 1)
        dx = self.displacement(state)
        gaps = np.array([self.gap(dx, pair) for pair in self.pairs])
        modes = np.sign(gaps).astype(int)
        # _unrounded_gap uses 54 significant decimal digits.
        modes[abs(gaps) <= 1e-48 * max(self.cutoff, np.max(abs(self.positions)))] = (
            _FACE
        )
        modes = self.select_faces(state, modes)
        start = 0.0
        release_gap = np.zeros(len(self.pairs))
        visited = set()
        arcs = []
        rhs_evaluations = 0

        def check_effort():
            nonlocal rhs_evaluations
            rhs_evaluations += 1
            if rhs_evaluations == _PARTITION_TRIAL_RHS_EVALUATIONS:
                # A rejected partition leaves the active arc untouched.
                partition = try_partition()
                if partition is not None:
                    raise _ContactPartitionAccepted(partition)

        while start < 1:
            signature = (start, tuple(modes))
            if signature in visited or len(visited) > 100:
                # A finite-precision release can re-enter at the same time.
                if try_partition is not None:
                    partition = try_partition()
                    if partition is not None:
                        return partition
                raise RuntimeError("Unresolved sequence of contact events")
            visited.add(signature)
            try:
                arc, event = self.integrate_arc(
                    start,
                    state,
                    modes,
                    max_step,
                    release_gap,
                    check_effort=check_effort if try_partition is not None else None,
                )
            except _ContactPartitionAccepted as recovered:
                return recovered.result
            if arc.t[-1] > start:
                arcs.append((arc, modes))
            start = float(arc.t[-1])
            state = arc.y[:, -1]
            if start < 1:
                if event is None:
                    raise RuntimeError("Missing contact transition")
                updated = self.transition(state, modes, *event)
                # A finite-precision face trajectory can end a fraction of an
                # ulp inside the cutoff. Measure the next crossing from that
                # same boundary value to avoid an artificial zero-time re-entry.
                # Absolute distances over the complete arc are checked below.
                for i in np.flatnonzero((updated != modes) & (updated != _FACE)):
                    residual = self.gap(self.displacement(state), self.pairs[i])
                    if abs(residual) > self.eps:
                        if try_partition is not None:
                            partition = try_partition()
                            if partition is not None:
                                return partition
                        raise RuntimeError(
                            "Contact release exceeds the geometric tolerance"
                        )
                    release_gap[i] = residual
                release_gap[updated == _FACE] = 0
                modes = updated

        dx = self.displacement(state)
        loss = float(state[-1] * self.energy_unit)
        self.verify_work(dx, loss, initial_potential)
        partition = verify_event_path(self, arcs, try_partition=try_partition)
        if partition is not None:
            return partition
        return dx, loss

    def verify_work(self, dx, loss, initial_potential):
        if not np.isfinite(dx).all() or not np.isfinite(loss) or loss < 0:
            raise RuntimeError("Invalid frozen contact displacement or dissipation")
        # Both the continuous endpoint and the coordinates that will be stored must balance.
        for stored in (False, True):
            endpoint = self.positions + dx if stored else self.positions
            increment = np.zeros_like(dx) if stored else dx
            motion = endpoint - self.positions if stored else dx
            gaps = [
                _unrounded_gap(endpoint[pair], increment[pair], self.cutoff)
                for pair in self.pairs
            ]
            balance = (
                self.force @ motion.ravel()
                - 0.5 * np.linalg.norm(self.basis @ motion.ravel()) ** 2
                + initial_potential
                - _potential(gaps, self.cutoff_force, self.decay)
            )
            tolerance = max(1e-10 * self.energy_unit, 1e-8 * max(abs(balance), loss))
            if abs(balance - loss) > tolerance:
                raise ContactWorkBalanceError(balance, loss, tolerance, stored)


def _potential(gaps, cutoff_force, decay):
    return float(
        cutoff_force * decay * np.sum(np.expm1(-np.minimum(gaps, 0.0) / decay))
    )


def _partition_frozen_step(
    system, initial_potential, initial_repulsion, spring_pairs, segment_pairs, amplitude
):
    """Try a bounded partition with the original loads, mobility and torsion basis."""
    response = _Response.from_basis(system.basis, system.mobility)
    empty_quads = np.empty((0, 4), dtype=int)
    empty_stiffness = np.empty(0)
    for count in (2, 4, 8):
        position = system.positions
        repulsion = initial_repulsion
        displacement = np.zeros_like(position)
        dissipation = 0.0
        try:
            for step in range(count):
                # Reanchor the same quadratic potential at this substep's start.
                restoring = system.basis.T @ (system.basis @ displacement.ravel())
                force = (system.force - restoring).reshape(position.shape) + repulsion
                change, loss = discrete_contact_step(
                    position,
                    empty_quads,
                    empty_stiffness,
                    system.mobility,
                    force,
                    repulsion,
                    spring_pairs,
                    segment_pairs,
                    amplitude,
                    system.decay,
                    system.cutoff,
                    system.dt / count,
                    frozen_response=response,
                )
                position = position + change
                displacement = position - system.positions
                if np.any(
                    np.linalg.norm(displacement, axis=1) > system.travel + system.eps
                ):
                    raise RuntimeError("Partition exceeds the frozen contact reach")
                dissipation += loss
                if step + 1 < count:
                    repulsion = compute_segment_repulsion_forces(
                        position,
                        spring_pairs,
                        segment_pairs,
                        amplitude,
                        system.cutoff,
                        system.decay,
                    )
            system.verify_work(displacement, dissipation, initial_potential)
        except (RuntimeError, np.linalg.LinAlgError):
            continue
        return displacement, dissipation
    return None


def _resolve_event_step(
    positions,
    quads,
    stiffness,
    mobility,
    total_forces,
    initial_repulsion,
    spring_pairs,
    segment_pairs,
    amplitude,
    decay,
    cutoff,
    dt,
    *,
    frozen_response: _Response | None = None,
):
    """Localize contact events with noncontact loads and mobility frozen over the outer step."""
    if (
        dt < 0
        or not np.isfinite(dt)
        or not np.isfinite(total_forces).all()
        or not np.isfinite(mobility).all()
    ):
        raise ValueError("Expected finite forces, mobility and a nonnegative timestep")
    if dt == 0:
        return np.zeros_like(positions), 0.0
    all_pairs = spring_pairs[segment_pairs].reshape(-1, 4)
    force = total_forces.ravel()
    if len(all_pairs) and amplitude != 0 and cutoff > 0:
        if amplitude < 0 or decay <= 0:
            raise ValueError("Invalid cutoff potential for frozen contact update")
        decay = max(1e-12, decay)
        cutoff_force = amplitude / decay * np.exp(-cutoff / decay)
        if not cutoff_force > 0:
            raise ValueError("Unresolved cutoff force")
        external = force - initial_repulsion.ravel()
        eps = 64 * np.finfo(float).eps * max(cutoff, np.max(abs(positions)))
        close = _candidate_indices(
            positions, all_pairs, np.zeros(len(positions)), cutoff, eps
        )
        zero = np.zeros((4, 3))
        initial_potential = _potential(
            [_unrounded_gap(positions[all_pairs[i]], zero, cutoff) for i in close],
            cutoff_force,
            decay,
        )
        power = float(external @ (mobility @ external))
        if not power >= 0:
            raise ValueError("Expected nonnegative hydrodynamic power")
        # With dissipation D and displacement x, |M^-1/2 x|^2 <= t D.
        # D + U + |B x|^2/2 = F0.x + U0 then bounds motion before any contact choices.
        free = dt * np.sqrt(power)
        reach = (free + np.hypot(free, 2 * np.sqrt(dt * initial_potential))) / 2
        beads = np.arange(len(positions))
        blocks = mobility.reshape(len(beads), 3, len(beads), 3)[beads, :, beads, :]
        travel = np.sqrt(np.max(np.sum(abs(blocks), axis=2), axis=1)) * reach
        candidates = _candidate_indices(positions, all_pairs, travel + eps, cutoff, eps)
        if candidates:
            basis = (
                frozen_response.basis
                if frozen_response is not None
                else weighted_dihedral_gradients(positions, quads, stiffness)
            )
            system = _FrozenContacts(
                positions,
                mobility,
                basis,
                external,
                cutoff,
                decay,
                cutoff_force,
                dt,
                all_pairs[candidates],
                travel,
                eps,
            )
            partition_attempted = False

            def try_partition():
                nonlocal partition_attempted
                if partition_attempted:
                    return None
                partition_attempted = True
                return _partition_frozen_step(
                    system,
                    initial_potential,
                    initial_repulsion,
                    spring_pairs,
                    segment_pairs,
                    amplitude,
                )

            # An entry and exit can lie between two ODE nodes. Localize again
            # at finer internal resolution if the whole-path check detects this.
            try:
                for max_step in (0.25, 0.0625):
                    try:
                        return system.solve(
                            initial_potential, max_step, try_partition=try_partition
                        )
                    except UnresolvedEventPath:
                        continue
                return system.solve(
                    initial_potential, 0.015625, try_partition=try_partition
                )
            except UncertifiedSlidingReactions:
                recovered = try_partition()
                if recovered is None:
                    raise
                return recovered
        if np.any(initial_repulsion):
            raise RuntimeError(
                "Initial repulsion disagrees with the event contact coverage"
            )
    if frozen_response is not None:
        delta, dissipation = frozen_response.free_motion(force, dt)
        return delta.reshape(positions.shape), dissipation
    delta, stiffness_work = torsion_exponential_step(
        positions, quads, stiffness, mobility, mobility @ force, dt
    )
    return delta, float(force @ delta.ravel()) - stiffness_work


def event_contact_step(
    positions,
    quads,
    stiffness,
    mobility,
    total_forces,
    initial_repulsion,
    spring_pairs,
    segment_pairs,
    amplitude,
    decay,
    cutoff,
    dt,
    *,
    spring_tangent_basis: np.ndarray | None = None,
):
    """Retain a valid endpoint solve, otherwise resolve contact events on the same clock."""
    args = (
        positions,
        quads,
        stiffness,
        mobility,
        total_forces,
        initial_repulsion,
        spring_pairs,
        segment_pairs,
        amplitude,
        decay,
        cutoff,
        dt,
    )
    frozen_response = None
    if spring_tangent_basis is not None and len(spring_tangent_basis):
        dihedrals = weighted_dihedral_gradients(positions, quads, stiffness)
        frozen_response = _Response.from_basis(
            np.vstack((dihedrals, spring_tangent_basis)), mobility
        )
    try:
        return discrete_contact_step(*args, frozen_response=frozen_response)
    except ContactEventRequired:
        return _resolve_event_step(*args, frozen_response=frozen_response)
