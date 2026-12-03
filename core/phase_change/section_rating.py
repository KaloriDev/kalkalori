# SPDX-License-Identifier: GPL-3.0-only
"""Safeguarded two-target inverse on an admissible forward-model domain."""
import numpy as np

from core.heat_transfer.wet_coil_solver import WetCoilConvergenceError, WetCoilTimeoutError


def solve_target_pair(evaluate, initial, *, bounds, tolerance, context):
    """Damped Newton/Broyden; every residual is a complete accepted forward solve.

    Inadmissible candidates shrink the step. No fabricated residual, clipped
    process state or failed forward solution enters the accepted Jacobian.
    Coordinates are dimensionless logs supplied by the caller.
    """
    from core.phase_change.wet_coil_provider import WetCoilProviderUnsupportedError
    lower, upper = map(lambda v: np.asarray(v, dtype=float), bounds)
    z = np.asarray(initial, dtype=float)
    last_error = None
    rejected = 0
    def trial(point):
        nonlocal last_error, rejected
        context.check(rating_joint_coordinates=tuple(point), rating_rejected_trials=rejected)
        try:
            value = np.asarray(evaluate(point), dtype=float)
        except (WetCoilTimeoutError, WetCoilProviderUnsupportedError):
            raise
        except (ValueError, WetCoilConvergenceError) as exc:
            last_error, rejected = exc, rejected+1
            return None
        if value.shape != (2,) or not np.isfinite(value).all():
            raise WetCoilConvergenceError('Section Rating returned invalid outlet residuals.')
        return value
    values = trial(z)
    if values is None:
        # Move only the area seed toward a low-transfer admissible state.
        # This supplies no accepted process target or altered engineering input.
        for step in range(1, 9):
            candidate = z.copy()
            candidate[0] = max(lower[0], z[0]-step*np.log(2.))
            values = trial(candidate)
            if values is not None:
                z = candidate
                break
        else:
            raise WetCoilConvergenceError('No admissible section Rating initial state.') from last_error
    matrix = None
    for iteration in range(60):
        context.check(rating_joint_iterations=iteration+1)
        if max(abs(values)) <= tolerance:
            return z
        fresh_matrix = matrix is None or iteration % 5 == 0
        if fresh_matrix:
            columns = []
            for axis in range(2):
                for step in (1e-4, -1e-4, 1e-5, -1e-5):
                    shifted = z.copy()
                    shifted[axis] += step
                    if np.any(shifted < lower) or np.any(shifted > upper):
                        continue
                    candidate = trial(shifted)
                    if candidate is not None:
                        columns.append((candidate-values)/step)
                        break
                else:
                    raise WetCoilConvergenceError('Rating derivative has no admissible neighborhood.') from last_error
            matrix = np.column_stack(columns)
        direction = np.linalg.lstsq(matrix, -values, rcond=1e-12)[0]
        direction /= max(1., np.max(abs(direction)))
        accepted = False
        for reduction in range(15):
            factor = 2.**-reduction
            candidate_z = z+factor*direction
            if np.any(candidate_z < lower) or np.any(candidate_z > upper):
                continue
            candidate = trial(candidate_z)
            if candidate is not None and (np.linalg.norm(candidate) < np.linalg.norm(values)*(1-1e-4*factor)
                                         or max(abs(candidate)) <= tolerance):
                accepted = True
                break
        if not accepted:
            if not fresh_matrix:
                matrix = None
                continue
            raise WetCoilConvergenceError('Section Rating cannot approach both targets within the admissible forward domain.') from last_error
        delta = candidate_z-z
        if delta@delta > 1e-24:
            matrix += np.outer(candidate-values-matrix@delta, delta)/(delta@delta)
        z, values = candidate_z, candidate
    raise WetCoilConvergenceError('Coupled section Rating targets did not converge in 60 safeguarded iterations.')
