# SPDX-License-Identifier: GPL-3.0-only
"""Countercurrent interface coupling, independent of constitutive providers."""
from dataclasses import dataclass
from time import monotonic

import numpy as np

from core.heat_transfer.wet_coil_solver import WetCoilConvergenceError


@dataclass(frozen=True)
class SectionNetworkSolution:
    sections: tuple
    iterations: int
    evaluations: int
    interface_residuals_J_kg: tuple
    elapsed_s: float


def solve_section_network(n_sections, cold_inlet_enthalpy, *, march,
                          enthalpy_bounds, tolerance_J_kg, context,
                          initial=None, max_iterations=80):
    """Gas-forward march with countercurrent liquid interface residuals.

    ``march`` receives the liquid inlet h of every section in gas-flow order
    and returns (section results, their liquid outlet h). The last liquid
    inlet is prescribed. All other inlets must equal the next section's
    outlet. Safeguarded Anderson/Aitken iteration accelerates this fixed point;
    no trial can leave the supplied physical enthalpy interval. Every accepted
    result belongs to one final, complete march, never mixed iterations.
    """
    lo, hi = enthalpy_bounds
    if not (isinstance(n_sections, int) and not isinstance(n_sections, bool)
            and n_sections > 0 and np.isfinite([lo, hi, cold_inlet_enthalpy, tolerance_J_kg]).all()
            and lo <= cold_inlet_enthalpy <= hi and hi > lo and tolerance_J_kg > 0):
        raise ValueError("Invalid section-network domain or tolerance.")
    if isinstance(max_iterations, bool) or not isinstance(max_iterations, int) or max_iterations < 1:
        raise ValueError("max_iterations must be a positive integer.")
    started = monotonic()
    x = np.full(n_sections-1, cold_inlet_enthalpy) if initial is None else np.asarray(initial, dtype=float).copy()
    if x.shape != (n_sections-1,) or not np.isfinite(x).all() or np.any(x < lo) or np.any(x > hi):
        raise ValueError("Invalid section-network initial interfaces.")
    previous = None
    history = []
    omega = 1.
    for iteration in range(1, max_iterations+1):
        context.check(section_network_iteration=iteration)
        sections, outlets = march(tuple(x) + (cold_inlet_enthalpy,))
        outlets = np.asarray(outlets, dtype=float)
        if len(sections) != n_sections or outlets.shape != (n_sections,) or not np.isfinite(outlets).all():
            raise WetCoilConvergenceError("Section provider returned an invalid network state.")
        residual = outlets[1:] - x
        norm = float(np.max(np.abs(residual), initial=0.))
        context.check(section_interface_residual_J_kg=norm)
        if norm <= tolerance_J_kg:
            return SectionNetworkSolution(tuple(sections), iteration, iteration*n_sections,
                                          tuple(residual), monotonic()-started)
        if previous is not None:
            delta = residual-previous
            denom = float(delta @ delta)
            if denom > np.finfo(float).eps:
                omega = float(np.clip(-omega * (previous @ delta)/denom, .1, 1.5))
        trial = x + omega*residual
        # A scalar relaxation cannot remove several interface error modes at
        # once. A small multisecant history supplies a bounded Anderson step;
        # rank-deficient or excessive extrapolation falls back to Aitken.
        history.append((x.copy(), residual.copy()))
        # Retain enough independent modes for larger physical networks. A
        # fixed depth of five repeatedly discarded unresolved interface modes
        # in twelve-section, high-effectiveness banks.
        history = history[-max(5, min(n_sections+1, 16)):]
        if len(history) >= 3 and n_sections > 2:
            dx = np.column_stack([b[0]-a[0] for a,b in zip(history, history[1:])])
            df = np.column_stack([b[1]-a[1] for a,b in zip(history, history[1:])])
            weights, _, rank, _ = np.linalg.lstsq(df, residual, rcond=1e-10)
            candidate = x+residual-(dx+df)@weights
            if (rank and np.isfinite(candidate).all() and np.all(candidate >= lo)
                    and np.all(candidate <= hi)
                    and np.max(np.abs(candidate-x), initial=0.) <= 5*norm):
                trial = candidate
        if np.any(trial < lo) or np.any(trial > hi):
            omega = .5
            trial = x+omega*residual
        if np.any(trial < lo) or np.any(trial > hi):
            raise WetCoilConvergenceError("Section provider produced an interface outside physical enthalpy bounds.")
        x, previous = trial, residual
    error = WetCoilConvergenceError(
        f"Countercurrent section interfaces did not converge after {max_iterations} marches; "
        f"maximum residual {norm:.9g} J/kg (limit {tolerance_J_kg:.9g}).")
    error.diagnostics = dict(iterations=max_iterations, evaluations=max_iterations*n_sections,
                             interface_residuals_J_kg=tuple(residual), elapsed_s=monotonic()-started)
    raise error
