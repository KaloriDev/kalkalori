# SPDX-License-Identifier: GPL-3.0-only
"""Opt-in attachment after all native thermal and hydraulic calculations finish."""
from __future__ import annotations

from dataclasses import replace
from functools import wraps
from math import isfinite
from types import SimpleNamespace

from .assessment import assess_condensate, liquid_availability
from .geometry import resolve_condensate_geometry
from .types import (CondensateManagementOptions, CondensateManagementResult,
    CondensateOperatingState, MechanismEstimate, LiquidProperties, PressureReference)


def _positive(value):
    return value is not None and not isinstance(value, bool) and isfinite(value) and value > 0


def pressure_reference_from_bank(bank):
    """Only a resolved bank-irreversible contract can be corrected as drag."""
    from core.heat_transfer.outside_flow import OutsideTubeBankHydraulicResult
    from core.pressure_drop.finned_tube_pressure_drop import FinnedTubeBankHydraulicResult
    known = isinstance(bank, (OutsideTubeBankHydraulicResult, FinnedTubeBankHydraulicResult))
    resolved = getattr(bank, 'validated_bank_irreversible', known)
    components = getattr(bank, 'components_resolved', known or resolved)
    if not resolved or not components:
        return None
    return PressureReference(bank.dp_drag, bank.dp_acceleration, bank.dp_total)


def accepted_condensate_state(result, bundle, options):
    """Extract accepted outside state; Rating required area is never installed area.

    Returns None when no native gas state/reference speed exists. No fluid
    provider is called to invent a missing gas velocity or recompute condensation.
    """
    final = getattr(result, 'final_result', None)
    hydraulic = getattr(final, 'outside_side_hydraulic', None)
    bank = getattr(hydraulic, 'tube_bank', None)
    point = getattr(bank, 'midpoint', None)
    props = getattr(point, 'props', None)
    velocity = getattr(point, 'reference_velocity', None)
    if (props is None or velocity is None or not isfinite(velocity) or velocity < 0
            or not _positive(getattr(props, 'rho', None)) or not _positive(getattr(props, 'mu', None))):
        return None
    phase = getattr(result, 'outside_phase_change', None)
    generated = getattr(phase, 'm_dot_condensate', None)
    required = getattr(result, 'A_required', None)
    installed = getattr(result, 'A_o', None)
    if not _positive(installed):
        installed = getattr(bundle, 'total_outer_area', None)
    wet_area = getattr(phase, 'wet_area', None)
    total_area = getattr(phase, 'outside_total_area', None)
    area = next((x for x in (wet_area, total_area, required, installed) if _positive(x)), None)
    scope = ('accepted Rating target/required-area state; not installed achievable performance'
             if hasattr(result, 'A_required') else 'accepted Simulation installed operating state')
    liquid = options.liquid
    if liquid is None and getattr(phase, 'component', None) == 'H2O':
        temperature = getattr(phase, 'wall_temperature_mean', None)
        if _positive(temperature):
            try:
                liquid = LiquidProperties.water(temperature)
            except (ValueError, NotImplementedError):
                # Unsupported water state remains unassessed; never substitute
                # room-temperature fluid properties for the actual liquid.
                liquid = None
    metadata = getattr(bank, 'metadata', None)
    basis = getattr(bank, 'reference_velocity_definition', None) or getattr(metadata, 'velocity_basis', None)
    basis = str(basis or 'native hydraulic reference_velocity; native provider area definition')
    return CondensateOperatingState(props.rho, props.mu, velocity, basis,
        generated, area, installed if _positive(installed) else None, liquid,
        pressure_reference_from_bank(bank), getattr(bank, 'dp_total', None), scope,
        bool(getattr(result, 'converged', True)) and bool(getattr(phase, 'converged', True))
        and bool(getattr(getattr(result, 'thermal_state', None), 'converged', True)))


def assess_condensate_result(result, bundle, options=None, *, allow_engineering_estimates=False):
    """Assess an existing accepted Rating/Simulation object without rerunning it."""
    if type(allow_engineering_estimates) is not bool:
        raise TypeError('allow_engineering_estimates must be bool.')
    if not allow_engineering_estimates:
        raise ValueError('Condensate assessment requires explicit engineering authorization.')
    options = options or CondensateManagementOptions()
    if not isinstance(options, CondensateManagementOptions):
        raise TypeError('options must be CondensateManagementOptions.')
    geometry = resolve_condensate_geometry(bundle, options)
    state = accepted_condensate_state(result, bundle, options)
    if state is None:
        phase = getattr(result, 'outside_phase_change', None)
        generated = getattr(phase, 'm_dot_condensate', None)
        availability = liquid_availability(SimpleNamespace(generated_mass_flow=generated), options)
        return CondensateManagementResult('UNASSESSED', availability, None, geometry=geometry,
            limitations=('NATIVE_GAS_STATE_OR_VELOCITY_UNAVAILABLE',))
    return assess_condensate(state, geometry, options, allow_engineering_estimates=True)


def _condensate_operation(function):
    """Keep the post-solve assessment outside the wet thermal operation budget."""
    @wraps(function)
    def wrapped(self, *args, **kwargs):
        selection = kwargs.pop('condensate_management', None)
        permission = kwargs.pop('allow_condensate_engineering_estimates', False)
        if type(permission) is not bool:
            raise TypeError('allow_condensate_engineering_estimates must be bool.')
        if selection is None or selection == 'disabled':
            return function(self, *args, **kwargs)
        if selection == 'engineering':
            selection = CondensateManagementOptions()
        if not isinstance(selection, CondensateManagementOptions):
            raise TypeError('condensate_management must be an options object, engineering or disabled.')
        if not permission:
            raise ValueError('Selected condensate assessment requires explicit engineering authorization.')
        result = function(self, *args, **kwargs)
        assessment = assess_condensate_result(result, self.bundle, selection,
                                              allow_engineering_estimates=True)
        result = replace(result, condensate_management=assessment)
        simulation = getattr(result, 'simulation', None)
        if simulation is not None:
            installed = assess_condensate_result(simulation, self.bundle, selection,
                                                 allow_engineering_estimates=True)
            result = replace(result, simulation=replace(simulation, condensate_management=installed))
        return result
    return wrapped
