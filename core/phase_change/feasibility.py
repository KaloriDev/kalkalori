# SPDX-License-Identifier: GPL-3.0-only
"""Necessary heat-quality bound for passive, fully drained water condensation.

This is not a sufficient process-feasibility test and uses no HTC or area.
Only the established native water-coolant caloric paths are enabled initially.
"""
from math import isfinite, ulp

from core.phase_change.capability import (
    detect_phase_change_capability, pure_water_provider_kind,
    pure_water_saturation_temperature,
)
from core.phase_change.types import PhaseChangeMode


ASSUMPTIONS = (
    'passive heat exchange; no external heat or heat pump',
    'outside H2O condensation from a non-condensable gas',
    'fully drained condensate at its condensation temperature',
    'no evaporation, re-entrainment or retained liquid inventory',
    'no supersaturated outlet vapor; constant thermodynamic pressures',
    'inside sensible liquid-water heating; native consistent enthalpy references',
    'zero approach necessary bound; passing does not guarantee feasibility',
)


class PhysicalInfeasibilityError(ValueError):
    """An applicable necessary thermodynamic bound excludes the target pair."""
    reason = 'WET_TEMPERATURE_PROGRAM_INTERNAL_PINCH'

    def __init__(self, diagnostics):
        self.diagnostics = diagnostics
        super().__init__(
            'Physically infeasible temperature program: internal thermal pinch. '
            f"Inlet gas dew point {diagnostics['inlet_gas_dew_point_K']:.9g} K; "
            f"required minimum coolant flow {diagnostics['coolant_mass_flow_min_kg_s']:.9g} kg/s "
            'exceeds the maximum permitted by high-temperature heat availability '
            f"{diagnostics['coolant_mass_flow_max_hot_kg_s']:.9g} kg/s. "
            'No overlap under the passive, fully drained, sensible-coolant assumptions. '
            'Inputs were not changed.'
        )


def condensation_pinch_preflight(inside, outside):
    """Return applicability/evidence, or raise before any nonlinear inversion.

    The nontrivial bound needs Tci < Tgo < Tdew < Tco < Tgi. Other
    temperature programs and unsupported media remain with their native guards.
    The known coolant mass, if supplied, is not replaced or inferred here.
    """
    result = dict(status='NOT_APPLICABLE', applicable=False, assumptions=ASSUMPTIONS,
                  sufficient=False)
    def skip(reason):
        return dict(result, applicability_reason=reason)
    if outside.phase_change_mode is not PhaseChangeMode.AUTO:
        return skip('outside condensation disabled')
    cap = detect_phase_change_capability(outside.provider)
    if not (cap.capable and cap.component == 'H2O' and cap.provider_kind == 'gas_mixture'
            and cap.W_in is not None and cap.W_in > 0):
        return skip('requires outside water vapor with a non-condensable carrier')
    if pure_water_provider_kind(inside.provider) not in ('iapws97', 'coolprop_water'):
        return skip('sensible coolant phase/caloric contract not established for this provider')
    imposed_phase = getattr(inside.provider, 'imposed_phase', None)
    if imposed_phase is not None and imposed_phase.lower() != 'liquid':
        return skip('coolant provider does not declare a sensible liquid path')
    for name in ('water_steam_state', 'water_steam_outlet_state'):
        state = getattr(inside, name, None)
        if state is not None and getattr(state.phase, 'value', state.phase) != 'subcooled_liquid':
            return skip('coolant state is not wholly subcooled liquid')
    temperatures = (inside.T_in, inside.T_out, outside.T_in, outside.T_out)
    if any(t is None or not isfinite(t) for t in temperatures):
        return skip('requires prescribed finite inlet/outlet temperature targets')
    if outside.m_dot is None or not isfinite(outside.m_dot) or outside.m_dot <= 0:
        return skip('requires known positive gas mass flow')
    from core.phase_change.water_equilibrium import (
        water_dew_point, water_mole_fraction_from_ratio, saturated_water_ratio, is_frost_regime,
    )
    from core.properties.water import (
        WATER_TRIPLE_POINT_TEMPERATURE_K, WATER_CRITICAL_TEMPERATURE_K,
        water_saturation_liquid_enthalpy,
    )
    from core.phase_change.wet_gas_enthalpy import WetGasEnthalpyEvaluator
    p_water = outside.p * water_mole_fraction_from_ratio(
        cap.W_in, M_dry=cap.M_dry, M_h2o=cap.M_condensable)
    if is_frost_regime(p_water) or outside.T_in >= WATER_CRITICAL_TEMPERATURE_K:
        return skip('outside liquid-water saturation/caloric domain not established')
    td = water_dew_point(p_water, tolerance_K=1e-10)
    if not WATER_TRIPLE_POINT_TEMPERATURE_K <= inside.T_in < outside.T_out < td < inside.T_out < outside.T_in:
        return skip('bound requires liquid-water domain and Tci < Tgo < Tdew < Tco < Tgi')
    saturation = pure_water_saturation_temperature(inside.provider, p=inside.p)
    if saturation is None or inside.T_out >= saturation:
        return skip('coolant target is not wholly subcooled liquid')
    from core.heat_transfer.wet_coil_adapters import InsideWallAdapter
    liquid = InsideWallAdapter(None, inside.provider, 1., inside.p)
    dh_total = liquid.enthalpy_difference(inside.T_in, inside.T_out)
    dh_hot = liquid.enthalpy_difference(td, inside.T_out)
    if not (isfinite(dh_total) and isfinite(dh_hot) and dh_total > dh_hot > 0):
        return skip('positive monotone sensible coolant enthalpy not established')
    gas = WetGasEnthalpyEvaluator(outside.p, cap)
    md = outside.m_dot / (1 + cap.W_in)
    wo = min(cap.W_in, saturated_water_ratio(p_total=outside.p, T=outside.T_out, M_dry=cap.M_dry))
    # Most generous drainage: every drop leaves at the highest possible dew
    # temperature. This minimizes required coolant duty without tuning a wall.
    q_min = md * (gas.enthalpy(outside.T_in, cap.W_in)
                  - gas.enthalpy(outside.T_out, wo)
                  - (cap.W_in - wo) * water_saturation_liquid_enthalpy(T=td))
    # No latent heat can be released above the inlet dew point.
    q_hot = md * (gas.enthalpy(outside.T_in, cap.W_in) - gas.enthalpy(td, cap.W_in))
    if not (isfinite(q_min) and isfinite(q_hot) and q_min > 0 and q_hot > 0):
        return skip('positive heat-availability bound not established')
    lower, upper = q_min / dh_total, q_hot / dh_hot
    # Floating-point roundoff only, not a physical or solver tolerance.
    no_overlap = lower - upper > 64 * max(ulp(lower), ulp(upper))
    result.update(applicable=True, status='PHYSICALLY_INFEASIBLE' if no_overlap else 'NECESSARY_CHECK_PASSED',
        applicability_reason='native water coolant and compatible prescribed temperature pair',
        inlet_gas_dew_point_K=td, outlet_water_ratio_max=wo,
        minimum_coolant_duty_W=q_min, high_temperature_heat_available_W=q_hot,
        coolant_mass_flow_min_kg_s=lower, coolant_mass_flow_max_hot_kg_s=upper,
        coolant_enthalpy_rise_J_kg=dh_total, coolant_hot_enthalpy_rise_J_kg=dh_hot,
        no_overlap=no_overlap)
    if no_overlap:
        raise PhysicalInfeasibilityError(result)
    return result
