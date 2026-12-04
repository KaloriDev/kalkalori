# SPDX-License-Identifier: GPL-3.0-only
"""Independent synthetic thermodynamic and authorization acceptance cases."""
from dataclasses import replace
from unittest.mock import patch

import pytest

from core import PhysicalInfeasibilityError, ElmahdyMitalasWetCoilProvider
from core.models.heat_balance import BalanceSideSpec
from core.phase_change.feasibility import condensation_pinch_preflight
from core.tests.phase_change_counter_crossflow_test import case, PROVIDER, OPTIONS


def targets(coolant_out=360., gas_in=370., backend='iapws'):
    hx, a, b = case(W=.06, hot=gas_in, cold=290.)
    if backend == 'coolprop':
        from core.properties.coolprop_backend import CoolPropFluidProvider
        a = replace(a, provider=CoolPropFluidProvider('Water'), h_in=None, quality_in=None)
    return hx, BalanceSideSpec(a.provider, a.p, None, a.T_in, coolant_out), BalanceSideSpec(
        b.provider, b.p, b.m_dot, b.T_in, 310.)


@pytest.mark.parametrize('backend', ['iapws', 'coolprop'])
@pytest.mark.parametrize('provider', [None, PROVIDER])
def test_internal_pinch_rejected_before_forward_or_inverse(backend, provider):
    hx, a, b = targets(backend=backend)
    with (patch('core.phase_change.counter_crossflow.simulate_sections', side_effect=AssertionError('forward')),
          patch('core.phase_change.wet_coil_integration.forward_wet_process', side_effect=AssertionError('forward'))):
        with pytest.raises(PhysicalInfeasibilityError, match='internal thermal pinch') as caught:
            hx.rate(a, b, wet_coil_provider=provider, allow_wet_counterflow_approximation=True)
    d = caught.value.diagnostics
    assert d['applicable'] and d['no_overlap'] and not d['sufficient']
    assert b.T_out < d['inlet_gas_dew_point_K'] < a.T_out
    assert d['coolant_mass_flow_min_kg_s'] > d['coolant_mass_flow_max_hot_kg_s']
    assert a.m_dot is None and (a.T_in, a.T_out, b.T_in, b.T_out) == (290., 360., 370., 310.)


@pytest.mark.parametrize('backend', ['iapws', 'coolprop'])
def test_nonempty_bounds_are_only_necessary_and_scale_with_gas_flow(backend):
    hx, a, b = targets(coolant_out=340., backend=backend)
    d = condensation_pinch_preflight(a, b)
    assert d['status'] == 'NECESSARY_CHECK_PASSED' and not d['sufficient']
    for mass in (b.m_dot/3, b.m_dot*2):
        changed = condensation_pinch_preflight(a, replace(b, m_dot=mass))
        for key in ('coolant_mass_flow_min_kg_s', 'coolant_mass_flow_max_hot_kg_s'):
            assert changed[key] == pytest.approx(d[key]*mass/b.m_dot, rel=1e-12)
    # Raising the high-temperature sensible supply removes this particular
    # contradiction; a finite-area design is still not promised.
    _, a, b = targets(gas_in=480., backend=backend)
    assert condensation_pinch_preflight(a, b)['status'] == 'NECESSARY_CHECK_PASSED'


@pytest.mark.parametrize('change', ['disabled', 'no_outlet', 'above_dew', 'unsupported_coolant', 'boiling'])
def test_preflight_has_a_narrow_applicability_contract(change):
    hx, a, b = targets()
    if change == 'disabled':
        from core.phase_change.types import PhaseChangeMode
        b = replace(b, phase_change_mode=PhaseChangeMode.DISABLED)
    elif change == 'no_outlet':
        b = replace(b, T_out=None)
    elif change == 'above_dew':
        b = replace(b, T_out=330.)
    elif change == 'unsupported_coolant':
        from core.properties.fluids import ConstantPropertyProvider
        from core.properties.common import FluidTransportProperties
        a = replace(a, provider=ConstantPropertyProvider(FluidTransportProperties(rho=1000., cp=4200., mu=.001, k=.6)),
                    h_in=None, h_out=None)
    else:
        # A saturated outlet explicitly changes the coolant process family.
        a = BalanceSideSpec(a.provider, a.p, None, 290., quality_out=.5)
    d = condensation_pinch_preflight(a, b)
    assert not d['applicable'] and d['status'] == 'NOT_APPLICABLE'


def test_native_preflight_does_not_assume_an_external_provider_process_contract():
    from core import WetCoilProviderUnsupportedError
    class DifferentProcess(ElmahdyMitalasWetCoilProvider):
        def is_applicable(self, *args, **kwargs):
            return False
    hx, a, b = targets()
    with patch('core.phase_change.feasibility.condensation_pinch_preflight',
               side_effect=AssertionError('native assumptions imposed on external physics')):
        with pytest.raises(WetCoilProviderUnsupportedError, match='not applicable'):
            hx.rate(a, b, wet_coil_provider=DifferentProcess())


def test_approximation_permission_does_not_replace_an_external_global_provider():
    from core import WetCoilProviderUnsupportedError
    class DifferentGlobal(ElmahdyMitalasWetCoilProvider):
        pass
    hx, a, b = targets()
    with patch('core.phase_change.wet_coil_integration._run_elmahdy',
               side_effect=AssertionError('substituted native global provider')):
        with pytest.raises(WetCoilProviderUnsupportedError, match='counterflow physical contract'):
            hx.rate(a, b, wet_coil_provider=DifferentGlobal(), allow_wet_counterflow_approximation=True)


def test_authorized_global_approximation_matches_explicit_legacy_and_keeps_circuit():
    hx, a, b = case()
    bundle = hx.bundle
    explicit = hx.simulate(a, b, flow_arrangement='counterflow', wet_solver_options=OPTIONS)
    result = hx.simulate(a, b, allow_wet_counterflow_approximation=True, wet_solver_options=OPTIONS)
    assert (result.q, result.T_out_inside, result.T_out_outside, result.outside_water_ratio_out) == pytest.approx(
        (explicit.q, explicit.T_out_inside, explicit.T_out_outside, explicit.outside_water_ratio_out), rel=1e-12)
    assert hx.bundle is bundle
    assert result.final_result.tube_side_hydraulic == explicit.final_result.tube_side_hydraulic
    assert result.final_result.outside_side_hydraulic == explicit.final_result.outside_side_hydraulic
    assert not result.section_diagnostics
    d = result.wet_coil_diagnostics
    assert d['effective_thermal_topology'] == 'counterflow'
    assert d['requested_n_thermal_sections'] == 2
    assert not d['section_resolved_wet_results']
    assert d['provider']['model_id'] == ElmahdyMitalasWetCoilProvider().model_id
    assert any(w.code == 'WET_AUTO_COUNTERFLOW_APPROXIMATION' for w in result.warnings)


@pytest.mark.parametrize('mode', ['simulation', 'rating'])
def test_authorization_preserves_exact_dry_auto(mode):
    hx, a, b = case(W=.001)
    if mode == 'rating':
        dry = hx.simulate(a, b)
        a = BalanceSideSpec(a.provider, a.p, a.m_dot, a.T_in)
        b = BalanceSideSpec(b.provider, b.p, b.m_dot, b.T_in, dry.T_out_outside)
        first = hx.rate(a, b)
        second = hx.rate(a, b, allow_wet_counterflow_approximation=True)
        assert (first.Q_required, first.UA_required, first.A_required) == (second.Q_required, second.UA_required, second.A_required)
    else:
        first = hx.simulate(a, b)
        second = hx.simulate(a, b, allow_wet_counterflow_approximation=True)
        assert (first.q, first.UA, first.T_out_inside, first.T_out_outside) == (second.q, second.UA, second.T_out_inside, second.T_out_outside)
    assert not second.outside_phase_change.active
    assert not (second.wet_coil_diagnostics or {}).get('wet_counterflow_approximation_authorized')


def test_authorization_does_not_change_explicit_provider_or_legacy_selection():
    hx, a, b = case()
    result = hx.simulate(a, b, wet_coil_provider=PROVIDER, allow_wet_counterflow_approximation=True, wet_solver_options=OPTIONS)
    assert result.section_diagnostics
    assert result.wet_coil_diagnostics['qualification'] == 'ENGINEERING_ESTIMATE'
    result = hx.simulate(a, b, flow_arrangement='counterflow', allow_wet_counterflow_approximation=True, wet_solver_options=OPTIONS)
    assert not result.wet_coil_diagnostics.get('wet_counterflow_approximation_authorized')


def test_finned_sections_need_separate_experimental_authorization():
    from core import WetCoilProviderUnsupportedError
    from core.geometry import CircularFinnedTube
    hx, a, b = case()
    from core.heat_transfer.outside_provider import OutsideProviderPolicy
    hx.outside_provider_policy = OutsideProviderPolicy(allow_engineering_estimates=True)
    hx.bundle = replace(hx.bundle, tube=CircularFinnedTube(core_tube=hx.bundle.tube,
        D_root=.016, D_fin=.026, fin_thickness_root=.0004, fin_thickness_tip=.0004,
        fin_pitch=.003, fin_k=190.), pitch_longitudinal=hx.bundle.pitch_transverse*3**.5/2)
    with pytest.raises(WetCoilProviderUnsupportedError, match='allow_experimental_wet_sections'):
        hx.simulate(a, b, wet_coil_provider=PROVIDER)
    with pytest.raises(ValueError, match='variable-mass hydraulic scope'):
        hx.simulate(a, b, wet_coil_provider=PROVIDER, allow_experimental_wet_sections=True, wet_solver_options=OPTIONS)
    result = hx.simulate(a, b, wet_coil_provider=PROVIDER, allow_experimental_wet_sections=True,
                         finned_pressure_drop_provider='robinson_briggs_1966', wet_solver_options=OPTIONS)
    assert result.wet_coil_diagnostics['qualification'] == 'EXPERIMENTAL'
    assert not result.wet_coil_diagnostics['wet_topology_accuracy_validated']


def test_strict_source_mode_keeps_approximation_rejected():
    from core import WetCoilProviderUnsupportedError
    hx, a, b = case()
    hx.strict_source_domain = True
    with pytest.raises(WetCoilProviderUnsupportedError, match='non-strict source'):
        hx.simulate(a, b, allow_wet_counterflow_approximation=True)


@pytest.mark.parametrize('unknown_flow', [False, True])
def test_authorized_rating_and_independent_installed_simulation(unknown_flow):
    hx, a, b = case()
    # This low-temperature synthetic inverse is weakly sensitive to coolant
    # flow. Request tighter numerical outlet accuracy for its round trip;
    # retain the normal operation-wide budget and all physical tolerances.
    controls = replace(OPTIONS, outlet_temperature_tolerance_K=1e-5)
    forward = hx.simulate(a, b, flow_arrangement='counterflow', wet_solver_options=controls)
    inside = BalanceSideSpec(a.provider, a.p, None if unknown_flow else a.m_dot,
                            a.T_in, forward.T_out_inside if unknown_flow else None)
    outside = BalanceSideSpec(b.provider, b.p, b.m_dot, b.T_in, forward.T_out_outside)
    result = hx.rate(inside, outside, allow_wet_counterflow_approximation=True,
                     include_simulation=True, wet_solver_options=controls)
    assert result.A_required == pytest.approx(hx.bundle.total_outer_area, rel=2e-4)
    assert result.closed_balance.inside.m_dot == pytest.approx(a.m_dot, rel=2e-4)
    assert result.closed_balance.outside.T_out == pytest.approx(forward.T_out_outside, abs=controls.outlet_temperature_tolerance_K)
    if unknown_flow:
        assert result.closed_balance.inside.T_out == pytest.approx(forward.T_out_inside, abs=controls.outlet_temperature_tolerance_K)
    assert result.Q_required == pytest.approx(forward.q, abs=OPTIONS.energy_tolerance_W)
    assert result.simulation.q == pytest.approx(forward.q, abs=OPTIONS.energy_tolerance_W)
    assert not result.section_diagnostics and not result.simulation.section_diagnostics
    assert result.simulation.wet_coil_diagnostics['effective_thermal_topology'] == 'counterflow'
