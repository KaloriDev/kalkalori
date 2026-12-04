# SPDX-License-Identifier: GPL-3.0-only
"""Independent synthetic inverse, property parity and transport-boundary checks."""
from dataclasses import replace
from unittest.mock import patch

import pytest

from core.tests.phase_change_counter_crossflow_test import case, PROVIDER, OPTIONS, assert_balances
from core.models.heat_balance import BalanceSideSpec
from core.phase_change.counter_crossflow import simulate_sections
from core.phase_change.integration import PhaseChangeSettings
from core.heat_transfer.wet_coil_solver import _solve_budget
from core.properties._operation_cache import section_property_scope, _active


@pytest.mark.parametrize('scale,unknown_mass,backend', [
    (1.3, False, 'iapws'), (.8, True, 'iapws'), (1.3, True, 'iapws'), (1.3, True, 'coolprop')])
def test_required_area_and_coupled_coolant_flow(scale, unknown_mass, backend):
    hx, a, b = case()
    if backend == 'coolprop':
        from core.properties.coolprop_backend import CoolPropFluidProvider
        from core.models.simulation import HXSideInput
        a = HXSideInput(CoolPropFluidProvider('Water'),a.m_dot,a.T_in,a.p,
                        phase_change_mode=a.phase_change_mode)
    forward = simulate_sections(hx, a, b, provider=PROVIDER, settings=PhaseChangeSettings(),
        context=_solve_budget(OPTIONS), area_scale=scale, _assemble_result=False)
    inside = BalanceSideSpec(a.provider, a.p, None if unknown_mass else a.m_dot,
                            a.T_in, forward.T_out_inside if unknown_mass else None)
    outside = BalanceSideSpec(b.provider, b.p, b.m_dot, b.T_in, forward.T_out_outside)
    original = hx.bundle
    with patch.object(hx, 'solve', wraps=hx.solve) as hydraulic_snapshots:
        result = hx.rate(inside, outside, wet_coil_provider=PROVIDER,
                         wet_solver_options=OPTIONS, include_simulation=True, Q=forward.q)
    # One required-process report and one installed-geometry report. Inverse
    # trials and interface iterations never evaluate the combined snapshot.
    assert hydraulic_snapshots.call_count == 2
    assert hx.bundle is original
    assert result.closed_balance.inside.m_dot == pytest.approx(a.m_dot, rel=3e-5)
    assert result.A_required == pytest.approx(hx.bundle.total_outer_area*scale, rel=3e-5)
    assert result.A_o == hx.bundle.total_outer_area
    assert result.overdesign_factor == pytest.approx(1/scale-1, abs=3e-5)
    assert result.Q_required == pytest.approx(forward.q, abs=.05)
    assert result.Q_achievable == result.simulation.q
    assert result.simulation.q != pytest.approx(result.Q_required, rel=1e-3)
    resolved = replace(a, h_in=None, quality_in=None,
                       m_dot=result.closed_balance.inside.m_dot)
    assert_balances(hx, resolved, b, result.simulation)
    # A new thermal solve, independent of the inverse cache, checks the
    # required-area state. Installed hydraulics remain the original bundle.
    recovered = simulate_sections(hx, resolved, b, provider=PROVIDER,
        settings=PhaseChangeSettings(), context=_solve_budget(OPTIONS),
        area_scale=result.A_required/result.A_o, _assemble_result=False)
    assert recovered.T_out_inside == pytest.approx(forward.T_out_inside, abs=1e-4)
    assert recovered.T_out_outside == pytest.approx(forward.T_out_outside, abs=1e-4)
    assert recovered.records[-1].gas_outlet.humidity_ratio == pytest.approx(
        forward.records[-1].gas_outlet.humidity_ratio, abs=1e-7)


def test_local_iteration_does_not_evaluate_hydraulics_or_public_simulation():
    hx, a, b = case()
    with patch.object(type(hx), 'solve', side_effect=AssertionError('hydraulics in local transport')):
        with patch.object(type(PROVIDER), 'simulate', side_effect=AssertionError('whole-operation provider')):
            result = simulate_sections(hx, a, b, provider=PROVIDER,
                settings=PhaseChangeSettings(), context=_solve_budget(OPTIONS), _assemble_result=False)
    assert result.q > 0 and result.records[-1].gas_outlet.humidity_ratio < result.capability.W_in


def test_finned_local_transport_retains_native_radial_surface():
    from core.geometry import CircularFinnedTube
    hx, a, b = case()
    tube = CircularFinnedTube(core_tube=hx.bundle.tube, D_root=.016, D_fin=.026,
        fin_thickness_root=.0004, fin_thickness_tip=.0004, fin_pitch=.003, fin_k=190.)
    hx.bundle = replace(hx.bundle, tube=tube,
                        pitch_longitudinal=hx.bundle.pitch_transverse*3**.5/2)
    result = simulate_sections(hx, a, b, provider=PROVIDER,
        settings=PhaseChangeSettings(), context=_solve_budget(OPTIONS), _assemble_result=False)
    surfaces = [s.wet_finned_surface for s in result.records if s.condensate > 0]
    assert surfaces
    for surface in surfaces:
        assert surface.m_dot_condensate > 0
        assert surface.Q_total == pytest.approx(surface.Q_primary_total+surface.Q_fin_total)
        assert abs(surface.energy_balance_error) < .01
        assert surface.fin_base_temperature <= surface.fin_tip_temperature


def test_condensation_can_begin_after_a_dry_section():
    hx, a, b = case(3, W=.011, hot=330.)
    result = hx.simulate(a, b, wet_coil_provider=PROVIDER, wet_solver_options=OPTIONS)
    assert result.section_diagnostics[0].condensate == 0
    assert any(s.condensate > 0 for s in result.section_diagnostics[1:])
    assert all(s.outside_physical_htc > 0 for s in result.section_diagnostics)
    assert_balances(hx, a, b, result)


def test_high_effectiveness_mean_uses_transport_field_bounds():
    # The former two-point crossflow proxy excluded a valid area mean.
    # The corrected native field criterion must also close whole-HX balances.
    hx, a, b = case(3, liquid_mass=.006)
    result = hx.simulate(a, b, wet_coil_provider=PROVIDER, wet_solver_options=OPTIONS)
    assert result.converged
    assert_balances(hx, a, b, result)


def test_native_transport_field_domain_rejection_is_preserved():
    hx, a, b = case()
    # An inconsistent field still fails at the native physical gate; the
    # correction neither removes the containment check nor widens a tolerance.
    with patch('core.phase_change.bulk_mean_closure.outside_crossflow_wall_samples',
               return_value=((280.,310.,280.),(280.,310.,281.))):
        with pytest.raises(ValueError, match='does not contain the solved global wall mean'):
            hx.simulate(a, b, wet_coil_provider=PROVIDER, wet_solver_options=OPTIONS)


@pytest.mark.parametrize('backend', ['iapws', 'coolprop'])
def test_sensible_water_interface_bounds_exclude_latent_enthalpy(backend):
    from core.properties.coolprop_backend import CoolPropFluidProvider
    from core.properties.water import IAPWS97WaterSteamProvider, water_saturation_temperature
    from core.models.simulation import HXSideInput
    hx, a, b = case(hot=430.)
    provider = IAPWS97WaterSteamProvider() if backend == 'iapws' else CoolPropFluidProvider('Water')
    a = HXSideInput(provider, a.m_dot, a.T_in, a.p, phase_change_mode=a.phase_change_mode)
    class BoundsChecked(Exception):
        pass
    def inspect(*args, enthalpy_bounds, **kwargs):
        native_inlet_h = provider.full_at(a.T_in, a.p).h
        upper_temperature = provider.temperature_from_h_p(native_inlet_h+enthalpy_bounds[1], a.p)
        saturation = (provider.saturation_temperature(a.p) if backend == 'coolprop'
                      else water_saturation_temperature(a.p))
        assert a.T_in < upper_temperature < saturation
        raise BoundsChecked
    with patch('core.phase_change.counter_crossflow.solve_section_network', side_effect=inspect):
        with pytest.raises(BoundsChecked):
            simulate_sections(hx, a, b, provider=PROVIDER, settings=PhaseChangeSettings(),
                              context=_solve_budget(OPTIONS), _assemble_result=False)


def test_coolprop_water_local_condensation_keeps_its_sensible_backend():
    from core.properties.coolprop_backend import CoolPropFluidProvider
    from core.models.simulation import HXSideInput
    hx, a, b = case(hot=430., W=.03)
    provider = CoolPropFluidProvider('Water')
    a = HXSideInput(provider, a.m_dot, a.T_in, a.p, phase_change_mode=a.phase_change_mode)
    result = simulate_sections(hx, a, b, provider=PROVIDER,
        settings=PhaseChangeSettings(), context=_solve_budget(OPTIONS), _assemble_result=False)
    qliquid = a.m_dot*(provider.full_at(result.T_out_inside, a.p).h-provider.full_at(a.T_in,a.p).h)
    assert abs(qliquid-result.q) < OPTIONS.energy_tolerance_W
    assert any(s.condensate > 0 for s in result.records)
    assert all(s.liquid_outlet.temperature < provider.saturation_temperature(a.p) for s in result.records)


@pytest.mark.parametrize('humidity', [.001, .018, .15])
def test_scoped_exact_transport_properties_match_original_backend(humidity):
    hx, a, b = case(W=humidity)
    temperatures = (282., 310., 440.)
    expected = [b.provider.at(t, b.p) for t in temperatures]
    @section_property_scope
    def evaluate():
        return [b.provider.at(t, b.p) for t in temperatures]
    assert _active.get() is None
    actual = evaluate()
    assert _active.get() is None
    for lhs, rhs in zip(actual, expected):
        for field in ('rho', 'mu', 'k', 'cp'):
            assert getattr(lhs, field) == pytest.approx(getattr(rhs, field), rel=2e-12)
    with pytest.raises(ValueError):
        section_property_scope(lambda: b.provider.at(-1., b.p))()
    assert _active.get() is None


def test_infeasible_target_rejected_without_changing_inputs():
    hx, a, b = case()
    inside = BalanceSideSpec(a.provider, a.p, None, a.T_in, b.T_in+1)
    outside = BalanceSideSpec(b.provider, b.p, b.m_dot, b.T_in, 300.)
    with pytest.raises(ValueError, match='between'):
        hx.rate(inside, outside, wet_coil_provider=PROVIDER)
    assert inside.m_dot is None


def test_conflicting_duty_rejected_before_hydraulic_reporting():
    hx, a, b = case()
    forward = simulate_sections(hx, a, b, provider=PROVIDER,
        settings=PhaseChangeSettings(), context=_solve_budget(OPTIONS), _assemble_result=False)
    inside = BalanceSideSpec(a.provider, a.p, a.m_dot, a.T_in)
    outside = BalanceSideSpec(b.provider, b.p, b.m_dot, b.T_in, forward.T_out_outside)
    with patch.object(hx, 'solve', side_effect=AssertionError('Rejected process reported hydraulics')):
        with pytest.raises(ValueError, match='duty conflicts'):
            hx.rate(inside, outside, Q=forward.q*2, wet_coil_provider=PROVIDER)


def test_joint_inverse_backtracks_invalid_forward_candidates():
    import numpy as np
    from core.phase_change.section_rating import solve_target_pair
    # Independent nonlinear algebraic reference. Newton's first full step
    # crosses an inadmissible domain boundary; the unique positive root is .7.
    rejected = []
    def residual(z):
        if z[0] > 1.:
            rejected.append(tuple(z))
            raise ValueError('Synthetic forward-domain exclusion')
        return [z[0]**2-.49, z[1]+z[0]-1.4]
    solved = solve_target_pair(residual, [.1, 0.], bounds=([0.,-3.],[3.,3.]),
        tolerance=1e-8, context=_solve_budget(OPTIONS))
    assert solved == pytest.approx([.7,.7], abs=1e-8)
    # A separate start verifies recovery from an inadmissible initial area.
    solved = solve_target_pair(residual, [2.,0.], bounds=([0.,-3.],[3.,3.]),
        tolerance=1e-8, context=_solve_budget(OPTIONS))
    assert rejected and np.max(np.abs(residual(solved))) < 1e-8
