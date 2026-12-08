# SPDX-License-Identifier: GPL-3.0-only
"""Independent synthetic end-to-end opt-in and thermal-result parity."""
from dataclasses import replace
from types import SimpleNamespace
import pytest

from core import (CondensateManagementOptions, LiquidProperties, PhysicalOrientation,
                  EdgeAssumptions, assess_condensate_result)
from core.condensate.integration import accepted_condensate_state
from core.geometry import BareTube, TubeBundle, TubeOrientation
from core.models.bare_tube import BareTubeHeatExchanger
from core.models.simulation import HXSideInput
from core.models.heat_balance import BalanceSideSpec
from core.properties.common import FluidTransportProperties
from core.properties.fluids import ConstantPropertyProvider


def exchanger():
    tube = BareTube(.019, .023, 1.1, 1., 45., tube_orientation=TubeOrientation.HORIZONTAL)
    bundle = TubeBundle(tube, 8, 7, .065, .055, 'staggered', 1, flow_arrangement='counterflow')
    return BareTubeHeatExchanger(bundle)


def providers():
    liquid = ConstantPropertyProvider(FluidTransportProperties(rho=987., mu=.0008, k=.58, cp=3900.))
    gas = ConstantPropertyProvider(FluidTransportProperties(rho=1.15, mu=1.9e-5, k=.032, cp=1070.))
    return liquid, gas


def options():
    return CondensateManagementOptions(liquid=LiquidProperties(987., .0008, .066),
        orientation=PhysicalOrientation.gas_flow('horizontal'), external_liquid_mass_flow=.001,
        edge=EdgeAssumptions(feed_fraction=.5), include_alternatives=False)


@pytest.mark.parametrize('selection', [None, 'disabled'])
def test_disabled_mode_never_calls_assessment(selection, monkeypatch):
    from core.condensate import integration
    monkeypatch.setattr(integration, 'assess_condensate_result', lambda *a, **k: pytest.fail('disabled assessment ran'))
    hx = exchanger(); liquid, gas = providers()
    inside = HXSideInput(liquid, 1.1, 295., 101325.)
    outside = HXSideInput(gas, 2.4, 470., 101325.)
    result = hx.simulate(inside, outside, condensate_management=selection)
    assert result.condensate_management is None


def test_authorization_and_selector_checked_before_thermal_work():
    hx = exchanger()
    with pytest.raises(ValueError, match='authorization'):
        hx.simulate(None, None, condensate_management=options())
    with pytest.raises(TypeError, match='condensate_management'):
        hx.rate(None, None, condensate_management='unknown', allow_condensate_engineering_estimates=True)


def test_selected_assessment_preserves_every_native_physical_output():
    hx = exchanger(); liquid, gas = providers()
    inside = HXSideInput(liquid, 1.1, 295., 101325.)
    outside = HXSideInput(gas, 2.4, 470., 101325.)
    native = hx.simulate(inside, outside)
    selected = hx.simulate(inside, outside, condensate_management=options(),
                            allow_condensate_engineering_estimates=True)
    for key in ('q', 'T_out_inside', 'T_out_outside', 'inside_alfa_mean', 'outside_alfa_mean',
                'U_mean', 'UA', 'outside_dp_drag', 'outside_dp_acceleration'):
        assert getattr(native, key) == getattr(selected, key), key
    assert native.thermal_state == selected.thermal_state
    assert native.outside_phase_change == selected.outside_phase_change
    assert native.inside_phase_change == selected.inside_phase_change
    assert selected.condensate_management.availability.status == 'EXTERNAL_LIQUID'
    assert selected.condensate_management.representative.drainage.values['thickness'] > 0
    assert native.condensate_management is None


def test_rating_and_nested_installed_simulation_have_separate_area_scope():
    hx = exchanger(); liquid, gas = providers()
    inside = BalanceSideSpec(provider=liquid, m_dot=1.1, T_in=295., p=101325.)
    outside = BalanceSideSpec(provider=gas, m_dot=2.4, T_in=470., T_out=430., p=101325.)
    result = hx.rate(inside, outside, include_simulation=True, condensate_management=options(),
                       allow_condensate_engineering_estimates=True)
    rating = result.condensate_management
    installed = result.simulation.condensate_management
    assert rating is not None and installed is not None
    assert 'Rating target' in rating.state.solution_scope
    assert 'Simulation installed' in installed.state.solution_scope
    assert rating.state.installed_area == pytest.approx(installed.state.installed_area)
    assert rating.state.generation_area != pytest.approx(installed.state.generation_area)
    assert rating.state.generated_mass_flow == 0.
    # The existing raw sensible nested driver does not attach phase metadata.
    # Preserve unknown production rather than fabricate an accepted zero.
    assert installed.state.generated_mass_flow is None


def test_existing_result_can_be_assessed_without_resolving_thermal_problem():
    hx = exchanger(); liquid, gas = providers()
    result = hx.simulate(HXSideInput(liquid, 1.1, 295., 101325.), HXSideInput(gas, 2.4, 470., 101325.))
    assessed = assess_condensate_result(result, hx.bundle, options(), allow_engineering_estimates=True)
    assert assessed.state.reference_velocity == result.outside_properties_midpoint.reference_velocity
    assert result.condensate_management is None
    missing = assess_condensate_result(SimpleNamespace(), hx.bundle, options(), allow_engineering_estimates=True)
    assert missing.status == 'UNASSESSED'
    assert missing.availability.status == 'EXTERNAL_LIQUID'
    assert missing.availability.values['total_new_liquid_mass_flow'] is None
    assert 'NATIVE_GAS_STATE_OR_VELOCITY_UNAVAILABLE' in missing.limitations


def test_unknown_liquid_properties_do_not_get_a_room_temperature_fallback():
    hx = exchanger(); liquid, gas = providers()
    result = hx.simulate(HXSideInput(liquid, 1.1, 295., 101325.), HXSideInput(gas, 2.4, 470., 101325.))
    state = accepted_condensate_state(result, hx.bundle, replace(options(), liquid=None))
    assert state.liquid is None
