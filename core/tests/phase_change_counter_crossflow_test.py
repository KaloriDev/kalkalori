# SPDX-License-Identifier: GPL-3.0-only
"""Public synthetic wet topology verification; no experimental validation."""
from dataclasses import replace
from math import isnan

import pytest

from core import BulkMeanAnalogyWetCoilProvider, WetCoilSolverOptions, WetCoilProviderUnsupportedError
from core.geometry import BareTube, TubeBundle
from core.models.bare_tube import BareTubeHeatExchanger
from core.models.simulation import HXSideInput
from core.models.heat_balance import BalanceSideSpec
from core.phase_change.capability import detect_phase_change_capability
from core.phase_change.wet_gas_enthalpy import WetGasEnthalpyEvaluator
from core.phase_change.types import PhaseChangeMode
from core.properties.gas_mixture import GasMixturePropertyProvider, gas_mixture_from_dry_composition_and_water_ratio
from core.properties.water import IAPWS97WaterSteamProvider


PROVIDER = BulkMeanAnalogyWetCoilProvider()
OPTIONS = WetCoilSolverOptions(timeout_s=300.)


def case(n=2, W=.018, *, carrier=None, liquid_mass=.10, cold=282., hot=310., **geometry):
    # Independent synthetic geometry and operating states, chosen only for
    # numerical coverage. They do not represent any engineering project.
    tube = BareTube(D_i=.012, D_o=.016, length_effective=.4, length_total=.4, wall_k=25.)
    data = dict(tube=tube, n_rows=4*n, n_tubes_per_row=8., pitch_transverse=.04,
                pitch_longitudinal=.035, layout='staggered', n_passes_tube=2*n,
                n_passes_transverse=2, flow_arrangement='auto')
    data.update(geometry)
    hx = BareTubeHeatExchanger(TubeBundle(**data))
    a = HXSideInput(IAPWS97WaterSteamProvider(), liquid_mass, cold, 2e5,
                    phase_change_mode=PhaseChangeMode.DISABLED)
    gas = GasMixturePropertyProvider(gas_mixture_from_dry_composition_and_water_ratio(
        carrier or {'N2': .79, 'O2': .21}, water_ratio=W, dry_basis='mole'))
    b = HXSideInput(gas, .12*(1+W), hot, 101325.)
    return hx, a, b


def simulate(hx, a, b, **kwargs):
    return hx.simulate(a, b, wet_coil_provider=PROVIDER, wet_solver_options=OPTIONS, **kwargs)


def assert_balances(hx, a, b, r):
    cap = detect_phase_change_capability(b.provider)
    evaluator = WetGasEnthalpyEvaluator(b.p, cap)
    pc = r.outside_phase_change
    qliquid = a.m_dot*(a.provider.full_at(r.T_out_inside, a.p).h
                      -a.provider.full_at(a.T_in, a.p).h)
    gasheat = b.m_dot/(1+cap.W_in)*(evaluator.enthalpy(b.T_in, cap.W_in)
               -evaluator.enthalpy(r.T_out_outside, pc.W_out))
    assert abs(gasheat-qliquid-pc.H_drain) < OPTIONS.energy_tolerance_W
    assert abs(qliquid-r.q) < OPTIONS.energy_tolerance_W
    assert pc.m_dot_water_vapor_in-pc.m_dot_water_vapor_out == pytest.approx(pc.m_dot_condensate, abs=1e-10)
    assert pc.m_dot_gas_in-pc.m_dot_gas_out == pytest.approx(pc.m_dot_condensate, abs=1e-10)
    assert sum(s.installed_outside_area for s in r.section_diagnostics) == pytest.approx(hx.bundle.total_outer_area)
    assert sum(s.physical_tubes for s in r.section_diagnostics) == hx.bundle.n_tubes_total
    assert r.section_diagnostics[-1].liquid_inlet.temperature == a.T_in
    assert r.section_diagnostics[0].gas_inlet.temperature == b.T_in
    for j, s in enumerate(r.section_diagnostics):
        assert s.gas_inlet.dry_carrier_mass_flow == pytest.approx(b.m_dot/(1+cap.W_in))
        assert s.liquid_inlet.mass_flow == a.m_dot
        assert s.gas_outlet.humidity_ratio <= s.gas_inlet.humidity_ratio
        assert s.condensate >= 0
        assert abs(s.energy_residual_W) < OPTIONS.energy_tolerance_W
        assert s.gas_inlet.enthalpy_basis == 'kg_dry_carrier'
        # Every non-condensing species retains its dry-carrier mole ratio.
        fractions = dict(s.gas_outlet.composition)
        drysum = sum(fractions[k] for k in cap.dry_mole_fractions)
        assert {k:fractions[k]/drysum for k in cap.dry_mole_fractions} == pytest.approx(cap.dry_mole_fractions)
        if j:
            previous = r.section_diagnostics[j-1]
            assert s.gas_inlet.temperature == previous.gas_outlet.temperature
            assert s.gas_inlet.mass_flow == previous.gas_outlet.mass_flow
            assert abs(s.liquid_outlet.specific_enthalpy-previous.liquid_inlet.specific_enthalpy)*a.m_dot < OPTIONS.energy_tolerance_W


@pytest.mark.parametrize('n', [2,3,6])
@pytest.mark.parametrize('carrier', [None, {'N2':.74, 'O2':.12, 'CO2':.14}], ids=['humid_air','combustion_carrier'])
def test_real_provider_mass_species_energy_and_order(n, carrier):
    hx, a, b = case(n, carrier=carrier)
    r = simulate(hx, a, b)
    assert r.converged and r.outside_phase_change.active
    assert r.n_thermal_sections == n
    assert_balances(hx, a, b, r)
    assert isnan(r.UA) and isnan(r.U_mean) and isnan(r.EMTD)
    assert r.F_equivalent is None
    assert r.wet_coil_diagnostics['pressure_drop_basis'] == 'whole_installed_bank_dry_reference'
    assert not r.wet_coil_diagnostics['wet_pressure_drop_supported']


def test_one_section_forward_matches_existing_crossflow():
    from core.phase_change.counter_crossflow import simulate_sections
    from core.phase_change.integration import PhaseChangeSettings
    from core.heat_transfer.wet_coil_solver import _solve_budget
    hx, a, b = case(1)
    baseline = simulate(hx, a, b)
    explicit_auto = simulate(hx, a, b, flow_arrangement='auto')
    assert explicit_auto.q == baseline.q
    composed = simulate_sections(hx, a, b, provider=PROVIDER,
        settings=PhaseChangeSettings(), context=_solve_budget(OPTIONS))
    assert (composed.q, composed.T_out_inside, composed.T_out_outside,
            composed.outside_phase_change.W_out) == pytest.approx(
        (baseline.q, baseline.T_out_inside, baseline.T_out_outside, baseline.outside_phase_change.W_out), rel=2e-5, abs=1e-7)


def test_rating_simulation_independent_round_trip():
    hx, a, b = case(2)
    predicted = simulate(hx, a, b, surface_margin=.2)
    inside = BalanceSideSpec(a.provider, a.p, a.m_dot, a.T_in)
    outside = BalanceSideSpec(b.provider, b.p, b.m_dot, b.T_in, predicted.T_out_outside)
    rating = hx.rate(inside, outside, wet_coil_provider=PROVIDER, wet_solver_options=OPTIONS,
                     Q=predicted.q, include_simulation=True)
    assert rating.A_required == pytest.approx(hx.bundle.total_outer_area/1.2, rel=2e-5)
    assert rating.Q_required == pytest.approx(predicted.q, abs=.05)
    assert rating.Q_achievable == rating.simulation.q == predicted.Q_full
    # Independently re-run; no reuse of Rating's trial cache.
    recovered = simulate(hx, a, b, surface_margin=rating.overdesign_factor)
    assert recovered.T_out_inside == pytest.approx(predicted.T_out_inside, abs=1e-4)
    assert recovered.outside_water_ratio_out == pytest.approx(predicted.outside_water_ratio_out, abs=1e-7)
    assert_balances(hx, a, b, recovered)


def test_default_active_source_profile_is_not_relabelled_crossflow():
    hx, a, b = case()
    with pytest.raises(WetCoilProviderUnsupportedError, match='counterflow physical contract'):
        hx.simulate(a, b, wet_solver_options=OPTIONS)


def test_default_dry_capable_gas_matches_existing_dry_auto():
    hx, a, b = case(W=.001)
    dry = hx.simulate(a, replace(b, phase_change_mode=PhaseChangeMode.DISABLED))
    auto = hx.simulate(a, b)
    assert (auto.q, auto.T_out_inside, auto.T_out_outside, auto.UA) == (
            dry.q, dry.T_out_inside, dry.T_out_outside, dry.UA)
    assert not auto.outside_phase_change.active
    assert auto.outside_phase_change.mode == PhaseChangeMode.AUTO


def test_bulk_provider_classifies_local_dry_and_unequal_sections():
    hx, a, b = case(W=.001, n_rows=6, n_tubes_per_row=8.5, row_parity_mode='continuous')
    r = simulate(hx, a, b)
    assert all(s.regime == 'DRY' for s in r.section_diagnostics)
    assert r.section_diagnostics[0].installed_outside_area != r.section_diagnostics[1].installed_outside_area
    assert_balances(hx, a, b, r)


def test_nonexact_partition_keeps_explicit_legacy_override():
    hx, a, b = case(n_rows=7)
    with pytest.raises(ValueError, match='exact physical row'):
        simulate(hx, a, b)
    explicit = simulate(hx, a, b, flow_arrangement='crossflow')
    assert explicit.converged and not explicit.section_diagnostics


def test_larger_builtin_transport_has_no_arbitrary_section_limit():
    hx,a,b=case(12)
    r = simulate(hx,a,b)
    assert r.n_thermal_sections == 12
    assert_balances(hx,a,b,r)


def test_dry_screen_preserves_explicit_auto_override():
    hx,a,b=case(W=.001,flow_arrangement='counterflow')
    dry=hx.simulate(a,replace(b,phase_change_mode=PhaseChangeMode.DISABLED),flow_arrangement='auto')
    resolved=hx.simulate(a,b,flow_arrangement='auto')
    assert resolved.n_thermal_sections == 2
    assert resolved.q == dry.q and resolved.UA == dry.UA


def test_external_provider_opt_in_preserves_context_geometry_and_serial_flow():
    class ExternalProvider:
        model_id = 'synthetic_section_adapter'
        model_name = 'Public synthetic external adapter'
        source = 'Independent provider plumbing fixture'
        applicability = 'Delegates unchanged public Bulk-Mean physics'
        supports_simulation = True
        supports_rating = False
        supports_crossflow_sections = True

        def __init__(self):
            self.calls = []

        def is_applicable(self, *args, **kwargs):
            return PROVIDER.is_applicable(*args, **kwargs)

        def simulate(self, hx, inside, outside, *, context, **options):
            self.calls.append((hx.bundle, inside, outside, context))
            return PROVIDER.simulate(hx, inside, outside, context=context, **options)

    hx, a, b = case(W=.001)
    provider = ExternalProvider()
    r = hx.simulate(a, b, wet_coil_provider=provider, wet_solver_options=OPTIONS)
    assert provider.calls
    budget = provider.calls[0][3]
    assert all(c[3] is budget for c in provider.calls)
    assert all(c[0].n_rows == 4 and c[0].n_sections_longitudinal == 1 for c in provider.calls)
    assert all(c[1].m_dot == a.m_dot and c[2].m_dot == pytest.approx(b.m_dot) for c in provider.calls)
    assert r.wet_coil_diagnostics['provider']['model_id'] == provider.model_id
    assert_balances(hx,a,b,r)


def test_unsupported_rating_inputs_and_shared_timeout_are_explicit():
    from core import WetCoilTimeoutError
    hx,a,b=case()
    si=BalanceSideSpec(a.provider,a.p,None,a.T_in)
    so=BalanceSideSpec(b.provider,b.p,b.m_dot,b.T_in,300.)
    with pytest.raises(ValueError,match='inside.m_dot or inside.T_out'):
        hx.rate(si,so,wet_coil_provider=PROVIDER)
    with pytest.raises(ValueError,match='positive and finite'):
        hx.rate(BalanceSideSpec(a.provider,a.p,a.m_dot,a.T_in),so,Q=-1.,wet_coil_provider=PROVIDER)
    with pytest.raises(WetCoilTimeoutError):
        hx.simulate(a,b,wet_coil_provider=PROVIDER,
                    wet_solver_options=WetCoilSolverOptions(timeout_s=1e-9))
