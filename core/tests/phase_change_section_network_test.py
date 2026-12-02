# SPDX-License-Identifier: GPL-3.0-only
"""Independent synthetic section-network balances and physical partitions."""
import numpy as np
import pytest

from core.geometry.thermal_sections import physical_thermal_sections
from core.heat_transfer.wet_coil_solver import _solve_budget, WetCoilSolverOptions, WetCoilConvergenceError
from core.phase_change.section_network import solve_section_network
from core.phase_change.section_states import SectionState, water_steam_state
from core.tests.counter_crossflow_integration_test import exchanger


@pytest.mark.parametrize('n', [1, 2, 3, 6, 12])
@pytest.mark.parametrize('unequal', [False, True])
def test_interfaces_against_independent_simultaneous_linear_balance(n, unequal):
    # Each synthetic cell exchanges sensible heat with specified (possibly
    # unequal) physical conductance. Solve all gas/liquid nodes simultaneously
    # as a reference, independently of the gas-forward residual iteration.
    gas_in, cold_in, cg, cc = 370., 280., 700., 1100.
    conductance = np.linspace(80., 180., n) if unequal else np.full(n, 130.)
    def march(inlets):
        gas = gas_in
        results, outlets = [], []
        for cold, g in zip(inlets, conductance):
            q = g*(gas-cold)
            gas -= q/cg
            outlet = cold+q/cc
            results.append((gas, outlet, q))
            outlets.append(outlet)
        return results, outlets
    solved = solve_section_network(n, cold_in, march=march,
        enthalpy_bounds=(cold_in, gas_in), tolerance_J_kg=1e-10,
        context=_solve_budget(WetCoilSolverOptions(timeout_s=None)), max_iterations=200)
    def residual(nodes):
        gas = np.r_[gas_in, nodes[:n]]
        cold = np.r_[nodes[n:], cold_in]
        q = conductance*(gas[:-1]-cold[1:])
        return np.r_[cg*(gas[:-1]-gas[1:])-q, cc*(cold[:-1]-cold[1:])-q]
    constant = residual(np.zeros(2*n))
    matrix = np.column_stack([residual(v)-constant for v in np.eye(2*n)])
    reference = np.linalg.solve(matrix, -constant)
    assert np.max(np.abs(residual(reference))) < 1e-7
    assert [r[0] for r in solved.sections] == pytest.approx(reference[:n], abs=1e-9)
    assert [r[1] for r in solved.sections] == pytest.approx(reference[n:], abs=1e-9)
    assert sum(r[2] for r in solved.sections) == pytest.approx(cc*(reference[n]-cold_in), abs=1e-7)


@pytest.mark.parametrize('mode,counts', [('reset', [29,29]), ('continuous', [29,28])])
def test_physical_partition_parity_and_unequal_area(mode, counts):
    bundle = exchanger(row_parity_mode=mode).bundle
    parts = physical_thermal_sections(bundle)
    assert [s.n_tubes_total for s in parts] == counts
    assert sum(s.total_outer_area for s in parts) == pytest.approx(bundle.total_outer_area)
    assert sum(s.total_inner_area for s in parts) == pytest.approx(bundle.total_inner_area)
    for j, s in enumerate(parts):
        assert s.tube is bundle.tube
        assert s.n_rows == 3 and s.n_passes_tube == 2
        assert s.frontal_flow_area == bundle.frontal_flow_area
        assert s.internal_flow_area_per_pass == pytest.approx(s.n_tubes_total/2*s.tube.flow_area)
        assert tuple(map(len, s.tube_center_coordinates)) == tuple(
            map(len, bundle.tube_center_coordinates[j*3:(j+1)*3]))
    if mode == 'continuous':
        assert parts[0].total_outer_area != parts[1].total_outer_area
        assert parts[1].tube_center_coordinates[0][0][1] == bundle.tube_center_coordinates[3][0][1]


def test_nonexact_rows_not_invented():
    with pytest.raises(ValueError, match='exact physical row'):
        physical_thermal_sections(exchanger(n_rows=7).bundle)


def test_nonconvergent_network_raises_with_completed_evidence():
    def impossible(inlets):
        return [None, None], [0., inlets[0]+1.]
    with pytest.raises(WetCoilConvergenceError, match='did not converge') as caught:
        solve_section_network(2, 0., march=impossible, enthalpy_bounds=(0., 100.),
            tolerance_J_kg=1e-6, context=_solve_budget(), max_iterations=3)
    assert caught.value.diagnostics['evaluations'] == 6


@pytest.mark.parametrize('changes', [dict(specific_enthalpy=float('nan')), dict(mass_flow=-1),
    dict(quality=1.1), dict(enthalpy_basis='wet_gas_ambiguous')])
def test_invalid_boundary_state_rejected(changes):
    data = dict(temperature=300., pressure=1e5, specific_enthalpy=1e5,
                mass_flow=1., enthalpy_basis='kg_fluid', phase='liquid')
    with pytest.raises(ValueError):
        SectionState(**(data | changes))


def test_two_phase_state_keeps_authoritative_enthalpy_and_quality():
    from core.properties.water import IAPWS97WaterSteamProvider
    provider = IAPWS97WaterSteamProvider()
    wet = provider.state(p=2e5, x=.35)
    state = water_steam_state(wet, 2.)
    assert state.specific_enthalpy == wet.h
    assert state.quality == .35 and state.mass_flow == 2.
    restored = provider.state(p=state.pressure, h=state.specific_enthalpy)
    assert restored.quality == pytest.approx(.35)


def test_nonlinear_wet_network_against_all_node_reference():
    """Artificial caloric/removal law tests coupling, not condensation physics."""
    from scipy.optimize import least_squares
    n, md, cc, cp, latent = 4, .5, 800., 1000., 2.4e6
    tg0, w0, tc0 = 340., .03, 282.
    conductance = [85., 95., 105., 115.]
    def cell(tg, w, tc, g):
        # Declared synthetic monotone saturation/removal fixture.
        ws = .007*np.exp((tc-285.)/18.)
        removed = md*.18*max(0., w-ws)
        drain = removed*4180.*tc
        q = g*(tg-tc)+removed*(latent-4180.*tc)
        wo = w-removed/md
        to = (md*(cp*tg+w*latent)-q-drain-md*wo*latent)/(md*cp)
        return to, wo, tc+q/cc, q, removed, drain
    def march(inlets):
        tg, w = tg0, w0
        result, cold = [], []
        for tc, g in zip(inlets, conductance):
            state = cell(tg,w,tc,g)
            result.append(state)
            tg,w = state[:2]
            cold.append(state[2])
        return result, cold
    solved = solve_section_network(n,tc0,march=march,enthalpy_bounds=(tc0,tg0),
        tolerance_J_kg=1e-10, context=_solve_budget(),max_iterations=200)
    def equations(nodes):
        tg=np.r_[tg0,nodes[:n]]
        humidity=np.r_[w0,nodes[n:2*n]]
        liquid=np.r_[nodes[2*n:],tc0]
        residual=[]
        for j,g in enumerate(conductance):
            to,wo,co,*_=cell(tg[j],humidity[j],liquid[j+1],g)
            residual.extend((tg[j+1]-to,1000*(humidity[j+1]-wo),liquid[j]-co))
        return residual
    ref=least_squares(equations,np.r_[np.full(n,320.),np.full(n,.025),np.full(n,300.)],
                      xtol=1e-13,ftol=1e-13,gtol=1e-13)
    assert max(map(abs,equations(ref.x))) < 1e-8
    assert [s[0] for s in solved.sections] == pytest.approx(ref.x[:n],abs=1e-9)
    assert [s[1] for s in solved.sections] == pytest.approx(ref.x[n:2*n],abs=1e-12)
    assert [s[2] for s in solved.sections] == pytest.approx(ref.x[2*n:],abs=1e-9)
    assert md*(w0-solved.sections[-1][1]) == pytest.approx(sum(s[4] for s in solved.sections),abs=1e-14)
    gas_drop=md*(cp*(tg0-solved.sections[-1][0])+latent*(w0-solved.sections[-1][1]))
    assert gas_drop == pytest.approx(sum(s[3]+s[5] for s in solved.sections),abs=1e-8)
