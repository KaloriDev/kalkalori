# SPDX-License-Identifier: GPL-3.0-only
"""Independent geometric and zero-shear film checks; synthetic physical data."""
from dataclasses import replace
from math import pi, sqrt
import pytest
from core.condensate import (CondensateManagementOptions, CondensateOperatingState,
    DrainageAssumptions, LiquidProperties, PhysicalOrientation, assess_condensate)
from core.condensate.geometry import resolve_condensate_geometry
from core.geometry import BareTube, CircularFinnedTube, TubeBundle, TubeOrientation


def bank(orientation):
    tube = BareTube(.018, .022, 1.4, 1.2, 45., tube_orientation=orientation)
    return TubeBundle(tube, 8, 6, .07, .06, 'staggered', 1)


def state(**changes):
    return replace(CondensateOperatingState(1.1, 1.9e-5, 3., 'synthetic uniform gas',
        .003, 12., 18., LiquidProperties(990., .0006, .068)), **changes)


def evaluate(bundle, options, operating=None):
    geometry = resolve_condensate_geometry(bundle, options)
    return assess_condensate(operating or state(), geometry, options, allow_engineering_estimates=True)


@pytest.mark.parametrize('orientation', [TubeOrientation.VERTICAL_UPWARD, TubeOrientation.VERTICAL_DOWNWARD])
def test_vertical_axis_uses_effective_length_and_independent_film_solution(orientation):
    bundle = bank(orientation)
    options = CondensateManagementOptions(orientation=PhysicalOrientation.gas_flow('horizontal'))
    result = evaluate(bundle, options)
    film = result.representative.drainage.values
    rho, mu, gas_rho, gravity = 990., .0006, 1.1, 9.81
    length, area, generated = 1.2, 12., .003
    # Integrate rho*u through a planar gravity film: Gamma=rho*Delta_rho*g*delta^3/(3*mu).
    delta = (3*mu*(generated/area)*length/(rho*(rho-gas_rho)*gravity))**(1/3)
    inventory = rho*area*.75*delta  # distributed generation: mean delta = 3/4 outlet delta
    assert result.geometry.collection_length == length
    assert film['thickness'] == pytest.approx(delta, rel=1e-8)
    assert film['inventory'] == pytest.approx(inventory, rel=1e-8)
    assert film['mean_residence_time'] == pytest.approx(inventory/generated, rel=1e-8)
    assert 'connected wet length is not measured' in ' '.join(result.geometry.assumptions)
    explicit = evaluate(bundle, replace(options, drainage=DrainageAssumptions(collection_length=length)))
    assert explicit.representative.drainage == result.representative.drainage
    override = evaluate(bundle, replace(options, drainage=DrainageAssumptions(collection_length=.3)))
    assert override.representative.drainage.values['collection_length'] == .3
    assert override.representative.drainage.values['thickness'] == pytest.approx(delta*(.3/length)**(1/3), rel=1e-8)


def test_horizontal_path_and_gravity_are_unchanged():
    result = evaluate(bank(TubeOrientation.HORIZONTAL), CondensateManagementOptions(
        orientation=PhysicalOrientation.gas_flow('horizontal')))
    length = pi*.022/2
    expected = (3*.0006*(.003/12)*length/(990*(990-1.1)*9.81/sqrt(2)))**(1/3)
    assert result.geometry.collection_length == length
    assert result.representative.drainage.values['thickness'] == pytest.approx(expected, rel=1e-8)


@pytest.mark.parametrize('axis', [None, (0., .6, .8)])
def test_unresolved_or_inclined_path_requires_an_explicit_length(axis):
    options = CondensateManagementOptions(orientation=PhysicalOrientation(
        gas_direction=(1., 0., 0.), tube_axis=axis, surface_normal=(0., 1., 0.)))
    bundle = bank(None)
    result = evaluate(bundle, options)
    assert result.geometry.collection_length is None
    assert 'BARE_DRAINAGE_PATH_REQUIRES_EXPLICIT_LENGTH' in result.geometry.limitations
    assert result.representative.drainage.status == 'UNASSESSED'
    supplied = evaluate(bundle, replace(options, drainage=DrainageAssumptions(collection_length=.4)))
    assert supplied.representative.drainage.values['collection_length'] == .4
    no_normal = evaluate(bundle, replace(options, orientation=PhysicalOrientation.gas_flow('horizontal')))
    assert no_normal.representative.drainage.status == 'UNASSESSED'


def test_vertical_transverse_fin_face_does_not_inherit_the_axial_path():
    bare = bank(TubeOrientation.VERTICAL_DOWNWARD)
    fin = CircularFinnedTube(core_tube=bare.tube, D_fin=.048, D_root=.022,
        fin_thickness_root=.0004, fin_thickness_tip=.0004, fin_k=180., fin_pitch=.0035)
    result = evaluate(replace(bare, tube=fin), CondensateManagementOptions(
        orientation=PhysicalOrientation.gas_flow('horizontal')))
    assert result.geometry.collection_length == pytest.approx((.048-.022)/2)
    assert result.geometry.collection_length != bare.tube.length_effective
    assert result.representative.drainage.status == 'NO_STEADY_DRAINAGE_DRIVE'


def test_physical_axis_override_and_required_area_do_not_rescale_axial_geometry():
    bundle = bank(TubeOrientation.HORIZONTAL)
    options = CondensateManagementOptions(orientation=PhysicalOrientation(
        gas_direction=(1., 0., 0.), tube_axis=(0., 0., -1.)))
    required = evaluate(bundle, options, state(generation_area=9., solution_scope='Rating target'))
    installed = evaluate(bundle, options, state(generation_area=18., solution_scope='installed Simulation'))
    assert required.geometry.collection_length == installed.geometry.collection_length == 1.2
    assert required.state.generation_area == 9.
    assert installed.state.generation_area == 18.
    assert required.representative.drainage.values['thickness']/installed.representative.drainage.values['thickness'] == pytest.approx(2**(1/3), rel=1e-8)
