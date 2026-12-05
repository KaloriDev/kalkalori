# SPDX-License-Identifier: GPL-3.0-only
"""Independent synthetic force/flux integrals and declared drag benchmarks."""
from dataclasses import replace
from math import cos, pi, sin, sqrt
import numpy as np
import pytest
from scipy.integrate import quad

from core.condensate import (
    AerodynamicAssumptions, CondensateOperatingState, LiquidProperties,
    SurfaceCondition, TransportAssumptions, attached_motion, capillary_length,
    edge_release, film_drainage, film_flux, force_onset, gravity_limited_footprint,
    planar_film, projected_bridge_blockage, released_drop_transport,
    specified_bridge, spherical_cap, static_capillary_head, terminal_slip)


def state():
    return CondensateOperatingState(1.2, 1.8e-5, 2., 'specified uniform gas', .001, 10.,
                                    liquid=LiquidProperties(1000., .001, .072))


@pytest.mark.parametrize('bad_gravity', [0., -9.81, float('nan')])
def test_standalone_transport_rejects_nonphysical_gravity(bad_gravity):
    with pytest.raises(ValueError, match='gravity'):
        terminal_slip(.001, state(), gravity=bad_gravity)


@pytest.mark.parametrize('angle', [20., 60., 90., 120., 150.])
def test_cap_volume_and_silhouette_by_independent_quadrature(angle):
    surface = SurfaceCondition(angle, angle, angle)
    footprint = .0013
    radius = footprint/(2*sin(angle*pi/180))
    center = -radius*cos(angle*pi/180)
    height = radius+center
    volume = quad(lambda z: pi*(radius**2-(z-center)**2), 0, height, epsabs=1e-22)[0]
    silhouette = quad(lambda z: 2*sqrt(max(0., radius**2-(z-center)**2)),
                      0, height, epsabs=1e-18)[0]
    cap = spherical_cap(surface=surface, footprint_diameter=footprint)
    assert cap['volume'] == pytest.approx(volume, rel=1e-11)
    assert cap['projected_area'] == pytest.approx(silhouette, rel=1e-8)
    inverse = spherical_cap(surface=surface, volume=volume)
    assert inverse['footprint_diameter'] == pytest.approx(footprint, rel=1e-11)
    assert cap['equivalent_volume_diameter'] != footprint


@pytest.mark.parametrize('direction, expected', [(0., 15.483957688597116),
                                               (1., 15.136481757660858),
                                               (-1., 15.839410342560104)])
def test_independent_hemisphere_force_benchmark(direction, expected):
    s = state()
    surface = SurfaceCondition.preset('pinned_high')
    cap = spherical_cap(surface=surface, footprint_diameter=.001)
    result = attached_motion(cap, surface, s, AerodynamicAssumptions(), gravity_dot_flow=direction)
    assert result.values['critical_reference_velocity'] == pytest.approx(expected, rel=1e-12)
    velocity = result.values['critical_local_velocity']
    drag = .5*s.gas_density*cap['projected_area']*velocity**2
    weight = (1000-1.2)*cap['volume']*9.81
    # Independent integration of the sinusoidal contact-line cosine profile.
    retention = abs(quad(lambda p: .072*.0005*(-.5*cos(p))*cos(p), 0, 2*pi)[0])
    assert sqrt((drag+weight*direction)**2+weight**2*(1-direction**2)) == pytest.approx(retention)


def test_no_gravity_cap_benchmark_and_nonidentifiable_force_factor():
    s = state(); surface = SurfaceCondition.preset('pinned_high')
    cap = spherical_cap(surface=surface, footprint_diameter=.001)
    a = attached_motion(cap, surface, s, AerodynamicAssumptions(), tangent_gravity_fraction=0.)
    b = attached_motion(cap, surface, s, AerodynamicAssumptions(drag_coefficient=.5, local_velocity_ratio=2.), tangent_gravity_fraction=0.)
    c = attached_motion(cap, surface, s, AerodynamicAssumptions(combined_force_factor=2.), tangent_gravity_fraction=0.)
    assert a.values['critical_reference_velocity'] == pytest.approx(15.491933384829666)
    assert b.values['critical_reference_velocity'] == pytest.approx(a.values['critical_reference_velocity']/sqrt(2))
    assert c.values['critical_reference_velocity'] == b.values['critical_reference_velocity']
    assert c.values['critical_local_velocity'] is None
    assert c.values['We_local'] is None
    with pytest.raises(ValueError):
        AerodynamicAssumptions(combined_force_factor=2., local_velocity_ratio=2.)


@pytest.mark.parametrize('retention, weight, expected', [(0., 0., 'ZERO_RETENTION'),
    (0., 1., 'ZERO_RETENTION'), (1., 2., 'GRAVITY_MOBILE_AT_ZERO_GAS')])
def test_force_limiting_cases(retention, weight, expected):
    status, required = force_onset(retention, weight, -1.)
    assert status == expected and required == 0.


def test_gravity_size_and_geometry_exclusions():
    s = state(); surface = SurfaceCondition.preset('pinned_high')
    width = gravity_limited_footprint(surface, s.liquid, s.gas_density, 9.81)
    cap = spherical_cap(surface=surface, footprint_diameter=width)
    assert .072*width*pi/4 == pytest.approx((1000-1.2)*9.81*cap['volume'])
    assert gravity_limited_footprint(surface, s.liquid, s.gas_density, 0.) is None
    out = attached_motion(cap, surface, s, AerodynamicAssumptions(), clear_gap=.0002)
    assert out.values['critical_reference_velocity'] is None
    assert 'OPPOSING_SURFACE_CONTACT' in out.limitations
    out = attached_motion(cap, surface, s, AerodynamicAssumptions(), curvature_radius=.005)
    assert out.status == 'GEOMETRY_OR_TOPOLOGY_INADMISSIBLE'


def test_distinct_schiller_naumann_and_extended_sphere_benchmarks():
    s = state()
    original = terminal_slip(.001, s, options=TransportAssumptions('schiller_naumann'))
    extended = terminal_slip(.001, s, options=TransportAssumptions('sphere_extended'))
    assert original.values['terminal_velocity'] == pytest.approx(3.872668456324468, rel=1e-11)
    assert extended.values['terminal_velocity'] == pytest.approx(3.8440958498767714, rel=1e-11)
    assert original.values['active_drag_branch'] == 'schiller_naumann'
    assert extended.values['active_drag_branch'] == 'extended'
    assert terminal_slip(.003, s, options=TransportAssumptions('schiller_naumann')).status == 'OUTSIDE_DRAG_DOMAIN'
    assert terminal_slip(.02, s).status == 'OUTSIDE_DRAG_DOMAIN'


def test_drag_transition_has_an_explicit_unassessed_gap():
    s = state()
    re = 200.
    low = 24*re*(1+.15*re**.687)
    high = .28*re**2+6*re**1.5+21*re
    target = (low+high)/2
    diameter = (target*3*s.gas_viscosity**2/(4*s.gas_density*(1000-s.gas_density)*9.81))**(1/3)
    result = terminal_slip(diameter, s)
    assert result.status == 'DRAG_TRANSITION_GAP'
    assert 'terminal_velocity' not in result.values


@pytest.mark.parametrize('diameter', [.0001, .0005, .001, .002, .005])
def test_free_sphere_force_balance(diameter):
    s = state(); result = terminal_slip(diameter, s)
    velocity, re = result.values['terminal_velocity'], result.values['Re']
    cd = (24/re*(1+.15*re**.687) if re <= 200 else .28+6/sqrt(re)+21/re)
    drag = .5*s.gas_density*cd*pi*diameter**2/4*velocity**2
    assert drag == pytest.approx((1000-s.gas_density)*pi*diameter**3/6*9.81, rel=1e-10)


def test_creeping_mobile_interface_and_rain_domains():
    s = state()
    creeping = terminal_slip(20e-6, s, options=TransportAssumptions('stokes'))
    assert creeping.values['terminal_velocity'] == pytest.approx(.012096577777777777)
    mobile = terminal_slip(20e-6, s, options=TransportAssumptions('hadamard_rybczynski'))
    assert mobile.values['terminal_velocity'] > creeping.values['terminal_velocity']
    assert terminal_slip(.001, s, options=TransportAssumptions('stokes')).status == 'OUTSIDE_CREEPING_FLOW_DOMAIN'
    assert terminal_slip(.001, s, options=TransportAssumptions('atlas_reference')).status == 'UNASSESSED'
    rain = terminal_slip(.005, s, options=TransportAssumptions('atlas_reference', reference_air_rain=True))
    assert rain.status == 'REFERENCE_RAIN_ONLY' and rain.values['Re'] is None
    assert released_drop_transport(.005, s, (0., 0., 1.), options=TransportAssumptions('atlas_reference', reference_air_rain=True)).status == 'REFERENCE_RAIN_ONLY'


@pytest.mark.parametrize('direction', [(1., 0., 0.), (0., 0., 1.), (0., 0., -1.)])
def test_transport_uses_physical_gas_direction(direction):
    s = replace(state(), reference_velocity=5.)
    result = released_drop_transport(.001, s, direction, options=TransportAssumptions(fall_height=1.3))
    assert result.values['net_downward_velocity'] == pytest.approx(3.8440958498767714-5*direction[2])
    if direction[2] == 1:
        assert result.values['horizontal_distance'] is None
    else:
        expected = 0. if direction[2] else 5*1.3/3.8440958498767714
        assert result.values['horizontal_distance'] == pytest.approx(expected)


@pytest.mark.parametrize('loading', [1e-5, .001, .01])
@pytest.mark.parametrize('shear', [-.2, 0., .2])
def test_film_flux_independent_cubic_and_profile_integral(loading, shear):
    s = state(); liquid = s.liquid
    roots = np.roots([liquid.density*(1000-1.2)*9.81/(3*liquid.viscosity),
                      liquid.density*shear/(2*liquid.viscosity), 0, -loading])
    expected = [r.real for r in roots if abs(r.imag) < 1e-10 and r.real > 0]
    film = planar_film(liquid=liquid, gas_density=1.2, mass_loading=loading,
                       gravity_tangent=9.81, signed_shear=shear)
    thickness = film.values['thickness']
    assert thickness == pytest.approx(expected[0], rel=1e-9)
    integral = quad(lambda y: ((1000-1.2)*9.81*(thickness*y-y*y/2)+shear*y)/.001,
                    0, thickness, epsabs=1e-19)[0]
    assert 1000*integral == pytest.approx(loading, rel=1e-8)


def test_film_reversal_inventory_and_capacity_are_separate():
    s = state(); thickness = 70e-6; drive = (1000-1.2)*9.81
    assert film_flux(thickness, s.liquid, 1.2, gravity_tangent=9.81,
        signed_shear=-drive*thickness/2)['surface_velocity'] == pytest.approx(0., abs=1e-14)
    assert film_flux(thickness, s.liquid, 1.2, gravity_tangent=9.81,
        signed_shear=-2*drive*thickness/3)['mass_flux_per_span'] == pytest.approx(0., abs=1e-14)
    film = film_drainage(s, liquid_mass_flow=.001, collection_length=.17,
                         wetted_fraction=.4, gravity_tangent=9.81)
    coefficient = 3*.001*(.001/10/.4)/(1000*(1000-1.2)*9.81)
    inventory = 1000*10*.4/.17*quad(lambda x: (coefficient*x)**(1/3), 0, .17, epsabs=1e-16)[0]
    assert film.values['inventory'] == pytest.approx(inventory, rel=1e-9)
    assert film.values['mean_residence_time'] == pytest.approx(inventory/.001)
    blocked = film_drainage(s, liquid_mass_flow=.1, collection_length=1., wetted_fraction=.1,
                            gravity_tangent=9.81, clear_gap=1e-5)
    assert blocked.values['thickness'] is None
    assert planar_film(liquid=s.liquid, gas_density=1.2, mass_loading=.001,
                       gravity_tangent=0.).status == 'NO_STEADY_DRAINAGE_DRIVE'


def test_opposing_pressure_and_assisting_shear_have_two_flux_branches():
    result = planar_film(liquid=state().liquid, gas_density=1.2, mass_loading=1e-5,
        gravity_tangent=0., signed_shear=.01, excess_pressure_gradient=100.)
    assert len(result.values['roots']) == 2
    assert result.values['flux_slope'] > 0
    assert any(r['flux_slope'] < 0 for r in result.values['roots'])
    assert 'not proof' in result.limitations[0]


def test_edge_release_feed_and_gravity_are_not_surface_motion():
    s = state()
    out = edge_release(.001, s, neck_radius=.0001, efficiency=.5)
    assert out.values['critical_reference_velocity'] == pytest.approx(6.837328708790905)
    assert out.values['active_release_possible'] is None
    fed = edge_release(.001, replace(s, reference_velocity=10), neck_radius=.0001,
                       efficiency=.5, feed_mass_flow=.001, active_edges=10)
    assert fed.values['active_release_possible'] is True and fed.values['fill_time'] > 0
    dry = edge_release(.001, replace(s, reference_velocity=10), neck_radius=.0001,
                       efficiency=.5, feed_mass_flow=0, active_edges=10, initial_drop_present=False)
    assert dry.values['active_release_possible'] is False
    retained = edge_release(.001, replace(s, reference_velocity=10), neck_radius=.0001,
                            efficiency=.5, feed_mass_flow=0, initial_drop_present=True)
    assert retained.values['active_release_possible'] is True
    unknown = edge_release(.001, replace(s, reference_velocity=10), neck_radius=.0001,
                           efficiency=.5, feed_mass_flow=0)
    assert unknown.values['active_release_possible'] is None
    heavy = edge_release(.003, s, neck_radius=.0001, efficiency=.5)
    assert heavy.status == 'GRAVITY_MOBILE_AT_ZERO_GAS'
    assert edge_release(.003, s, neck_radius=.0001, efficiency=.5,
                         available_span=.002).status == 'POTENTIAL_GEOMETRY_CONTACT'


def test_capillary_bridge_pressure_force_and_projected_blockage():
    s = state(); surface = SurfaceCondition.preset('pinned_high')
    bridge = specified_bridge(radius=.001, gap=.002, surface=surface, state=s)
    pressure = .072/.001
    assert bridge.values['axial_tension'] == pytest.approx(2*pi*.001*.072-pi*.001**2*pressure)
    assert bridge.values['volume'] == pytest.approx(pi*.001**2*.002)
    assert projected_bridge_blockage(projected_areas=[2e-6, 3e-6], passage_area=1e-4).values['projected_blockage'] == pytest.approx(.05)
    with pytest.raises(ValueError):
        projected_bridge_blockage(projected_areas=[1e-4], passage_area=1e-4)
    head = static_capillary_head(.001, 0., s.liquid, s.gas_density)
    assert head.values['capillary_head'] == pytest.approx(2*.072/(.001*(1000-1.2)*9.81))
    assert capillary_length(1000, 1.2, .072) == pytest.approx(.0027107687954230054)
