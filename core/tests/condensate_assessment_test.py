# SPDX-License-Identifier: GPL-3.0-only
"""Synthetic availability, orientation, applicability and pressure contracts."""
from dataclasses import replace
from math import pi
from types import SimpleNamespace
import pytest

from core.condensate import *
from core.condensate.integration import pressure_reference_from_bank
from core.geometry import (BareTube, CircularFinnedTube, EllipticalTube,
    RectangularIndividualFin, RectangularFinnedEllipticalTube, TubeBundle, TubeOrientation)


def operating(**changes):
    state = CondensateOperatingState(1.15, 1.9e-5, 4., 'synthetic uniform gas', .002, 20.,
        25., LiquidProperties(987., .0008, .066), PressureReference(90., -6., 84.))
    return replace(state, **changes)


def local(**changes):
    geometry = CondensateGeometry('plain_fin', .003, .012, collection_length=.01,
        edge_thickness=.0004, candidate_edge_count=200., surface_normal=(0., 1., 0.),
        gas_direction=(1., 0., 0.), assumptions=('synthetic local planar patch',), supports_uniform_gap=True)
    return replace(geometry, **changes)


def evaluate(state=None, geometry=None, options=None):
    return assess_condensate(state or operating(), geometry or local(), options,
                              allow_engineering_estimates=True)


@pytest.mark.parametrize('generated,inventory,external,status,available', [
    (0., None, 0., 'NO_NEW_LIQUID_INVENTORY_UNKNOWN', None),
    (0., 0., 0., 'NO_LIQUID_IN_SPECIFIED_SCENARIO', False),
    (None, 0., 0., 'GENERATION_UNKNOWN', None),
    (.001, 0., 0., 'GENERATING_LIQUID', True),
    (0., 0., .001, 'EXTERNAL_LIQUID', True),
    (0., .01, 0., 'PREEXISTING_LIQUID', True)])
def test_liquid_availability_never_equates_zero_generation_with_dryness(generated, inventory, external, status, available):
    result = evaluate(operating(generated_mass_flow=generated), options=CondensateManagementOptions(
        preexisting_inventory=inventory, external_liquid_mass_flow=external))
    assert result.availability.status == status
    assert result.availability.values['liquid_available'] is available
    if available is False:
        assert result.representative.edge_release.values['edge_feed_mass_flow'] == 0.
        assert result.representative.edge_release.values['active_release_possible'] is False
        extra = evaluate(operating(generated_mass_flow=0.), options=CondensateManagementOptions(
            preexisting_inventory=0., wet_hydraulics=WetHydraulicOptions(
                'additional_loss', explicit_additional_loss=3., provenance='synthetic wet-loss scenario')))
        assert extra.representative.wet_hydraulics.status == 'UNASSESSED'
        assert extra.representative.wet_hydraulics.values['corrected_pressure'] is None


def test_authorization_and_unknown_properties_are_explicit():
    with pytest.raises(ValueError, match='authorization'):
        assess_condensate(operating(), local())
    result = evaluate(operating(liquid=None))
    assert result.status == 'UNASSESSED' and result.representative is None
    assert evaluate(operating(converged=False)).status == 'UNASSESSED'


def test_representative_and_alternatives_do_not_make_one_bank_velocity():
    result = evaluate()
    assert result.representative.surface_motion.values['critical_reference_velocity'] > 0
    assert result.representative.drainage.values['thickness'] > 0
    assert len(result.alternatives) >= 5
    assert result.spread['surface_motion.critical_reference_velocity'][0] < result.spread['surface_motion.critical_reference_velocity'][1]
    assert not hasattr(result, 'critical_bank_velocity')
    assert not hasattr(result, 'outlet_carryover_fraction')
    assert 'confidence' in ';'.join(result.limitations)


def test_explicit_diameter_and_surface_override_representative_preset():
    surface = SurfaceCondition(112., 83., 95., provenance='independent measured input')
    options = CondensateManagementOptions(surface=surface,
        size=DropSize('specified', equivalent_volume_diameter=.0007))
    result = evaluate(options=options)
    assert result.representative.size.values['equivalent_volume_diameter'] == pytest.approx(.0007)
    assert all(x.label != 'alternative_hysteresis' for x in result.alternatives)
    footprint = evaluate(options=replace(options, size=DropSize('specified', footprint_diameter=.0007)))
    assert footprint.representative.size.values['footprint_diameter'] == pytest.approx(.0007)
    assert footprint.representative.size.values['equivalent_volume_diameter'] != pytest.approx(.0007)


def test_missing_orientation_and_geometry_are_controlled():
    result = evaluate(geometry=CondensateGeometry('unresolved'))
    assert result.representative.surface_motion.status == 'UNASSESSED'
    assert result.representative.drainage.status == 'UNASSESSED'
    assert result.representative.transport.status == 'PARTIALLY_ASSESSED'


def test_unknown_loading_does_not_turn_into_zero_drainage():
    result = evaluate(operating(generated_mass_flow=None))
    assert result.representative.drainage.status == 'UNASSESSED'
    assert result.representative.edge_release.values.get('edge_feed_status') == 'UNKNOWN'


def test_reference_speed_film_stress_follows_physical_gas_direction():
    options = CondensateManagementOptions(drainage=DrainageAssumptions(interfacial_friction_factor=.01))
    no_shear = evaluate().representative.drainage.values['thickness']
    up = evaluate(geometry=local(gas_direction=(0., 0., 1.)), options=options).representative.drainage
    down = evaluate(geometry=local(gas_direction=(0., 0., -1.)), options=options).representative.drainage
    assert up.values['signed_shear_pa'] < 0 < down.values['signed_shear_pa']
    assert up.values['thickness'] > no_shear > down.values['thickness']
    with pytest.raises(ValueError):
        DrainageAssumptions(signed_shear_pa=.1, interfacial_friction_factor=.01)


def test_explicit_edge_feed_and_no_liquid_gate():
    options = CondensateManagementOptions(edge=EdgeAssumptions(feed_fraction=.5), preexisting_inventory=0.)
    fed = evaluate(options=options)
    assert fed.representative.edge_release.values['edge_feed_mass_flow'] == pytest.approx(.001)
    assert fed.representative.edge_release.values['fill_time'] > 0
    dry = evaluate(operating(generated_mass_flow=0.), options=options)
    assert dry.representative.edge_release.values['active_release_possible'] is False


@pytest.mark.parametrize('blockage', [0., .1, .4])
def test_fixed_area_replaces_irreversible_only_and_preserves_signed_acceleration(blockage):
    state = operating()
    result = wet_hydraulic_scenario(state, local(), WetHydraulicOptions(
        'fixed_resistance_area', projected_blockage=blockage))
    assert result.values['corrected_pressure'] == pytest.approx(90/(1-blockage)**2-6)
    assert result.values['additional_irreversible'] == pytest.approx(90*((1-blockage)**-2-1))
    if blockage == 0:
        assert result.values['corrected_pressure'] == state.pressure.native_total
    assert state.pressure.native_total == 84.


def test_complete_static_pressure_is_not_multiplied():
    pressure = PressureReference(90., -6., 99., 'resolved_static', 12., 3.)
    result = wet_hydraulic_scenario(operating(pressure=pressure), local(), WetHydraulicOptions(
        'fixed_resistance_area', projected_blockage=.2))
    assert result.values['corrected_pressure'] == pytest.approx(90/.8**2-6+12+3)
    with pytest.raises(ValueError, match='decomposition'):
        PressureReference(90., 0., 90., 'unresolved_source_pressure')
    with pytest.raises(ValueError, match='components'):
        PressureReference(90., 6., 90.)
    with pytest.raises(ValueError, match='resolved_static'):
        PressureReference(90., 0., 95., gas_gravity=5.)
    unresolved = SimpleNamespace(validated_bank_irreversible=False, dp_drag=80., dp_acceleration=0., dp_total=80.)
    assert pressure_reference_from_bank(unresolved) is None


def test_uniform_film_blockage_requires_declared_topology():
    options = CondensateManagementOptions(wet_hydraulics=WetHydraulicOptions(
        'fixed_resistance_area', uniform_two_sided_film=True))
    result = evaluate(options=options)
    thickness = result.representative.drainage.values['thickness']
    assert result.representative.wet_hydraulics.values['projected_blockage'] == pytest.approx(2*thickness/.003)
    assert 'all affected passages' in ';'.join(result.representative.wet_hydraulics.assumptions)
    rejected = evaluate(geometry=local(supports_uniform_gap=False), options=options)
    assert rejected.representative.wet_hydraulics.status == 'UNASSESSED'


def test_qualified_laminar_channel_is_not_a_bank_multiplier():
    state = operating(reference_velocity=.2)
    gap, length = .002, .1
    dry = 12*state.gas_viscosity*length*state.reference_velocity/gap**2
    state = replace(state, pressure=PressureReference(dry, 0., dry, 'ideal_parallel_channel'))
    geometry = local(family='ideal_parallel_channel', clear_gap=gap)
    options = WetHydraulicOptions('laminar_channel', projected_blockage=.1, channel_length=length)
    result = wet_hydraulic_scenario(state, geometry, options)
    assert result.values['corrected_pressure'] == pytest.approx(dry/.9**3)
    assert wet_hydraulic_scenario(state, local(), options).status == 'UNASSESSED'
    assert wet_hydraulic_scenario(operating(), geometry, options).status == 'UNASSESSED'


def test_extra_loss_is_separate_and_prevents_double_counting():
    result = wet_hydraulic_scenario(operating(), local(), WetHydraulicOptions(
        'additional_loss', explicit_additional_loss=7., provenance='independent synthetic separate loss'))
    assert result.values['corrected_pressure'] == 91.
    with pytest.raises(ValueError):
        WetHydraulicOptions('fixed_resistance_area', projected_blockage=.2, explicit_additional_loss=7.)
    with pytest.raises(ValueError):
        WetHydraulicOptions('fixed_resistance_area', projected_blockage=.2, uniform_two_sided_film=True)


def bundle(tube, **changes):
    parameters = dict(tube=tube, n_rows=8, n_tubes_per_row=7,
        pitch_transverse=.065, pitch_longitudinal=.055, layout='staggered', n_passes_tube=1)
    parameters.update(changes)
    return TubeBundle(**parameters)


def bare(orientation=None):
    return BareTube(.019, .023, 1.1, 1., 45., tube_orientation=orientation)


def test_geometry_orientation_is_physical_and_not_thermal_arrangement():
    fin = CircularFinnedTube(bare(TubeOrientation.HORIZONTAL), 180., .052, .024,
                             .0004, .004, fin_thickness_tip=.0004)
    options = CondensateManagementOptions(orientation=PhysicalOrientation.gas_flow('horizontal'))
    first = resolve_condensate_geometry(bundle(fin, flow_arrangement='counterflow'), options)
    second = resolve_condensate_geometry(bundle(fin, flow_arrangement='crossflow'), options)
    assert first == second
    assert first.clear_gap == pytest.approx(.0036)
    assert evaluate(geometry=first).representative.drainage.values['thickness'] > 0
    vertical = replace(fin, core_tube=bare(TubeOrientation.VERTICAL_UPWARD))
    geometry = resolve_condensate_geometry(bundle(vertical), options)
    assert evaluate(geometry=geometry).representative.drainage.status == 'NO_STEADY_DRAINAGE_DRIVE'
    unspecified = resolve_condensate_geometry(bundle(replace(fin, core_tube=bare())), options)
    assert unspecified.surface_normal is None
    assert 'PHYSICAL_TUBE_AXIS_UNSPECIFIED' in unspecified.limitations


def test_bare_ellipse_needs_resolved_local_parameter_and_curvature():
    tube = EllipticalTube(.018, .009, .016, .007, 1.1, 1., 45., tube_orientation=TubeOrientation.HORIZONTAL)
    options = CondensateManagementOptions(orientation=PhysicalOrientation.gas_flow('horizontal'))
    missing = resolve_condensate_geometry(bundle(tube), options)
    assert evaluate(geometry=missing).representative.surface_motion.status == 'UNASSESSED'
    resolved = resolve_condensate_geometry(bundle(tube), replace(options,
        orientation=PhysicalOrientation.gas_flow('horizontal', patch_angle_rad=pi/2)))
    assert resolved.curvature_radius == pytest.approx(.018**2/.009)
    assert resolved.surface_normal is not None


def test_rectangular_fin_horizontal_face_has_no_gravity_film_drive():
    tube = EllipticalTube(.018, .009, .016, .007, 1.1, 1., 45., tube_orientation=TubeOrientation.VERTICAL_DOWNWARD)
    fin = RectangularFinnedEllipticalTube(tube, RectangularIndividualFin(.034, .06, .0003, .004, 45.))
    geometry = resolve_condensate_geometry(bundle(fin), CondensateManagementOptions(
        orientation=PhysicalOrientation.gas_flow('horizontal')))
    result = evaluate(geometry=geometry)
    assert result.representative.drainage.status == 'NO_STEADY_DRAINAGE_DRIVE'
    assert geometry.clear_gap == pytest.approx(.0037)


def test_reporting_exposes_events_and_pressure_scenario_without_carryover_fraction():
    assessment = evaluate()
    result = SimpleNamespace(condensate_management=assessment)
    fields = condensate_reporting_fields(result)
    assert fields['condensate_surface_motion_velocity_m_s'] > 0
    assert fields['condensate_film_inventory_kg'] > 0
    assert fields['condensate_dry_reference_dp_Pa'] == 84.
    assert 'condensate_qualified_corrected_dp_Pa' in fields
    assert 'advancing=120, receding=60, cap=90' in fields['condensate_assumptions']
    assert 'uniform unbounded gas' in fields['condensate_assumptions']
    assert fields['condensate_surface_tension_N_m'] == .066
    assert fields['condensate_liquid_density_kg_m3'] == 987.
    assert not any('carryover_percent' in key for key in fields)
