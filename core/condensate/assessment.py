# SPDX-License-Identifier: GPL-3.0-only
"""Compact scenario orchestration after an accepted thermal solution."""
from __future__ import annotations

from dataclasses import replace
from math import pi

from .geometry import tangent_directions
from .hydraulics import wet_hydraulic_scenario
from .physics import (attached_motion, capillary_length, edge_release,
    film_drainage, gravity_limited_footprint, released_drop_transport,
    spherical_cap, static_capillary_head)
from .types import (AerodynamicAssumptions, CondensateManagementOptions,
    CondensateManagementResult, CondensateScenarioResult, DropSize,
    MechanismEstimate, SurfaceCondition)


def liquid_availability(state, options):
    generated = state.generated_mass_flow
    external = options.external_liquid_mass_flow
    inventory = options.preexisting_inventory
    if generated is not None and generated > 0:
        status, available = 'GENERATING_LIQUID', True
    elif external > 0:
        status, available = 'EXTERNAL_LIQUID', True
    elif inventory is not None and inventory > 0:
        status, available = 'PREEXISTING_LIQUID', True
    elif generated is None:
        status, available = 'GENERATION_UNKNOWN', None
    elif inventory is None:
        status, available = 'NO_NEW_LIQUID_INVENTORY_UNKNOWN', None
    else:
        status, available = 'NO_LIQUID_IN_SPECIFIED_SCENARIO', False
    return MechanismEstimate(status, dict(generated_mass_flow=generated,
        external_liquid_mass_flow=external, preexisting_inventory=inventory,
        liquid_available=available, total_new_liquid_mass_flow=None if generated is None else generated+external),
        limitations=('generation does not establish a local drop population, edge feed or bridge inventory',))


def _size(state, geometry, options, tangent_fraction):
    liquid = state.liquid
    if liquid is None:
        return MechanismEstimate('UNASSESSED', limitations=('LIQUID_PROPERTIES_UNKNOWN',))
    size, surface = options.size, options.surface
    if size.closure == 'specified':
        if size.equivalent_volume_diameter is not None:
            shape = spherical_cap(surface=surface, volume=pi*size.equivalent_volume_diameter**3/6)
        else:
            shape = spherical_cap(surface=surface, footprint_diameter=size.footprint_diameter)
    elif size.closure == 'capillary_length':
        diameter = size.fraction*capillary_length(liquid.density, state.gas_density,
                                                 liquid.surface_tension, options.gravity)
        shape = spherical_cap(surface=surface, volume=pi*diameter**3/6)
    elif size.closure == 'clear_gap':
        if geometry.clear_gap is None:
            return MechanismEstimate('UNASSESSED', limitations=('CLEAR_GAP_UNAVAILABLE',))
        diameter = size.fraction*geometry.clear_gap
        shape = spherical_cap(surface=surface, volume=pi*diameter**3/6)
    elif size.closure == 'gravity_limit':
        if tangent_fraction is None or tangent_fraction == 0:
            return MechanismEstimate('UNASSESSED', limitations=('NO_FINITE_TANGENT_GRAVITY_SIZE',))
        width = gravity_limited_footprint(surface, liquid, state.gas_density,
            options.gravity*tangent_fraction, options.aerodynamics.contact_line_factor)
        if width == 0:
            return MechanismEstimate('UNASSESSED', limitations=('NO_POSITIVE_PINNED_SIZE_WITH_ZERO_HYSTERESIS',))
        shape = spherical_cap(surface=surface, footprint_diameter=size.fraction*width)
    else:
        neck = options.edge.neck_radius
        if neck is None and geometry.edge_thickness is not None:
            neck = geometry.edge_thickness/2
        if neck is None:
            return MechanismEstimate('UNASSESSED', limitations=('EDGE_NECK_UNAVAILABLE',))
        capacity = options.edge.neck_efficiency*2*pi*neck*liquid.surface_tension
        volume = size.fraction*capacity/((liquid.density-state.gas_density)*options.gravity)
        shape = spherical_cap(surface=surface, volume=volume)
    return MechanismEstimate('ENGINEERING_DIMENSION_SCENARIO', dict(shape, closure=size.closure),
                             ('characteristic dimension is an explicit hypothesis, not a population prediction',))


def _scenario(label, state, geometry, options, availability):
    tangent, cosine, gas_available = tangent_directions(geometry.surface_normal, geometry.gas_direction)
    size = _size(state, geometry, options, tangent)
    unavailable = MechanismEstimate('UNASSESSED', limitations=('CHARACTERISTIC_SIZE_UNASSESSED',))
    motion = release = transport = unavailable
    shape = size.values
    if shape:
        if (tangent is None or cosine is None or geometry.family in ('unresolved', 'unsupported')
                or (geometry.family == 'bare_elliptical' and geometry.curvature_radius is None)):
            motion = MechanismEstimate('UNASSESSED', limitations=('LOCAL_PATCH_OR_PHYSICAL_DIRECTION_UNRESOLVED',))
        else:
            motion = attached_motion(shape, options.surface, state, options.aerodynamics,
                gravity=options.gravity, tangent_gravity_fraction=tangent, gravity_dot_flow=cosine,
                clear_gap=geometry.clear_gap, patch_width=geometry.patch_width,
                curvature_radius=geometry.curvature_radius, tangential_gas_available=gas_available)
        transport = released_drop_transport(shape['equivalent_volume_diameter'], state,
            geometry.gas_direction, gravity=options.gravity, options=options.transport)
        neck = options.edge.neck_radius
        neck_assumption = 'explicit neck radius'
        if neck is None and geometry.edge_thickness is not None:
            neck = geometry.edge_thickness/2
            neck_assumption = 'neck radius assumed equal to half local edge thickness'
        if neck is None:
            release = MechanismEstimate('UNASSESSED', limitations=('NO_SPECIFIED_OR_GEOMETRIC_EDGE_NECK',))
        else:
            feed = availability.values['total_new_liquid_mass_flow']
            if feed == 0:
                # No allocation of a known zero total can supply an edge.
                feed = 0.
            elif feed is not None and options.edge.feed_fraction is not None:
                feed *= options.edge.feed_fraction
            else:
                feed = None
            release = edge_release(shape['equivalent_volume_diameter'], state,
                neck_radius=neck, efficiency=options.edge.neck_efficiency,
                aerodynamic_factor=(options.edge.aerodynamic_force_factor
                    if options.edge.aerodynamic_force_factor is not None else options.aerodynamics.force_factor),
                gravity=options.gravity,
                gravity_dot_flow=0. if geometry.gas_direction is None else -geometry.gas_direction[2],
                available_span=geometry.clear_gap if options.edge.confined_to_gap else None,
                feed_mass_flow=feed,
                initial_drop_present=False if options.preexisting_inventory == 0 else None,
                active_edges=options.edge.active_edge_count or geometry.candidate_edge_count)
            release = replace(release, assumptions=release.assumptions+(neck_assumption,))
            if geometry.gas_direction is None and release.status == 'ENGINEERING_ESTIMATE':
                release = MechanismEstimate('UNASSESSED',
                    dict(release.values, critical_reference_velocity=None, velocity_ratio=None,
                         active_release_possible=None),
                    release.assumptions, release.limitations+('PHYSICAL_GAS_DIRECTION_UNKNOWN',))
    length = options.drainage.collection_length or geometry.collection_length
    if tangent is None or length is None:
        drainage = MechanismEstimate('UNASSESSED', limitations=('DRAINAGE_PATH_OR_ORIENTATION_UNKNOWN',))
    elif options.drainage.interfacial_friction_factor is not None and (cosine is None or tangent == 0):
        drainage = MechanismEstimate('UNASSESSED', limitations=('PHYSICAL_STRESS_PROJECTION_OR_DRAINAGE_DIRECTION_UNKNOWN',))
    else:
        shear = options.drainage.signed_shear_pa
        if options.drainage.interfacial_friction_factor is not None:
            shear = .5*options.drainage.interfacial_friction_factor*state.gas_density*state.reference_velocity**2*cosine
        drainage = film_drainage(state,
            liquid_mass_flow=availability.values['total_new_liquid_mass_flow'], collection_length=length,
            wetted_fraction=options.drainage.wetted_fraction, gravity_tangent=options.gravity*tangent,
            signed_shear=shear,
            excess_pressure_gradient=options.drainage.excess_pressure_gradient,
            clear_gap=geometry.clear_gap)
    if state.liquid is None:
        capillary = MechanismEstimate('UNASSESSED', limitations=('LIQUID_PROPERTIES_UNKNOWN',))
    else:
        capillary = MechanismEstimate('CAPILLARY_SCALE_ONLY',
            dict(capillary_length=capillary_length(state.liquid.density, state.gas_density,
                state.liquid.surface_tension, options.gravity)))
        if geometry.clear_gap is not None:
            slit = static_capillary_head(geometry.clear_gap, options.surface.shape_angle_deg,
                                        state.liquid, state.gas_density, options.gravity)
            capillary = MechanismEstimate(slit.status, dict(capillary.values, **slit.values),
                                          slit.assumptions, slit.limitations)
    hydraulic = wet_hydraulic_scenario(state, geometry, options.wet_hydraulics, drainage)
    if (availability.values['liquid_available'] is False
            and (hydraulic.values.get('projected_blockage') not in (None, 0.)
                 or hydraulic.values.get('additional_irreversible') not in (None, 0.))
            and hydraulic.status == 'QUALIFIED_ENGINEERING_SCENARIO'):
        hydraulic = MechanismEstimate('UNASSESSED', dict(hydraulic.values, corrected_pressure=None,
            additional_irreversible=None), limitations=('NO_LIQUID_FOR_SPECIFIED_RESTRICTION',))
    return CondensateScenarioResult(label, size, motion, drainage, release, transport,
        capillary, hydraulic, geometry.assumptions+(
            f'surface: {options.surface.name}; {options.surface.provenance}',
            f'surface angles [deg]: advancing={options.surface.advancing_angle_deg:g}, '
            f'receding={options.surface.receding_angle_deg:g}, cap={options.surface.shape_angle_deg:g}; '
            f'morphology={options.surface.morphology}; contact-line factor={options.aerodynamics.contact_line_factor:g}',
            f'velocity basis: {state.velocity_basis}; Cd*kappa^2={options.aerodynamics.force_factor:g}',
            'film and isolated-drop topologies are alternative scenarios, not simultaneous inventories'))


class EngineeringCondensateProvider:
    model_id = 'qualified_0d_condensate_engineering'

    def assess(self, state, geometry, options):
        availability = liquid_availability(state, options)
        if not state.converged:
            return CondensateManagementResult('UNASSESSED', availability, None,
                state=state, geometry=geometry, limitations=('THERMAL_SOLUTION_NOT_ACCEPTED',))
        if state.liquid is None:
            return CondensateManagementResult('UNASSESSED', availability, None,
                state=state, geometry=geometry, limitations=('LIQUID_PROPERTIES_UNKNOWN',))
        representative = _scenario('representative', state, geometry, options, availability)
        alternatives = []
        if options.include_alternatives:
            definitions = [('small_capillary_dimension', replace(options, size=DropSize(fraction=.1))),
                ('half_clear_gap', replace(options, size=DropSize('clear_gap'))),
                ('half_gravity_footprint', replace(options, size=DropSize('gravity_limit'))),
                ('half_edge_capacity_volume', replace(options, size=DropSize('edge_capacity')))]
            if options.surface.provenance.startswith('manufactured'):
                name = 'pinned_low' if options.surface.name != 'pinned_low' else 'pinned_high'
                definitions.append(('alternative_hysteresis', replace(options, surface=SurfaceCondition.preset(name))))
            for label, multiplier in [('weak_aerodynamic_exposure', .3*.35**2),
                                      ('strong_aerodynamic_exposure', 2.*2.**2)]:
                aero = AerodynamicAssumptions(combined_force_factor=options.aerodynamics.force_factor*multiplier,
                                               contact_line_factor=options.aerodynamics.contact_line_factor)
                definitions.append((label, replace(options, aerodynamics=aero)))
            alternatives = [_scenario(label, state, geometry, selection, availability)
                            for label, selection in definitions]
        spread = {}
        for mechanism, quantity in [('surface_motion', 'critical_reference_velocity'),
                                     ('edge_release', 'critical_reference_velocity'),
                                     ('transport', 'terminal_velocity')]:
            values = [getattr(case, mechanism).values.get(quantity)
                      for case in [representative]+alternatives]
            values = [x for x in values if x is not None]
            if values:
                spread[f'{mechanism}.{quantity}'] = (min(values), max(values))
        conditions = []
        if availability.values['liquid_available'] is not True:
            conditions.append('liquid availability or initial inventory controls active interpretation')
        if representative.surface_motion.values.get('current_speed_exceeds_onset'):
            conditions.append('surface motion possible; drainage or edge feeding is a separate outcome')
        if representative.edge_release.values.get('active_release_possible'):
            conditions.append('specified fed-edge release possible under the assumed neck capacity')
        if representative.transport.values.get('transport_status') == 'NO_DOWNWARD_TERMINAL_SETTLING':
            conditions.append('an already released drop has no downward terminal settling')
        if representative.drainage.status in ('NO_ADMISSIBLE_STEADY_BRANCH', 'NO_STEADY_DRAINAGE_DRIVE'):
            conditions.append('stated steady film path cannot drain the supplied loading')
        assessed = [representative.surface_motion, representative.drainage,
                    representative.edge_release, representative.transport]
        status = ('PARTIALLY_ASSESSED' if any(x.status in ('UNASSESSED', 'GEOMETRY_OR_TOPOLOGY_INADMISSIBLE')
                                             for x in assessed) else 'ENGINEERING_ASSESSMENT')
        return CondensateManagementResult(status, availability, representative, tuple(alternatives),
            spread, state, geometry, tuple(conditions), geometry.limitations+(
                'scenario spread is not a statistical confidence interval or conservative safety bound',
                'normal lift-off, automatic bridge formation/rupture, film shedding and outlet mass fraction unresolved'))


def assess_condensate(state, geometry, options=None, *, allow_engineering_estimates=False,
                      provider=None):
    """Explicit opt-in assessment of an accepted state; no thermal iterations."""
    if type(allow_engineering_estimates) is not bool:
        raise TypeError('allow_engineering_estimates must be bool.')
    if not allow_engineering_estimates:
        raise ValueError('Condensate assessment requires explicit engineering authorization.')
    options = options or CondensateManagementOptions()
    if not isinstance(options, CondensateManagementOptions):
        raise TypeError('options must be CondensateManagementOptions.')
    if options.liquid is not None:
        state = replace(state, liquid=options.liquid)
    selected = provider or EngineeringCondensateProvider()
    result = selected.assess(state, geometry, options)
    if not isinstance(result, CondensateManagementResult):
        raise TypeError('Condensate provider must return CondensateManagementResult.')
    return result
