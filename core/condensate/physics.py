# SPDX-License-Identifier: GPL-3.0-only
"""Independent 0D force, film and transport balances, SI throughout.

References and derivations: docs/condensate_management.md. These engineering
approximations are separate events; none predicts an outlet liquid fraction.
"""
from __future__ import annotations

from math import cos, exp, pi, sin, sqrt, tan
from scipy.optimize import brentq

from .types import (AerodynamicAssumptions, CondensateOperatingState,
                    LiquidProperties, MechanismEstimate, SurfaceCondition,
                    TransportAssumptions, finite)


def capillary_length(liquid_density, gas_density, surface_tension, gravity=9.81):
    for key, value in (('liquid_density', liquid_density), ('gas_density', gas_density),
                       ('surface_tension', surface_tension), ('gravity', gravity)):
        finite(key, value, minimum=0, strict=True)
    if liquid_density <= gas_density:
        raise ValueError('Require positive liquid/gas density difference.')
    return sqrt(surface_tension/((liquid_density-gas_density)*gravity))


def spherical_cap(*, surface, volume=None, footprint_diameter=None):
    """Cap volume [m3], footprint/height/span [m], transverse silhouette [m2].

    Geometric integration of a sphere cut by a plane. The footprint diameter
    is not the equivalent-volume diameter. Obtuse caps bulge beyond it.
    """
    if (volume is None) == (footprint_diameter is None):
        raise ValueError('Supply exactly one volume or footprint diameter.')
    theta = surface.shape_angle_deg*pi/180
    ratio = tan(theta/2)
    if volume is not None:
        finite('drop volume', volume, minimum=0, strict=True)
        radius = (6*volume/(pi*ratio*(3+ratio*ratio)))**(1/3)
    else:
        radius = finite('footprint_diameter', footprint_diameter, minimum=0, strict=True)/2
    height = radius*ratio
    volume = pi*height*(3*radius*radius+height*height)/6
    sphere_radius = (radius*radius+height*height)/(2*height)
    # Stable small-angle evaluation of the circular-segment silhouette.
    segment = (theta-sin(theta)*cos(theta) if theta > 1e-3 else
               2*theta**3/3-2*theta**5/15+4*theta**7/315)
    return dict(volume=volume, footprint_diameter=2*radius, height=height,
                projected_area=sphere_radius*sphere_radius*segment,
                equivalent_volume_diameter=(6*volume/pi)**(1/3),
                maximum_span=(2*radius if theta <= pi/2 else 2*sphere_radius))


def force_onset(retention, weight, gravity_dot_flow):
    """First loss of an isotropic resultant capacity, not a velocity trajectory.

    Furmidge-type tangential retention plus an explicitly assumed circular
    force-capacity domain. Also reused as a declared net-neck approximation.
    """
    finite('retention', retention, minimum=0)
    finite('weight', weight, minimum=0)
    finite('gravity_dot_flow', gravity_dot_flow)
    if abs(gravity_dot_flow) > 1+1e-12:
        raise ValueError('Force-direction cosine must lie in [-1,1].')
    direction = max(-1., min(1., gravity_dot_flow))  # unit-vector roundoff only
    if retention == 0:
        return 'ZERO_RETENTION', 0.
    if weight >= retention:
        return 'GRAVITY_MOBILE_AT_ZERO_GAS', 0.
    required = -weight*direction+sqrt(retention**2-weight**2*(1-direction**2))
    return 'ENGINEERING_ESTIMATE', required


def attached_motion(shape, surface, state, aerodynamics, *, gravity=9.81,
                    tangent_gravity_fraction=1., gravity_dot_flow=0.,
                    clear_gap=None, patch_width=None, curvature_radius=None,
                    tangential_gas_available=True):
    """Contact-line retention; normal attachment is assumed, never inferred."""
    if state.liquid is None:
        return MechanismEstimate('UNASSESSED', limitations=('LIQUID_PROPERTIES_UNKNOWN',))
    finite('gravity', gravity, minimum=0, strict=True)
    finite('tangent_gravity_fraction', tangent_gravity_fraction, minimum=0)
    if tangent_gravity_fraction > 1:
        raise ValueError('Tangent gravity fraction must not exceed one.')
    liquid = state.liquid
    hysteresis = cos(surface.receding_angle_deg*pi/180)-cos(surface.advancing_angle_deg*pi/180)
    retention = aerodynamics.contact_line_factor*liquid.surface_tension*shape['footprint_diameter']*hysteresis
    weight = (liquid.density-state.gas_density)*shape['volume']*gravity*tangent_gravity_fraction
    status, required = force_onset(retention, weight, gravity_dot_flow)
    reasons = []
    if surface.morphology != 'isolated_drop':
        reasons.append('FILM_IS_NOT_AN_ISOLATED_DROP')
    if clear_gap is not None and shape['height'] >= clear_gap:
        reasons.append('OPPOSING_SURFACE_CONTACT')
    if patch_width is not None and shape['maximum_span'] >= patch_width:
        reasons.append('CONTACT_PATCH_EXCEEDS_GEOMETRY')
    curvature_ratio = None if curvature_radius is None else shape['maximum_span']/curvature_radius
    if curvature_ratio is not None and curvature_ratio > .1:
        # Declared local-flat engineering tolerance, not an empirical law.
        reasons.append('LOCAL_FLAT_APPROXIMATION_POOR')
    if not tangential_gas_available and required > 0:
        reasons.append('NO_RESOLVED_TANGENTIAL_GAS_FORCE')
    reference = sqrt(2*required/(state.gas_density*shape['projected_area']*aerodynamics.force_factor))
    local = (None if aerodynamics.combined_force_factor is not None else
             reference*aerodynamics.local_velocity_ratio)
    values = dict(shape, retention_force=retention, tangent_weight=weight,
        drag_required=required, critical_reference_velocity=None if reasons else reference,
        critical_local_velocity=None if reasons else local,
        velocity_ratio=None if reasons or reference == 0 else state.reference_velocity/reference,
        current_speed_exceeds_onset=None if reasons else state.reference_velocity >= reference,
        curvature_ratio=curvature_ratio, aerodynamic_force_factor=aerodynamics.force_factor,
        Bo=(liquid.density-state.gas_density)*gravity*shape['footprint_diameter']**2/liquid.surface_tension,
        We_local=None if local is None else state.gas_density*local**2*shape['footprint_diameter']/liquid.surface_tension,
        Re_local=None if local is None else state.gas_density*local*shape['footprint_diameter']/state.gas_viscosity,
        opposing_droplet_contact_possible=clear_gap is not None and 2*shape['height'] >= clear_gap)
    return MechanismEstimate('GEOMETRY_OR_TOPOLOGY_INADMISSIBLE' if reasons else status,
        values, ('static cap; isotropic tangent retention; normal attachment assumed',),
        tuple(reasons)+('motion does not establish airborne release',
                        'loaded shape and local drag remain engineering assumptions'))


def gravity_limited_footprint(surface, liquid, gas_density, gravity_tangent,
                              contact_line_factor=pi/4):
    finite('gravity_tangent', gravity_tangent, minimum=0)
    finite('contact_line_factor', contact_line_factor, minimum=0, strict=True)
    finite('gas_density', gas_density, minimum=0, strict=True)
    if liquid.density <= gas_density:
        raise ValueError('Require positive liquid/gas density difference.')
    if gravity_tangent == 0:
        return None
    cap = spherical_cap(surface=surface, footprint_diameter=1.)
    hysteresis = cos(surface.receding_angle_deg*pi/180)-cos(surface.advancing_angle_deg*pi/180)
    return sqrt(contact_line_factor*liquid.surface_tension*hysteresis/
                ((liquid.density-gas_density)*gravity_tangent*cap['volume']))


def _drag_product(reynolds, law):
    """Cd*Re^2, including its finite zero-Re limit."""
    if law == 'schiller_naumann':
        return 24*reynolds*(1+.15*reynolds**.687)
    return .28*reynolds**2+6*reynolds**1.5+21*reynolds


def terminal_slip(diameter, state, *, gravity=9.81, options=None):
    """Free-drop terminal slip [m/s]; explicit drag-law selection and domain.

    Schiller-Naumann: 0<Re<1000 (van Wachem et al. 2025, Eq. 3.6).
    Extended sphere: SN through 200; Sommers et al. 2012 Eq.18 above 200
    below 4000. Its small jump is rejected where neither branch has a root.
    Creeping/interface limits: Ervik & Bjoerklund 2017, Eqs.40/48.
    Atlas reference: Chen et al. 2020 Eq.2; reference rain only.
    """
    finite('free volume diameter', diameter, minimum=0, strict=True)
    finite('gravity', gravity, minimum=0, strict=True)
    options = options or TransportAssumptions()
    if state.liquid is None:
        return MechanismEstimate('UNASSESSED', limitations=('LIQUID_PROPERTIES_UNKNOWN',))
    liquid = state.liquid
    drho = liquid.density-state.gas_density
    model = options.drag_model
    values = dict(equivalent_volume_diameter=diameter, drag_model=model)
    if model == 'atlas_reference':
        if not options.reference_air_rain:
            return MechanismEstimate('UNASSESSED', values, limitations=('REFERENCE_AIR_RAIN_AUTHORIZATION_REQUIRED',))
        if not .0006 <= diameter <= .005:
            return MechanismEstimate('OUTSIDE_DRAG_DOMAIN', values)
        velocity = 9.65-10.3*exp(-600*diameter)
        # No Reynolds/property scaling from the supplied hot-gas state.
        values.update(terminal_velocity=velocity, Re=None, Bo=None, We=None)
        return MechanismEstimate('REFERENCE_RAIN_ONLY', values,
            ('reference water/air rain fit; arbitrary supplied gas properties not used',),
            ('not an operating-state flue-gas transport prediction',))
    if model in ('stokes', 'hadamard_rybczynski'):
        velocity = drho*gravity*diameter**2/(18*state.gas_viscosity)
        if model == 'hadamard_rybczynski':
            velocity *= 3*(liquid.viscosity+state.gas_viscosity)/(3*liquid.viscosity+2*state.gas_viscosity)
        reynolds = state.gas_density*velocity*diameter/state.gas_viscosity
        if reynolds > .1:
            return MechanismEstimate('OUTSIDE_CREEPING_FLOW_DOMAIN', dict(values, Re=reynolds))
    else:
        area_factor = options.oblate_axis_ratio**(-2/3) if model == 'oblate_area' else 1.
        target = 4*state.gas_density*drho*gravity*diameter**3/(3*state.gas_viscosity**2*area_factor)
        if model == 'schiller_naumann':
            if target >= _drag_product(1000., 'schiller_naumann'):
                return MechanismEstimate('OUTSIDE_DRAG_DOMAIN', values, limitations=('Schiller-Naumann requires Re<1000',))
            law, lower, upper = 'schiller_naumann', 0., 1000.
        else:
            low_end = _drag_product(200., 'schiller_naumann')
            high_start = _drag_product(200., 'extended')
            if target <= low_end:
                law, lower, upper = 'schiller_naumann', 0., 200.
            elif target <= high_start:
                return MechanismEstimate('DRAG_TRANSITION_GAP', values,
                    limitations=('the two recovered drag laws have a small discontinuity at Re=200',))
            elif target >= _drag_product(4000., 'extended'):
                return MechanismEstimate('OUTSIDE_DRAG_DOMAIN', values, limitations=('extended sphere requires Re<4000',))
            else:
                law, lower, upper = 'extended', 200., 4000.
        reynolds = brentq(lambda re: _drag_product(re, law)-target, lower, upper, xtol=1e-12)
        velocity = reynolds*state.gas_viscosity/(state.gas_density*diameter)
        values.update(active_drag_branch=law, area_factor=area_factor)
    values.update(terminal_velocity=velocity, Re=reynolds,
                  Bo=drho*gravity*diameter**2/liquid.surface_tension,
                  We=state.gas_density*velocity**2*diameter/liquid.surface_tension)
    return MechanismEstimate('ENGINEERING_ESTIMATE', values,
        ('isolated free drop; uniform unbounded gas',),
        (('oblate projected-area sensitivity only; spherical Cd retained' if model == 'oblate_area'
          else 'spherical/selected interface approximation; deformation and breakup not predicted'),))


def released_drop_transport(diameter, state, gas_direction, *, gravity=9.81, options=None):
    options = options or TransportAssumptions()
    slip = terminal_slip(diameter, state, gravity=gravity, options=options)
    if 'terminal_velocity' not in slip.values or slip.status == 'REFERENCE_RAIN_ONLY':
        return slip
    if gas_direction is None:
        return MechanismEstimate('PARTIALLY_ASSESSED', slip.values, slip.assumptions,
                                 slip.limitations+('PHYSICAL_GAS_DIRECTION_UNKNOWN',))
    upward = state.reference_velocity*gas_direction[2]
    horizontal = state.reference_velocity*sqrt(gas_direction[0]**2+gas_direction[1]**2)
    downward = slip.values['terminal_velocity']-upward
    values = dict(slip.values, gas_upward_velocity=upward,
                  net_downward_velocity=downward, settling_time=None, horizontal_distance=None)
    if downward > 0 and options.fall_height is not None:
        values['settling_time'] = options.fall_height/downward
        values['horizontal_distance'] = horizontal*values['settling_time']
    values['transport_status'] = ('NO_DOWNWARD_TERMINAL_SETTLING' if downward <= 0 else 'DOWNWARD_TERMINAL_SETTLING')
    return MechanismEstimate(slip.status, values,
        slip.assumptions+('whole-drop free-volume release size; terminal gas following',),
        slip.limitations+('no finite-flight acceleration, interception or outlet carryover fraction',))


def film_flux(thickness, liquid, gas_density, *, gravity_tangent, signed_shear=0.,
              excess_pressure_gradient=0.):
    """Integrated planar laminar momentum balance, Reitze et al. 2021 Eqs21-25.

    Downhill positive; pressure gradient excludes gas hydrostatic gradient.
    Returns mass flow per wetted span [kg/(m s)] and velocities [m/s].
    """
    finite('film thickness', thickness, minimum=0)
    finite('gas_density', gas_density, minimum=0, strict=True)
    finite('gravity_tangent', gravity_tangent, minimum=0)
    finite('signed_shear', signed_shear)
    finite('excess_pressure_gradient', excess_pressure_gradient)
    drive = (liquid.density-gas_density)*gravity_tangent-excess_pressure_gradient
    flux = drive*thickness**3/(3*liquid.viscosity)+signed_shear*thickness**2/(2*liquid.viscosity)
    surface = drive*thickness**2/(2*liquid.viscosity)+signed_shear*thickness/liquid.viscosity
    return dict(mass_flux_per_span=liquid.density*flux, surface_velocity=surface,
                mean_velocity=0. if thickness == 0 else flux/thickness,
                drive_pressure_gradient=drive)


def planar_film(*, liquid, gas_density, mass_loading, gravity_tangent,
                signed_shear=0., excess_pressure_gradient=0., maximum_thickness=None):
    """Enumerate all positive cubic branches; no fold is called flooding."""
    finite('mass_loading', mass_loading, minimum=0)
    finite('gas_density', gas_density, minimum=0, strict=True)
    finite('gravity_tangent', gravity_tangent, minimum=0)
    finite('signed_shear', signed_shear)
    finite('excess_pressure_gradient', excess_pressure_gradient)
    if maximum_thickness is not None:
        finite('maximum_thickness', maximum_thickness, minimum=0, strict=True)
    if mass_loading == 0:
        return MechanismEstimate('NO_NEW_LIQUID', dict(thickness=0., mass_loading=0., Re_l=0., roots=()))
    drive = (liquid.density-gas_density)*gravity_tangent-excess_pressure_gradient
    A = liquid.density*drive/(3*liquid.viscosity)
    B = liquid.density*signed_shear/(2*liquid.viscosity)
    if A <= 0 and B <= 0:
        return MechanismEstimate('NO_STEADY_DRAINAGE_DRIVE', dict(thickness=None, mass_loading=mass_loading))
    # Critical points split monotone flux branches. Include the dry boundary.
    turning = -2*B/(3*A) if A != 0 else -1.
    if maximum_thickness is None:
        scale = (mass_loading/abs(A))**(1/3) if A else sqrt(mass_loading/B)
        upper = max(scale*4, turning*2, 1e-12)
    else:
        upper = maximum_thickness
    points = [0.]+([turning] if 0 < turning < upper else [])+[upper]
    residual = lambda d: A*d**3+B*d**2-mass_loading
    roots = [d for d in points if d > 0 and residual(d) == 0]
    for left, right in zip(points[:-1], points[1:]):
        if residual(left)*residual(right) < 0:
            roots.append(brentq(residual, left, right, xtol=1e-16))
    records = []
    for thickness in sorted(set(roots)):
        slope = 3*A*thickness**2+2*B*thickness
        profile = film_flux(thickness, liquid, gas_density, gravity_tangent=gravity_tangent,
            signed_shear=signed_shear, excess_pressure_gradient=excess_pressure_gradient)
        records.append(dict(thickness=thickness, flux_slope=slope,
                            branch='ascending_flux' if slope > 0 else 'descending_or_fold', **profile))
    values = dict(mass_loading=mass_loading, Re_l=4*mass_loading/liquid.viscosity,
                  thickness=None, roots=tuple(records), drive_pressure_gradient=drive)
    admissible = [r for r in records if r['flux_slope'] > 0]
    if len(admissible) != 1:
        return MechanismEstimate('NO_ADMISSIBLE_STEADY_BRANCH', values,
            limitations=('no unique ascending-flux root within geometry; not validated flooding',))
    root = admissible[0]
    thickness = root['thickness']
    values.update(root, surface_reversal=root['surface_velocity'] < 0,
                  net_draining=root['mass_flux_per_span'] > 0,
                  surface_reversal_shear=-drive*thickness/2,
                  zero_net_flux_shear=-2*drive*thickness/3,
                  whole_profile_uphill_shear=-drive*thickness)
    return MechanismEstimate('CONDITIONAL_LAMINAR_FILM', values,
        ('planar fully wetted Newtonian film; prescribed interfacial stress',),
        ('ascending flux is not proof of dynamic/wave stability',))


def film_drainage(state, *, liquid_mass_flow, collection_length, wetted_fraction,
                  gravity_tangent, signed_shear=0., excess_pressure_gradient=0., clear_gap=None):
    if state.liquid is None or state.generation_area is None or liquid_mass_flow is None:
        return MechanismEstimate('UNASSESSED', limitations=('LIQUID_LOADING_OR_PROPERTIES_UNKNOWN',))
    finite('liquid_mass_flow', liquid_mass_flow, minimum=0)
    finite('collection_length', collection_length, minimum=0, strict=True)
    finite('wetted_fraction', wetted_fraction, minimum=0, strict=True)
    if wetted_fraction > 1:
        raise ValueError('wetted_fraction must not exceed one.')
    loading = liquid_mass_flow/state.generation_area*collection_length/wetted_fraction
    film = planar_film(liquid=state.liquid, gas_density=state.gas_density,
        mass_loading=loading, gravity_tangent=gravity_tangent, signed_shear=signed_shear,
        excess_pressure_gradient=excess_pressure_gradient,
        maximum_thickness=None if clear_gap is None else clear_gap/2*(1-1e-9))
    values = dict(film.values, generation_per_area=liquid_mass_flow/state.generation_area,
                  collection_length=collection_length, wetted_fraction=wetted_fraction,
                  signed_shear_pa=signed_shear, excess_pressure_gradient=excess_pressure_gradient,
                  inventory=None, mean_residence_time=None)
    thickness = values.get('thickness')
    if thickness is not None and signed_shear == 0 and excess_pressure_gradient == 0:
        mean = .75*thickness
        inventory = state.liquid.density*state.generation_area*wetted_fraction*mean
        values.update(mean_thickness=mean, inventory=inventory,
                      mean_residence_time=inventory/liquid_mass_flow if liquid_mass_flow > 0 else None)
    return MechanismEstimate(film.status, values,
        film.assumptions+('uniform distributed generation on the stated connected collection path',),
        film.limitations+('film inventory only for the closed no-shear distributed-generation case',))


def edge_release(diameter, state, *, neck_radius, efficiency, aerodynamic_factor=1.,
                 gravity=9.81, gravity_dot_flow=0., available_span=None,
                 feed_mass_flow=None, active_edges=None, initial_drop_present=None):
    """Specified isotropic net neck capacity eta*sigma*perimeter.

    Independently derived capillary/weight/drag balance; whole-drop neck
    rupture is an engineering assumption, not a calibrated shedding law.
    """
    for key, value in (('diameter', diameter), ('neck_radius', neck_radius),
                       ('efficiency', efficiency), ('aerodynamic_factor', aerodynamic_factor)):
        finite(key, value, minimum=0, strict=True)
    if efficiency > 1:
        raise ValueError('Neck efficiency must not exceed one.')
    finite('gravity', gravity, minimum=0, strict=True)
    if available_span is not None:
        finite('available_span', available_span, minimum=0, strict=True)
    if neck_radius >= diameter/2:
        return MechanismEstimate('NECK_NOT_SMALLER_THAN_DROP')
    if available_span is not None and diameter >= available_span:
        return MechanismEstimate('POTENTIAL_GEOMETRY_CONTACT', limitations=('confined drop may contact another surface; bridge formation not predicted',))
    if state.liquid is None:
        return MechanismEstimate('UNASSESSED', limitations=('LIQUID_PROPERTIES_UNKNOWN',))
    volume = pi*diameter**3/6
    capacity = efficiency*2*pi*neck_radius*state.liquid.surface_tension
    weight = (state.liquid.density-state.gas_density)*volume*gravity
    status, force = force_onset(capacity, weight, gravity_dot_flow)
    critical = sqrt(2*force/(state.gas_density*pi*diameter**2/4*aerodynamic_factor))
    maximum_volume = capacity/((state.liquid.density-state.gas_density)*gravity)
    fill = None
    if feed_mass_flow is not None:
        finite('edge feed mass flow', feed_mass_flow, minimum=0)
    if active_edges is not None:
        finite('active_edges', active_edges, minimum=0, strict=True)
    if initial_drop_present is not None and type(initial_drop_present) is not bool:
        raise TypeError('initial_drop_present must be bool or None.')
    if feed_mass_flow is not None and feed_mass_flow > 0 and active_edges is not None:
        fill = state.liquid.density*maximum_volume*active_edges/feed_mass_flow
    forcing_allows_release = state.reference_velocity >= critical
    available = True if (feed_mass_flow is not None and feed_mass_flow > 0) or initial_drop_present is True else (
        False if feed_mass_flow == 0 and initial_drop_present is False else None)
    values = dict(volume=volume, neck_radius=neck_radius, neck_capacity=capacity,
        weight=weight, critical_reference_velocity=critical,
        velocity_ratio=None if critical == 0 else state.reference_velocity/critical,
        hypothetical_speed_exceeds_capacity=state.reference_velocity >= critical,
        gravity_limit_volume=maximum_volume, fill_time=fill,
        edge_feed_mass_flow=feed_mass_flow,
        edge_feed_status='UNKNOWN' if feed_mass_flow is None else 'ZERO_FEED' if feed_mass_flow == 0 else 'SUPPLIED_FEED',
        initial_drop_present=initial_drop_present,
        active_release_possible=None if available is None else available and forcing_allows_release)
    return MechanismEstimate(status, values,
        ('net isotropic neck capacity; specified geometry/efficiency; whole-drop release assumed',),
        ('no residual/satellite mass, neck dynamics or outlet carryover fraction',))


def static_capillary_head(gap, angle_deg, liquid, gas_density, gravity=9.81):
    finite('clear_gap', gap, minimum=0, strict=True)
    finite('contact angle', angle_deg)
    finite('gravity', gravity, minimum=0, strict=True)
    finite('gas_density', gas_density, minimum=0, strict=True)
    if liquid.density <= gas_density:
        raise ValueError('Require positive liquid/gas density difference.')
    if not 0 <= angle_deg <= 180:
        raise ValueError('Contact angle must lie in [0,180] degrees.')
    pressure = 2*liquid.surface_tension*cos(angle_deg*pi/180)/gap
    return MechanismEstimate('STATIC_SLIT_ESTIMATE',
        dict(capillary_pressure=pressure, capillary_head=pressure/((liquid.density-gas_density)*gravity)),
        ('wide slit connected to a reservoir; no retained mass or bridge formation inferred',))


def specified_bridge(*, radius, gap, surface, state, aerodynamic_factor=1.,
                     contact_line_factor=pi/4, gravity=9.81, gravity_dot_flow=0.):
    finite('bridge radius', radius, minimum=0, strict=True)
    finite('bridge gap', gap, minimum=0, strict=True)
    finite('aerodynamic_factor', aerodynamic_factor, minimum=0, strict=True)
    finite('contact_line_factor', contact_line_factor, minimum=0, strict=True)
    finite('gravity', gravity, minimum=0, strict=True)
    if surface.shape_angle_deg != 90:
        return MechanismEstimate('CYLINDER_SHAPE_INCONSISTENT', limitations=('static cylindrical bridge requires a 90 degree shape angle',))
    if state.liquid is None:
        return MechanismEstimate('UNASSESSED', limitations=('LIQUID_PROPERTIES_UNKNOWN',))
    liquid = state.liquid
    volume = pi*radius**2*gap
    hysteresis = cos(surface.receding_angle_deg*pi/180)-cos(surface.advancing_angle_deg*pi/180)
    retention = 4*contact_line_factor*liquid.surface_tension*radius*hysteresis
    status, force = force_onset(retention, (liquid.density-state.gas_density)*volume*gravity,
                               gravity_dot_flow)
    critical = sqrt(2*force/(state.gas_density*(2*radius*gap)*aerodynamic_factor))
    return MechanismEstimate(status, dict(volume=volume, projected_area=2*radius*gap,
        laplace_pressure=liquid.surface_tension/radius,
        axial_tension=pi*radius*liquid.surface_tension,
        critical_movement_reference_velocity=critical,
        pressure_deformation_reference_velocity=sqrt(2*liquid.surface_tension/(radius*state.gas_density*aerodynamic_factor)),
        free_filament_rayleigh_ratio=gap/(2*pi*radius)),
        ('specified existing cylinder; Laplace pressure included in net axial tension',),
        ('movement and deformation scales do not predict bridge formation, stability or rupture',))


def projected_bridge_blockage(*, projected_areas, passage_area):
    """Known non-overlapping bridge projections; no retained-volume conversion."""
    finite('passage_area', passage_area, minimum=0, strict=True)
    areas = [finite('projected bridge area', x, minimum=0) for x in projected_areas]
    fraction = sum(areas)/passage_area
    if fraction >= 1:
        raise ValueError('Specified bridge projections close the passage.')
    return MechanismEstimate('SPECIFIED_PROJECTED_BLOCKAGE', dict(projected_blockage=fraction),
                             ('supplied projections are non-overlapping in the same actual flow passage',))
