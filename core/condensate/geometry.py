# SPDX-License-Identifier: GPL-3.0-only
"""Local physical geometry for condensate estimates, independent of NTU topology."""
from __future__ import annotations

from math import cos, pi, sin, sqrt
from dataclasses import replace
from .types import CondensateGeometry


def dot(left, right):
    return sum(a*b for a, b in zip(left, right))


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def normalized(vector):
    length = sqrt(dot(vector, vector))
    return None if length < 1e-14 else tuple(x/length for x in vector)


def tangent_directions(normal, gas_direction):
    """Tangent gravity magnitude fraction and cosine to projected gas direction."""
    if normal is None:
        return None, None, False
    gravity = (0., 0., -1.)
    tangent_gravity = tuple(g-dot(gravity, normal)*n for g, n in zip(gravity, normal))
    fraction = sqrt(dot(tangent_gravity, tangent_gravity))
    if gas_direction is None:
        return fraction, None, False
    tangent_gas = tuple(g-dot(gas_direction, normal)*n for g, n in zip(gas_direction, normal))
    direction = normalized(tangent_gas)
    if direction is None:
        return fraction, 0., False
    cosine = 0. if fraction < 1e-14 else dot(tangent_gravity, direction)/fraction
    return min(1., fraction), max(-1., min(1., cosine)), True


def resolve_condensate_geometry(bundle, options):
    """Resolve compatible local patches, never invent a bank throat/exposure.

    A horizontal tube's azimuth uses the crossflow frame (axis perpendicular
    to the horizontal gas projection); this does not change gravity projections.
    Unknown tube orientation remains unknown. More complex fins require an
    explicit, justified local_geometry override.
    """
    if options.local_geometry is not None:
        local = options.local_geometry
        if not local.assumptions:
            return CondensateGeometry('unresolved', limitations=('LOCAL_SCENARIO_JUSTIFICATION_REQUIRED',))
        return replace(local,
            surface_normal=local.surface_normal or options.orientation.surface_normal,
            gas_direction=local.gas_direction or options.orientation.gas_direction)
    from core.geometry.tube import BareTube, TubeOrientation
    from core.geometry.elliptical_tube import EllipticalTube
    from core.geometry.finned_tube import CircularFinnedTube
    from core.geometry.rectangular_finned_tube import RectangularFinnedEllipticalTube

    tube = getattr(bundle, 'tube', None)
    if tube is None:
        return CondensateGeometry('unresolved', limitations=('TUBE_GEOMETRY_UNAVAILABLE',))
    core = getattr(tube, 'core_tube', tube)
    physical = options.orientation
    gas = physical.gas_direction
    axis = physical.tube_axis
    declared = []
    limitations = []
    if axis is None:
        orientation = getattr(core, 'tube_orientation', None)
        if orientation is TubeOrientation.HORIZONTAL:
            axis = ((0., 1., 0.) if gas is None or abs(gas[2]) > 1-1e-12 else
                    normalized(cross((0., 0., 1.), gas)))
            declared.append('horizontal tube axis in physical crossflow frame')
        elif orientation in (TubeOrientation.VERTICAL_UPWARD, TubeOrientation.VERTICAL_DOWNWARD):
            axis = (0., 0., 1. if orientation is TubeOrientation.VERTICAL_UPWARD else -1.)
        else:
            limitations.append('PHYSICAL_TUBE_AXIS_UNSPECIFIED')
    if gas is None:
        limitations.append('PHYSICAL_GAS_DIRECTION_UNSPECIFIED')
    elif axis is not None and abs(dot(axis, gas)) > 1-1e-10:
        limitations.append('GAS_PARALLEL_TO_TUBE_AXIS_OUTSIDE_CROSSFLOW_MAPPING')
        gas = None
    normal = physical.surface_normal
    gap = width = length = edge = count = radius = None
    uniform = False
    common = getattr(bundle, 'continuous_fin_geometry', None)
    if common is not None:
        family = 'continuous_plain_fin'
        gap = common.pitch-common.thickness
        width = min(bundle.pitch_transverse-common.collar_outer_diameter,
                    bundle.pitch_longitudinal-common.collar_outer_diameter)/2
        if width <= 0:
            return CondensateGeometry(family, limitations=('NO_RESOLVED_PLAIN_FIN_PATCH',))
        length = width
        edge = common.thickness
        count = 2.*common.sheet_count
        uniform = True
        normal = normal if normal is not None else axis
        declared.append('local clear ligament collection path; common-sheet redistribution unmodeled')
    elif type(tube) is CircularFinnedTube:
        family = 'individual_circular_fin'
        gap = tube.clear_spacing_root
        width = length = (tube.D_fin-tube.D_root)/2
        edge = tube.fin_thickness_tip_effective
        count = bundle.n_tubes_total*tube.length_effective/tube.fin_pitch
        uniform = tube.fin_thickness_root == tube.fin_thickness_tip_effective
        normal = normal if normal is not None else axis
        declared.append('representative radial clear ligament on an individual fin face')
        if not uniform:
            declared.append('tapered fin: root gap bounds local contact; no uniform-gap pressure inference')
    elif type(tube) is RectangularFinnedEllipticalTube:
        family = 'individual_rectangular_fin'
        gap = tube.fin.axial_pitch-tube.fin.thickness
        width = length = min(tube.fin.outer_width/2-core.outer_semi_minor_axis,
                             tube.fin.outer_height/2-core.outer_semi_major_axis)
        edge = tube.fin.thickness
        count = bundle.n_tubes_total*tube.length_effective/tube.fin.axial_pitch
        uniform = True
        normal = normal if normal is not None else axis
        declared.append('local shortest clear fin ligament; no root-to-edge redistribution prediction')
    elif type(tube) in (BareTube, EllipticalTube):
        family = 'bare_circular' if type(tube) is BareTube else 'bare_elliptical'
        if type(tube) is BareTube:
            radius = tube.D_o/2
            width = pi*tube.D_o/4
            length = pi*tube.D_o/2
            if normal is None and axis is not None:
                crown = normalized(tuple(-dot((0., 0., 1.), axis)*a+u
                                          for a, u in zip(axis, (0., 0., 1.))))
                if crown is not None:
                    side = normalized(cross(axis, crown))
                    if gas is not None and dot(side, gas) < 0:
                        side = tuple(-x for x in side)
                    angle = pi/4 if physical.patch_angle_rad is None else physical.patch_angle_rad
                    normal = tuple(cos(angle)*a+sin(angle)*b for a, b in zip(crown, side))
                    declared.append('upper-quarter circular patch when no patch angle is supplied')
                elif gas is not None:
                    normal = normalized(cross(axis, gas))
                    declared.append('side patch on a vertical bare tube')
        else:
            a, b = core.outer_semi_major_axis, core.outer_semi_minor_axis
            parameter = physical.patch_angle_rad
            if axis is not None and gas is not None and parameter is not None:
                flow = normalized(tuple(g-dot(gas, axis)*v for g, v in zip(gas, axis)))
                transverse = normalized(cross(axis, flow)) if flow is not None else None
                if transverse is not None:
                    rotation = core.orientation_angle
                    major = tuple(cos(rotation)*x+sin(rotation)*y for x, y in zip(flow, transverse))
                    minor = tuple(-sin(rotation)*x+cos(rotation)*y for x, y in zip(flow, transverse))
                    if normal is None:
                        normal = normalized(tuple(cos(parameter)/a*x+sin(parameter)/b*y
                                                  for x, y in zip(major, minor)))
                    radius = (a*a*sin(parameter)**2+b*b*cos(parameter)**2)**1.5/(a*b)
                    width = min(a, b)
                    length = core.outside_perimeter/2
                    declared.append('explicit ellipse parameter, physical axis and geometric normal/curvature')
            if radius is None:
                limitations.append('ELLIPSE_LOCAL_PARAMETER_OR_FRAME_UNRESOLVED')
        # A circumferential path drains around a horizontal tube. On a
        # vertical tube gravity instead acts along its axis, irrespective of
        # the sign used for the tube-side flow direction. This is a geometric
        # engineering hypothesis, not a measured connected wet length.
        if axis is not None and abs(abs(axis[2])-1.) < 1e-10:
            length = core.length_effective
            declared.append('full effective axial tube length as representative vertical bare-tube '
                            'collection path; connected wet length is not measured')
        elif axis is not None and abs(axis[2]) < 1e-10:
            declared.append('half outside perimeter as representative horizontal bare-tube collection path')
        else:
            length = None
            if options.drainage.collection_length is None:
                limitations.append('BARE_DRAINAGE_PATH_REQUIRES_EXPLICIT_LENGTH')
            else:
                declared.append('explicit collection length supplies the unresolved/inclined bare-tube path')
    else:
        return CondensateGeometry('unsupported', gas_direction=gas,
            limitations=('GEOMETRY_REQUIRES_JUSTIFIED_LOCAL_SCENARIO',))
    if normal is None:
        limitations.append('LOCAL_SURFACE_NORMAL_UNRESOLVED')
    return CondensateGeometry(family, gap, width, radius, length, edge, count,
        normal, gas, tuple(declared), tuple(limitations), uniform)
