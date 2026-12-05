# SPDX-License-Identifier: GPL-3.0-only
"""Explicit SI inputs and results for a qualified, post-solve 0D assessment.

Engineering presets are hypotheses, never measured material properties.
No result here partitions condensate mass or modifies thermal/hydraulic state.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from math import isfinite, pi, sqrt
from numbers import Real
from typing import Mapping, Protocol


def finite(name, value, *, minimum=None, strict=False):
    if isinstance(value, bool) or not isinstance(value, Real) or not isfinite(value):
        raise ValueError(f'{name} must be a finite SI number.')
    if minimum is not None and (value <= minimum if strict else value < minimum):
        raise ValueError(f'{name} must be {">" if strict else ">="} {minimum}.')
    return float(value)


def unit_vector(name, value):
    if not isinstance(value, (tuple, list)) or len(value) != 3:
        raise ValueError(f'{name} must contain three direction components.')
    values = tuple(finite(name, x) for x in value)
    norm = sqrt(sum(x*x for x in values))
    if abs(norm-1) > 1e-10:
        raise ValueError(f'{name} must be a unit direction, not a velocity vector.')
    return values


@dataclass(frozen=True)
class LiquidProperties:
    density: float
    viscosity: float
    surface_tension: float
    provenance: str = 'explicit liquid properties'

    def __post_init__(self):
        for key in ('density', 'viscosity', 'surface_tension'):
            finite(key, getattr(self, key), minimum=0, strict=True)
        if not self.provenance:
            raise ValueError('Liquid property provenance is required.')

    @classmethod
    def water(cls, temperature):
        """Pure saturated liquid assumption; IAPWS-IF97 and IAPWS surface tension.

        No acid/contaminant mixture or arbitrary-temperature fallback is implied.
        The installed iapws dependency evaluates its own property validity.
        """
        from iapws import IAPWS97
        finite('liquid temperature', temperature, minimum=0, strict=True)
        point = IAPWS97(T=temperature, x=0)
        return cls(point.rho, point.mu, point.sigma,
                   'pure saturated water at accepted wall temperature; chemistry assumed')


@dataclass(frozen=True)
class SurfaceCondition:
    advancing_angle_deg: float
    receding_angle_deg: float
    shape_angle_deg: float
    name: str = 'explicit surface condition'
    morphology: str = 'isolated_drop'
    provenance: str = 'explicit input'

    def __post_init__(self):
        for key in ('advancing_angle_deg', 'receding_angle_deg', 'shape_angle_deg'):
            finite(key, getattr(self, key))
        if not 0 <= self.receding_angle_deg <= self.advancing_angle_deg <= 180:
            raise ValueError('Require 0 <= receding <= advancing <= 180 degrees.')
        if not 0 < self.shape_angle_deg < 180:
            raise ValueError('Shape angle must lie strictly between 0 and 180 degrees.')
        if not self.receding_angle_deg <= self.shape_angle_deg <= self.advancing_angle_deg:
            raise ValueError('The selected static cap shape must lie within its hysteresis interval.')
        if self.morphology not in ('isolated_drop', 'film'):
            raise ValueError('Unknown surface morphology.')

    @classmethod
    def preset(cls, name):
        # Manufactured engineering scenarios, not exact Cu/Al/steel wetting data.
        pairs = {'pinned_high': (120., 60., 90., 'isolated_drop'),
                 'pinned_low': (100., 80., 90., 'isolated_drop'),
                 'wetting_film': (30., 10., 20., 'film'),
                 'repellent_drop': (160., 140., 150., 'isolated_drop')}
        if name not in pairs:
            raise ValueError(f'Unknown surface preset: {name}')
        a, r, shape, morphology = pairs[name]
        return cls(a, r, shape, name, morphology,
                   'manufactured engineering scenario; no material inference')


@dataclass(frozen=True)
class AerodynamicAssumptions:
    drag_coefficient: float = 1.
    local_velocity_ratio: float = 1.
    combined_force_factor: float | None = None
    contact_line_factor: float = pi/4

    def __post_init__(self):
        for key in ('drag_coefficient', 'local_velocity_ratio', 'contact_line_factor'):
            finite(key, getattr(self, key), minimum=0, strict=True)
        if self.combined_force_factor is not None:
            finite('combined_force_factor', self.combined_force_factor, minimum=0, strict=True)
            if self.drag_coefficient != 1. or self.local_velocity_ratio != 1.:
                raise ValueError('Supply Cd*kappa^2 or separate Cd/kappa, not both.')

    @property
    def force_factor(self):
        return (self.combined_force_factor if self.combined_force_factor is not None
                else self.drag_coefficient*self.local_velocity_ratio**2)


@dataclass(frozen=True)
class DropSize:
    closure: str = 'capillary_length'
    fraction: float = .5
    equivalent_volume_diameter: float | None = None
    footprint_diameter: float | None = None

    def __post_init__(self):
        if self.closure not in ('capillary_length', 'clear_gap', 'gravity_limit',
                                'edge_capacity', 'specified'):
            raise ValueError('Unknown characteristic-size closure.')
        finite('size fraction', self.fraction, minimum=0, strict=True)
        supplied = (self.equivalent_volume_diameter, self.footprint_diameter)
        if self.closure == 'specified':
            if sum(x is not None for x in supplied) != 1:
                raise ValueError('Specify exactly one volume diameter or footprint diameter.')
        elif any(x is not None for x in supplied):
            raise ValueError('Explicit diameters require the specified size closure.')
        for x in supplied:
            if x is not None:
                finite('drop dimension', x, minimum=0, strict=True)


@dataclass(frozen=True)
class PhysicalOrientation:
    """World z is upward; gas direction is independent of thermal arrangement.

    Directions are physical, not a counterflow/crossflow thermal selector.
    A local normal/axis override uses this same world frame.
    """
    gas_direction: tuple[float, float, float] | None = None
    tube_axis: tuple[float, float, float] | None = None
    surface_normal: tuple[float, float, float] | None = None
    patch_angle_rad: float | None = None

    def __post_init__(self):
        for key in ('gas_direction', 'tube_axis', 'surface_normal'):
            value = getattr(self, key)
            if value is not None:
                object.__setattr__(self, key, unit_vector(key, value))
        if self.patch_angle_rad is not None:
            finite('patch_angle_rad', self.patch_angle_rad)

    @classmethod
    def gas_flow(cls, direction, **kwargs):
        vectors = {'horizontal': (1., 0., 0.), 'upward': (0., 0., 1.),
                   'downward': (0., 0., -1.)}
        if direction not in vectors:
            raise ValueError('Gas direction must be horizontal, upward or downward.')
        return cls(gas_direction=vectors[direction], **kwargs)


@dataclass(frozen=True)
class DrainageAssumptions:
    collection_length: float | None = None
    wetted_fraction: float = 1.
    signed_shear_pa: float = 0.
    excess_pressure_gradient: float = 0.
    interfacial_friction_factor: float | None = None

    def __post_init__(self):
        if self.collection_length is not None:
            finite('collection_length', self.collection_length, minimum=0, strict=True)
        finite('wetted_fraction', self.wetted_fraction, minimum=0, strict=True)
        if self.wetted_fraction > 1:
            raise ValueError('wetted_fraction must not exceed one.')
        finite('signed_shear_pa', self.signed_shear_pa)
        finite('excess_pressure_gradient', self.excess_pressure_gradient)
        if self.interfacial_friction_factor is not None:
            finite('interfacial_friction_factor', self.interfacial_friction_factor, minimum=0, strict=True)
            if self.signed_shear_pa != 0:
                raise ValueError('Select specified signed stress or a reference-speed friction-factor scenario.')


@dataclass(frozen=True)
class EdgeAssumptions:
    neck_radius: float | None = None
    neck_efficiency: float = .5
    feed_fraction: float | None = None
    active_edge_count: float | None = None
    confined_to_gap: bool = False
    aerodynamic_force_factor: float | None = None

    def __post_init__(self):
        for key in ('neck_radius', 'active_edge_count'):
            value = getattr(self, key)
            if value is not None:
                finite(key, value, minimum=0, strict=True)
        finite('neck_efficiency', self.neck_efficiency, minimum=0, strict=True)
        if self.neck_efficiency > 1:
            raise ValueError('neck_efficiency must not exceed one.')
        if self.feed_fraction is not None:
            finite('feed_fraction', self.feed_fraction, minimum=0)
            if self.feed_fraction > 1:
                raise ValueError('feed_fraction must not exceed one.')
        if type(self.confined_to_gap) is not bool:
            raise TypeError('confined_to_gap must be bool.')
        if self.aerodynamic_force_factor is not None:
            finite('edge aerodynamic_force_factor', self.aerodynamic_force_factor, minimum=0, strict=True)


@dataclass(frozen=True)
class TransportAssumptions:
    drag_model: str = 'sphere_extended'
    fall_height: float | None = None
    oblate_axis_ratio: float = 1.
    reference_air_rain: bool = False

    def __post_init__(self):
        if self.drag_model not in ('stokes', 'hadamard_rybczynski', 'schiller_naumann',
                                   'sphere_extended', 'oblate_area', 'atlas_reference'):
            raise ValueError('Unknown free-drop drag model.')
        if self.fall_height is not None:
            finite('fall_height', self.fall_height, minimum=0, strict=True)
        finite('oblate_axis_ratio', self.oblate_axis_ratio, minimum=0, strict=True)
        if self.oblate_axis_ratio > 1:
            raise ValueError('Oblate minor/major axis ratio must not exceed one.')
        if type(self.reference_air_rain) is not bool:
            raise TypeError('reference_air_rain must be bool.')


@dataclass(frozen=True)
class WetHydraulicOptions:
    model: str = 'disabled'
    projected_blockage: float | None = None
    uniform_two_sided_film: bool = False
    channel_length: float | None = None
    explicit_additional_loss: float = 0.
    provenance: str = ''

    def __post_init__(self):
        if self.model not in ('disabled', 'fixed_resistance_area', 'laminar_channel', 'additional_loss'):
            raise ValueError('Unknown wet hydraulic scenario.')
        if type(self.uniform_two_sided_film) is not bool:
            raise TypeError('uniform_two_sided_film must be bool.')
        if self.projected_blockage is not None:
            finite('projected_blockage', self.projected_blockage, minimum=0)
            if self.projected_blockage >= 1:
                raise ValueError('Passage is closed: projected_blockage must be <1.')
        if self.channel_length is not None:
            finite('channel_length', self.channel_length, minimum=0, strict=True)
        finite('explicit_additional_loss', self.explicit_additional_loss, minimum=0)
        if self.explicit_additional_loss and self.model != 'additional_loss':
            raise ValueError('Additional loss cannot be combined with area/channel replacement.')
        if self.model == 'additional_loss' and (not self.provenance or self.projected_blockage is not None
                                               or self.uniform_two_sided_film):
            raise ValueError('Explicit extra loss requires provenance and no overlapping area correction.')
        if self.projected_blockage is not None and self.uniform_two_sided_film:
            raise ValueError('Select specified blockage or film-derived blockage, not both.')


@dataclass(frozen=True)
class PressureReference:
    irreversible: float
    acceleration: float
    native_total: float
    scope: str = 'bank_drag_plus_acceleration'
    gas_gravity: float = 0.
    other_static: float = 0.

    def __post_init__(self):
        finite('irreversible', self.irreversible, minimum=0)
        for key in ('acceleration', 'native_total', 'gas_gravity', 'other_static'):
            finite(key, getattr(self, key))
        if self.scope not in ('bank_drag_plus_acceleration', 'resolved_static', 'ideal_parallel_channel'):
            raise ValueError('Unsupported pressure decomposition.')
        if self.scope != 'resolved_static' and (self.gas_gravity != 0 or self.other_static != 0):
            raise ValueError('Gas gravity/other static losses require the resolved_static pressure scope.')
        total = self.irreversible+self.acceleration+self.gas_gravity+self.other_static
        if abs(total-self.native_total) > 1e-9*max(1., abs(total), abs(self.native_total)):
            raise ValueError('Pressure components do not reproduce the native total.')


@dataclass(frozen=True)
class CondensateOperatingState:
    gas_density: float
    gas_viscosity: float
    reference_velocity: float
    velocity_basis: str
    generated_mass_flow: float | None
    generation_area: float | None
    installed_area: float | None = None
    liquid: LiquidProperties | None = None
    pressure: PressureReference | None = None
    native_pressure_total: float | None = None
    solution_scope: str = 'explicit accepted state'
    converged: bool = True

    def __post_init__(self):
        for key in ('gas_density', 'gas_viscosity'):
            finite(key, getattr(self, key), minimum=0, strict=True)
        finite('reference_velocity', self.reference_velocity, minimum=0)
        if not self.velocity_basis:
            raise ValueError('An actual reference velocity definition is required.')
        if self.liquid is not None and not isinstance(self.liquid, LiquidProperties):
            raise TypeError('liquid must be LiquidProperties or None.')
        if self.pressure is not None and not isinstance(self.pressure, PressureReference):
            raise TypeError('pressure must be PressureReference or None.')
        if self.native_pressure_total is not None:
            finite('native_pressure_total', self.native_pressure_total)
        if self.generated_mass_flow is not None:
            finite('generated_mass_flow', self.generated_mass_flow, minimum=0)
        for key in ('generation_area', 'installed_area'):
            value = getattr(self, key)
            if value is not None:
                finite(key, value, minimum=0, strict=True)
        if self.liquid is not None and self.liquid.density <= self.gas_density:
            raise ValueError('Falling-liquid assessment requires rho_liquid > rho_gas.')
        if type(self.converged) is not bool:
            raise TypeError('converged must be bool.')


@dataclass(frozen=True)
class CondensateGeometry:
    """Resolved local scenario; no invented whole-bank flow area [SI]."""
    family: str
    clear_gap: float | None = None
    patch_width: float | None = None
    curvature_radius: float | None = None
    collection_length: float | None = None
    edge_thickness: float | None = None
    candidate_edge_count: float | None = None
    surface_normal: tuple[float, float, float] | None = None
    gas_direction: tuple[float, float, float] | None = None
    assumptions: tuple[str, ...] = ()
    limitations: tuple[str, ...] = ()
    supports_uniform_gap: bool = False

    def __post_init__(self):
        if type(self.supports_uniform_gap) is not bool:
            raise TypeError('supports_uniform_gap must be bool.')
        for key in ('assumptions', 'limitations'):
            value = getattr(self, key)
            if isinstance(value, str) or not all(isinstance(x, str) for x in value):
                raise TypeError(f'{key} must contain complete text statements.')
            object.__setattr__(self, key, tuple(value))
        for key in ('clear_gap', 'patch_width', 'curvature_radius', 'collection_length',
                    'edge_thickness', 'candidate_edge_count'):
            value = getattr(self, key)
            if value is not None:
                finite(key, value, minimum=0, strict=True)
        for key in ('surface_normal', 'gas_direction'):
            value = getattr(self, key)
            if value is not None:
                object.__setattr__(self, key, unit_vector(key, value))


@dataclass(frozen=True)
class CondensateManagementOptions:
    preset: str = 'engineering'
    surface: SurfaceCondition = field(default_factory=lambda: SurfaceCondition.preset('pinned_high'))
    size: DropSize = field(default_factory=DropSize)
    aerodynamics: AerodynamicAssumptions = field(default_factory=AerodynamicAssumptions)
    orientation: PhysicalOrientation = field(default_factory=PhysicalOrientation)
    drainage: DrainageAssumptions = field(default_factory=DrainageAssumptions)
    edge: EdgeAssumptions = field(default_factory=EdgeAssumptions)
    transport: TransportAssumptions = field(default_factory=TransportAssumptions)
    wet_hydraulics: WetHydraulicOptions = field(default_factory=WetHydraulicOptions)
    liquid: LiquidProperties | None = None
    local_geometry: CondensateGeometry | None = None
    external_liquid_mass_flow: float = 0.
    preexisting_inventory: float | None = None
    include_alternatives: bool = True
    gravity: float = 9.81

    def __post_init__(self):
        if self.preset != 'engineering':
            raise ValueError('Select the qualified engineering assessment explicitly.')
        expected = {'surface': SurfaceCondition, 'size': DropSize,
            'aerodynamics': AerodynamicAssumptions, 'orientation': PhysicalOrientation,
            'drainage': DrainageAssumptions, 'edge': EdgeAssumptions,
            'transport': TransportAssumptions, 'wet_hydraulics': WetHydraulicOptions}
        for key, kind in expected.items():
            if not isinstance(getattr(self, key), kind):
                raise TypeError(f'{key} must be {kind.__name__}.')
        if self.liquid is not None and not isinstance(self.liquid, LiquidProperties):
            raise TypeError('liquid must be LiquidProperties or None.')
        if self.local_geometry is not None and not isinstance(self.local_geometry, CondensateGeometry):
            raise TypeError('local_geometry must be CondensateGeometry or None.')
        finite('external_liquid_mass_flow', self.external_liquid_mass_flow, minimum=0)
        if self.preexisting_inventory is not None:
            finite('preexisting_inventory', self.preexisting_inventory, minimum=0)
        finite('gravity', self.gravity, minimum=0, strict=True)
        if type(self.include_alternatives) is not bool:
            raise TypeError('include_alternatives must be bool.')


@dataclass(frozen=True)
class MechanismEstimate:
    status: str
    values: Mapping[str, object] = field(default_factory=dict)
    assumptions: tuple[str, ...] = ()
    limitations: tuple[str, ...] = ()


@dataclass(frozen=True)
class CondensateScenarioResult:
    label: str
    size: MechanismEstimate
    surface_motion: MechanismEstimate
    drainage: MechanismEstimate
    edge_release: MechanismEstimate
    transport: MechanismEstimate
    capillary_retention: MechanismEstimate
    wet_hydraulics: MechanismEstimate
    assumptions: tuple[str, ...] = ()


@dataclass(frozen=True)
class CondensateManagementResult:
    status: str
    availability: MechanismEstimate
    representative: CondensateScenarioResult | None
    alternatives: tuple[CondensateScenarioResult, ...] = ()
    spread: Mapping[str, tuple[float, float]] = field(default_factory=dict)
    state: CondensateOperatingState | None = None
    geometry: CondensateGeometry | None = None
    controlling_conditions: tuple[str, ...] = ()
    limitations: tuple[str, ...] = ()
    model_id: str = 'qualified_0d_condensate_engineering'


class CondensateManagementProvider(Protocol):
    model_id: str
    def assess(self, state: CondensateOperatingState, geometry: CondensateGeometry,
               options: CondensateManagementOptions) -> CondensateManagementResult: ...
