# SPDX-License-Identifier: GPL-3.0-only
"""Qualified opt-in condensate management; independent of thermal condensation."""
from .types import (AerodynamicAssumptions, CondensateGeometry,
    CondensateManagementOptions, CondensateManagementProvider, CondensateManagementResult,
    CondensateOperatingState, CondensateScenarioResult, DrainageAssumptions, DropSize,
    EdgeAssumptions, LiquidProperties, MechanismEstimate, PhysicalOrientation,
    PressureReference, SurfaceCondition, TransportAssumptions, WetHydraulicOptions)
from .assessment import EngineeringCondensateProvider, assess_condensate
from .geometry import resolve_condensate_geometry
from .integration import assess_condensate_result
from .physics import (attached_motion, capillary_length, edge_release, film_drainage,
    film_flux, force_onset, gravity_limited_footprint, planar_film,
    projected_bridge_blockage, released_drop_transport, specified_bridge,
    spherical_cap, static_capillary_head, terminal_slip)
from .hydraulics import wet_hydraulic_scenario
from .reporting import condensate_reporting_fields
