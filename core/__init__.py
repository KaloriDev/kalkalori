# KalKalori — Heat Exchanger Open Engine
# Copyright (C) 2025  KalKalori Project Authors
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, version 3 of the License.

"""
KalKalori core computational engine.

This package contains the fundamental thermohydraulic models
for tubular heat exchangers with air or gas on the external side
and liquid or steam on the tube side.
"""

__version__ = "0.10.0"

from core.heat_transfer.wet_coil_solver import (
    WetCoilSolverOptions, WetCoilConvergenceError, WetCoilTimeoutError,
)
from core.phase_change.wet_coil_provider import (
    WetCoilModelProvider, WetCoilOperationContext,
    WetCoilProviderUnsupportedError, ElmahdyMitalasWetCoilProvider,
    BulkMeanAnalogyWetCoilProvider,
)
from core.phase_change.feasibility import PhysicalInfeasibilityError
from core.condensate import (
    CondensateManagementOptions, CondensateManagementResult,
    CondensateOperatingState, CondensateGeometry, EngineeringCondensateProvider,
    SurfaceCondition, DropSize, AerodynamicAssumptions, PhysicalOrientation,
    DrainageAssumptions, EdgeAssumptions, TransportAssumptions, WetHydraulicOptions,
    LiquidProperties, PressureReference, assess_condensate, assess_condensate_result,
    condensate_reporting_fields,
)
