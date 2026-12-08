# KalKalori â€” Heat Exchanger Open Engine
# Copyright (C) 2025  KalKalori Project Authors
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, version 3 of the License.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

# NOTE ON UNITS
# -------------
# All calculations in the KalKalori core engine are performed using
# plain Python floats in consistent SI units.

from __future__ import annotations

from core.heat_transfer.wet_coil_solver import WetCoilSolverOptions, _wet_operation
from core.phase_change.wet_coil_provider import WetCoilModelProvider
from core.condensate.integration import _condensate_operation
from core.condensate.types import CondensateManagementOptions

from core.enhancements.base import (
    TubeSideEnhancement, EnhancementResult, EnhancementUnsupportedError,
    EnhancementOperationContext,
)
from core.enhancements.integration import evaluate_for_bundle, guard_side, hydraulic_evaluator, check_model_identity

import math
from copy import copy
from dataclasses import dataclass, replace
from enum import Enum
from typing import TYPE_CHECKING

from core.geometry.bundle import TubeBundle
from core.geometry.tube import TubeSurfaceType

from core.heat_transfer.internal_dispatch import internal_heat_transfer_coefficient, straight_friction_evaluator
from core.heat_transfer.internal_flow import (
    FluidProps as InternalFlowFluidProps,
    heat_transfer_coefficient_internal,  # Historical module-level integration hook.
)

from core.pressure_drop.internal_pressure_drop import (
    TubeBundleHydraulicResult,
    TubeSideHydraulicPoint,
    calculate_tube_bundle_hydraulics,
)

from core.heat_transfer.outside_flow import FluidProps as OutsideFlowFluidProps
from core.heat_transfer.outside_provider import OutsideThermalProvider, OutsideThermalProviderResult, OutsideProviderPolicy
from core.pressure_drop.outside_provider import OutsideHydraulicProvider

from core.heat_transfer.outside_dispatch import (
    DEFAULT_FINNED_DP_PROVIDER,
    DEFAULT_FINNED_HT_PROVIDER,
    FinnedTubeDiagnostics,
    OutsideBankHydraulicPoint,
    OutsideBankHydraulicResult,
    build_finned_tube_diagnostics,
    calculate_resistance_network,
    evaluate_outside_hydraulics,
    evaluate_outside_thermal,
    point_reynolds,
    tube_surface_type,
)

from core.pressure_drop.outside_pressure_drop import (
    EulerProvider,
)

from core.pressure_drop.flow_path import (
    PressureDropPathResult,
    SourceDomainPressureEstimateResult,
    build_tube_side_pressure_drop_result,
    build_outside_pressure_drop_result,
)

from core.heat_transfer.ntu import (
    effectiveness_ntu,
    heat_duty_from_effectiveness,
)

from core.heat_transfer.streams import EnergyStream
from core.heat_transfer.fouling import normalize_fouling_resistance

from core.common.warnings import (
    ModelWarning,
    make_warning,
)
from core.properties.common import FluidTransportProperties
from core.properties.fluids import PropertyProvider

if TYPE_CHECKING:
    from core.phase_change.wet_finned_surface import WetFinnedSurfaceResult


@dataclass(frozen=True)
class HXOutSideThermalResults:
    v: float
    Re: float
    Pr: float
    alfa: float
    provider_result: OutsideThermalProviderResult | None = None


@dataclass(frozen=True)
class HXTubeSideHydraulicResults:
    """Tube-side tube-bundle hydraulics and compatibility accessors.

    Since v0.5.6 the nested result contains distributed straight-tube
    friction, signed acceleration pressure change, and tube-sheet entrance/
    exit losses (see ``dp_straight_tubes`` for the pre-v0.5.6 friction +
    acceleration-only scope).  ``dp_inlet``, ``dp_outlet`` and ``dp_turns``
    remain as zero-valued compatibility accessors for the older,
    unused K_inlet/K_outlet/K_turn helpers; they are unrelated to the new
    tube-sheet entrance/exit calculation.
    """

    tube_bundle: TubeBundleHydraulicResult

    @property
    def dp_total(self) -> float:
        return self.tube_bundle.dp_tube_bundle

    @property
    def dp_tubes(self) -> float:
        return self.tube_bundle.dp_friction

    @property
    def dp_inlet(self) -> float:
        return 0.0

    @property
    def dp_outlet(self) -> float:
        return 0.0

    @property
    def dp_turns(self) -> float:
        return 0.0

    @property
    def Re(self) -> float:
        return self.tube_bundle.midpoint.reynolds

    @property
    def f(self) -> float:
        return self.tube_bundle.midpoint.friction_factor

    @property
    def v(self) -> float:
        return self.tube_bundle.midpoint.velocity

    @property
    def dp_friction(self) -> float:
        return self.tube_bundle.dp_friction

    @property
    def dp_acceleration(self) -> float:
        return self.tube_bundle.dp_acceleration

    @property
    def dp_straight_tubes(self) -> float:
        return self.tube_bundle.dp_straight_tubes

    @property
    def dp_tube_entrances(self) -> float:
        return self.tube_bundle.dp_tube_entrances

    @property
    def dp_tube_exits(self) -> float:
        return self.tube_bundle.dp_tube_exits

    @property
    def dp_tube_bundle(self) -> float:
        return self.tube_bundle.dp_tube_bundle

    @property
    def tube_path_type(self):
        return self.tube_bundle.tube_path_type

    @property
    def entrance_count(self) -> int:
        return self.tube_bundle.entrance_count

    @property
    def exit_count(self) -> int:
        return self.tube_bundle.exit_count

    @property
    def pass_boundary_method(self) -> str:
        return self.tube_bundle.pass_boundary_method

    @property
    def pass_boundary_states(self):
        return self.tube_bundle.pass_boundary_states

    @property
    def entrance_results(self):
        return self.tube_bundle.entrance_results

    @property
    def exit_results(self):
        return self.tube_bundle.exit_results

    @property
    def inlet(self):
        return self.tube_bundle.inlet

    @property
    def midpoint(self):
        return self.tube_bundle.midpoint

    @property
    def outlet(self):
        return self.tube_bundle.outlet


@dataclass(frozen=True)
class HXOutSideHydraulicResults:
    dp_total: float
    Re: float
    v: float
    tube_bank: OutsideBankHydraulicResult | None = None

    @property
    def dp_drag(self) -> float:
        return float("nan") if self.tube_bank is None else self.tube_bank.dp_drag

    @property
    def dp_acceleration(self) -> float:
        return float("nan") if self.tube_bank is None else self.tube_bank.dp_acceleration

    @property
    def dp_outside_total(self) -> float:
        return self.dp_total

    @property
    def outside_dp_drag(self) -> float:
        return self.dp_drag

    @property
    def outside_dp_acceleration(self) -> float:
        return self.dp_acceleration

    @property
    def outside_dp(self) -> float:
        """Compatibility alias for total tube-bank pressure change."""
        return self.dp_total

    @property
    def outside_pressure_drop(self) -> float:
        return self.dp_total

    @property
    def inlet(self):
        return None if self.tube_bank is None else self.tube_bank.inlet

    @property
    def midpoint(self):
        return None if self.tube_bank is None else self.tube_bank.midpoint

    @property
    def outlet(self):
        return None if self.tube_bank is None else self.tube_bank.outlet


@dataclass(frozen=True)
class HXTubeSidePressureDropResults:
    """Tube-side complete pressure-drop result (v0.5.6 architecture).

    ``tube_bundle`` is the existing calculated straight tube-bundle result,
    decomposed in ``flow_path`` into irreversible core loss and signed
    dynamic-pressure change. With no explicitly calculated local-loss path,
    ``dp_local`` is ``0.0`` and ``dp_static_total`` equals the legacy signed
    ``tube_bundle.dp_tube_bundle`` pressure difference exactly.
    """

    tube_bundle: TubeBundleHydraulicResult
    flow_path: PressureDropPathResult

    @property
    def dp_core(self) -> float:
        return self.flow_path.dp_core

    @property
    def dp_local(self) -> float:
        return self.flow_path.dp_local

    @property
    def dp_total(self) -> float:
        return self.flow_path.dp_total

    @property
    def delta_dynamic_pressure_core(self) -> float:
        return self.flow_path.delta_dynamic_pressure_core

    @property
    def delta_dynamic_pressure_local(self) -> float:
        return self.flow_path.delta_dynamic_pressure_local

    @property
    def delta_dynamic_pressure_total(self) -> float:
        return self.flow_path.delta_dynamic_pressure_total

    @property
    def dp_static_core(self) -> float:
        return self.flow_path.dp_static_core

    @property
    def dp_static_local(self) -> float:
        return self.flow_path.dp_static_local

    @property
    def dp_static_total(self) -> float:
        return self.flow_path.dp_static_total


@dataclass(frozen=True)
class HXOutsidePressureDropResults:
    """Outside-side complete pressure-drop result (v0.5.6 architecture).

    ``tube_bank`` is the calculated plain- or circular-finned-tube-bank result (``None``
    when the outside side was not specified), decomposed in ``flow_path``
    into irreversible drag and signed dynamic-pressure change. With no
    explicitly calculated local-loss path, ``dp_local`` is ``0.0`` and
    ``dp_static_total`` equals the legacy signed ``tube_bank.dp_total``
    pressure difference exactly. A rectangular-finned ellipse instead carries
    SourceDomainPressureEstimateResult: its finite total is not a decomposed
    irreversible loss; inspect pressure_basis and validated_bank_irreversible.
    """

    tube_bank: OutsideBankHydraulicResult | None
    flow_path: PressureDropPathResult | SourceDomainPressureEstimateResult

    @property
    def dp_core(self) -> float:
        return self.flow_path.dp_core

    @property
    def dp_local(self) -> float:
        return self.flow_path.dp_local

    @property
    def dp_total(self) -> float:
        return self.flow_path.dp_total

    @property
    def delta_dynamic_pressure_core(self) -> float:
        return self.flow_path.delta_dynamic_pressure_core

    @property
    def delta_dynamic_pressure_local(self) -> float:
        return self.flow_path.delta_dynamic_pressure_local

    @property
    def delta_dynamic_pressure_total(self) -> float:
        return self.flow_path.delta_dynamic_pressure_total

    @property
    def dp_static_core(self) -> float:
        return self.flow_path.dp_static_core

    @property
    def dp_static_local(self) -> float:
        return self.flow_path.dp_static_local

    @property
    def dp_static_total(self) -> float:
        return self.flow_path.dp_static_total


@dataclass(frozen=True)
class HXResult:
    """Single-pass exchanger result and its solver-owned diagnostics.

    ``inside_properties_*`` and ``outside_properties_*`` expose the existing
    inlet/midpoint/outlet hydraulic points. Each point contains the exact
    temperature, representative pressure, transport properties, and Prandtl
    number used by the hydraulic calculation. The midpoint definition is
    recorded on ``tube_bundle_hydraulic.midpoint_method`` or
    ``outside_tube_bank_hydraulic.midpoint_method``.

    These point states are distinct from representative 0D thermal
    properties reported by higher-level Simulation/Rating results.
    """

    # Geometry / areas
    A_i: float          # [m^2] inner heat transfer area (effective)
    A_o: float          # [m^2] outer heat transfer area (effective)
    A_frontal: float    # [m^2] frontal area for outside approach flow (effective)

    # Thermal performance
    UA: float           # [W/K]
    eps: float          # [-]
    Q: float            # [W]
    T_hot_out: float    # [K]
    T_cold_out: float   # [K]

    # Diagnostics
    tube_side_thermal: HXOutSideThermalResults
    tube_side_hydraulic: HXTubeSideHydraulicResults | None

    # Generic gross-area effective HTC; for circular fins the physical
    # correlation HTC is exposed separately by ``finned_tube_diagnostics``.
    outside_side_thermal: HXOutSideThermalResults
    outside_side_hydraulic: HXOutSideHydraulicResults

    # Complete pressure-drop flow-path results (v0.5.6 architecture):
    # stage-by-stage/grouped irreversible losses plus separate signed
    # dynamic- and static-pressure changes for each side.
    tube_side_pressure_drop: HXTubeSidePressureDropResults | None
    outside_side_pressure_drop: HXOutsidePressureDropResults

    # Warnings and applicability diagnostics
    warnings: list[ModelWarning] | None = None

    # Present only for TubeSurfaceType.CIRCULAR_FINNED. It keeps the physical
    # film coefficient separate from eta_fin/area enhancement and carries the
    # dedicated Briggs-Young/Robinson-Briggs basis and provenance.
    finned_tube_diagnostics: FinnedTubeDiagnostics | None = None
    tube_side_enhancement: EnhancementResult | None = None
    fouling_resistance_inside: float = 0.0  # [m² K/W], inner area
    fouling_resistance_outside: float = 0.0  # [m² K/W], gross outer area
    resistance_fouling_inside: float = 0.0  # [K/W], installed geometry
    resistance_fouling_outside: float = 0.0  # [K/W], installed geometry
    thermal_topology_model: str | None = None
    n_thermal_sections: int | None = None
    inter_section_mixing: str | None = None
    LMTD_countercurrent: float | None = None
    F_equivalent: float | None = None

    @property
    def tube_surface_type(self) -> TubeSurfaceType:
        if self.finned_tube_diagnostics is None:
            return TubeSurfaceType.PLAIN
        return self.finned_tube_diagnostics.tube_surface_type

    @property
    def finned_tube(self) -> FinnedTubeDiagnostics | None:
        """Concise alias for :attr:`finned_tube_diagnostics`."""
        return self.finned_tube_diagnostics

    @property
    def wet_finned_surface(self) -> "WetFinnedSurfaceResult | None":
        """Converged wet circular-fin diagnostics, or ``None`` when absent."""
        diagnostics = self.finned_tube_diagnostics
        return None if diagnostics is None else diagnostics.wet_surface

    @property
    def outside_dp_dry_reference(self) -> float | None:
        """Dry circular-finned-bank pressure-drop reference [Pa]."""
        diagnostics = self.finned_tube_diagnostics
        return None if diagnostics is None else diagnostics.outside_dp_dry_reference

    @property
    def wet_pressure_drop_supported(self) -> bool | None:
        """Whether a wet circular-fin pressure-drop correction is supported."""
        diagnostics = self.finned_tube_diagnostics
        return None if diagnostics is None else diagnostics.wet_pressure_drop_supported

    @property
    def tube_bundle_hydraulic(self) -> TubeBundleHydraulicResult | None:
        return None if self.tube_side_hydraulic is None else self.tube_side_hydraulic.tube_bundle

    @property
    def inside_properties_inlet(self) -> TubeSideHydraulicPoint | None:
        return None if self.tube_bundle_hydraulic is None else self.tube_bundle_hydraulic.inlet

    @property
    def inside_properties_midpoint(self) -> TubeSideHydraulicPoint | None:
        return None if self.tube_bundle_hydraulic is None else self.tube_bundle_hydraulic.midpoint

    @property
    def inside_properties_outlet(self) -> TubeSideHydraulicPoint | None:
        return None if self.tube_bundle_hydraulic is None else self.tube_bundle_hydraulic.outlet

    @property
    def outside_properties_inlet(self) -> OutsideBankHydraulicPoint | None:
        hydraulic = self.outside_tube_bank_hydraulic
        return None if hydraulic is None else hydraulic.inlet

    @property
    def outside_properties_midpoint(self) -> OutsideBankHydraulicPoint | None:
        hydraulic = self.outside_tube_bank_hydraulic
        return None if hydraulic is None else hydraulic.midpoint

    @property
    def outside_properties_outlet(self) -> OutsideBankHydraulicPoint | None:
        hydraulic = self.outside_tube_bank_hydraulic
        return None if hydraulic is None else hydraulic.outlet

    @property
    def inside_dp_friction(self) -> float:
        return math.nan if self.tube_side_hydraulic is None else self.tube_side_hydraulic.dp_friction

    @property
    def inside_dp_acceleration(self) -> float:
        return math.nan if self.tube_side_hydraulic is None else self.tube_side_hydraulic.dp_acceleration

    @property
    def inside_dp_tube_bundle(self) -> float:
        return math.nan if self.tube_side_hydraulic is None else self.tube_side_hydraulic.dp_tube_bundle

    @property
    def inside_dp_total(self) -> float:
        """Compatibility alias for the straight tube-bundle pressure change."""
        return self.inside_dp_tube_bundle

    # -- Canonical tube-side pressure-drop field names (v0.5.6) -----------
    # The tube-side core now covers distributed straight-tube friction,
    # signed acceleration pressure change, and tube-sheet entrance/exit
    # losses (dp_tube_bundle = dp_straight_tubes + dp_tube_entrances +
    # dp_tube_exits). ``inside_dp_local`` remains 0.0 in this commit: no
    # inlet/return/outlet local-loss path is automatically invoked (see
    # core.pressure_drop.flow_path). ``inside_dp_tube_bundle`` ==
    # ``inside_dp_total``.

    @property
    def inside_dp_tube_bundle_friction(self) -> float:
        return math.nan if self.tube_side_hydraulic is None else self.tube_side_hydraulic.dp_friction

    @property
    def inside_dp_tube_bundle_acceleration(self) -> float:
        return math.nan if self.tube_side_hydraulic is None else self.tube_side_hydraulic.dp_acceleration

    @property
    def inside_dp_straight_tube_friction(self) -> float:
        return math.nan if self.tube_side_hydraulic is None else self.tube_side_hydraulic.dp_friction

    @property
    def inside_dp_straight_tube_acceleration(self) -> float:
        return math.nan if self.tube_side_hydraulic is None else self.tube_side_hydraulic.dp_acceleration

    @property
    def inside_dp_straight_tubes(self) -> float:
        return math.nan if self.tube_side_hydraulic is None else self.tube_side_hydraulic.dp_straight_tubes

    @property
    def inside_dp_tube_entrances(self) -> float:
        return math.nan if self.tube_side_hydraulic is None else self.tube_side_hydraulic.dp_tube_entrances

    @property
    def inside_dp_tube_exits(self) -> float:
        return math.nan if self.tube_side_hydraulic is None else self.tube_side_hydraulic.dp_tube_exits

    @property
    def tube_path_type(self):
        return None if self.tube_side_hydraulic is None else self.tube_side_hydraulic.tube_path_type

    @property
    def entrance_count(self) -> int:
        return 0 if self.tube_side_hydraulic is None else self.tube_side_hydraulic.entrance_count

    @property
    def exit_count(self) -> int:
        return 0 if self.tube_side_hydraulic is None else self.tube_side_hydraulic.exit_count

    @property
    def pass_boundary_method(self) -> str:
        return None if self.tube_side_hydraulic is None else self.tube_side_hydraulic.pass_boundary_method

    @property
    def pass_boundary_states(self):
        return () if self.tube_side_hydraulic is None else self.tube_side_hydraulic.pass_boundary_states

    @property
    def entrance_results(self):
        return () if self.tube_side_hydraulic is None else self.tube_side_hydraulic.entrance_results

    @property
    def exit_results(self):
        return () if self.tube_side_hydraulic is None else self.tube_side_hydraulic.exit_results

    @property
    def inside_dp_local(self) -> float:
        return math.nan if self.tube_side_pressure_drop is None else self.tube_side_pressure_drop.dp_local

    @property
    def outside_tube_bank_hydraulic(self) -> OutsideBankHydraulicResult | None:
        return self.outside_side_hydraulic.tube_bank

    @property
    def outside_dp_drag(self) -> float:
        return self.outside_side_hydraulic.dp_drag

    @property
    def outside_dp_acceleration(self) -> float:
        return self.outside_side_hydraulic.dp_acceleration

    @property
    def outside_dp_total(self) -> float:
        return self.outside_side_hydraulic.dp_outside_total

    @property
    def outside_dp(self) -> float:
        return self.outside_dp_total

    @property
    def outside_pressure_drop(self) -> float:
        return self.outside_dp_total

    # -- Canonical outside-side pressure-drop field names (v0.5.6) --------
    # The outside result covers plain-bank Euler or circular-finned-bank
    # Robinson-Briggs drag plus signed acceleration pressure change;
    # ``outside_dp_local`` is 0.0 and
    # ``outside_dp_tube_bank`` == ``outside_dp_total`` because the standard
    # solver does not invoke the separately available local-path models.

    @property
    def outside_dp_tube_bank_drag(self) -> float:
        return self.outside_side_hydraulic.dp_drag

    @property
    def outside_dp_tube_bank_acceleration(self) -> float:
        return self.outside_side_hydraulic.dp_acceleration

    @property
    def outside_dp_tube_bank(self) -> float:
        return self.outside_dp_total

    @property
    def outside_dp_local(self) -> float:
        return self.outside_side_pressure_drop.dp_local


class _EnhancementDefault(Enum):
    """Distinguish an omitted call override from explicit smooth selection."""
    INHERIT = "inherit"


class BareTubeHeatExchanger:
    """
    Heat exchanger model retaining its historical public class name.

    Outside-side correlation dispatch supports both smooth ``BareTube`` and
    dry ``CircularFinnedTube`` geometry; tube-side geometry remains the
    composed circular core tube in either case.

    The thermal conductivity of the tube wall is no longer passed to the
    exchanger; it is expected to be supplied on the ``bundle.tube``
    geometry object (``BareTube.wall_k``).

    Implemented features (current stage)
    ------------------------------------
    - Tube-side: internal convection correlation -> alfa_i
    - Tube-side: universal three-state straight-bundle hydraulics plus
      tube-sheet entrance/exit losses (v0.5.6):
        dp_tube_bundle = dp_straight_tubes + dp_tube_entrances + dp_tube_exits
        dp_straight_tubes = dp_friction + dp_acceleration
      with no nozzle, chamber, return, bend, header, or collector
      local-loss coefficients (those remain in the optional, explicitly
      invoked pressure-drop path architecture; see core.pressure_drop.flow_path).
    - Outside side: forced flow from mass flow rate -> alfa_o and universal
      three-state tube-bank drag plus signed acceleration pressure change
    - Overall thermal duty: Îµâ€“NTU with flow_arrangement:
        "counterflow", "cocurrentflow", "crossflow"

    Literature anchors in code
    --------------------------
    - Îµâ€“NTU: Incropera et al., Heat Exchangers chapter
    - Darcyâ€“Weisbach & K-loss decomposition: White; Idelchik; Crane TP-410
    """

    def __init__(
        self, bundle: TubeBundle, *,
        tube_side_enhancement: TubeSideEnhancement | None = None,
        fouling_resistance_inside: float | None = None,
        fouling_resistance_outside: float | None = None,
        airside_model=None,
        outside_thermal_provider: OutsideThermalProvider | None = None,
        outside_hydraulic_provider: OutsideHydraulicProvider | None = None,
        outside_provider_policy: OutsideProviderPolicy | None = None,
        elliptical_flow_assumptions=None,
        elliptical_roughness_policy=None,
        tube_wall_model=None,
        strict_source_domain=False,
    ):
        """Configure thermal fouling [m² K/W] on inner/gross outer areas.

        Missing or None resolves to zero. Fouling changes only the thermal
        circuit, including solved wet surfaces, never installed hydraulics.

        Independent dry outside providers may supply physical film h and a
        declared-scope pressure result. Unselected channels keep their built-in
        models; engineering estimates require an explicit outside provider policy.
        """
        # One configuration is shared by all thermal and hydraulic paths.
        if tube_side_enhancement is not None and not isinstance(tube_side_enhancement, TubeSideEnhancement):
            raise TypeError("tube_side_enhancement must be a TubeSideEnhancement configuration.")
        from core.heat_transfer.outside_provider import OutsideProviderPolicy
        for name, provider in (('outside_thermal_provider', outside_thermal_provider),
                               ('outside_hydraulic_provider', outside_hydraulic_provider)):
            if provider is not None and not callable(getattr(provider, 'evaluate', None)):
                raise TypeError(f'{name} must expose evaluate(request).')
        if outside_provider_policy is not None and not isinstance(outside_provider_policy, OutsideProviderPolicy):
            raise TypeError('outside_provider_policy must be OutsideProviderPolicy or None.')
        self.outside_thermal_provider = outside_thermal_provider
        self.outside_hydraulic_provider = outside_hydraulic_provider
        self.outside_provider_policy = outside_provider_policy or OutsideProviderPolicy()
        self.bundle = bundle
        from core.heat_transfer.finned_ellipse_airside import Zhao2017AirsideModel
        from core.heat_transfer.serrated_airside import Holfeld2016SerratedStaggeredModel
        from core.heat_transfer.continuous_airside import ExperimentalWang2000Model
        from core.heat_transfer.internal_model_contract import EllipticalFlowAssumptions
        from core.heat_transfer.wall_conduction import TubeWallModel
        if airside_model is not None and not isinstance(airside_model,(Zhao2017AirsideModel,Holfeld2016SerratedStaggeredModel,ExperimentalWang2000Model)):
            raise TypeError('airside_model must be a supported explicit airside profile or None.')
        if isinstance(airside_model, (Holfeld2016SerratedStaggeredModel, ExperimentalWang2000Model)):
            airside_model.validate_bundle(bundle)
        if elliptical_flow_assumptions is not None and not isinstance(elliptical_flow_assumptions,EllipticalFlowAssumptions):
            raise TypeError('elliptical_flow_assumptions must be EllipticalFlowAssumptions or None.')
        from core.geometry.tube import TubeCrossSectionFamily
        if elliptical_flow_assumptions is not None and bundle.tube.cross_section_family is not TubeCrossSectionFamily.ELLIPTICAL:
            raise ValueError('elliptical_flow_assumptions requires elliptical tube geometry.')
        self.airside_model = airside_model
        self.elliptical_flow_assumptions = elliptical_flow_assumptions
        from core.heat_transfer.internal_model_contract import EllipticalRoughnessPolicy
        if elliptical_roughness_policy is not None and not isinstance(elliptical_roughness_policy, EllipticalRoughnessPolicy):
            raise TypeError('elliptical_roughness_policy must be EllipticalRoughnessPolicy or None.')
        self.elliptical_roughness_policy = elliptical_roughness_policy or EllipticalRoughnessPolicy()
        self.tube_wall_model = None if tube_wall_model is None else TubeWallModel(tube_wall_model)
        if not isinstance(strict_source_domain, bool):
            raise TypeError('strict_source_domain must be boolean.')
        self.strict_source_domain = strict_source_domain
        self._tube_side_enhancement = tube_side_enhancement
        self._enhancement_operation_context = None
        self._fouling_resistance_inside = normalize_fouling_resistance(
            fouling_resistance_inside, "fouling_resistance_inside")
        self._fouling_resistance_outside = normalize_fouling_resistance(
            fouling_resistance_outside, "fouling_resistance_outside")

    @property
    def fouling_resistance_inside(self) -> float:
        return self._fouling_resistance_inside

    @property
    def fouling_resistance_outside(self) -> float:
        return self._fouling_resistance_outside

    @property
    def resistance_fouling_inside(self) -> float:
        """Installed inner-area fouling contribution [K/W]."""
        return self.fouling_resistance_inside / self.bundle.total_inner_area

    @property
    def resistance_fouling_outside(self) -> float:
        """Installed gross outer-area fouling contribution [K/W]."""
        return self.fouling_resistance_outside / self.bundle.total_outer_area

    @property
    def tube_side_enhancement(self) -> TubeSideEnhancement | None:
        return self._tube_side_enhancement

    @property
    def enhancement_operation_context(self) -> EnhancementOperationContext | None:
        """Call-local budget, shared unchanged by nested solver evaluations."""
        return self._enhancement_operation_context

    def _for_enhancement_call(self, selection, operation_context=None):
        if operation_context is not None and not isinstance(operation_context, EnhancementOperationContext):
            raise TypeError("enhancement_operation_context must be an EnhancementOperationContext or None.")
        if selection is _EnhancementDefault.INHERIT and operation_context is None:
            return self
        if (selection is not _EnhancementDefault.INHERIT and selection is not None
                and not isinstance(selection, TubeSideEnhancement)):
            raise TypeError("tube_side_enhancement must be a TubeSideEnhancement configuration or None.")
        # Preserve the exchanger/subclass and the exact provider object, but
        # keep selection local to this solve, including nested solver calls.
        selected = copy(self)
        if selection is not _EnhancementDefault.INHERIT:
            selected._tube_side_enhancement = selection
        if operation_context is not None:
            selected._enhancement_operation_context = operation_context
        return selected

    def tube_wall_resistance(self, *, model=None) -> float:
        """Public accessor for selected tube-wall conduction resistance [K/W].

        Exposed so orchestration layers (e.g.
        ``core.heat_transfer.thermal_iteration``) can reuse the existing
        wall-resistance model without duplicating it.
        """
        if model is None:
            return self._tube_wall_resistance()
        return self._tube_wall_resistance(model=model)

    def _tube_wall_resistance(self, *, model=None) -> float:
        """
        Cylindrical wall conduction resistance (total) [K/W].

        R_wall = ln(Do/Di) / (2*pi*k*L_eff*N_tubes)

        Ref: standard conduction through cylindrical wall (heat transfer textbooks).
        """
        from core.heat_transfer.wall_conduction import tube_wall_resistance
        from core.geometry.rectangular_finned_tube import RectangularFinnedEllipticalTube
        tube=self.bundle.tube
        if isinstance(tube,RectangularFinnedEllipticalTube):
            tube=tube.core_tube
        return tube_wall_resistance(tube, n_tubes=self.bundle.n_tubes_total,
                                    model=self.tube_wall_model if model is None else model)

    def _internal_hydraulics_kwargs(self):
        """Exact elliptical straight friction; never borrow circular end losses."""
        kwargs=dict(straight_friction_evaluator=straight_friction_evaluator(
            self.bundle.tube,assumptions=self.elliptical_flow_assumptions,
            roughness_policy=self.elliptical_roughness_policy))
        from core.geometry.tube import TubeCrossSectionFamily
        if self.bundle.tube.cross_section_family is TubeCrossSectionFamily.ELLIPTICAL:
            kwargs['include_tube_end_losses']=False
        return kwargs

    def solve(
        self,
        hot_stream: EnergyStream,
        cold_stream: EnergyStream,
        *,
        # Tube-side (total across exchanger):
        m_dot_tube_side: float,
        tube_side_props: InternalFlowFluidProps,
        tube_side_provider: PropertyProvider | None = None,
        tube_side_temperature_in: float | None = None,
        tube_side_temperature_out: float | None = None,
        tube_side_pressure: float | None = None,
        tube_side_heat_flow_direction: str = "unknown",

        # Outside-side (preferred path):
        m_dot_outside: float | None = None,
        outside_props: OutsideFlowFluidProps | None = None,
        outside_provider: PropertyProvider | None = None,
        outside_temperature_in: float | None = None,
        outside_temperature_out: float | None = None,
        outside_pressure: float | None = None,

        # Retained for public-call compatibility. Local losses are outside the
        # v0.5.5 straight-tube-bundle scope and these values are not applied.
        K_inlet: float = 0.5,
        K_outlet: float = 1.0,
        K_turn: float = 1.5,

        # Outside alfa override (validation / calibration):
        alfa_o: float | None = None,

        # Thermal flow arrangement:
        flow_arrangement: str | None = None,

        # Outside pressure-drop provider selection:
        euler_provider: str | EulerProvider = "zukauskas",

        # Dedicated circular-finned-tube providers. Their defaults are
        # inactive for plain tubes and selected automatically for finned ones.
        finned_heat_transfer_provider: object = DEFAULT_FINNED_HT_PROVIDER,
        finned_pressure_drop_provider: object = DEFAULT_FINNED_DP_PROVIDER,

    ) -> HXResult:
        # Use the arrangement resolved from bundle circuiting if not provided.
        from core.heat_transfer.outside_provider import require_outside_models
        require_outside_models(self)
        from core.heat_transfer.outside_dispatch import guard_outside_execution
        guard_outside_execution(self, inside_provider=tube_side_provider, outside_provider=outside_provider)
        uses_bundle_flow_arrangement = flow_arrangement is None
        topology_warnings = (
            self.bundle.topology_warnings if uses_bundle_flow_arrangement else ()
        )
        from core.geometry._thermal_topology import resolve_thermal_topology
        flow_arrangement = resolve_thermal_topology(self.bundle, flow_arrangement)

        if m_dot_tube_side <= 0.0:
            raise ValueError("m_dot_tube_side must be positive.")

        # --- Areas (effective) ---
        A_i = self.bundle.total_inner_area
        from core.heat_transfer.outside_dispatch import outside_reference_area
        A_o = outside_reference_area(self.bundle, self.airside_model)
        A_frontal = self.bundle.frontal_flow_area

        # --------------------------------------------------------------
        # Tube-side: thermal (per pass flow area)
        # --------------------------------------------------------------
        # m_dot_tube_side is total across exchanger. In a multi-pass bundle,
        # the flow is distributed among tubes within a pass.
        flow_area_pass = self.bundle.internal_flow_area_per_pass
        D_h = self.bundle.internal_hydraulic_diameter

        if tube_side_temperature_in is not None and tube_side_temperature_out is not None:
            if tube_side_temperature_out < tube_side_temperature_in:
                tube_side_heat_flow_direction = "cooling"
            elif tube_side_temperature_out > tube_side_temperature_in:
                tube_side_heat_flow_direction = "heating"
        from core.enhancements.integration import (
            hydraulic_property_reference, thermal_property_reference, requires_wall_state,
        )
        wall_temperature = None
        wall_props = None
        if (thermal_property_reference(self.tube_side_enhancement) != "bulk"
                or hydraulic_property_reference(self.tube_side_enhancement) != "bulk"
                or requires_wall_state(self.tube_side_enhancement)):
            # Even a fixed-bulk snapshot needs a resolved wall for a film/wall
            # reference. Reuse the existing local resistance-network iteration.
            from core.heat_transfer.thermal_iteration import _solve_wall_temperature_probe
            from core.enhancements import EnhancementUnsupportedError
            if (tube_side_provider is None or outside_provider is None
                    or tube_side_temperature_in is None or outside_temperature_in is None
                    or tube_side_pressure is None or outside_pressure is None):
                raise EnhancementUnsupportedError("enhancement_thermal_reference_state_required")
            probe = _solve_wall_temperature_probe(
                self, m_dot_inside=m_dot_tube_side, m_dot_outside=m_dot_outside,
                inside_provider=tube_side_provider, outside_provider=outside_provider,
                inside_bulk_temperature=.5*(tube_side_temperature_in + (tube_side_temperature_out if tube_side_temperature_out is not None else tube_side_temperature_in)),
                outside_bulk_temperature=.5*(outside_temperature_in + (outside_temperature_out if outside_temperature_out is not None else outside_temperature_in)),
                p_inside=tube_side_pressure, p_outside=outside_pressure,
                euler_provider=euler_provider, finned_heat_transfer_provider=finned_heat_transfer_provider)
            if not probe.converged:
                raise EnhancementUnsupportedError("enhancement_wall_iteration_not_converged")
            wall_temperature = probe.inside_wall_temperature
            wall_props = tube_side_provider.at(T=wall_temperature, p=tube_side_pressure)
        enhancement = evaluate_for_bundle(
            self.tube_side_enhancement, self.bundle, m_dot_tube_side, tube_side_props,
            temperature=(None if tube_side_temperature_in is None else
                         .5*(tube_side_temperature_in + (tube_side_temperature_out
                             if tube_side_temperature_out is not None else tube_side_temperature_in))),
            pressure=tube_side_pressure, property_provider=tube_side_provider,
            wall_temperature=wall_temperature, wall_props=wall_props,
            heat_flow_direction=tube_side_heat_flow_direction,
            operation_context=self.enhancement_operation_context,
        )
        if enhancement is None:
            v_i, Re_i, Pr_i, alfa_i, internal_ht_warnings = internal_heat_transfer_coefficient(
                roughness_policy=self.elliptical_roughness_policy,
                strict_source_domain=self.strict_source_domain,
                assumptions=self.elliptical_flow_assumptions,
                m_dot=m_dot_tube_side,
                tube=self.bundle.tube,
                flow_area=flow_area_pass,
                props=tube_side_props,
                # Thermal-entry laminar model also applies without wall
                # iteration. Preserve the existing noniterative turbulent path.
                L_heated=(self.bundle.tube.length_effective
                          if m_dot_tube_side*D_h/(flow_area_pass*tube_side_props.mu) < 2300
                          else None),
            )
        else:
            ref = enhancement.reference
            v_i, Re_i, Pr_i = ref.velocity, ref.reynolds, ref.prandtl
            alfa_i, internal_ht_warnings = enhancement.alpha_inside, list(enhancement.warnings)

        enhancement_evaluator = hydraulic_evaluator(
            self.tube_side_enhancement, self.bundle, tube_side_provider,
            wall_temperature=wall_temperature,
            heat_flow_direction=tube_side_heat_flow_direction,
            operation_context=self.enhancement_operation_context)
        tube_thermal = HXOutSideThermalResults(v=v_i, Re=Re_i, Pr=Pr_i, alfa=alfa_i)

        # --------------------------------------------------------------
        # Tube-side: universal three-state straight-bundle hydraulics.  The
        # representative pressure is held constant for all three provider
        # evaluations; no pressure-distribution iteration is introduced here.
        # --------------------------------------------------------------
        if tube_side_provider is None:
            hydraulic_props = FluidTransportProperties(
                rho=tube_side_props.rho,
                mu=tube_side_props.mu,
                k=tube_side_props.k,
                cp=tube_side_props.cp,
            )
            tube_bundle_hydraulic = calculate_tube_bundle_hydraulics(
                **self._internal_hydraulics_kwargs(),
                m_dot=m_dot_tube_side,
                flow_area_per_pass=flow_area_pass,
                enhancement_evaluator=enhancement_evaluator,
                hydraulic_diameter=D_h,
                hydraulic_length_total=self.bundle.internal_length_total,
                n_tube_passes=self.bundle.n_passes_tube,
                tube_path_type=self.bundle.tube_path_type,
                roughness_inner=getattr(self.bundle.tube, "roughness_inner", None),
                inlet_props=hydraulic_props,
                temperature_in=tube_side_temperature_in,
                temperature_out=tube_side_temperature_out,
                pressure=tube_side_pressure,
            )
        else:
            T_in_hyd = 300.0 if tube_side_temperature_in is None else tube_side_temperature_in
            T_out_hyd = T_in_hyd if tube_side_temperature_out is None else tube_side_temperature_out
            p_hyd = 101325.0 if tube_side_pressure is None else tube_side_pressure
            tube_bundle_hydraulic = calculate_tube_bundle_hydraulics(
                **self._internal_hydraulics_kwargs(),
                m_dot=m_dot_tube_side,
                flow_area_per_pass=flow_area_pass,
                enhancement_evaluator=enhancement_evaluator,
                hydraulic_diameter=D_h,
                hydraulic_length_total=self.bundle.internal_length_total,
                n_tube_passes=self.bundle.n_passes_tube,
                tube_path_type=self.bundle.tube_path_type,
                roughness_inner=getattr(self.bundle.tube, "roughness_inner", None),
                provider=tube_side_provider,
                temperature_in=T_in_hyd,
                temperature_out=T_out_hyd,
                pressure=p_hyd,
            )

        check_model_identity(enhancement, tube_bundle_hydraulic.inlet.enhancement,
                             tube_bundle_hydraulic.midpoint.enhancement,
                             tube_bundle_hydraulic.outlet.enhancement)
        tube_hyd = HXTubeSideHydraulicResults(
            tube_bundle=tube_bundle_hydraulic,
        )

        # --------------------------------------------------------------
        # Outside-side: explicit surface-family dispatch. Circular fins can
        # never enter the historical bare Zukauskas/Euler functions.
        # --------------------------------------------------------------
        have_outside = (m_dot_outside is not None) and (outside_props is not None)
        surface = tube_surface_type(self.bundle)
        if surface is not TubeSurfaceType.PLAIN and alfa_o is not None:
            if surface is TubeSurfaceType.RECTANGULAR_INDIVIDUAL_FINNED:
                raise ValueError('Rectangular-finned ellipse does not accept alfa_o override; use the explicit physical-film correction before fin efficiency.')
            raise ValueError(
                "CircularFinnedTube does not accept the bare alfa_o override: "
                "it would decouple fin efficiency and Briggs-Young provenance "
                "from the physical outside film coefficient."
            )

        if have_outside:
            from core.heat_transfer.outside_dispatch import make_mean_fin_temperature_model
            gas_temperature = (None if outside_temperature_in is None else
                0.5 * (outside_temperature_in + (outside_temperature_out
                    if outside_temperature_out is not None else outside_temperature_in)))
            inside_temperature = (None if tube_side_temperature_in is None else
                0.5 * (tube_side_temperature_in + (tube_side_temperature_out
                    if tube_side_temperature_out is not None else tube_side_temperature_in)))
            fin_temperature_model = (
                make_mean_fin_temperature_model(
                    bundle=self.bundle, inside_bulk_temperature=inside_temperature,
                    outside_bulk_temperature=gas_temperature, alpha_inside=alfa_i,
                    resistance_core_wall=self.tube_wall_resistance(),
                    fouling_resistance_inside=self.fouling_resistance_inside,
                    fouling_resistance_outside=self.fouling_resistance_outside,
                ) if surface is TubeSurfaceType.CIRCULAR_FINNED
                and inside_temperature is not None and gas_temperature is not None else None
            )
            outside_thermal_dispatch = evaluate_outside_thermal(
                property_provider=outside_provider,
                outside_thermal_provider=self.outside_thermal_provider,
                outside_provider_policy=self.outside_provider_policy,
                pressure=outside_pressure,
                airside_model=self.airside_model,
                bundle=self.bundle,
                m_dot=m_dot_outside,
                props=outside_props,
                euler_provider=euler_provider,
                finned_heat_transfer_provider=finned_heat_transfer_provider,
                gas_temperature=gas_temperature,
                fin_temperature_model=fin_temperature_model,
                strict_source_domain=self.strict_source_domain,
            )
            v_o = outside_thermal_dispatch.face_velocity
            Re_o = outside_thermal_dispatch.reynolds_number
            Pr_o = outside_thermal_dispatch.prandtl_number
            alfa_o_calc = outside_thermal_dispatch.alpha_physical
            outside_warnings = list(outside_thermal_dispatch.warnings)
            outside_bank_hydraulic = evaluate_outside_hydraulics(
                outside_hydraulic_provider=self.outside_hydraulic_provider,
                outside_provider_policy=self.outside_provider_policy,
                airside_model=self.airside_model,
                bundle=self.bundle,
                m_dot=m_dot_outside,
                property_provider=outside_provider,
                temperature_in=outside_temperature_in,
                temperature_out=outside_temperature_out,
                pressure=outside_pressure,
                euler_provider=euler_provider,
                inlet_props=outside_props if outside_provider is None else None,
                finned_pressure_drop_provider=finned_pressure_drop_provider,
                strict_source_domain=self.strict_source_domain,
            )
            dp_o = outside_bank_hydraulic.dp_total
        else:
            if surface is not TubeSurfaceType.PLAIN:
                if surface is TubeSurfaceType.RECTANGULAR_INDIVIDUAL_FINNED:
                    raise ValueError('Rectangular-finned ellipse requires outside mass flow and properties for the Zhao2017 baseline; alfa_o-only bypass is unsupported.')
                raise ValueError(
                    "CircularFinnedTube dry solve requires m_dot_outside and "
                    "outside_props so the layout-specific outside providers can be "
                    "evaluated; an alfa_o-only bypass is unsupported."
                )
            v_o, Re_o, Pr_o, alfa_o_calc, dp_o, outside_warnings, _outside_euler_result = (
                float("nan"),
                float("nan"),
                float("nan"),
                None,
                float("nan"),
                [],
                None,
            )
            outside_bank_hydraulic = None
            outside_thermal_dispatch = None

        if alfa_o is not None:
            if alfa_o <= 0.0:
                raise ValueError("alfa_o must be positive when provided.")
            alfa_o_physical = alfa_o
        else:
            if alfa_o_calc is None:
                raise ValueError(
                    "Outside side not specified. Provide either:\n"
                    "- (m_dot_outside and outside_props) to compute alfa_o, or\n"
                    "- alfa_o directly as an override."
                )
            alfa_o_physical = alfa_o_calc

        outside_hyd = HXOutSideHydraulicResults(
            dp_total=dp_o,
            Re=(
                point_reynolds(outside_bank_hydraulic.midpoint)
                if outside_bank_hydraulic is not None
                else Re_o
            ),
            v=(
                outside_bank_hydraulic.midpoint.face_velocity
                if outside_bank_hydraulic is not None
                else v_o
            ),
            tube_bank=outside_bank_hydraulic,
        )

        # --------------------------------------------------------------
        # Overall UA
        # --------------------------------------------------------------
        R_w = self._tube_wall_resistance()
        resistance_network = calculate_resistance_network(
            bundle=self.bundle,
            alpha_inside=alfa_i,
            outside_alpha_physical=alfa_o_physical,
            resistance_core_wall=R_w,
            fouling_resistance_inside=self.fouling_resistance_inside,
            fouling_resistance_outside=self.fouling_resistance_outside,
            airside_model=self.airside_model,
            outside_thermal_result=outside_thermal_dispatch,
        )
        # Generic exchanger-facing alfa is referenced to authoritative gross
        # outside area and reconstructs the complete outside resistance.  For
        # a plain tube it is exactly the physical film coefficient.
        outside_thermal = HXOutSideThermalResults(
            v=v_o,
            Re=Re_o,
            Pr=Pr_o,
            alfa=resistance_network.outside_alpha_effective_gross,
            provider_result=None if outside_thermal_dispatch is None else outside_thermal_dispatch.external_result,
        )
        UA = resistance_network.UA

        # --------------------------------------------------------------
        # Îµâ€“NTU thermal duty
        # --------------------------------------------------------------
        # C_inside/C_outside are derived from the physical tube-side and
        # outside-side inputs directly (not from hot_stream/cold_stream),
        # so their *physical* identity (which is mixed, which is unmixed)
        # is preserved regardless of which one happens to be hot or cold.
        # This is required for the crossflow branch below; see
        # core.heat_transfer.ntu module docstring.
        C_inside = m_dot_tube_side * tube_side_props.cp
        C_outside = (
            m_dot_outside * outside_props.cp
            if (have_outside and outside_props is not None)
            else None
        )
        if flow_arrangement.lower() == "crossflow" and C_outside is None:
            raise ValueError(
                "flow_arrangement='crossflow' requires the outside side to "
                "be specified via (m_dot_outside and outside_props) so that "
                "C_outside can be resolved; the alfa_o override path alone "
                "does not carry enough information to identify the mixed "
                "(outside) stream's capacity rate."
            )

        eps = effectiveness_ntu(
            C_hot=hot_stream.capacity_rate(),
            C_cold=cold_stream.capacity_rate(),
            UA=UA,
            flow_arrangement=flow_arrangement,
            C_inside=C_inside,
            C_outside=C_outside,
        )

        Q, T_hot_out, T_cold_out = heat_duty_from_effectiveness(
            eps=eps,
            hot_stream=hot_stream,
            cold_stream=cold_stream,
        )

        # --------------------------------------------------------------
        # Collect warnings
        # --------------------------------------------------------------
        warnings_list: list[ModelWarning] = []
        warnings_list.extend(topology_warnings)

        # Internal heat-transfer applicability warnings (e.g. gas
        # wall-property correction, only non-empty when T_bulk/T_wall are
        # supplied to heat_transfer_coefficient_internal).
        warnings_list.extend(internal_ht_warnings)
        warnings_list.extend(tube_bundle_hydraulic.warnings)

        # Add outside flow applicability warnings
        if have_outside:
            warnings_list.extend(outside_warnings)
            existing_outside_warning_ids = {
                (warning.source, warning.code) for warning in warnings_list
            }
            for warning in outside_bank_hydraulic.warnings:
                if (warning.source, warning.code) not in existing_outside_warning_ids:
                    warnings_list.append(warning)
                    existing_outside_warning_ids.add((warning.source, warning.code))

        if surface is TubeSurfaceType.CIRCULAR_FINNED:
            warnings_list.extend(self.bundle.tube.geometry_warnings)

        # Tube-side regime diagnostics (most internal correlations assume turbulence).
        if enhancement is None and self.bundle.tube.cross_section_family.value == 'circular' and Re_i < 2300.0:
            warnings_list.append(
                make_warning(
                    code="tube_ht_laminar_regime",
                    message="tube_ht: laminar circular-tube model selected; thermal development uses the supplied heated length and constant-wall-temperature approximation.",
                    source="tube_ht",
                    severity="info",
                )
            )
        elif enhancement is None and self.bundle.tube.cross_section_family.value == 'circular' and 2300.0 <= Re_i <= 4000.0:
            warnings_list.append(
                make_warning(
                    code="tube_ht_transition_regime",
                    message="tube_ht: tube-side Reynolds number is in the transition region; heat-transfer prediction uncertainty is increased.",
                    source="tube_ht",
                    severity="warning",
                )
            )

        # Outside-side regime diagnostics when outside flow is computed.
        if (
            surface is TubeSurfaceType.PLAIN
            and self.outside_thermal_provider is None
            and have_outside
            and not math.isnan(Re_o)
        ):
            if Re_o < 2300.0:
                warnings_list.append(
                    make_warning(
                        code="outside_ht_laminar_regime",
                        message="outside_ht: outside-side Reynolds number indicates laminar flow while turbulent behavior is expected by the selected model.",
                        source="outside_ht",
                        severity="warning",
                    )
                )
            elif 2300.0 <= Re_o <= 4000.0:
                warnings_list.append(
                    make_warning(
                        code="outside_ht_transition_regime",
                        message="outside_ht: outside-side Reynolds number is in the transition region; heat-transfer prediction uncertainty is increased.",
                        source="outside_ht",
                        severity="warning",
                    )
                )

        # NTU diagnostic for very high NTU where effectiveness approaches unity.
        C_hot = hot_stream.capacity_rate()
        C_cold = cold_stream.capacity_rate()
        C_min = min(C_hot, C_cold)
        if C_min > 0.0:
            ntu = UA / C_min
            if ntu > 10.0:
                warnings_list.append(
                    make_warning(
                        code="ntu_extreme_high",
                        message="ntu: NTU is very high (>10), so effectiveness is near unity and additional area may provide diminishing returns.",
                        source="ntu",
                        severity="info",
                    )
                )

        # --------------------------------------------------------------
        # Pressure-drop flow-path aggregation (v0.5.6 architecture). The
        # standard solver never accepts or evaluates local-loss path
        # geometry (nozzles, ducts, screens, elbows, external pipework,
        # inlet/outlet/return assemblies): this is always the thin,
        # core-only wrapper around the existing tube-bundle/tube-bank
        # results, so dp_local==0. The new path dp_core/dp_total fields are
        # irreversible loss; dp_static_core/dp_static_total reproduce the
        # existing signed core pressure difference exactly. Local pressure-
        # drop paths are calculated only by explicitly invoking
        # core.pressure_drop.flow_path.calculate_tube_side_pressure_drop_path
        # or calculate_outside_pressure_drop_path.
        # --------------------------------------------------------------
        tube_side_pressure_drop = HXTubeSidePressureDropResults(
            tube_bundle=tube_bundle_hydraulic,
            flow_path=build_tube_side_pressure_drop_result(
                tube_bundle_hydraulic,
                n_tube_passes=self.bundle.n_passes_tube,
            ),
        )
        outside_side_pressure_drop = HXOutsidePressureDropResults(
            tube_bank=outside_bank_hydraulic,
            flow_path=build_outside_pressure_drop_result(
                outside_bank_hydraulic,
            ),
        )
        existing_warning_ids = {(warning.source, warning.code) for warning in warnings_list}
        for warning in (
            tuple(tube_side_pressure_drop.flow_path.warnings)
            + tuple(outside_side_pressure_drop.flow_path.warnings)
        ):
            if (warning.source, warning.code) not in existing_warning_ids:
                warnings_list.append(warning)
                existing_warning_ids.add((warning.source, warning.code))

        finned_diagnostics = None
        if outside_thermal_dispatch is not None:
            geometry_warnings = tuple(
                getattr(self.bundle.tube, "geometry_warnings", ())
            )
            finned_diagnostics = build_finned_tube_diagnostics(
                network=resistance_network,
                thermal=outside_thermal_dispatch,
                hydraulic=outside_bank_hydraulic,
                geometry_warnings=geometry_warnings,
            )

        from core.heat_transfer.topology_reporting import dry_topology_diagnostics
        topology_diagnostics = dry_topology_diagnostics(flow_arrangement,
            hot_stream.inlet_temperature(), cold_stream.inlet_temperature(),
            T_hot_out, T_cold_out, abs(Q)/UA)
        return HXResult(
            **topology_diagnostics,
            A_i=A_i,
            A_o=A_o,
            A_frontal=A_frontal,
            UA=UA,
            eps=eps,
            Q=Q,
            T_hot_out=T_hot_out,
            T_cold_out=T_cold_out,
            tube_side_thermal=tube_thermal,
            tube_side_enhancement=enhancement,
            tube_side_hydraulic=tube_hyd,
            outside_side_thermal=outside_thermal,
            outside_side_hydraulic=outside_hyd,
            tube_side_pressure_drop=tube_side_pressure_drop,
            outside_side_pressure_drop=outside_side_pressure_drop,
            warnings=warnings_list if warnings_list else None,
            finned_tube_diagnostics=finned_diagnostics,
            fouling_resistance_inside=self.fouling_resistance_inside,
            fouling_resistance_outside=self.fouling_resistance_outside,
            resistance_fouling_inside=self.resistance_fouling_inside,
            resistance_fouling_outside=self.resistance_fouling_outside,
        )



    @_condensate_operation
    @_wet_operation
    def simulate(
        self,
        inside: "HXSideInput",
        outside: "HXSideInput",
        *,
        tube_side_enhancement: TubeSideEnhancement | None | _EnhancementDefault = _EnhancementDefault.INHERIT,
        enhancement_operation_context: EnhancementOperationContext | None = None,
        surface_margin: float = 0.0,
        iterate: bool = True,
        flow_arrangement: str | None = None,
        K_inlet: float = 0.5,
        K_outlet: float = 1.0,
        K_turn: float = 1.5,
        euler_provider: str = "zukauskas",
        finned_heat_transfer_provider: object = DEFAULT_FINNED_HT_PROVIDER,
        finned_pressure_drop_provider: object = DEFAULT_FINNED_DP_PROVIDER,
        max_iter: int = 30,
        temperature_tolerance_K: float = 0.05,
        relative_duty_tolerance: float = 1e-4,
        relaxation_factor: float = 0.5,
        relative_alfa_tolerance: float = 1e-3,
        wet_solver_options: WetCoilSolverOptions | None = None,
        wet_coil_provider: WetCoilModelProvider | None = None,
        allow_wet_counterflow_approximation: bool = False,
        allow_experimental_wet_sections: bool = False,
        phase_change_onset_tolerance_K: float = 0.0,
        phase_change_activation_band_K: float = 0.5,
        lewis_number: float = 1.0,
        phase_change_max_iterations: int = 50,
        phase_change_temperature_tolerance_K: float = 0.05,
        phase_change_relative_Q_tolerance: float = 1e-4,
        phase_change_water_ratio_tolerance: float = 1e-6,
        phase_change_condensate_tolerance_kg_s: float = 1e-8,
        phase_change_wall_temperature_tolerance_K: float = 0.05,
        phase_change_wet_fraction_tolerance: float = 1e-3,
        phase_change_relaxation_factor: float = 0.5,
        condensate_management: CondensateManagementOptions | str | None = None,
        allow_condensate_engineering_estimates: bool = False,
    ) -> "HXSimulationResult":
        """Simulate this exchanger, converging the wall/length-corrected
        iterative thermal state by default (v0.5.3).

        ``condensate_management`` selects an independent post-convergence 0D
        assessment. Options or ``"engineering"`` require the separate
        ``allow_condensate_engineering_estimates=True`` authorization.
        Omission/``"disabled"`` leaves the assessment absent. Native thermal
        and pressure results remain unchanged; see docs/condensate_management.md.

        ``wet_coil_provider`` selects a global model object (default Elmahdy-
        Mitalas). Unsupported selections raise; DISABLED bypasses the provider.

        ``allow_wet_counterflow_approximation=True`` explicitly authorizes a
        global Elmahdy counterflow thermal estimate for eligible active wet AUTO.
        Dry AUTO, installed geometry and hydraulics retain their existing paths.
        Circular-fin section transport separately requires
        ``allow_experimental_wet_sections=True``; its wet topology accuracy is
        unvalidated. Neither option changes providers or applicability policies.

        ``wet_solver_options`` controls outside wet-coil convergence and one
        operation-wide timeout; omission uses ``WetCoilSolverOptions()``.

        This is the intended default entry point for Simulation: given
        geometry, both inlet temperatures, and both flow rates, compute the
        achievable outlet temperatures (and duty). By default (``iterate=
        True``) this calls ``solve_iterative_thermal_state`` -- the same
        function used by ``.rate(...)`` -- so ``inside_alfa_mean``/
        ``outside_alfa_mean``/``U_mean``/``UA`` are wall/length-corrected,
        for any property provider (including ``ConstantPropertyProvider``:
        unlike earlier versions, constant bulk properties no longer skip
        wall-temperature iteration, since the wall correction still needs to
        converge).

        ``tube_side_enhancement`` selects a complete geometry/provider/phase
        configuration for this call only. Omission inherits the exchanger
        configuration; explicit ``None`` selects the legacy smooth path.
        The original exchanger is unchanged; the selected provider instance
        is reused throughout the solve.

        ``enhancement_operation_context`` optionally supplies a shared
        monotonic deadline for tube-side provider calls. Construct it with
        ``EnhancementOperationContext.from_timeout(seconds)``; omission is
        unlimited. Nested calls reuse it, without resetting the deadline.

        ``surface_margin`` (default ``0.0``, "on the nose") is the Simulation
        input derating applied to the full-geometry ``UA`` before duty and
        outlet temperatures are computed. It remains echoed on the result for
        diagnostics. ``result.overdesign_factor`` is the distinct canonical
        output margin, calculated from ``result.UA_actual`` and
        ``result.UA_process``; for a valid Simulation it is normally equal to
        ``surface_margin`` within floating-point tolerance. See
        ``core.models.simulation`` for the exact relation.

        ``iterate=False`` is an explicit escape hatch: a single, fast,
        *uncorrected* ``solve()`` pass at the inlet state (``converged=True``,
        ``iterations=1``, ``thermal_state=None`` on the result) -- no wall-
        temperature correction is applied by the smooth-tube path. An
        enhancement declaring a nonbulk reference or ``requires_wall_state``
        resolves a representative wall through the existing wall probe.

        For Rating (closing a known heat balance to get overdesign/margin),
        see ``.rate(...)``.

        See ``core.models.simulation.run_simulation`` for the full algorithm,
        arguments and result fields.

        Phase change (v0.6.3)
        ----------------------
        After the sensible-only dry baseline above, this method calls
        ``core.phase_change.integration.apply_phase_change``, which detects
        H2O phase-change capability (``inside.provider``/``outside.provider``)
        and, when ``phase_change_mode=PhaseChangeMode.AUTO`` (the default,
        set per side on ``HXSideInput``) shows a side's minimum wall
        temperature below its water dew point, solves partial wet-gas H2O
        condensation inside or outside. Only one side can be active.
        See that module and ``core.phase_change.types.PhaseChangeMode`` for
        the full AUTO/DISABLED semantics, and ``docs/property_models.md``
        Pure IAPWS water may additionally evaporate only inside tubes through
        PREHEAT/EVAPORATION/SUPERHEAT zones. See
        ``core.phase_change.steam_integration`` and
        ``core.phase_change.water_evaporator``. The ``phase_change_*`` keyword arguments
        here control only the phase-change onset/iteration; they have no
        effect for a call where neither side is phase-change capable.
        """
        from core.heat_transfer.outside_provider import require_outside_models
        require_outside_models(self)
        from core.heat_transfer.outside_dispatch import guard_outside_execution
        guard_outside_execution(self, inside_provider=inside.provider, outside_provider=outside.provider)
        from core.models.simulation import run_simulation
        from core.phase_change.integration import PhaseChangeSettings, apply_phase_change
        self = self._for_enhancement_call(tube_side_enhancement, enhancement_operation_context)
        settings = PhaseChangeSettings(
            onset_tolerance_K=phase_change_onset_tolerance_K,
            activation_band_K=phase_change_activation_band_K,
            lewis_number=lewis_number,
            max_iterations=phase_change_max_iterations,
            temperature_tolerance_K=phase_change_temperature_tolerance_K,
            relative_Q_tolerance=phase_change_relative_Q_tolerance,
            water_ratio_tolerance=phase_change_water_ratio_tolerance,
            condensate_tolerance_kg_s=phase_change_condensate_tolerance_kg_s,
            wall_temperature_tolerance_K=phase_change_wall_temperature_tolerance_K,
            wet_fraction_tolerance=phase_change_wet_fraction_tolerance,
            relaxation_factor=phase_change_relaxation_factor,
        )
        from core.phase_change.steam_integration import (
            apply_water_evaporation_simulation,
            apply_water_steam_simulation,
            is_inside_water_evaporation_case,
            is_inside_water_steam_case,
            reject_outside_pure_water_evaporation_crossing,
            reject_unsupported_outside_pure_steam,
            translate_saturation_crossing_error,
            water_evaporation_reaches_saturation,
        )
        from core.phase_change.capability import (
            guard_pure_water_single_phase_provider,
            reject_liquid_water_in_gas_inlet,
            reject_unsupported_pure_water_phase_crossing,
        )

        guard_side(self.tube_side_enhancement, inside)
        reject_liquid_water_in_gas_inlet(
            inside.provider, T_in=inside.T_in, p=inside.p, side="inside"
        )
        reject_liquid_water_in_gas_inlet(
            outside.provider, T_in=outside.T_in, p=outside.p, side="outside"
        )
        reject_unsupported_outside_pure_steam(outside)
        if (
            is_inside_water_evaporation_case(inside, outside)
            and water_evaporation_reaches_saturation(
                self,
                inside,
                outside,
                euler_provider=euler_provider,
                finned_heat_transfer_provider=finned_heat_transfer_provider,
                finned_pressure_drop_provider=finned_pressure_drop_provider,
                surface_margin=surface_margin,
                iterate=iterate,
                flow_arrangement=flow_arrangement,
                max_iter=max_iter,
                temperature_tolerance_K=temperature_tolerance_K,
                relative_duty_tolerance=relative_duty_tolerance,
                relaxation_factor=relaxation_factor,
                relative_alfa_tolerance=relative_alfa_tolerance,
            )
        ):
            if self.tube_side_enhancement is not None:
                raise EnhancementUnsupportedError("enhancement_phase_change_unsupported: evaporation")
            return apply_water_evaporation_simulation(
                self, inside, outside,
                surface_margin=surface_margin,
                iterate=iterate,
                flow_arrangement=flow_arrangement,
                K_inlet=K_inlet,
                K_outlet=K_outlet,
                K_turn=K_turn,
                euler_provider=euler_provider,
                finned_heat_transfer_provider=finned_heat_transfer_provider,
                finned_pressure_drop_provider=finned_pressure_drop_provider,
                max_iter=max_iter,
                temperature_tolerance_K=temperature_tolerance_K,
                relative_duty_tolerance=relative_duty_tolerance,
                relaxation_factor=relaxation_factor,
                relative_alfa_tolerance=relative_alfa_tolerance,
                settings=settings,
            )
        if is_inside_water_steam_case(inside):
            if self.tube_side_enhancement is not None:
                raise EnhancementUnsupportedError("enhancement_phase_change_unsupported: steam")
            return apply_water_steam_simulation(
                self, inside, outside,
                surface_margin=surface_margin,
                iterate=iterate,
                flow_arrangement=flow_arrangement,
                K_inlet=K_inlet,
                K_outlet=K_outlet,
                K_turn=K_turn,
                euler_provider=euler_provider,
                finned_heat_transfer_provider=finned_heat_transfer_provider,
                finned_pressure_drop_provider=finned_pressure_drop_provider,
                max_iter=max_iter,
                temperature_tolerance_K=temperature_tolerance_K,
                relative_duty_tolerance=relative_duty_tolerance,
                relaxation_factor=relaxation_factor,
                relative_alfa_tolerance=relative_alfa_tolerance,
                settings=settings,
            )

        from core.phase_change.wet_coil_integration import route_outside_wet
        wet_result = route_outside_wet(
            self, inside, outside, mode="simulation", settings=settings,
            wet_solver_options=wet_solver_options,
            wet_coil_provider=wet_coil_provider,
            allow_wet_counterflow_approximation=allow_wet_counterflow_approximation,
            allow_experimental_wet_sections=allow_experimental_wet_sections,
            K_inlet=K_inlet, K_outlet=K_outlet, K_turn=K_turn,
            max_iter=max_iter, temperature_tolerance_K=temperature_tolerance_K,
            relative_duty_tolerance=relative_duty_tolerance,
            relaxation_factor=relaxation_factor,
            relative_alfa_tolerance=relative_alfa_tolerance,
            surface_margin=surface_margin, iterate=iterate,
            flow_arrangement=flow_arrangement, euler_provider=euler_provider,
            finned_heat_transfer_provider=finned_heat_transfer_provider,
            finned_pressure_drop_provider=finned_pressure_drop_provider,
        )
        if wet_result is not None:
            return wet_result

        guarded_inside_provider = guard_pure_water_single_phase_provider(
            inside.provider, T_in=inside.T_in, p=inside.p
        )
        guarded_outside_provider = guard_pure_water_single_phase_provider(
            outside.provider, T_in=outside.T_in, p=outside.p
        )
        dry_inside = (
            inside
            if guarded_inside_provider is inside.provider
            else replace(inside, provider=guarded_inside_provider)
        )
        dry_outside = (
            outside
            if guarded_outside_provider is outside.provider
            else replace(outside, provider=guarded_outside_provider)
        )

        try:
            from core.phase_change.wet_coil_provider import BulkMeanAnalogyWetCoilProvider
            capacity_rates = None
            if (isinstance(wet_coil_provider,BulkMeanAnalogyWetCoilProvider)
                and wet_coil_provider.is_applicable(self,inside,outside,settings=settings,
                                                   flow_arrangement=flow_arrangement)):
                from core.phase_change.bulk_mean_caloric import bulk_mean_caloric_rates
                capacity_rates = bulk_mean_caloric_rates(self,dry_inside,dry_outside)
            dry_result = run_simulation(
                self,
                dry_inside,
                dry_outside,
                surface_margin=surface_margin,
                iterate=iterate,
                flow_arrangement=flow_arrangement,
                K_inlet=K_inlet,
                K_outlet=K_outlet,
                K_turn=K_turn,
                euler_provider=euler_provider,
                finned_heat_transfer_provider=finned_heat_transfer_provider,
                finned_pressure_drop_provider=finned_pressure_drop_provider,
                max_iter=max_iter,
                temperature_tolerance_K=temperature_tolerance_K,
                relative_duty_tolerance=relative_duty_tolerance,
                relaxation_factor=relaxation_factor,
                relative_alfa_tolerance=relative_alfa_tolerance,
                _capacity_rates=capacity_rates,
            )
        except ValueError as exc:
            translate_saturation_crossing_error(inside, exc, outside)
        reject_outside_pure_water_evaporation_crossing(
            outside, T_out=dry_result.T_out_outside
        )
        reject_unsupported_pure_water_phase_crossing(
            inside.provider,
            T_in=inside.T_in,
            T_out=dry_result.T_out_inside,
            p=inside.p,
        )
        reject_unsupported_pure_water_phase_crossing(
            outside.provider,
            T_in=outside.T_in,
            T_out=dry_result.T_out_outside,
            p=outside.p,
        )
        return apply_phase_change(
            self, inside, outside, dry_result,
            iterate=iterate,
            flow_arrangement=flow_arrangement,
            euler_provider=euler_provider,
            finned_heat_transfer_provider=finned_heat_transfer_provider,
            finned_pressure_drop_provider=finned_pressure_drop_provider,
            settings=settings,
        )

    @_condensate_operation
    @_wet_operation
    def rate(
        self,
        inside: "BalanceSideSpec",
        outside: "BalanceSideSpec",
        *,
        tube_side_enhancement: TubeSideEnhancement | None | _EnhancementDefault = _EnhancementDefault.INHERIT,
        enhancement_operation_context: EnhancementOperationContext | None = None,
        Q: float | None = None,
        effectiveness: float | None = None,
        flow_arrangement: str | None = None,
        K_inlet: float = 0.5,
        K_outlet: float = 1.0,
        K_turn: float = 1.5,
        euler_provider: str = "zukauskas",
        finned_heat_transfer_provider: object = DEFAULT_FINNED_HT_PROVIDER,
        finned_pressure_drop_provider: object = DEFAULT_FINNED_DP_PROVIDER,
        include_simulation: bool = False,
        over_specified_tolerance: float = 1e-3,
        max_iterations: int = 25,
        wall_temperature_tolerance_K: float = 0.05,
        relative_alfa_tolerance: float = 1e-3,
        relaxation_factor: float = 0.5,
        wet_solver_options: WetCoilSolverOptions | None = None,
        wet_coil_provider: WetCoilModelProvider | None = None,
        allow_wet_counterflow_approximation: bool = False,
        allow_experimental_wet_sections: bool = False,
        phase_change_onset_tolerance_K: float = 0.0,
        phase_change_activation_band_K: float = 0.5,
        lewis_number: float = 1.0,
        phase_change_max_iterations: int = 50,
        phase_change_temperature_tolerance_K: float = 0.05,
        phase_change_relative_Q_tolerance: float = 1e-4,
        phase_change_water_ratio_tolerance: float = 1e-6,
        phase_change_condensate_tolerance_kg_s: float = 1e-8,
        phase_change_wall_temperature_tolerance_K: float = 0.05,
        phase_change_wet_fraction_tolerance: float = 1e-3,
        phase_change_relaxation_factor: float = 0.5,
        condensate_management: CondensateManagementOptions | str | None = None,
        allow_condensate_engineering_estimates: bool = False,
    ) -> "HXRatingResult":
        """Rate this exchanger against a closed heat balance (overdesign).

        ``condensate_management`` has the same explicit opt-in/authorization
        contract as ``simulate``. Required-area and optional installed
        Simulation states receive separate post-convergence assessments.

        ``tube_side_enhancement`` has the same call-local selection semantics
        as ``simulate``: omit to inherit, supply a configuration to override,
        or pass ``None`` for the legacy smooth path. This also governs the
        optional Rating-to-Simulation bridge.

        ``enhancement_operation_context`` has the same shared-deadline
        semantics as ``simulate``, including repeated forward evaluations,
        wall probes, hydraulics and the optional nested Simulation.

        ``wet_coil_provider`` selects a global model object (default Elmahdy-
        Mitalas). Unsupported selections raise; DISABLED bypasses the provider.

        ``allow_wet_counterflow_approximation=True`` explicitly authorizes a
        global Elmahdy counterflow thermal estimate for eligible active wet AUTO.
        Dry AUTO, installed geometry and hydraulics retain their existing paths.
        Circular-fin section transport separately requires
        ``allow_experimental_wet_sections=True``; its wet topology accuracy is
        unvalidated. Neither option changes providers or applicability policies.

        ``wet_solver_options`` controls outside wet-coil convergence and one
        deadline shared by all thermal-area/flow trials and optional Simulation.

        This is the Rating entry point (v0.5.1, thermal state wiring since
        v0.5.3): given geometry and a *closed* heat balance (duty, both
        temperature programs, both flow rates -- with some fields optionally
        left for ``close_heat_balance`` to solve), report how much surface
        margin / overdesign the geometry provides (``overdesign_factor``,
        ``ua_margin``).

        ``inside``/``outside`` are ``BalanceSideSpec`` (fields may be left
        ``None`` for the closure to solve); ``Q`` or ``effectiveness`` may be
        supplied directly instead of implying duty from a fully specified
        side. See ``core.models.heat_balance.close_heat_balance`` for the
        closure algorithm and ``core.models.rating.run_rating`` for the
        overdesign algorithm and the wall/length-corrected ``U``/``UA_actual``
        source.

        ``max_iterations``/``wall_temperature_tolerance_K``/
        ``relative_alfa_tolerance``/``relaxation_factor`` control the
        underlying wall-temperature iteration (same meaning as
        ``.solve_thermal_state(...)``).

        For Simulation (computing achievable outlet temperatures from known
        inlets), see ``.simulate(...)``.

        Phase change (v0.6.3)
        ----------------------
        See
        ``core.phase_change.rating_integration.apply_phase_change_to_rating``
        for inside/outside wet-gas H2O condensation Rating and its scope.
        The active wet side requires a specified mass flow and temperature
        program; duty must come from explicit ``Q`` or the fully specified
        non-condensing side. Pure-water tube-side evaporation also accepts
        IAPWS outlet quality, enthalpy or unambiguous temperature and shares
        its zone physics with Simulation. ``phase_change_mode`` is per
        ``BalanceSideSpec``.

        Derived pure-steam mass flow (v0.7.1)
        --------------------------------------
        For a tube-side pure water/steam Rating, ``inside.m_dot`` may be left
        ``None``: the required steam mass flow is then solved from an
        independently known duty (explicit ``Q`` or a fully specified
        opposing-side temperature program) and the steam outlet target
        (explicit, or saturated liquid ``quality_out=0.0`` by default), as
        ``m_dot = Q_required / (h_in - h_out_target)``. See
        ``core.phase_change.steam_integration.apply_water_steam_rating``.

        Derived pure-water heating mass flow (v0.9.9)
        ---------------------------------------------
        Water heating/evaporation also accepts ``inside.m_dot=None`` with
        independently known duty and an explicit ``T_out``, ``h_out`` or
        ``quality_out`` target. It uses ``m_dot = Q_required / (h_out - h_in)``;
        there is no default evaporation outlet. Outside mass flow must be
        known. Caller inputs stay unchanged, and ``include_simulation=True``
        uses the resolved inside mass flow.
        """
        from core.heat_transfer.outside_provider import require_outside_models
        require_outside_models(self)
        from core.heat_transfer.outside_dispatch import guard_outside_execution
        guard_outside_execution(self, inside_provider=inside.provider, outside_provider=outside.provider)
        from core.phase_change.rating_integration import apply_phase_change_to_rating
        from core.phase_change.integration import PhaseChangeSettings

        self = self._for_enhancement_call(tube_side_enhancement, enhancement_operation_context)
        settings = PhaseChangeSettings(
            onset_tolerance_K=phase_change_onset_tolerance_K,
            activation_band_K=phase_change_activation_band_K,
            lewis_number=lewis_number,
            max_iterations=phase_change_max_iterations,
            temperature_tolerance_K=phase_change_temperature_tolerance_K,
            relative_Q_tolerance=phase_change_relative_Q_tolerance,
            water_ratio_tolerance=phase_change_water_ratio_tolerance,
            condensate_tolerance_kg_s=phase_change_condensate_tolerance_kg_s,
            wall_temperature_tolerance_K=phase_change_wall_temperature_tolerance_K,
            wet_fraction_tolerance=phase_change_wet_fraction_tolerance,
            relaxation_factor=phase_change_relaxation_factor,
        )
        from core.phase_change.steam_integration import (
            apply_water_evaporation_rating,
            apply_water_steam_rating,
            is_inside_water_evaporation_rating_case,
            is_inside_water_steam_case,
            reject_outside_pure_water_evaporation_rating,
            reject_unsupported_outside_pure_steam,
            translate_saturation_crossing_error,
        )
        from core.phase_change.capability import reject_liquid_water_in_gas_inlet

        guard_side(self.tube_side_enhancement, inside)
        reject_liquid_water_in_gas_inlet(
            inside.provider, T_in=inside.T_in, p=inside.p, side="inside"
        )
        reject_liquid_water_in_gas_inlet(
            outside.provider, T_in=outside.T_in, p=outside.p, side="outside"
        )
        reject_unsupported_outside_pure_steam(outside)
        reject_outside_pure_water_evaporation_rating(
            outside, inside, Q=Q
        )
        from core.phase_change.wet_coil_integration import route_outside_wet
        wet_result = route_outside_wet(
            self, inside, outside, mode="rating", settings=settings,
            wet_solver_options=wet_solver_options,
            wet_coil_provider=wet_coil_provider,
            allow_wet_counterflow_approximation=allow_wet_counterflow_approximation,
            allow_experimental_wet_sections=allow_experimental_wet_sections,
            K_inlet=K_inlet, K_outlet=K_outlet, K_turn=K_turn,
            Q=Q, effectiveness=effectiveness, include_simulation=include_simulation,
            over_specified_tolerance=over_specified_tolerance,
            flow_arrangement=flow_arrangement, euler_provider=euler_provider,
            finned_heat_transfer_provider=finned_heat_transfer_provider,
            finned_pressure_drop_provider=finned_pressure_drop_provider,
        )
        if wet_result is not None:
            return wet_result

        if is_inside_water_evaporation_rating_case(
            inside,
            outside,
            Q=Q,
            effectiveness=effectiveness,
        ):
            if self.tube_side_enhancement is not None:
                raise EnhancementUnsupportedError("enhancement_phase_change_unsupported: evaporation")
            return apply_water_evaporation_rating(
                self, inside, outside,
                Q=Q, effectiveness=effectiveness,
                flow_arrangement=flow_arrangement,
                K_inlet=K_inlet, K_outlet=K_outlet, K_turn=K_turn,
                euler_provider=euler_provider,
                finned_heat_transfer_provider=finned_heat_transfer_provider,
                finned_pressure_drop_provider=finned_pressure_drop_provider,
                include_simulation=include_simulation,
                over_specified_tolerance=over_specified_tolerance,
                max_iterations=max_iterations,
                wall_temperature_tolerance_K=wall_temperature_tolerance_K,
                relative_alfa_tolerance=relative_alfa_tolerance,
                relaxation_factor=relaxation_factor,
                settings=settings,
            )
        if is_inside_water_steam_case(inside):
            if self.tube_side_enhancement is not None:
                raise EnhancementUnsupportedError("enhancement_phase_change_unsupported: steam")
            return apply_water_steam_rating(
                self, inside, outside,
                Q=Q, effectiveness=effectiveness,
                flow_arrangement=flow_arrangement,
                K_inlet=K_inlet, K_outlet=K_outlet, K_turn=K_turn,
                euler_provider=euler_provider,
                finned_heat_transfer_provider=finned_heat_transfer_provider,
                finned_pressure_drop_provider=finned_pressure_drop_provider,
                include_simulation=include_simulation,
                over_specified_tolerance=over_specified_tolerance,
                max_iterations=max_iterations,
                wall_temperature_tolerance_K=wall_temperature_tolerance_K,
                relative_alfa_tolerance=relative_alfa_tolerance,
                relaxation_factor=relaxation_factor,
                settings=settings,
            )
        try:
            return apply_phase_change_to_rating(
                self, inside, outside,
                Q=Q, effectiveness=effectiveness,
                flow_arrangement=flow_arrangement,
                K_inlet=K_inlet, K_outlet=K_outlet, K_turn=K_turn,
                euler_provider=euler_provider,
                finned_heat_transfer_provider=finned_heat_transfer_provider,
                finned_pressure_drop_provider=finned_pressure_drop_provider,
                include_simulation=include_simulation,
                over_specified_tolerance=over_specified_tolerance,
                max_iterations=max_iterations,
                wall_temperature_tolerance_K=wall_temperature_tolerance_K,
                relative_alfa_tolerance=relative_alfa_tolerance,
                relaxation_factor=relaxation_factor,
                settings=settings,
                allow_wet_counterflow_approximation=allow_wet_counterflow_approximation,
            )
        except ValueError as exc:
            translate_saturation_crossing_error(inside, exc)

    def solve_thermal_state(
        self,
        *,
        m_dot_inside: float,
        m_dot_outside: float,
        inside_provider: "PropertyProvider",
        outside_provider: "PropertyProvider",
        T_in_inside: float,
        T_in_outside: float,
        p_inside: float,
        p_outside: float,
        flow_arrangement: str | None = None,
        euler_provider: str = "zukauskas",
        finned_heat_transfer_provider: object = DEFAULT_FINNED_HT_PROVIDER,
        max_iterations: int = 25,
        wall_temperature_tolerance_K: float = 0.05,
        relative_alfa_tolerance: float = 1e-3,
        relaxation_factor: float = 0.5,
    ) -> "IterativeThermalState":
        """Iterative mean-property and wall-temperature thermal state (v0.5.2).

        Refines alfa_i/alfa_o with separate inside/outside wall-property
        corrections and both tube-wall surface temperatures, on top of the
        mean-bulk-property iteration. This is a physics-kernel capability
        alongside ``.solve()``/``.simulate()``/``.rate()`` -- it is not a new
        application calculation mode, and present/future modes may reuse it.

        See ``core.heat_transfer.thermal_iteration.solve_iterative_thermal_state``
        for the full algorithm, convergence controls and result fields.
        """
        from core.heat_transfer.outside_provider import require_outside_models
        require_outside_models(self)
        from core.heat_transfer.outside_dispatch import guard_outside_execution
        guard_outside_execution(self, inside_provider=inside_provider, outside_provider=outside_provider)
        from core.heat_transfer.thermal_iteration import solve_iterative_thermal_state

        return solve_iterative_thermal_state(
            self,
            m_dot_inside=m_dot_inside,
            m_dot_outside=m_dot_outside,
            inside_provider=inside_provider,
            outside_provider=outside_provider,
            T_in_inside=T_in_inside,
            T_in_outside=T_in_outside,
            p_inside=p_inside,
            p_outside=p_outside,
            flow_arrangement=flow_arrangement,
            euler_provider=euler_provider,
            finned_heat_transfer_provider=finned_heat_transfer_provider,
            max_iterations=max_iterations,
            wall_temperature_tolerance_K=wall_temperature_tolerance_K,
            relative_alfa_tolerance=relative_alfa_tolerance,
            relaxation_factor=relaxation_factor,
        )
