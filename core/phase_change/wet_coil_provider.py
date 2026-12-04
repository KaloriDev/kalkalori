# SPDX-License-Identifier: GPL-3.0-only
"""Direct-object GLOBAL wet model contract; no registry or model discovery."""
from __future__ import annotations

from dataclasses import dataclass, replace
from typing import TYPE_CHECKING, Protocol

from core.heat_transfer.wet_coil_solver import WetCoilSolverOptions, _solve_budget
from core.phase_change.types import PhaseChangeMode

if TYPE_CHECKING:
    from core.models.bare_tube import BareTubeHeatExchanger
    from core.models.heat_balance import BalanceSideSpec
    from core.models.rating import HXRatingResult
    from core.models.simulation import HXSideInput, HXSimulationResult
    from core.phase_change.integration import PhaseChangeSettings


class WetCoilProviderUnsupportedError(ValueError):
    """Selected provider cannot perform the requested operation or case."""


def _reject_builtin_continuous_sheet(hx):
    if getattr(hx.bundle, "continuous_fin_geometry", None) is not None:
        raise WetCoilProviderUnsupportedError(
            "Built-in wet providers have no continuous-sheet wet surface model; dry Wang/Schmidt cannot supply wet-sheet physics.")


class WetCoilOperationContext(Protocol):
    """The existing whole-operation budget, shared by all nested solves.

    Providers must call ``check`` during work and pass this same context to
    their nested solves. Times are monotonic seconds; deadline None is unlimited.
    """
    options: WetCoilSolverOptions
    started: float
    deadline: float | None

    def check(self, **state: object) -> None: ...


class WetCoilModelProvider(Protocol):
    """Global model using the existing HX inputs/results and SI units.

    Unsupported methods may raise WetCoilProviderUnsupportedError; the dispatcher
    checks their support flag before calling. Applicability is evaluated only
    for enabled, supported operations.
    Simulation retains installed geometry/hydraulics and surface-margin
    semantics. Rating solves thermal area with installed hydraulic geometry.
    """
    model_id: str
    model_name: str
    source: str
    applicability: str
    supports_simulation: bool
    supports_rating: bool

    # Optional capability, queried with getattr for existing external objects.
    # True authorizes simulate() on physical one-section crossflow geometry,
    # with complete outlet mixing, serial mass flow, locally drained water,
    # native independent balances and a shared context. A global counterflow
    # approximation must not opt in simply because it accepts "crossflow".
    # This optional attribute is intentionally not a required Protocol member.

    def is_applicable(
        self, hx: BareTubeHeatExchanger,
        inside: HXSideInput | BalanceSideSpec,
        outside: HXSideInput | BalanceSideSpec,
        *, settings: PhaseChangeSettings, **options: object,
    ) -> bool: ...

    def simulate(
        self, hx: BareTubeHeatExchanger, inside: HXSideInput, outside: HXSideInput,
        *, settings: PhaseChangeSettings, wet_solver_options: WetCoilSolverOptions,
        context: WetCoilOperationContext, **options: object,
    ) -> HXSimulationResult: ...

    def rate(
        self, hx: BareTubeHeatExchanger, inside: BalanceSideSpec, outside: BalanceSideSpec,
        *, settings: PhaseChangeSettings, wet_solver_options: WetCoilSolverOptions,
        context: WetCoilOperationContext, **options: object,
    ) -> HXRatingResult: ...


@dataclass(frozen=True)
class ElmahdyMitalasWetCoilProvider:
    """Thin adapter; all equations and inverse solving remain in the engine."""
    model_id: str = "elmahdy_mitalas_energyplus_v25_2_adapted"
    model_name: str = "Elmahdy-Mitalas (source-profile adaptation)"
    source: str = "Elmahdy-Mitalas 1977; EnergyPlus v25.2; docs/elmahdy_mitalas.md"
    applicability: str = (
        "Outside wet gas cooled by inside liquid; counterflow mean-property/"
        "secant approximation; Lewis number 1; no tube-side enhancement."
    )
    supports_simulation: bool = True
    supports_rating: bool = True

    def is_applicable(self, hx, inside, outside, *, settings, **options):
        from core.phase_change.wet_coil_integration import _eligible
        if getattr(hx.bundle, "continuous_fin_geometry", None) is not None:
            return False
        flow = options.get("flow_arrangement") or hx.bundle.flow_arrangement_resolved
        return (_eligible(inside, outside) and hx.tube_side_enhancement is None
                and flow != "cocurrentflow" and settings.lewis_number == 1.0)

    def simulate(self, hx, inside, outside, *, settings, wet_solver_options, context, **options):
        from core.phase_change.wet_coil_integration import _run_elmahdy
        _reject_builtin_continuous_sheet(hx)
        # This engine has no dry baseline; these controls belong only to
        # providers that run the historical sensible Simulation first.
        for name in ("max_iter", "temperature_tolerance_K", "relative_duty_tolerance",
                     "relaxation_factor", "relative_alfa_tolerance"):
            options.pop(name, None)
        return _run_elmahdy(hx, inside, outside, mode="simulation", settings=settings,
                            wet_solver_options=wet_solver_options, _budget=context, **options)

    def rate(self, hx, inside, outside, *, settings, wet_solver_options, context, **options):
        from core.phase_change.wet_coil_integration import _run_elmahdy
        _reject_builtin_continuous_sheet(hx)
        return _run_elmahdy(hx, inside, outside, mode="rating", settings=settings,
                            wet_solver_options=wet_solver_options, _budget=context, **options)


@dataclass(frozen=True)
class BulkMeanAnalogyWetCoilProvider:
    """KalKalori 0D bulk-mean heat/mass analogy, explicitly selected."""

    model_id: str = "bulk_mean_analogy"
    model_name: str = "Bulk-Mean Heat/Mass Transfer Analogy"
    source: str = "KalKalori c80e779 (v0.8.2); docs/wet_coil_providers.md"
    applicability: str = (
        "Outside H2O in a carrier gas; sensible inside fluid; BareTube or "
        "CircularFinnedTube; installed bundle flow; no tube-side enhancement; "
        "non-negative thermal surface_margin; no frost or simultaneous active phase-change sides."
    )
    supports_simulation: bool = True
    supports_rating: bool = False
    supports_crossflow_sections: bool = True

    def create_section_transport(self, hx, *, settings, context, **options):
        from core.phase_change.local_transport import BulkMeanSectionTransport
        return BulkMeanSectionTransport(hx, settings=settings, context=context, **options)

    def is_applicable(self, hx, inside, outside, *, settings, **options):
        from core.geometry.tube import TubeSurfaceType
        from core.phase_change.capability import detect_phase_change_capability

        cap = detect_phase_change_capability(outside.provider)
        flow = options.get("flow_arrangement") or hx.bundle.flow_arrangement_resolved
        return (
            cap.capable and cap.component == "H2O" and cap.provider_kind == "gas_mixture"
            and getattr(hx.bundle, "continuous_fin_geometry", None) is None
            and hx.bundle.tube.surface_type in (TubeSurfaceType.PLAIN, TubeSurfaceType.CIRCULAR_FINNED)
            and hx.tube_side_enhancement is None
            and flow == hx.bundle.flow_arrangement_resolved
        )

    def simulate(self, hx, inside, outside, *, settings, wet_solver_options, context, **options):
        from core.phase_change.legacy_wet_coil_integration import run_legacy_simulation

        _reject_builtin_continuous_sheet(hx)
        return run_legacy_simulation(hx, inside, outside, settings=settings,
                                     context=context, **options)

    def rate(self, *args, **kwargs):
        raise WetCoilProviderUnsupportedError("Bulk-mean analogy provider does not support rating")


def dispatch_wet_coil(hx, inside, outside, *, mode, settings,
                      wet_coil_provider=None, force_candidate=False, **options):
    """Select once; unsupported selections and provider failures never fall back."""
    from core.geometry.applicability import require_circular_tube
    require_circular_tube(hx.bundle.tube, 'Wet-coil condensation')
    if outside.phase_change_mode is PhaseChangeMode.DISABLED:
        return None
    if mode not in ("simulation", "rating"):
        raise ValueError(f"Unknown wet-coil operation: {mode}")
    approximation = options.pop('allow_wet_counterflow_approximation', False)
    experimental_sections = options.pop('allow_experimental_wet_sections', False)
    if type(approximation) is not bool or type(experimental_sections) is not bool:
        raise TypeError('Wet topology authorizations must be bool values.')
    preflight = None
    if mode == 'rating' and (wet_coil_provider is None or type(wet_coil_provider) in
            (ElmahdyMitalasWetCoilProvider, BulkMeanAnalogyWetCoilProvider)):
        from core.phase_change.feasibility import condensation_pinch_preflight
        preflight = condensation_pinch_preflight(inside, outside)
    # Resolve a method-level AUTO override before a global provider examines
    # its local arrangement. Never pass the unresolved label into wet NTU
    # reporting or lose an actual multi-section descriptor.
    if options.get('flow_arrangement') == 'auto':
        from core.geometry._thermal_topology import resolve_thermal_topology
        options['flow_arrangement'] = resolve_thermal_topology(hx.bundle, 'auto')
    provider = wet_coil_provider
    if provider is None:
        # Preserve historical default routing, including the later forced
        # candidate path. Model-specific validation remains in the adapter.
        from core.phase_change.wet_coil_integration import _eligible
        flow = options.get("flow_arrangement") or hx.bundle.flow_arrangement_resolved
        if not force_candidate and (not _eligible(inside, outside)
                or hx.tube_side_enhancement is not None or flow == "cocurrentflow"):
            return None
        provider = ElmahdyMitalasWetCoilProvider()
    else:
        from core.geometry._thermal_topology import CounterCrossflowTopology, resolve_thermal_topology
        sectioned = isinstance(resolve_thermal_topology(hx.bundle, options.get('flow_arrangement')), CounterCrossflowTopology)
        if sectioned and getattr(provider, 'supports_crossflow_sections', False):
            result = _dispatch_sections(hx, inside, outside, mode=mode, settings=settings,
                provider=provider, allow_experimental_wet_sections=experimental_sections, **options)
            return _attach_preflight(result, preflight)
        if not getattr(provider, f"supports_{mode}", False):
            raise WetCoilProviderUnsupportedError(f"Selected wet provider does not support {mode}")
        if not provider.is_applicable(hx, inside, outside, settings=settings, **options):
            raise WetCoilProviderUnsupportedError(
                f"Wet provider {provider.model_id} is not applicable: {provider.applicability}")
    from core.geometry._thermal_topology import CounterCrossflowTopology, resolve_thermal_topology
    if isinstance(resolve_thermal_topology(hx.bundle, options.get('flow_arrangement')), CounterCrossflowTopology):
        if approximation and type(provider) is ElmahdyMitalasWetCoilProvider:
            # Rating retains its established dry onset screen; only a forced
            # active candidate reaches the global approximation.
            if mode == 'rating' and not force_candidate:
                from core.phase_change.rating_integration import apply_phase_change_to_rating
                # Enter the dry screen directly. Returning to public routing
                # here can classify unknown-flow IAPWS liquid heating as a
                # tube-side evaporation candidate before the wet screen runs.
                # Provider applicability still excludes non-liquid states.
                _solve_budget(options.pop('wet_solver_options', None)).check()
                result = apply_phase_change_to_rating(hx, inside, outside,
                    settings=settings, allow_wet_counterflow_approximation=True, **options)
                return _attach_preflight(result, preflight)
            result = _counterflow_approximation(hx, inside, outside, mode=mode,
                settings=settings, provider=provider, **options)
        else:
            result = _dispatch_sections(hx, inside, outside, mode=mode, settings=settings,
                provider=provider, allow_experimental_wet_sections=experimental_sections, **options)
        return _attach_preflight(result, preflight)
    budget = _solve_budget(options.pop("wet_solver_options", None))
    budget.used = True
    budget.check()
    method = provider.simulate if mode == "simulation" else provider.rate
    result = method(hx, inside, outside, settings=settings,
                    wet_solver_options=budget.options, context=budget, **options)
    budget.check()
    from core.models.rating import HXRatingResult
    from core.models.simulation import HXSimulationResult
    expected = HXSimulationResult if mode == "simulation" else HXRatingResult
    if not isinstance(result, expected):
        raise TypeError(f"Wet provider {provider.model_id} must return {expected.__name__}")
    return _attach_preflight(_attach_provider_diagnostics(result, provider), preflight)


def _dispatch_sections(hx, inside, outside, *, mode, settings, provider,
                       allow_experimental_wet_sections=False, **options):
    from core.phase_change.counter_crossflow import simulate_sections, rate_sections
    budget = _solve_budget(options.pop('wet_solver_options', None))
    budget.used = True
    requested_flow = options.pop('flow_arrangement', None)
    from core.geometry.tube import TubeSurfaceType
    experimental = (type(provider) is BulkMeanAnalogyWetCoilProvider
                    and hx.bundle.tube.surface_type is TubeSurfaceType.CIRCULAR_FINNED)
    if experimental and not allow_experimental_wet_sections:
        raise WetCoilProviderUnsupportedError(
            'Circular-fin wet sections require allow_experimental_wet_sections=True; '
            'partial-wet aggregation and wet topology accuracy are unvalidated.')
    limit = getattr(provider, 'max_crossflow_sections', None)
    if limit is not None and hx.bundle.n_sections_longitudinal > limit and mode == 'simulation':
        dry = hx.simulate(inside, replace(outside, phase_change_mode=PhaseChangeMode.DISABLED),
            wet_solver_options=budget.options,
            flow_arrangement=requested_flow, **options)
        if dry.outside_phase_change is not None and not dry.outside_phase_change.possible:
            return replace(dry, outside_input=outside,
                outside_phase_change=replace(dry.outside_phase_change, mode=outside.phase_change_mode))
    if not getattr(provider, 'supports_crossflow_sections', False):
        # Preserve the old sensible result when no active wet model is needed.
        # Capability alone does not establish condensation. Active or forced
        # candidates retain an explicit applicability error.
        if mode == 'rating' and type(provider) is ElmahdyMitalasWetCoilProvider:
            return None  # The existing dry Rating screen rejects only active unsupported phase change.
        if mode == 'simulation' and _has_outside_wet_capability(outside):
            dry = hx.simulate(inside, replace(outside, phase_change_mode=PhaseChangeMode.DISABLED),
                              wet_solver_options=budget.options, flow_arrangement=requested_flow, **options)
            if dry.outside_phase_change is not None and not dry.outside_phase_change.possible:
                return replace(dry, outside_input=outside,
                    outside_phase_change=replace(dry.outside_phase_change, mode=outside.phase_change_mode))
        raise WetCoilProviderUnsupportedError(
            "AUTO phase-change counter-crossflow requires supports_crossflow_sections. "
            "The default source-profile provider has a counterflow physical contract; "
            "dry single-phase operation remains supported.")
    method = simulate_sections if mode == 'simulation' else rate_sections
    result = method(hx, inside, outside, provider=provider, settings=settings, context=budget, **options)
    budget.check()
    result = _attach_provider_diagnostics(result, provider)
    if type(provider) is BulkMeanAnalogyWetCoilProvider:
        result = _qualify_result(result, dict(
            qualification='EXPERIMENTAL' if experimental else 'ENGINEERING_ESTIMATE',
            requested_thermal_topology='counter_crossflow_equal_ua',
            requested_n_thermal_sections=hx.bundle.n_sections_longitudinal,
            effective_thermal_topology='counter_crossflow_physical_wet_sections',
            effective_n_thermal_sections=hx.bundle.n_sections_longitudinal,
            section_resolved_wet_results=True,
            wet_topology_accuracy_validated=False,
            qualification_scope='circular-fin native partial-wet closure' if experimental else
                'bare circular-tube physical sections; sensible coolant; exact row partition'),
            'WET_SECTION_MODEL_QUALIFICATION',
            'Circular-fin wet section predictions are experimental; wet topology accuracy is unvalidated.'
            if experimental else 'Bare-tube wet section transport is an engineering estimate; numerical balances do not establish experimental accuracy.')
    return result


def _attach_preflight(result, diagnostics):
    if result is None or diagnostics is None:
        return result
    return _qualify_result(result, {'physical_feasibility_preflight': diagnostics})


def _qualify_result(result, additions, warning_code=None, message=None):
    """Keep top-level, phase, final snapshot and nested Simulation consistent."""
    from core.common.warnings import make_warning, deduplicate_warnings
    diagnostics = dict(result.wet_coil_diagnostics or {}, **additions)
    updates = dict(wet_coil_diagnostics=diagnostics)
    if result.outside_phase_change is not None:
        updates['outside_phase_change'] = replace(result.outside_phase_change, wet_coil_diagnostics=diagnostics)
    if warning_code:
        warnings = deduplicate_warnings(list(result.warnings or []) + [make_warning(
            code=warning_code, message=message, source='wet_thermal_topology', severity='warning')])
        updates['warnings'] = warnings
        if result.final_result is not None:
            updates['final_result'] = replace(result.final_result, warnings=warnings)
        if result.outside_phase_change is not None:
            updates['outside_phase_change'] = replace(updates['outside_phase_change'], warnings=tuple(warnings))
    if getattr(result, 'simulation', None) is not None:
        updates['simulation'] = _qualify_result(result.simulation, additions, warning_code, message)
    return replace(result, **updates)


def _counterflow_approximation(hx, inside, outside, *, mode, settings, provider, **options):
    """Explicit global thermal approximation; never a section transport adapter."""
    budget = _solve_budget(options.pop('wet_solver_options', None))
    requested = options.get('flow_arrangement')
    if mode == 'simulation':
        dry = hx.simulate(inside, replace(outside, phase_change_mode=PhaseChangeMode.DISABLED),
                          wet_solver_options=budget.options, **options)
        if dry.outside_phase_change is not None and not dry.outside_phase_change.possible:
            return replace(dry, outside_input=outside,
                outside_phase_change=replace(dry.outside_phase_change, mode=outside.phase_change_mode))
    from core.geometry.tube import TubeSurfaceType
    from core.geometry._thermal_topology import resolve_thermal_topology
    if (hx.bundle.n_rows < 4 or hx.bundle.layout.lower() not in ('inline', 'staggered')
            or hx.bundle.tube.surface_type not in (TubeSurfaceType.PLAIN, TubeSurfaceType.CIRCULAR_FINNED)
            or getattr(hx.bundle, 'continuous_fin_geometry', None) is not None
            or hx.strict_source_domain):
        raise WetCoilProviderUnsupportedError(
            'Wet AUTO counterflow engineering approximation requires at least four rows, '
            'an inline/staggered circular-tube bank without common sheets, and non-strict source mode.')
    options['flow_arrangement'] = 'counterflow'
    if not provider.is_applicable(hx, inside, outside, settings=settings, **options):
        raise WetCoilProviderUnsupportedError('Selected Elmahdy provider is not applicable to the authorized counterflow approximation.')
    budget.used = True
    budget.check()
    method = provider.simulate if mode == 'simulation' else provider.rate
    result = method(hx, inside, outside, settings=settings,
                    wet_solver_options=budget.options, context=budget, **options)
    budget.check()
    result = _attach_provider_diagnostics(result, provider)
    return _qualify_result(result, dict(qualification='ENGINEERING_ESTIMATE',
        requested_thermal_topology=resolve_thermal_topology(hx.bundle, requested).model,
        requested_flow_arrangement='auto', requested_n_thermal_sections=hx.bundle.n_sections_longitudinal,
        effective_thermal_topology='counterflow', effective_n_thermal_sections=1,
        wet_counterflow_approximation_authorized=True, section_resolved_wet_results=False,
        industrial_flue_gas_experimental_validation=False),
        'WET_AUTO_COUNTERFLOW_APPROXIMATION',
        'Requested AUTO counter-crossflow uses an explicitly authorized global Elmahdy counterflow thermal engineering estimate. '
        'Installed geometry and hydraulic circuit are retained. No section-resolved wet results or industrial flue-gas experimental validation.')


def _has_outside_wet_capability(outside):
    from core.phase_change.capability import detect_phase_change_capability
    cap = detect_phase_change_capability(outside.provider)
    return cap.capable and cap.W_in is not None and cap.W_in > 0


def _attach_provider_diagnostics(result, provider):
    """Also cover the adapter's cached Rating-to-Simulation report."""
    diagnostics = dict(result.wet_coil_diagnostics or {})
    # Applied exchanger parameters also accompany Legacy/custom provider
    # reports. Preserve Elmahdy's process-area resistance decomposition.
    snapshot = getattr(result, "final_result", None)
    if snapshot is not None:
        for name in ("fouling_resistance_inside", "fouling_resistance_outside"):
            diagnostics.setdefault(name, getattr(snapshot, name))
        for name in ("resistance_fouling_inside", "resistance_fouling_outside"):
            diagnostics.setdefault(name, getattr(snapshot, name))
    diagnostics["global_wet_model"] = provider.model_id
    diagnostics["provider"] = dict(
        model_id=provider.model_id, model_name=provider.model_name,
        source=provider.source, applicability=provider.applicability,
        supports_simulation=provider.supports_simulation, supports_rating=provider.supports_rating,
    )
    phase = result.outside_phase_change
    if phase is not None:
        phase = replace(phase, method=provider.model_id, wet_coil_diagnostics=diagnostics)
    updates = dict(wet_coil_diagnostics=diagnostics, outside_phase_change=phase)
    simulation = getattr(result, "simulation", None)
    if simulation is not None:
        updates["simulation"] = _attach_provider_diagnostics(simulation, provider)
    return replace(result, **updates)
