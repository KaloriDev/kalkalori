# SPDX-License-Identifier: GPL-3.0-only
"""Physical section composition for explicitly compatible wet providers.

No condensation or pressure-drop correlation is defined here. A provider must
opt in to local outside-mixed crossflow, and retain its native surface checks.
Whole-bank hydraulics remain one qualified dry-reference calculation.
"""
from copy import copy
from dataclasses import dataclass, replace
from math import isfinite
from time import monotonic

from scipy.optimize import brentq

from core.geometry.thermal_sections import physical_thermal_sections
from core.heat_transfer.wet_coil_adapters import InsideWallAdapter
from core.heat_transfer.wet_coil_solver import WetCoilConvergenceError
from core.phase_change.capability import detect_phase_change_capability
from core.phase_change.section_network import solve_section_network
from core.phase_change.section_states import sensible_state, wet_gas_state
from core.phase_change.types import PhaseChangeMode, PhaseChangeDirection
from core.phase_change.wet_gas_composition import wet_gas_provider_at_water_ratio
from core.phase_change.wet_gas_enthalpy import WetGasEnthalpyEvaluator
from core.properties._operation_cache import section_property_scope


@dataclass(frozen=True)
class WetSectionDiagnostic:
    index: int
    physical_rows: int
    physical_tubes: int
    installed_outside_area: float
    installed_inside_area: float
    thermal_outside_area: float
    gas_flow_area: float
    tube_flow_area: float
    transverse_passes: int
    gas_inlet: object
    gas_outlet: object
    liquid_inlet: object
    liquid_outlet: object
    heat: float
    sensible_heat: float
    latent_heat: float
    condensate: float
    drainage_enthalpy: float
    inside_htc: float
    outside_effective_htc: float
    outside_physical_htc: float | None
    fin_efficiency: float | None
    regime: str
    water_residual_kg_s: float
    energy_residual_W: float
    provider_diagnostics: dict
    provider_process_conductance: float
    conductance_basis: str
    pressure_reference_states: tuple
    wet_finned_surface: object | None = None


@dataclass(frozen=True)
class SectionThermalSolution:
    """Accepted forward physics retained for inverse trials; no hydraulics."""
    inside: object
    outside: object
    records: tuple
    network: object
    capability: object
    evaluator: object
    scale: float
    surface_margin: float
    interfaces: tuple

    @property
    def q(self):
        return sum(r.heat for r in self.records)

    @property
    def T_out_inside(self):
        return self.records[0].liquid_outlet.temperature

    @property
    def T_out_outside(self):
        return self.records[-1].gas_outlet.temperature

    def report(self, hx, context, **options):
        result = _assemble(hx, self.inside, self.outside, self.records, self.network,
            self.capability, self.evaluator, scale=self.scale,
            surface_margin=self.surface_margin, context=context, **options)
        result.wet_coil_diagnostics['convergence']['interface_inlet_enthalpies_J_kg'] = self.interfaces
        return result


def _input_at(side, temperature, *, provider=None, mass=None):
    from core.models.simulation import HXSideInput
    # Construct from T+p for a sensible liquid. Dataclass replace would retain
    # derived water h/x fields and create an over-specified inlet.
    return HXSideInput(side.provider if provider is None else provider,
        side.m_dot if mass is None else mass, temperature, side.p,
        phase_change_mode=side.phase_change_mode)


@section_property_scope
def simulate_sections(hx, inside, outside, *, provider, settings, context,
                      area_scale=1., surface_margin=0., _initial_interfaces=None,
                      _assemble_result=True, **options):
    """Compose local providers, preserving full serial mass flows and areas."""
    from core.phase_change.wet_coil_provider import WetCoilProviderUnsupportedError
    from core.models.simulation import HXSimulationResult
    if not getattr(provider, 'supports_crossflow_sections', False):
        raise WetCoilProviderUnsupportedError(
            "AUTO phase-change counter-crossflow requires a provider declaring "
            "supports_crossflow_sections; dry single-phase calculations remain supported. "
            "The default source-profile provider uses a counterflow approximation and "
            "cannot be treated as an outside-mixed crossflow section.")
    if not isfinite(surface_margin) or surface_margin < 0:
        raise ValueError("surface_margin must be non-negative and finite")
    local_factory = getattr(provider, 'create_section_transport', None)
    if not isfinite(area_scale) or area_scale <= 0:
        raise ValueError('area_scale must be positive and finite')
    if area_scale > 1 and local_factory is None:
        raise WetCoilProviderUnsupportedError(
            "Section provider API currently supports required thermal area up to installed area only.")
    if not options.get('iterate', True):
        raise ValueError("Wet section topology requires iterate=True")
    if not getattr(provider, 'supports_simulation', False):
        raise WetCoilProviderUnsupportedError("Section topology requires provider Simulation support.")
    cap = detect_phase_change_capability(outside.provider)
    if not cap.capable or cap.W_in is None or cap.W_in <= 0:
        raise WetCoilProviderUnsupportedError("Wet section topology requires an outside H2O/carrier-gas state.")
    if not inside.T_in < outside.T_in:
        raise WetCoilProviderUnsupportedError("Wet section topology requires a hotter outside gas.")
    icap = detect_phase_change_capability(inside.provider)
    state = getattr(inside, 'water_steam_state', None)
    if (icap.capable and icap.W_in is not None and inside.phase_change_mode == PhaseChangeMode.AUTO) or (
            state is not None and getattr(state.phase, 'value', state.phase) != 'subcooled_liquid'):
        raise WetCoilProviderUnsupportedError("Simultaneous phase change or tube-side phase change is unsupported in wet sections.")
    bundles = physical_thermal_sections(hx.bundle)
    limit = getattr(provider, 'max_crossflow_sections', None)
    if limit is not None and len(bundles) > limit:
        raise WetCoilProviderUnsupportedError(
            f"Selected wet provider is verified for at most {limit} physical sections; "
            "larger whole-operation provider compositions exceeded the execution budget. "
            "The general section network does not establish provider performance applicability.")
    local_hxs = []
    for bundle in bundles:
        local = copy(hx)
        local.bundle = bundle
        local_hxs.append(local)
    n = len(bundles)
    adapter = InsideWallAdapter(hx.bundle, inside.provider, inside.m_dot, inside.p)
    # A relative enthalpy coordinate avoids depending on a liquid's arbitrary
    # caloric datum; stored boundary states still retain the native datum.
    hot_bound = outside.T_in
    from core.properties.water import IAPWS97WaterSteamProvider
    if isinstance(inside.provider, IAPWS97WaterSteamProvider):
        hot_bound = min(hot_bound, inside.provider.state(p=inside.p, x=0.).T-1e-5)
    upper = adapter.enthalpy_difference(inside.T_in, hot_bound)
    def temperature(h):
        if h == 0:
            return inside.T_in
        return brentq(lambda t: adapter.enthalpy_difference(inside.T_in, t)-h,
                      inside.T_in, hot_bound, xtol=1e-10)
    evaluator = WetGasEnthalpyEvaluator(outside.p, cap, reuse_dry_backend_state=True)
    md = outside.m_dot/(1+cap.W_in)
    scale = area_scale/(1+surface_margin)
    local_options = dict(options, surface_margin=1/scale-1, flow_arrangement='crossflow')
    local_options.pop('iterate', None)
    controls = context.options
    # Interface error must be small on BOTH the temperature and global energy
    # scales. Native provider tolerances are checked independently below.
    cp_bound = max(inside.provider.at(t, inside.p).cp
                   for t in (inside.T_in, (inside.T_in+hot_bound)/2, hot_bound))
    tolerance = min(controls.energy_tolerance_W/(10*n*inside.m_dot),
                    controls.outlet_temperature_tolerance_K*cp_bound/10)
    # A whole-operation tolerance must not be spent independently N times.
    # Native Bulk-Mean convergence uses its older controls, so tighten those
    # controls for the local solve; never accept its historical engineering
    # residual merely because its own converged flag is true.
    local_temperature = min(1e-5, controls.outlet_temperature_tolerance_K/20,
                            controls.energy_tolerance_W/(100*n*inside.m_dot*cp_bound))
    q_bound = inside.m_dot*upper + md*cap.W_in*3e6
    local_relative_duty = min(1e-6, controls.energy_tolerance_W/(100*n*max(q_bound,1.)))
    local_settings = replace(settings,
        temperature_tolerance_K=min(settings.temperature_tolerance_K, local_temperature),
        wall_temperature_tolerance_K=min(settings.wall_temperature_tolerance_K, local_temperature),
        relative_Q_tolerance=min(settings.relative_Q_tolerance, local_relative_duty),
        water_ratio_tolerance=min(settings.water_ratio_tolerance, controls.mass_tolerance_kg_s/(100*n*md)))
    local_options.update(temperature_tolerance_K=local_temperature,
                         relative_duty_tolerance=local_relative_duty, relative_alfa_tolerance=1e-7,
                         max_iter=max(60, local_options.get('max_iter', 30)))
    transports = None if local_factory is None else tuple(local_factory(
        local, settings=local_settings, context=context, **local_options) for local in local_hxs)
    if _initial_interfaces is None and n > 1:
        # A single existing dry solve is an initializer only. Starting all
        # interfaces at the cold inlet requires a warming front to traverse N
        # complete provider marches. A bounded dry duty profile avoids that
        # costly cold start without supplying any accepted wet conductance.
        from core.heat_transfer.thermal_iteration import _evaluate_local_wall_state
        from core.heat_transfer.ntu import effectiveness_ntu
        ip = inside.provider.at(inside.T_in, inside.p)
        op = outside.provider.at(outside.T_in, outside.p)
        local = _evaluate_local_wall_state(hx,
            m_dot_inside=inside.m_dot, m_dot_outside=outside.m_dot,
            inside_provider=inside.provider, outside_provider=outside.provider,
            inside_bulk_temperature=inside.T_in, outside_bulk_temperature=outside.T_in,
            p_inside=inside.p, p_outside=outside.p,
            inside_wall_temperature=None, outside_wall_temperature=None,
            euler_provider=options.get('euler_provider', 'zukauskas'),
            finned_heat_transfer_provider=options.get('finned_heat_transfer_provider', 'auto'))
        ci, co = inside.m_dot*ip.cp, outside.m_dot*op.cp
        from core.geometry._thermal_topology import resolve_thermal_topology
        eps = effectiveness_ntu(co, ci, local.resistance_network.UA,
            flow_arrangement=resolve_thermal_topology(hx.bundle), C_inside=ci, C_outside=co)
        dry_heat = eps*min(ci,co)*(outside.T_in-inside.T_in)
        initial_heat = max(0., min(dry_heat*scale/inside.m_dot, upper*.95))
        _initial_interfaces = tuple(initial_heat*(n-j-1)/n for j in range(n-1))
        context.check(section_initialization='bounded_existing_dry_duty_profile')

    provider_evaluations = 0
    def march(inlets):
        nonlocal provider_evaluations
        gas = outside
        results, outlets = [], []
        for j, (local, h) in enumerate(zip(local_hxs, inlets)):
            context.check(section_index=j)
            liquid = _input_at(inside, temperature(h))
            if not provider.is_applicable(local, liquid, gas, settings=local_settings, **local_options):
                raise WetCoilProviderUnsupportedError(f"Wet provider is not applicable in physical section {j}.")
            provider_evaluations += 1
            context.check(section_provider_evaluations=provider_evaluations)
            started = monotonic()
            if transports is None:
                result = provider.simulate(local, liquid, gas, settings=local_settings,
                    wet_solver_options=controls, context=context, **local_options)
            else:
                result = transports[j].solve(liquid, gas, thermal_area_scale=scale)
            context.check(last_section_provider_elapsed_s=monotonic()-started)
            from core.phase_change.local_transport import LocalTransportResult
            if not isinstance(result, (HXSimulationResult, LocalTransportResult)) or not result.converged:
                raise WetCoilConvergenceError(f"Wet provider failed in section {j}.")
            phase = result.outside_phase_change
            if phase is None or not phase.converged or phase.W_out is None:
                raise WetCoilConvergenceError(f"Section {j} did not return a resolved gas species state.")
            wi = detect_phase_change_capability(gas.provider).W_in
            wo = phase.W_out
            if not isfinite(wo) or wo < 0 or wo > wi or phase.m_dot_condensate < 0:
                raise WetCoilConvergenceError(f"Section {j} produced invalid vapour or negative condensation.")
            water_error = md*(wi-wo)-phase.m_dot_condensate
            for value, expected in ((phase.m_dot_dry_carrier, md),
                    (phase.m_dot_gas_in, gas.m_dot), (phase.m_dot_gas_out, md*(1+wo)),
                    (phase.m_dot_water_vapor_out, md*wo)):
                if value is None or not isfinite(value) or abs(value-expected) > controls.mass_tolerance_kg_s:
                    raise WetCoilConvergenceError(f"Section {j} returned inconsistent carrier/gas/species mass flow.")
            drainage = (result.wet_coil_diagnostics or {}).get('H_drain', phase.H_drain)
            qliquid = inside.m_dot*adapter.enthalpy_difference(liquid.T_in, result.T_out_inside)
            gas_heat = md*(evaluator.enthalpy(gas.T_in, wi)-evaluator.enthalpy(result.T_out_outside, wo))
            energy_error = gas_heat-qliquid-drainage
            if abs(water_error) > controls.mass_tolerance_kg_s or max(abs(energy_error), abs(qliquid-result.q)) > controls.energy_tolerance_W:
                raise WetCoilConvergenceError(
                    f"Section {j} violates independent balances: water={water_error:.9g} kg/s, "
                    f"energy={energy_error:.9g} W, liquid duty={qliquid-result.q:.9g} W.")
            results.append((result, liquid, gas, water_error, energy_error))
            outlets.append(adapter.enthalpy_difference(inside.T_in, result.T_out_inside))
            gas = _input_at(gas, result.T_out_outside,
                provider=wet_gas_provider_at_water_ratio(cap, wo), mass=md*(1+wo))
        return results, outlets

    solution = solve_section_network(n, 0., march=march, enthalpy_bounds=(0., upper),
        tolerance_J_kg=tolerance, context=context, initial=_initial_interfaces)
    records = []
    for j, (bundle, entry) in enumerate(zip(bundles, solution.sections)):
        r, liquid, gas, water_error, energy_error = entry
        pc, d = r.outside_phase_change, r.wet_coil_diagnostics or {}
        wi = detect_phase_change_capability(gas.provider).W_in
        drain = d.get('H_drain', pc.H_drain)
        fd = r.finned_tube_diagnostics
        pressure_reference = r.outside_tube_bank_hydraulic
        records.append(WetSectionDiagnostic(j, bundle.n_rows, bundle.n_tubes_total,
            bundle.total_outer_area, bundle.total_inner_area, bundle.total_outer_area*scale,
            bundle.frontal_flow_area, bundle.internal_flow_area_per_pass, bundle.n_passes_tube,
            wet_gas_state(cap, evaluator, gas.T_in, gas.p, md, wi),
            wet_gas_state(cap, evaluator, r.T_out_outside, gas.p, md, pc.W_out,
                          condensate=pc.m_dot_condensate, drainage=drain),
            sensible_state(liquid.provider, liquid.T_in, liquid.p, liquid.m_dot, bundle),
            sensible_state(liquid.provider, r.T_out_inside, liquid.p, liquid.m_dot, bundle),
            r.q, pc.Q_sensible, pc.Q_latent, pc.m_dot_condensate, drain,
            r.inside_alfa_mean, r.outside_alfa_mean,
            pc.alfa_dry if pc.alfa_dry is not None else getattr(r.thermal_state, 'outside_alpha_physical', None),
            None if fd is None else fd.fin_efficiency,
            d.get('surface', {}).get('wet_regime', 'WET' if pc.active else 'DRY'),
            water_error, energy_error, d, r.UA_process, r.ua_reporting_basis,
            (() if pressure_reference is None else
             (pressure_reference.inlet, pressure_reference.midpoint, pressure_reference.outlet)),
            wet_finned_surface=pc.wet_finned_surface))
    interfaces = tuple(
        adapter.enthalpy_difference(inside.T_in, entry[1].T_in) for entry in solution.sections[:-1])
    _check_balances(hx, inside, records, context)
    forward = SectionThermalSolution(inside, outside, tuple(records), solution, cap,
                                    evaluator, scale, surface_margin, interfaces)
    if not _assemble_result:
        return forward
    result = forward.report(hx, context, **options)
    if surface_margin:
        full = simulate_sections(hx, inside, outside, provider=provider, settings=settings,
                                 context=context, area_scale=area_scale, **options)
        result = replace(result, Q_full=full.q)
        result.wet_coil_diagnostics['full_area_provider_evaluations'] = full.wet_coil_diagnostics['convergence']['provider_evaluations']
    return result


def _check_balances(hx, inside, records, context):
    """Independent endpoint/drain check, including non-reporting inverse trials."""
    first, last = records[0], records[-1]
    adapter = InsideWallAdapter(hx.bundle, inside.provider, inside.m_dot, inside.p)
    cold_heat = inside.m_dot*adapter.enthalpy_difference(inside.T_in, first.liquid_outlet.temperature)
    drain = sum(r.drainage_enthalpy for r in records)
    water_error = (first.gas_inlet.water_vapor_mass_flow-last.gas_outlet.water_vapor_mass_flow
                   -sum(r.condensate for r in records))
    energy_error = first.gas_inlet.dry_carrier_mass_flow*(
        first.gas_inlet.specific_enthalpy-last.gas_outlet.specific_enthalpy)-cold_heat-drain
    if (max(abs(energy_error), abs(cold_heat-sum(r.heat for r in records))) > context.options.energy_tolerance_W
            or abs(water_error) > context.options.mass_tolerance_kg_s):
        raise WetCoilConvergenceError(f'Global section balances failed: energy={energy_error:.9g} W, '
                                      f'water={water_error:.9g} kg/s.')
    return cold_heat, drain, water_error, energy_error


def _assemble(hx, inside, outside, records, solution, cap, evaluator, *,
              scale, surface_margin, context, **options):
    from core.models.simulation import HXSimulationResult
    from core.heat_transfer.streams import SensibleHeatStream
    from core.heat_transfer.outside_dispatch import evaluate_outside_hydraulics
    from core.pressure_drop.flow_path import build_outside_pressure_drop_result
    from core.properties.adapters import to_internal_fluid_props, to_outside_fluid_props
    from core.common.warnings import make_warning, deduplicate_warnings

    first, last = records[0], records[-1]
    q = sum(r.heat for r in records)
    cold_out, gas_out = first.liquid_outlet, last.gas_outlet
    cold_heat, drain, water_error, energy_error = _check_balances(hx, inside, records, context)
    condensate = sum(r.condensate for r in records)
    md = first.gas_inlet.dry_carrier_mass_flow
    controls = context.options
    ti, to = (inside.T_in+cold_out.temperature)/2, (outside.T_in+gas_out.temperature)/2
    wm = (cap.W_in+gas_out.humidity_ratio)/2
    op = wet_gas_provider_at_water_ratio(cap, wm)
    iprops, oprops = inside.provider.at(ti, inside.p), op.at(to, outside.p)
    hydraulic_options = {k: v for k, v in options.items() if k in (
        'K_inlet', 'K_outlet', 'K_turn', 'euler_provider',
        'finned_heat_transfer_provider', 'finned_pressure_drop_provider')}
    # This snapshot supplies installed bank hydraulics only. The accepted
    # thermal states/duty always come from the coupled physical sections.
    snapshot = hx.solve(SensibleHeatStream(md*(1+wm)*oprops.cp, outside.T_in),
        SensibleHeatStream(inside.m_dot*iprops.cp, inside.T_in),
        m_dot_tube_side=inside.m_dot, tube_side_props=to_internal_fluid_props(iprops),
        tube_side_provider=inside.provider, tube_side_temperature_in=inside.T_in,
        tube_side_temperature_out=cold_out.temperature, tube_side_pressure=inside.p,
        m_dot_outside=md*(1+wm), outside_props=to_outside_fluid_props(oprops),
        outside_provider=op, outside_temperature_in=outside.T_in,
        outside_temperature_out=gas_out.temperature, outside_pressure=outside.p,
        **hydraulic_options)
    bank = evaluate_outside_hydraulics(bundle=hx.bundle,
        outside_provider_policy=hx.outside_provider_policy,
        strict_source_domain=hx.strict_source_domain,
        m_dot=md*(1+wm), inlet_props=outside.provider.at(outside.T_in, outside.p),
        midpoint_props=oprops, outlet_props=wet_gas_provider_at_water_ratio(cap, gas_out.humidity_ratio).at(gas_out.temperature, outside.p),
        temperature_in=outside.T_in, temperature_out=gas_out.temperature, pressure=outside.p,
        m_dot_inlet=outside.m_dot, m_dot_midpoint=md*(1+wm), m_dot_outlet=gas_out.mass_flow,
        **{k: v for k, v in hydraulic_options.items() if k in ('euler_provider', 'finned_pressure_drop_provider')})
    bank = replace(bank, midpoint_method='arithmetic_temperature_and_water_ratio')
    limitations = ('No unique whole-exchanger wet U, UA, EMTD or F is defined. '
                   'NaN scalar conductances are unavailable, not zero. '
                   'Physical local coefficients and areas remain in section_diagnostics.')
    warning = make_warning(code='WET_SECTION_EQUIVALENT_UNDEFINED', message=limitations,
                           source='wet_section_topology', severity='info')
    pressure_warning = make_warning(code='WET_SECTION_DRY_REFERENCE_PRESSURE',
        message='Whole installed bank dry-reference drag with resolved endpoint gas mass and native acceleration; no validated wet pressure-drop model.',
        source='wet_section_topology', severity='warning')
    warnings = deduplicate_warnings([w for entry in solution.sections for w in (entry[0].warnings or [])]
                                   + list(snapshot.warnings or [])+[warning, pressure_warning])
    nan = float('nan')
    topology = dict(thermal_topology_model='counter_crossflow_physical_wet_sections',
                    n_thermal_sections=len(records), inter_section_mixing='complete',
                    LMTD_countercurrent=None, F_equivalent=None)
    snapshot = replace(snapshot, **topology, UA=nan, Q=q, eps=nan,
        T_hot_out=gas_out.temperature, T_cold_out=cold_out.temperature,
        outside_side_hydraulic=replace(snapshot.outside_side_hydraulic,
            dp_total=bank.dp_total, Re=bank.midpoint.reynolds, v=bank.midpoint.face_velocity, tube_bank=bank),
        outside_side_pressure_drop=replace(snapshot.outside_side_pressure_drop,
            tube_bank=bank, flow_path=build_outside_pressure_drop_result(bank)),
        finned_tube_diagnostics=None, warnings=warnings)
    area = hx.bundle.total_outer_area
    weighted = lambda name: sum(getattr(r, name)*r.installed_outside_area for r in records)/area
    native = solution.sections[0][0]
    probes = tuple(p for entry in solution.sections for p in entry[0].wall_temperature_envelope.probes)
    if not probes:
        raise WetCoilConvergenceError("Section provider did not return its physical surface envelope.")
    area_mean = lambda name: sum(getattr(entry[0].wall_temperature_envelope, name)*r.installed_outside_area
                                for r, entry in zip(records, solution.sections))/area
    envelope = replace(native.wall_temperature_envelope,
        inside_min=min(p.inside_wall_temperature for p in probes),
        inside_max=max(p.inside_wall_temperature for p in probes),
        outside_min=min(p.outside_wall_temperature for p in probes),
        outside_max=max(p.outside_wall_temperature for p in probes), probes=probes,
        outside_skin_min=min(r[0].wall_temperature_envelope.outside_skin_min for r in solution.sections),
        outside_skin_max=max(r[0].wall_temperature_envelope.outside_skin_max for r in solution.sections),
        inside_mean=area_mean('inside_mean'), outside_mean=area_mean('outside_mean'),
        outside_skin_mean=area_mean('outside_skin_mean'),
        primary_surface_mean=area_mean('primary_surface_mean'),
        fin_base_mean=area_mean('fin_base_mean'), fin_tip_mean=area_mean('fin_tip_mean'),
        fin_base_min=min(e[0].wall_temperature_envelope.fin_base_min for e in solution.sections),
        fin_base_max=max(e[0].wall_temperature_envelope.fin_base_max for e in solution.sections),
        fin_tip_min=min(e[0].wall_temperature_envelope.fin_tip_min for e in solution.sections),
        fin_tip_max=max(e[0].wall_temperature_envelope.fin_tip_max for e in solution.sections),
        spatial_assumption='provider_native_envelopes_per_coupled_physical_section',
        mean_method='physical_section_outside_area_weighted',
        method='coupled_physical_section_envelopes')
    # Scalar film averages are explicitly area weighted; they do not supply a
    # fictitious whole-bank constitutive resistance or correction factor.
    from core.heat_transfer.thermal_iteration import ThermalIterationDiagnostics, IterativeThermalState
    averaged_diagnostics = ThermalIterationDiagnostics(None, None, None, None, None,
        weighted('inside_htc'), weighted('inside_htc'), nan, nan, nan)
    state = IterativeThermalState(U=nan, UA=nan, inside_bulk_temperature=ti, outside_bulk_temperature=to,
        alfa_i=weighted('inside_htc'), alfa_o=weighted('outside_effective_htc'),
        inside_wall_temperature=envelope.inside_mean, outside_wall_temperature=envelope.outside_mean,
        inside_bulk_props=iprops, outside_bulk_props=oprops,
        inside_wall_props=None, outside_wall_props=None,
        outside_alpha_physical=nan, outside_alpha_effective_gross=weighted('outside_effective_htc'),
        iterations=solution.iterations, converged=True,
        residual=max(map(abs, solution.interface_residuals_J_kg), default=0.)/iprops.cp,
        diagnostics=averaged_diagnostics,
        inside_provider_name=type(inside.provider).__name__,
        outside_provider_name=type(outside.provider).__name__,
        finned_tube_diagnostics=None, ua_reporting_basis='undefined_wet_section_equivalent',
        ua_is_equivalent=False)
    wet_area = sum((entry[0].outside_phase_change.wet_area or 0.) for entry in solution.sections)
    d = dict(section_diagnostics=tuple(records), convergence=dict(
        iterations=solution.iterations, provider_evaluations=solution.evaluations,
        interface_residuals_J_kg=solution.interface_residuals_J_kg, elapsed_s=solution.elapsed_s),
        H_drain=drain, independent_mass_residual=water_error, independent_energy_residual=energy_error,
        thermal_outside_area=area*scale, installed_outside_area=area,
        ua_reporting_limitation=limitations, wet_pressure_drop_supported=False,
        outside_dp_reference_only=True, pressure_drop_basis='whole_installed_bank_dry_reference',
        pressure_integration='one_whole_bank_evaluation; section_pressure_losses_not_summed',
        pressure_state_basis='constant_thermodynamic_pressure; diagnostic_drop_not_fed_back',
        regime='DRY' if not condensate else ('FULLY_WET' if all(r.regime == 'FULLY_WET' for r in records) else 'PARTIALLY_WET'),
        film_average_basis='installed_outside_area_weighted; local_values_authoritative')
    pc = replace(native.outside_phase_change, W_in=cap.W_in, W_out=gas_out.humidity_ratio,
        W_mid=wm, active=condensate > 0, possible=any(e[0].outside_phase_change.possible for e in solution.sections),
        direction=PhaseChangeDirection.CONDENSATION if condensate else PhaseChangeDirection.NONE,
        m_dot_dry_carrier=md, m_dot_water_vapor_in=md*cap.W_in,
        m_dot_water_vapor_out=gas_out.water_vapor_mass_flow,
        m_dot_gas_in=outside.m_dot, m_dot_gas_out=gas_out.mass_flow,
        m_dot_condensate=condensate, Q_total=q, Q_sensible=sum(r.sensible_heat for r in records),
        iterations=solution.iterations, warnings=tuple(warnings),
        near_onset=any(e[0].outside_phase_change.near_onset for e in solution.sections),
        onset_margin_K=min((e[0].outside_phase_change.onset_margin_K for e in solution.sections
                            if e[0].outside_phase_change.onset_margin_K is not None), default=None),
        onset_wall_temperature=None, onset_temperature_method='provider_native_per_section; see section diagnostics',
        Q_latent=sum(r.latent_heat for r in records),
        mass_balance_error=water_error, energy_balance_error=energy_error,
        wet_area=wet_area, outside_total_area=area*scale, wet_surface_fraction=wet_area/(area*scale),
        wet_finned_surface=None, wet_coil_diagnostics=d,
        wall_temperature_min=envelope.outside_skin_min, wall_temperature_max=envelope.outside_skin_max,
        wall_temperature_mean=envelope.outside_skin_mean,
        wall_temperature_wet_mean=None, W_sat_wet_surface=None,
        dew_point_out=solution.sections[-1][0].outside_phase_change.dew_point_out,
        alfa_dry=None, alfa_effective=weighted('outside_effective_htc'),
        residuals={'global_energy_W': energy_error, 'global_water_kg_s': water_error},
        wet_surface_fraction_method='sum_of_provider_native_section_wet_areas',
        assumptions=('physical_sections_countercurrent_complete_mixing', 'fully_drained_local_condensate',
                     'provider_native_local_crossflow_approximation', 'qualified_whole_bank_dry_reference_hydraulics'))
    from core.phase_change.integration import capability_only_result
    ipc = native.inside_phase_change or capability_only_result(
        'inside', inside.phase_change_mode, detect_phase_change_capability(inside.provider), q)
    return HXSimulationResult(**topology, converged=True, iterations=solution.iterations,
        residual_q_rel=abs(energy_error)/max(abs(q),1.),
        residual_T_inside_K=max(map(abs, solution.interface_residuals_J_kg), default=0.)/iprops.cp,
        residual_T_outside_K=0., T_mean_inside=ti, T_mean_outside=to,
        inside_props_mean=iprops, outside_props_mean=oprops,
        inside_velocity_mean=snapshot.tube_side_thermal.v, outside_velocity_mean=bank.midpoint.face_velocity,
        inside_Re_mean=snapshot.tube_side_thermal.Re, outside_Re_mean=bank.midpoint.reynolds,
        inside_Pr_mean=snapshot.tube_side_thermal.Pr, outside_Pr_mean=oprops.cp*oprops.mu/oprops.k,
        inside_alfa_mean=weighted('inside_htc'), outside_alfa_mean=weighted('outside_effective_htc'),
        U_mean=nan, UA=nan, EMTD=nan, q=q, T_out_inside=cold_out.temperature,
        T_out_outside=gas_out.temperature, surface_margin=surface_margin,
        overdesign_factor=1/scale-1, Q_full=q if scale == 1 else nan, Q_derated=q,
        final_result=snapshot, thermal_state=state, wall_temperature_envelope=envelope,
        warnings=warnings, inside_phase_change=replace(ipc, Q_total=q, Q_sensible=q),
        outside_phase_change=pc, ua_reporting_basis='undefined_wet_section_equivalent',
        wet_coil_diagnostics=d, section_diagnostics=tuple(records),
        resolved_outside_outlet_state=gas_out, inside_input=inside, outside_input=outside)


@section_property_scope
def rate_sections(hx, inside, outside, *, provider, settings, context,
                  Q=None, effectiveness=None, include_simulation=False,
                  over_specified_tolerance=1e-3, **options):
    """Invert physical section transport on a fixed installed flow geometry."""
    from core.models.rating import HXRatingResult
    from core.models.heat_balance import ClosedBalance, ClosedBalanceSide
    from core.phase_change.wet_coil_integration import WetRatingIncompatibilityError, _validate_rating_inputs
    from core.phase_change.wet_coil_provider import WetCoilProviderUnsupportedError
    _validate_rating_inputs(inside, outside)
    if effectiveness is not None:
        raise WetCoilProviderUnsupportedError("Section wet Rating does not define a whole-exchanger effectiveness.")
    if Q is not None and (not isfinite(Q) or Q <= 0):
        raise WetRatingIncompatibilityError("Prescribed section Rating duty must be positive and finite.")
    if not inside.T_in < outside.T_out < outside.T_in:
        raise WetRatingIncompatibilityError("Section Rating outlet target must lie between inlet temperatures.")
    from math import exp, log
    import numpy as np
    b = _input_at(outside, outside.T_in)
    cache = {}
    def trial(scale, mass):
        context.check(rating_area_scale=scale, rating_coolant_mass_flow=mass)
        key = (float(scale), float(mass))
        if key not in cache:
            initial = None
            if cache:
                nearest = min(cache, key=lambda k: abs(log(k[0]/scale))+abs(log(k[1]/mass)))
                initial = tuple(h*min(1., scale/nearest[0]) for h in cache[nearest].interfaces)
            a = _input_at(inside, inside.T_in, mass=mass)
            cache[key] = simulate_sections(hx, a, b, provider=provider, settings=settings,
                context=context, area_scale=scale, _initial_interfaces=initial,
                _assemble_result=False, **options)
        return cache[key]
    root_tolerance = min(1e-5, context.options.outlet_temperature_tolerance_K/1000)
    def residual(scale, mass):
        value = trial(scale, mass).T_out_outside-outside.T_out
        # Stop the scalar inverse on a strict physical outlet residual, before
        # roundoff in converged local solves causes repeated area trials.
        return 0. if abs(value) <= root_tolerance else value
    if inside.m_dot is not None:
        mass = inside.m_dot
        value = residual(1., mass)
        if value == 0:
            scale = 1.
        else:
            previous = (1., value)
            direction = 2. if value > 0 else .5
            for step in range(24):
                candidate = previous[0]*direction
                if candidate > 1 and not hasattr(provider, 'create_section_transport'):
                    raise WetCoilProviderUnsupportedError(
                        'Required area exceeds installed area; selected provider has no independent local thermal-area contract.')
                try:
                    current = residual(candidate, mass)
                except (ValueError, WetCoilConvergenceError) as exc:
                    from core.heat_transfer.wet_coil_solver import WetCoilTimeoutError
                    if isinstance(exc, (WetCoilTimeoutError, WetCoilProviderUnsupportedError)):
                        raise
                    invalid = candidate
                    for _ in range(18):
                        candidate = (previous[0]*invalid)**.5
                        try:
                            current = residual(candidate, mass)
                        except (ValueError, WetCoilConvergenceError) as inner:
                            if isinstance(inner, (WetCoilTimeoutError, WetCoilProviderUnsupportedError)):
                                raise
                            invalid = candidate
                            continue
                        if current*previous[1] <= 0:
                            break
                        previous = (candidate, current)
                    else:
                        raise WetRatingIncompatibilityError(
                            'Required target lies beyond the admissible section transport domain.') from exc
                if current*previous[1] <= 0:
                    lower, upper = sorted((candidate, previous[0]))
                    scale = brentq(lambda s: residual(s, mass), lower, upper, xtol=2e-8, rtol=2e-8)
                    break
                previous = (candidate, current)
            else:
                raise WetRatingIncompatibilityError('Cannot bracket a physically attainable section Rating target.')
    else:
        # Condensation/drainage enters the seed as well as EVERY accepted
        # forward trial. The seed is a cold-surface bound, never a closed duty.
        from core.heat_transfer.wet_coil_adapters import WetGasThermodynamics
        cap = detect_phase_change_capability(outside.provider)
        thermo = WetGasThermodynamics(outside.p, cap, _reuse_inverse_state=True)
        wc = min(cap.W_in, thermo.saturation_humidity(inside.T_in))
        md = outside.m_dot/(1+cap.W_in)
        q_bound = md*(thermo.enthalpy(outside.T_in, cap.W_in)
            -thermo.enthalpy(outside.T_out, wc)
            -(cap.W_in-wc)*thermo.condensate_enthalpy(inside.T_in))
        caloric = InsideWallAdapter(hx.bundle, inside.provider, 1., inside.p)
        mass0 = q_bound/caloric.enthalpy_difference(inside.T_in, inside.T_out)
        if not isfinite(mass0) or mass0 <= 0:
            raise WetRatingIncompatibilityError('Rating has no positive coolant-flow energy bound.')
        def residuals(z):
            context.check(rating_joint_trial=tuple(z))
            r = trial(exp(z[0]), exp(z[1]))
            return np.array([r.T_out_outside-outside.T_out, r.T_out_inside-inside.T_out])
        origin = np.array([0., log(mass0)])
        upper_area = 10. if hasattr(provider, 'create_section_transport') else 0.
        from core.phase_change.section_rating import solve_target_pair
        solved = solve_target_pair(residuals, origin,
            bounds=([-10., origin[1]-10.], [upper_area, origin[1]+10.]),
            tolerance=root_tolerance, context=context)
        scale, mass = map(exp, solved)
    forward = trial(scale, mass)
    if abs(forward.T_out_outside-outside.T_out) > context.options.outlet_temperature_tolerance_K:
        raise WetCoilConvergenceError("Section Rating outlet target did not converge.")
    if inside.T_out is not None and abs(forward.T_out_inside-inside.T_out) > context.options.outlet_temperature_tolerance_K:
        raise WetRatingIncompatibilityError("Prescribed section Rating inside outlet conflicts with the coupled wet solution.")
    if Q is not None and abs(Q-forward.q) > max(context.options.energy_tolerance_W, abs(Q)*1e-7):
        raise WetRatingIncompatibilityError("Prescribed section Rating duty conflicts with the coupled wet solution.")
    result = forward.report(hx, context, **options)
    ci = result.q/(result.T_out_inside-inside.T_in)
    co = result.q/(outside.T_in-result.T_out_outside)
    balance = ClosedBalance(
        ClosedBalanceSide(inside.provider, inside.p, mass, inside.T_in,
                          result.T_out_inside, ci/mass, ci),
        ClosedBalanceSide(outside.provider, outside.p, outside.m_dot, outside.T_in,
                          result.T_out_outside, co/outside.m_dot, co),
        False, result.q, float('nan'), float('nan'))
    d = dict(result.wet_coil_diagnostics, required_area_scale=scale,
        rating_forward_evaluations=len(cache),
        rating_provider_evaluations=sum(v.network.evaluations for v in cache.values()),
        rating_coolant_mass_flow=mass,
        rating_joint_iterations=context.diagnostics.get('rating_joint_iterations', 0),
        rating_rejected_trials=context.diagnostics.get('rating_rejected_trials', 0),
        physical_surface_overdesign=1/scale-1,
        margin_basis='installed_area / required_area - 1; UA margin undefined')
    # Installed Simulation is a fresh physical solve at scale=1, with the
    # resolved flow. Required-area trials never change hydraulic geometry.
    full = None
    if include_simulation:
        full = simulate_sections(hx, _input_at(inside, inside.T_in, mass=mass), b,
            provider=provider, settings=settings, context=context, **options)
    return HXRatingResult(overdesign_factor=1/scale-1, ua_margin=float('nan'),
        A_o=hx.bundle.total_outer_area, A_required=hx.bundle.total_outer_area*scale,
        UA_required=float('nan'), UA_actual=float('nan'), U_mean=float('nan'), EMTD=float('nan'),
        alfa_i=result.inside_alfa_mean, alfa_o=result.outside_alfa_mean,
        Q_required=result.q, Q_achievable=full.q if include_simulation else None,
        closed_balance=balance, final_result=result.final_result,
        simulation=full if include_simulation else None, thermal_state=result.thermal_state,
        wall_temperature_envelope=result.wall_temperature_envelope, warnings=result.warnings,
        inside_phase_change=result.inside_phase_change,
        outside_phase_change=replace(result.outside_phase_change, wet_coil_diagnostics=d),
        ua_reporting_basis=result.ua_reporting_basis, wet_coil_diagnostics=d,
        thermal_topology_model=result.thermal_topology_model, n_thermal_sections=result.n_thermal_sections,
        inter_section_mixing='complete', section_diagnostics=result.section_diagnostics,
        resolved_outside_outlet_state=result.resolved_outside_outlet_state)
