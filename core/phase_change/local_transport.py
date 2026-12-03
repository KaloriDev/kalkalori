# SPDX-License-Identifier: GPL-3.0-only
"""Optional thermal-only section boundary, independent of public HX results.

A provider may expose ``create_section_transport``. The returned operation-local
object solves on installed flow geometry with an independent positive thermal
area multiplier. Existing providers may continue returning public Simulation
results through their original interface.
"""
from dataclasses import dataclass, replace
from typing import Protocol

from core.heat_transfer.thermal_iteration import (
    solve_iterative_thermal_state, estimate_wall_temperature_envelope,
)
from core.heat_transfer.ntu import effectiveness_ntu, heat_duty_from_effectiveness
from core.heat_transfer.streams import SensibleHeatStream


class SectionTransport(Protocol):
    def solve(self, inside, outside, *, thermal_area_scale: float) -> 'LocalTransportResult':
        """Resolve heat, species and surface states without installed hydraulics."""
        ...


@dataclass(frozen=True)
class LocalTransportResult:
    converged: bool
    q: float
    T_out_inside: float
    T_out_outside: float
    inside_alfa_mean: float
    outside_alfa_mean: float
    UA_process: float
    thermal_state: object
    wall_temperature_envelope: object
    surface_margin: float
    inside_phase_change: object = None
    outside_phase_change: object = None
    wet_coil_diagnostics: dict | None = None
    warnings: tuple = ()
    outside_tube_bank_hydraulic: object = None
    ua_reporting_basis: str = 'native_local_thermal_conductance'

    @property
    def finned_tube_diagnostics(self):
        return self.thermal_state.finned_tube_diagnostics


class BulkMeanSectionTransport:
    """Reuse native Bulk-Mean closures without pressure or HX result assembly."""
    def __init__(self, hx, *, settings, context, **options):
        self.hx, self.settings, self.context = hx, settings, context
        self.options = options
        self.evaluator = None

    def solve(self, inside, outside, *, thermal_area_scale):
        from core.phase_change.bulk_mean_caloric import bulk_mean_caloric_rates
        from core.phase_change.legacy_wet_coil_integration import _apply_legacy_outside
        from core.phase_change.capability import guard_pure_water_single_phase_provider
        hx, opt = self.hx, self.options
        from core.phase_change.counter_crossflow import _input_at
        guarded = _input_at(inside, inside.T_in, provider=guard_pure_water_single_phase_provider(
            inside.provider, T_in=inside.T_in, p=inside.p))
        from core.phase_change.capability import detect_phase_change_capability
        capability = detect_phase_change_capability(outside.provider)
        if self.evaluator is None or self.evaluator.capability != capability:
            from core.phase_change.wet_gas_enthalpy import WetGasEnthalpyEvaluator
            self.evaluator = WetGasEnthalpyEvaluator(outside.p,
                capability, reuse_dry_backend_state=True)
        rates = bulk_mean_caloric_rates(hx, guarded, outside, _evaluator=self.evaluator)
        thermal_options = dict(flow_arrangement='crossflow',
            euler_provider=opt.get('euler_provider', 'zukauskas'),
            finned_heat_transfer_provider=opt.get('finned_heat_transfer_provider', 'auto'),
            max_iterations=opt.get('max_iter', 60),
            wall_temperature_tolerance_K=opt.get('temperature_tolerance_K', 1e-5),
            relative_alfa_tolerance=opt.get('relative_alfa_tolerance', 1e-7),
            relaxation_factor=opt.get('relaxation_factor', .5))
        self.context.check()
        state = solve_iterative_thermal_state(hx, m_dot_inside=inside.m_dot,
            m_dot_outside=outside.m_dot, inside_provider=guarded.provider,
            outside_provider=outside.provider, T_in_inside=inside.T_in,
            T_in_outside=outside.T_in, p_inside=inside.p, p_outside=outside.p,
            _capacity_rates=rates, _duty_area_scale=thermal_area_scale, **thermal_options)
        ci, co = rates(2*state.inside_bulk_temperature-inside.T_in,
            2*state.outside_bulk_temperature-outside.T_in,
            inside.m_dot*state.inside_bulk_props.cp, outside.m_dot*state.outside_bulk_props.cp)
        eps = effectiveness_ntu(C_hot=co, C_cold=ci, UA=state.UA*thermal_area_scale,
            flow_arrangement='crossflow', C_inside=ci, C_outside=co)
        q, to, ti = heat_duty_from_effectiveness(eps,
            SensibleHeatStream(co, outside.T_in), SensibleHeatStream(ci, inside.T_in))
        # These native endpoint probes enter the physical onset decision.
        # They cannot be deferred as reporting-only work.
        probe_options = dict(thermal_options)
        envelope = estimate_wall_temperature_envelope(hx,
            m_dot_inside=inside.m_dot, m_dot_outside=outside.m_dot,
            inside_provider=guarded.provider, outside_provider=outside.provider,
            inside_inlet_temperature=inside.T_in, inside_outlet_temperature=ti,
            outside_inlet_temperature=outside.T_in, outside_outlet_temperature=to,
            p_inside=inside.p, p_outside=outside.p, **probe_options)
        dry = LocalTransportResult(state.converged, q, ti, to, state.alfa_i,
            state.alfa_o, state.UA*thermal_area_scale, state, envelope,
            1/thermal_area_scale-1, warnings=tuple(state.warnings)+tuple(envelope.warnings))
        result = _apply_legacy_outside(hx, inside, outside, dry, iterate=True,
            settings=self.settings, check=self.context.check,
            euler_provider=thermal_options['euler_provider'],
            finned_heat_transfer_provider=thermal_options['finned_heat_transfer_provider'],
            flow_arrangement='crossflow', _local_transport=True, _enthalpy_evaluator=self.evaluator)
        return result


def local_wet_result(hx, dry, solution, inside_phase, outside_phase, warnings, inside, outside):
    """Adapt a native accepted closure, without any hydraulic calculation."""
    from core.phase_change.bulk_mean_surface_reporting import outside_surface_envelope
    from core.phase_change.condensation_solver_helpers import condensate_enthalpy_flow
    wet = solution.wet_finned_surface
    drainage = (wet.condensate_enthalpy_rate if wet is not None else condensate_enthalpy_flow(
        m_dot_condensate=solution.m_dot_condensate, condensation_mass_tolerance=0.,
        wet_surface_fraction=solution.wet_surface_fraction, wet_area=solution.wet_area,
        wall_temperature_wet_mean=solution.wall_temperature_wet_mean))
    envelope = outside_surface_envelope(hx, solution,
        inside_mean=(solution.T_out_inside+inside.T_in)/2,
        outside_mean=(solution.T_out_outside+outside.T_in)/2,
        surface_margin=dry.surface_margin)
    return replace(dry, converged=solution.converged, q=solution.Q_total,
        T_out_inside=solution.T_out_inside, T_out_outside=solution.T_out_outside,
        inside_alfa_mean=solution.alfa_i, outside_alfa_mean=solution.alfa_o_effective,
        UA_process=solution.UA_effective/(1+dry.surface_margin), thermal_state=solution,
        wall_temperature_envelope=envelope,
        inside_phase_change=replace(inside_phase, Q_total=solution.Q_total, Q_sensible=solution.Q_total),
        outside_phase_change=outside_phase, warnings=tuple(dry.warnings)+tuple(warnings),
        wet_coil_diagnostics=dict(H_drain=drainage, native_method=outside_phase.method,
            native_residuals=solution.residuals, wet_finned_surface=wet, surface=dict(
                wet_regime='FULLY_WET' if solution.wet_surface_fraction == 1 else 'PARTIALLY_WET',
                wet_surface_fraction=solution.wet_surface_fraction,
                surface_temperature_min=envelope.outside_skin_min,
                surface_temperature_max=envelope.outside_skin_max,
                surface_temperature_mean=envelope.outside_skin_mean,
                wall_temperature_wet_mean=solution.wall_temperature_wet_mean,
                fin_base_temperature=None if wet is None else wet.fin_base_temperature,
                fin_tip_temperature=None if wet is None else wet.fin_tip_temperature,
                wet_dry_boundary_radius=None if wet is None else wet.wet_dry_boundary_radius)))
