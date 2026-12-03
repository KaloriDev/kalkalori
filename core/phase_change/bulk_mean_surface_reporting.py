# SPDX-License-Identifier: GPL-3.0-only
"""Expose the accepted bulk-mean wet states without rerunning a dry model."""
import math

from core.heat_transfer.thermal_iteration import WallTemperatureEnvelope, WallTemperatureProbe


def inside_surface_envelope(hx, solution, *, inside_mean, outside_mean):
    """Native inside-gas interface and tube metal; no independent dry re-solve."""
    rfi = hx.resistance_fouling_inside
    rfo = hx.resistance_fouling_outside
    ro = 1 / (solution.alfa_o * hx.bundle.total_outer_area)
    downstream = rfi + hx.tube_wall_resistance() + ro
    probes = []
    def append(ti, to, ts, q):
        wi, wo = ts - q * rfi, to + q * ro
        exposed = wo - q * rfo
        probes.append(WallTemperatureProbe(
            ti, to, wi, wo, solution.alfa_i_effective, solution.alfa_o,
            solution.converged, solution.iterations, heat_rate_probe=q,
            outside_skin_temperature_min=exposed, outside_skin_temperature_max=exposed,
            outside_surface_temperature_mean=exposed, inside_surface_temperature=ts))
    for ti, to, ts in getattr(solution, "surface_temperature_samples", ()):
        append(ti, to, ts, (ts - to) / downstream)
    append(inside_mean, outside_mean, solution.T_wall_inside, solution.Q_total)
    mean = probes[-1]
    return WallTemperatureEnvelope(
        min(p.inside_wall_temperature for p in probes), max(p.inside_wall_temperature for p in probes),
        min(p.outside_wall_temperature for p in probes), max(p.outside_wall_temperature for p in probes),
        tuple(probes), method="inside_bulk_mean_native_interface_envelope",
        inside_mean=mean.inside_wall_temperature, outside_mean=mean.outside_wall_temperature,
        outside_skin_min=min(p.outside_skin_temperature_min for p in probes),
        outside_skin_max=max(p.outside_skin_temperature_max for p in probes),
        outside_skin_mean=mean.outside_surface_temperature_mean,
        primary_surface_mean=mean.outside_surface_temperature_mean,
        inside_surface_min=min(p.inside_surface_temperature for p in probes),
        inside_surface_max=max(p.inside_surface_temperature for p in probes),
        inside_surface_mean=mean.inside_surface_temperature,
        temperature_definition="inside_gas_facing_interface_separate_from_tube_metal",
        spatial_assumption="native_0d_interface_iterate_with_resistance_sensitivities",
        applicability="inside_carrier_gas_condensation_native_states",
        mean_method="global_interface_balance")


def outside_surface_envelope(hx, solution, *, inside_mean, outside_mean, surface_margin):
    """Provider-specific metal, interface and radial diagnostics, all in K.

    Bare wet-area inputs remain representative 0D states. Crossflow additionally
    exposes the corner extrema of its frozen uniform-source transport field;
    the representative two-point proxy need not contain the area mean.
    Finned bounds are native radial metal states at the 0D mean operating point;
    an equilibrium cold-zone offset is never presented as actual metal.
    """
    if solution.transport_other_temperature is not None:
        inside_mean = solution.transport_other_temperature
    if solution.transport_gas_temperature is not None:
        outside_mean = solution.transport_gas_temperature
    scale = 1 + surface_margin
    ri = (1 / (solution.alfa_i * hx.bundle.total_inner_area)
          + hx.resistance_fouling_inside) * scale
    rfo = hx.resistance_fouling_outside * scale
    rw = hx.tube_wall_resistance() * scale
    wet = solution.wet_finned_surface
    probes = []
    if wet is None:
        downstream = ri + rw + rfo
        samples = (getattr(solution, 'transport_surface_temperature_samples', ())
                   or solution.surface_temperature_samples)
        for ti, to, ts in samples:
            q = (ts - ti) / downstream
            probes.append(WallTemperatureProbe(
                ti, to, ti + q * ri, ts - q * rfo,
                solution.alfa_i, solution.alfa_o_effective, solution.converged,
                solution.iterations, heat_rate_probe=-q,
                outside_primary_surface_temperature=ts,
                outside_skin_temperature_min=ts, outside_skin_temperature_max=ts,
                outside_surface_temperature_mean=ts,
            ))
        ts = solution.T_wall_outside
        metal = ts - solution.Q_total * rfo
        primary, fb, ft, skin_min, skin_max, surface_mean = ts, None, None, ts, ts, ts
        assumption = ("outside_mixed_crossflow_uniform_source_field_corners"
            if getattr(solution, 'transport_surface_temperature_samples', ())
            else "topology_paired_0d_interface_balance_uniform_latent_source")
    else:
        ts, metal = wet.primary_surface_temperature, wet.core_wall_temperature
        primary, fb, ft = ts, wet.fin_base_temperature, wet.fin_tip_temperature
        skin_min, skin_max = min(primary, fb, ft), max(primary, fb, ft)
        surface_mean = wet.outside_surface_temperature_area_mean
        assumption = "native_radial_fin_solution_at_0d_mean_bulk_state"
    probes.append(WallTemperatureProbe(
        inside_mean, outside_mean, solution.T_wall_inside, metal,
        solution.alfa_i, solution.alfa_o_effective, solution.converged,
        solution.iterations, heat_rate_probe=-solution.Q_total,
        outside_primary_surface_temperature=primary,
        fin_base_temperature=fb, fin_tip_temperature=ft,
        outside_skin_temperature_min=skin_min, outside_skin_temperature_max=skin_max,
        outside_surface_temperature_mean=surface_mean,
    ))
    return WallTemperatureEnvelope(
        min(p.inside_wall_temperature for p in probes),
        max(p.inside_wall_temperature for p in probes),
        min(p.outside_wall_temperature for p in probes),
        max(p.outside_wall_temperature for p in probes), tuple(probes),
        method="bulk_mean_analogy_native_surface_envelope",
        inside_mean=solution.T_wall_inside, outside_mean=metal,
        outside_skin_min=min(p.outside_skin_temperature_min for p in probes),
        outside_skin_max=max(p.outside_skin_temperature_max for p in probes),
        outside_skin_mean=surface_mean, primary_surface_mean=primary,
        fin_base_min=fb if fb is not None else math.nan,
        fin_base_max=fb if fb is not None else math.nan,
        fin_tip_min=ft if ft is not None else math.nan,
        fin_tip_max=ft if ft is not None else math.nan,
        fin_base_mean=fb if fb is not None else math.nan,
        fin_tip_mean=ft if ft is not None else math.nan,
        fin_surface_min=min(fb, ft) if fb is not None else math.nan,
        fin_surface_max=max(fb, ft) if fb is not None else math.nan,
        temperature_definition=("gas_facing_interface_separate_from_metal_wall" if wet is None
                                else "native_radial_exposed_metal; equilibrium_offset_separate"),
        spatial_assumption=assumption,
        applicability="bulk_mean_provider_native_0d_states",
        mean_method="global_interface_balance" if wet is None else "native_radial_area_integral",
    )
