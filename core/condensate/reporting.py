# SPDX-License-Identifier: GPL-3.0-only
"""Pure result fields for downstream standard reports; no I/O or serialization."""


def condensate_reporting_fields(result):
    assessment = getattr(result, 'condensate_management', None)
    if assessment is None:
        return {}
    fields = dict(condensate_assessment_status=assessment.status,
        condensate_model=assessment.model_id,
        condensate_availability=assessment.availability.status,
        condensate_generated_kg_s=assessment.availability.values.get('generated_mass_flow'),
        condensate_external_liquid_kg_s=assessment.availability.values.get('external_liquid_mass_flow'),
        condensate_initial_inventory_kg=assessment.availability.values.get('preexisting_inventory'),
        condensate_controlling_conditions='; '.join(assessment.controlling_conditions),
        condensate_limitations='; '.join(assessment.limitations),
        condensate_scenario_spread_basis='specified alternatives; not confidence/safety bounds')
    state = assessment.state
    if state is not None:
        fields.update(condensate_reference_velocity_m_s=state.reference_velocity,
                      condensate_velocity_basis=state.velocity_basis,
                      condensate_gas_density_kg_m3=state.gas_density,
                      condensate_gas_viscosity_Pa_s=state.gas_viscosity,
                      condensate_solution_scope=state.solution_scope,
                      condensate_generation_area_m2=state.generation_area,
                      condensate_installed_area_m2=state.installed_area,
                      condensate_liquid_properties=None if state.liquid is None else state.liquid.provenance)
        if state.liquid is not None:
            fields.update(condensate_liquid_density_kg_m3=state.liquid.density,
                          condensate_liquid_viscosity_Pa_s=state.liquid.viscosity,
                          condensate_surface_tension_N_m=state.liquid.surface_tension)
    representative = assessment.representative
    if representative is None:
        return fields
    sources = {
        'film_thickness_m': ('drainage', 'thickness'),
        'film_inventory_kg': ('drainage', 'inventory'),
        'film_residence_s': ('drainage', 'mean_residence_time'),
        'film_surface_reversal': ('drainage', 'surface_reversal'),
        'film_net_draining': ('drainage', 'net_draining'),
        'film_signed_shear_Pa': ('drainage', 'signed_shear_pa'),
        'film_excess_pressure_gradient_Pa_m': ('drainage', 'excess_pressure_gradient'),
        'surface_motion_velocity_m_s': ('surface_motion', 'critical_reference_velocity'),
        'surface_motion_U_over_Ucrit': ('surface_motion', 'velocity_ratio'),
        'drop_volume_diameter_m': ('size', 'equivalent_volume_diameter'),
        'drop_footprint_diameter_m': ('size', 'footprint_diameter'),
        'drop_Bo': ('surface_motion', 'Bo'), 'drop_We_local': ('surface_motion', 'We_local'),
        'edge_release_velocity_m_s': ('edge_release', 'critical_reference_velocity'),
        'edge_release_U_over_Ucrit': ('edge_release', 'velocity_ratio'),
        'edge_feed_kg_s': ('edge_release', 'edge_feed_mass_flow'),
        'edge_fill_time_s': ('edge_release', 'fill_time'),
        'released_terminal_slip_m_s': ('transport', 'terminal_velocity'),
        'released_net_downward_m_s': ('transport', 'net_downward_velocity'),
        'released_horizontal_distance_m': ('transport', 'horizontal_distance'),
        'released_transport_status': ('transport', 'transport_status'),
        'projected_blockage': ('wet_hydraulics', 'projected_blockage'),
        'dry_reference_dp_Pa': ('wet_hydraulics', 'native_pressure_total'),
        'dry_irreversible_dp_Pa': ('wet_hydraulics', 'dry_irreversible'),
        'original_acceleration_dp_Pa': ('wet_hydraulics', 'original_acceleration'),
        'additional_wet_dp_Pa': ('wet_hydraulics', 'additional_irreversible'),
        'qualified_corrected_dp_Pa': ('wet_hydraulics', 'corrected_pressure')}
    for label, (mechanism, key) in sources.items():
        fields['condensate_'+label] = getattr(representative, mechanism).values.get(key)
    for name in ('surface_motion', 'drainage', 'edge_release', 'transport', 'wet_hydraulics'):
        estimate = getattr(representative, name)
        fields['condensate_'+name+'_status'] = estimate.status
        fields['condensate_'+name+'_limitations'] = '; '.join(estimate.limitations)
    assumptions = list(representative.assumptions)
    for name in ('size', 'surface_motion', 'drainage', 'edge_release', 'transport',
                 'capillary_retention', 'wet_hydraulics'):
        assumptions.extend(getattr(representative, name).assumptions)
    fields['condensate_assumptions'] = '; '.join(dict.fromkeys(assumptions))
    for name, bounds in assessment.spread.items():
        key = 'condensate_scenario_'+name.replace('.', '_')
        fields[key+'_minimum'], fields[key+'_maximum'] = bounds
    return fields
