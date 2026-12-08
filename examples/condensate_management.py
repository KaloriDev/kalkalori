# SPDX-License-Identifier: GPL-3.0-only
"""Synthetic, standalone 0D assessment; no thermal state is changed."""
from core.condensate import (
    CondensateOperatingState, CondensateGeometry, CondensateManagementOptions,
    EdgeAssumptions, LiquidProperties, PressureReference, TransportAssumptions,
    WetHydraulicOptions, assess_condensate,
)


def main():
    state = CondensateOperatingState(
        gas_density=1.15, gas_viscosity=1.9e-5, reference_velocity=4.,
        velocity_basis='specified synthetic passage reference',
        generated_mass_flow=.002, generation_area=12., installed_area=18.,
        liquid=LiquidProperties(987., .0008, .066),
        pressure=PressureReference(80., -3.5, 76.5),
    )
    geometry = CondensateGeometry(
        family='synthetic_plain_fin', clear_gap=.004, patch_width=.015,
        collection_length=.012, edge_thickness=.0003, candidate_edge_count=120.,
        surface_normal=(0., 1., 0.), gas_direction=(1., 0., 0.),
        supports_uniform_gap=True,
        assumptions=('specified vertical local face; connected clear-ligament drainage path',),
    )
    options = CondensateManagementOptions(
        edge=EdgeAssumptions(feed_fraction=.5),
        transport=TransportAssumptions(fall_height=1.),
        wet_hydraulics=WetHydraulicOptions('fixed_resistance_area', uniform_two_sided_film=True),
    )
    result = assess_condensate(state, geometry, options, allow_engineering_estimates=True)
    representative = result.representative
    print('Availability:', result.availability.status)
    print('Tangent-motion onset [m/s]:', representative.surface_motion.values.get('critical_reference_velocity'))
    print('Conditional edge-release onset [m/s]:', representative.edge_release.values.get('critical_reference_velocity'))
    print('Film outlet thickness [m]:', representative.drainage.values.get('thickness'))
    print('Released-drop terminal slip [m/s]:', representative.transport.values.get('terminal_velocity'))
    print('Native reference pressure [Pa]:', state.pressure.native_total)
    print('Qualified pressure scenario [Pa]:', representative.wet_hydraulics.values.get('corrected_pressure'))


if __name__ == '__main__':
    main()
