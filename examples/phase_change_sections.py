"""Independent synthetic section example; numerical verification only.

Run from the repository root with: python -m examples.phase_change_sections
Requires the optional CoolProp property backend. The default source-profile
provider is intentionally not opted into this crossflow section contract.
"""
from core import BulkMeanAnalogyWetCoilProvider, WetCoilSolverOptions
from core.geometry import BareTube, TubeBundle
from core.models.bare_tube import BareTubeHeatExchanger
from core.models.simulation import HXSideInput
from core.phase_change.types import PhaseChangeMode
from core.properties.gas_mixture import (
    GasMixturePropertyProvider, gas_mixture_from_dry_composition_and_water_ratio,
)
from core.properties.water import IAPWS97WaterSteamProvider


def main():
    tube = BareTube(D_i=.012, D_o=.016, length_effective=.4,
                    length_total=.4, wall_k=25.)
    bundle = TubeBundle(tube=tube, n_rows=8, n_tubes_per_row=8.,
        pitch_transverse=.04, pitch_longitudinal=.035, layout='staggered',
        n_passes_tube=4, n_passes_transverse=2, flow_arrangement='auto')
    gas = GasMixturePropertyProvider(gas_mixture_from_dry_composition_and_water_ratio(
        {'N2': .79, 'O2': .21}, water_ratio=.018, dry_basis='mole'))
    result = BareTubeHeatExchanger(bundle).simulate(
        HXSideInput(IAPWS97WaterSteamProvider(), .10, 282., 2e5,
                    phase_change_mode=PhaseChangeMode.DISABLED),
        HXSideInput(gas, .12*1.018, 310., 101325.),
        wet_coil_provider=BulkMeanAnalogyWetCoilProvider(),
        wet_solver_options=WetCoilSolverOptions(timeout_s=300.))
    print('Duty [W]:', result.q)
    print('Condensate [kg/s]:', result.outside_condensate_mass_flow)
    for section in result.section_diagnostics:
        print(section.index, section.physical_rows, section.regime,
              section.heat, section.gas_outlet.humidity_ratio)
    print(result.wet_coil_diagnostics['ua_reporting_limitation'])


if __name__ == '__main__':
    main()
