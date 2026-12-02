# SPDX-License-Identifier: GPL-3.0-only
"""Boundary states with explicit caloric bases and locally drained liquid."""
from dataclasses import dataclass
from math import isfinite, isclose


@dataclass(frozen=True)
class SectionState:
    temperature: float
    pressure: float
    specific_enthalpy: float
    mass_flow: float
    enthalpy_basis: str
    phase: str
    quality: float | None = None
    dry_carrier_mass_flow: float | None = None
    water_vapor_mass_flow: float | None = None
    humidity_ratio: float | None = None
    # Mole fractions, immutable so an accepted interface cannot be mutated.
    composition: tuple[tuple[str, float], ...] = ()
    condensate_mass_flow: float = 0.0
    condensate_enthalpy_flow: float = 0.0

    def __post_init__(self):
        if not all(isfinite(x) for x in (self.temperature, self.pressure,
                                        self.specific_enthalpy, self.mass_flow,
                                        self.condensate_mass_flow, self.condensate_enthalpy_flow)):
            raise ValueError("Section states must be finite.")
        if min(self.temperature, self.pressure, self.mass_flow) <= 0 or self.condensate_mass_flow < 0:
            raise ValueError("Invalid section temperature, pressure or mass flow.")
        if self.quality is not None and not 0 <= self.quality <= 1:
            raise ValueError("Section vapour quality must be in [0,1].")
        if self.enthalpy_basis not in ('kg_fluid', 'kg_dry_carrier', 'cp_integral_from_273.15_K'):
            raise ValueError("Unknown section enthalpy basis.")
        if self.dry_carrier_mass_flow is not None:
            md, mv, w = self.dry_carrier_mass_flow, self.water_vapor_mass_flow, self.humidity_ratio
            if mv is None or w is None or not all(isfinite(x) for x in (md, mv, w)) or md <= 0 or min(mv, w) < 0:
                raise ValueError("Invalid wet-gas mass/species state.")
            if self.enthalpy_basis != 'kg_dry_carrier' or not isclose(md+mv, self.mass_flow, rel_tol=1e-12) or not isclose(md*w, mv, rel_tol=1e-12, abs_tol=1e-15):
                raise ValueError("Inconsistent wet-gas basis or species balance.")
        if self.composition and (any(not isfinite(v) or v < 0 for _, v in self.composition)
                                 or not isclose(sum(v for _, v in self.composition), 1., abs_tol=1e-10)):
            raise ValueError("Invalid section gas composition.")
        if len({k for k, _ in self.composition}) != len(self.composition):
            raise ValueError("Duplicate species in section gas composition.")


def sensible_state(provider, temperature, pressure, mass_flow, bundle):
    """Use native h when supplied; explicitly identify a cp-integral datum."""
    from core.heat_transfer.wet_coil_adapters import InsideWallAdapter
    from core.properties.water import IAPWS97WaterSteamProvider
    if isinstance(provider, IAPWS97WaterSteamProvider):
        state = provider.state(T=temperature, p=pressure)
        return water_steam_state(state, mass_flow)
    if hasattr(provider, 'specific_enthalpy'):
        h, basis = provider.specific_enthalpy(temperature, pressure), 'kg_fluid'
    elif hasattr(provider, 'full_at'):
        h, basis = provider.full_at(temperature, pressure).h, 'kg_fluid'
    else:
        h = InsideWallAdapter(bundle, provider, mass_flow, pressure).enthalpy_difference(273.15, temperature)
        basis = 'cp_integral_from_273.15_K'
    return SectionState(temperature, pressure, h, mass_flow, basis, 'single_phase')


def water_steam_state(state, mass_flow):
    """Accept only an authoritative resolved p+h/p+x/provider state."""
    return SectionState(state.T, state.p, state.h, mass_flow, 'kg_fluid',
                        getattr(state.phase, 'value', state.phase), state.quality)


def wet_gas_state(capability, evaluator, temperature, pressure, dry_mass_flow,
                  humidity, *, condensate=0., drainage=0.):
    from core.phase_change.wet_gas_composition import wet_gas_provider_at_water_ratio
    provider = wet_gas_provider_at_water_ratio(capability, humidity)
    return SectionState(temperature, pressure, evaluator.enthalpy(temperature, humidity),
        dry_mass_flow*(1+humidity), 'kg_dry_carrier', 'gas',
        dry_carrier_mass_flow=dry_mass_flow, water_vapor_mass_flow=dry_mass_flow*humidity,
        humidity_ratio=humidity, composition=tuple(provider.mole_fractions.items()),
        condensate_mass_flow=condensate, condensate_enthalpy_flow=drainage)
