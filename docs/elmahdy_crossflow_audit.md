# Elmahdy mixed-crossflow transport audit

Default-provider local mixed-crossflow section transport remains unsupported.
v0.9.12 separately authorizes a global counterflow thermal approximation with
`allow_wet_counterflow_approximation=True` for eligible active AUTO. A crossflow label
does not change the production source-profile transport equation.
This does not preclude diagnostic use of the existing explicit global
counterflow approximation. The [targeted closure audit](wet_topology_closure_audit.md)
separates that practical approximation from a true mixed-crossflow extension,
and records the independent partial-wet aggregation gate.

The audit compares the pinned EnergyPlus detailed-geometry equations with
`elmahdy_mitalas.py`, `wet_coil.py` and `wet_coil_adapters.py`. The pinned
[source and equation provenance](elmahdy_mitalas.md) remains authoritative.
The independent [NBS HVACSIM+ reference manual, Type 12](https://nvlpubs.nist.gov/nistpubs/Legacy/IR/nbsir84-2996.pdf#page=75)
also describes its LMTD/LMHD model as a counterflow approximation to multirow
cross-counterflow. The [EnergyPlus detailed-geometry reference](https://bigladdersoftware.com/epx/docs/25-2/engineering-reference/coils.html#chilled-water-based-detailed-geometry-air-cooling-coil)
retains that approximation. The original 1977 paper has not been independently
obtained and verified in this work.

## Reusable constitutive pieces

The existing configured gas enthalpy, water saturation, dew point and
condensate liquid enthalpy functions are topology independent. So are the
physical film HTC dispatch, cylindrical wall and fouling resistances, and
the native radial annular-fin conduction/heat/mass response at prescribed
bulk and surface states. Their existing geometry, pressure, Reynolds and
authorization domains still apply. The EnergyPlus flat-fin wet multiplier
and water HTC are source-specific coefficients, not substitutes for the
industrial bare/annular-tube adapters.

## Pieces that cannot be transplanted

`_Region.thermal` advances gas enthalpy and liquid temperature on a common
counterflow coordinate with boundary conditions at opposite ends. Its
homogeneous exponent contains `K*(1/md-b/Cw)`. Replacing a dry effectiveness
formula cannot change this wet transport law.

`_Region.point` constructs gas temperature and humidity from an effective
saturation enthalpy and the bypass of the **remaining counterflow wet length**.
Its derivative determines local condensate removal. The same removal drives
the drain forcing of the thermal equations. This is a nonlocal moisture
construction, not a local mass-flux constitutive law.

The partial-wet solver locates a single wet/dry interface on that coordinate.
Its interface saturation and liquid boundary conditions do not establish
the wet-front location over a mixed/unmixed crossflow surface. The radial
fin response supplies conditional condensate enthalpy distribution; its
raw mass magnitude does not currently replace the source-profile removal.

## Exact remaining theory and verification requirement

A local mixed-crossflow model needs compatible gas mixing and unmixed coolant
transport equations, a moisture law with its own supported physical basis,
surface saturation and wet/dry boundary conditions, and drainage coupled into
those same conservation equations. It must recover the dry mixed-crossflow
limit and close local/global water and energy balances with changing gas mass.
An independently solved crossflow boundary-value reference and mesh/order
convergence are required for dry, incipient, partial and fully wet states;
annular-fin acceptance additionally needs radial/front verification.

The available source-profile construction does not supply these crossflow
relations. Introducing a Lewis mass-transfer ODE would constitute another
model, even if it reused the same HTC. BulkMean is therefore explicitly named
when selected, and is never substituted behind the Elmahdy identifier.
No source-supported local Elmahdy adapter is claimed on this evidence.
