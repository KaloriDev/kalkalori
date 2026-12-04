# Wet topology and local closure audit

This development audit separates thermal topology, constitutive approximation,
and numerical acceptance. The v0.9.12 engineering-preview release accepts a narrower domain:
bare-tube BulkMean sections and a separately authorized global Elmahdy
counterflow approximation. The partial-wet scientific limitations remain.

## Practical counterflow approximation

The [EnergyPlus detailed-geometry cooling-coil reference](https://energyplus.readthedocs.io/en/stable/guides/engineering-reference/15.2-coils.html)
describes the Elmahdy–Mitalas counterflow approximation for multi-row
cross-counterflow cooling/dehumidifying coils. Its recommendation concerns
coils with at least four rows. The [Modelica Buildings v13.0.1 reference](https://simulationresearch.lbl.gov/modelica/releases/v13.0.1/help/Buildings_Fluid_HeatExchangers.html#Buildings.Fluid.HeatExchangers.WetCoilEffectivenessNTU)
also recommends more than four rows for crossflow use. Modelica's implementation
uses Braun's wet effectiveness formulation and a fuzzy partial-wet transition;
it is not an independent implementation of every equation in this engine.
It explicitly limits its psychrometric medium to air. Sources checked
2026-12-04; the original 1977 paper was not independently obtained.

These sources support an explicitly qualified engineering approximation. They
do not establish industrial flue-gas validation, an error bound for arbitrary
circuits, or a true outside-mixed crossflow moisture solution. Existing explicit
counterflow remains available with its native physical and hydraulic guards.
The dedicated `allow_wet_counterflow_approximation=True` option now authorizes
this global thermal approximation for eligible active multi-section AUTO.
Default dry AUTO is preserved. General engineering authorization alone does
not authorize a topology change. Strict source mode remains rejected.
The [mixed-crossflow transport audit](elmahdy_crossflow_audit.md) concerns the
additional equations needed for that distinct objective, not a prerequisite for
diagnostic use of the existing global approximation.

## Two-point wet-area proxy versus transport extrema

BulkMean sensible transport solves constant-coefficient stream equations with a
uniform total latent source L. With total conductance G and gas film resistance
fraction b, its local interface is

`Ts = (1-b)*Tg + b*Tc + b*(1-b)*L/G`.

For outside-mixed crossflow, each unmixed coolant path solves

`dTc/dy = (G*(Tg-Tc) + b*L)/Cc`, with `Tc(x,0) = Tc_in`.

The mixed gas satisfies the integrated sensible balance in the other coordinate.
Those temperatures are nonlinear in area. A pair of interface estimates at
terminal gas temperatures and the *arithmetic mean* coolant temperature does
not provide extrema of this field. Its midpoint need not equal the area mean;
even the interval between those estimates can exclude a valid area mean.

The outside bare-tube acceptance criterion now uses the four corner extrema of
the **same frozen-coefficient uniform-source crossflow field**. It retains a
strict containment check and the original source, energy, species and convergence
gates. It does not clip a mean or enlarge a physical tolerance. Native surface
reporting includes these corner probes with their approximation identified.
The preexisting two-point wet-area estimate and its representative wet
temperature remain separate and unchanged. They are still an approximation,
not an independently reconstructed wetted-area distribution. Counterflow,
cocurrent and native annular-fin physical criteria retain their existing basis.

Independent numerical integration of the mixed stream and every unmixed path
checks the corner bounds and area mean, including a synthetic case in which
the old proxy excludes the mean. A separate integration test verifies that
inconsistent transport bounds still raise at the native acceptance gate.

## Partial-wet aggregation is not invariant under partitioning

The circular-fin BulkMean closure first solves a radial field at one pair of
representative bulk states. If that field is entirely dry while the dry onset
screen finds a cold endpoint, its existing fallback uses a cold-zone area
fraction and a temperature offset **for mass and latent transfer only**.
That equilibrium temperature is not the metal temperature. Existing result
assumptions and warnings identify this fallback.

A whole bank and its physical sections can enter different branches of this
closure: a global mean can require the fallback while a cold section has an
ordinary partially wet radial field. The global fallback and the section sum
therefore do not differ solely through topology. In general,

`integral[km * max(W - Wsat(Ts), 0) dA]`

cannot be recovered from a mean wall temperature, an endpoint-derived area
fraction and a single shifted saturation temperature. Changing the averaging
domain changes these approximations. A local radial mesh convergence check
does not validate the missing longitudinal/crossflow wet-area distribution.
Conservation alone also cannot establish the condensate prediction.

Even with a fixed, fully wet wall, replacing an integral by a single mean
humidity is an approximation. For constant mass-transfer conductance and
fixed saturation humidity, the exact excess-humidity decay is `exp(-NTUm)`.
Using the inlet/outlet arithmetic humidity in one cell instead gives
`(1-NTUm/2)/(1+NTUm/2)`. Subdividing that numerical integration changes this
approximation; it is not evidence that the physical circuit should change.
The engine's declared `km = alpha/cp_gas * Le^(-2/3)` W-basis law is shared by
both provider paths. No section-count normalization is introduced. Its
first-model heat/mass analogy is not an independent high-humidity diffusion
reference; changing the mass-fraction/Stefan-flow convention would be a
separate constitutive change requiring its own verification.

Isolated lightweight and whole-operation BulkMean calls use the same native
radial closure. The discrepancy was already present before lightweight
transport. This identifies a native wet-area aggregation limitation rather
than evidence of a new mass-flow, surface-area or local transport defect.
The bare-interface containment correction above does not repair this separate
circular-fin approximation. No coefficient adjustment, imposed duty ordering,
or broad transport rewrite is made to conceal the limitation.

## Remaining scientific gate

A predictive comparison needs a compatible surface-temperature distribution,
local saturation driving potential, heat/mass flux integration, mixing boundary
conditions and fully drained condensate enthalpy in the same transport equations.
For fins, the radial response must be coupled to those distributed bulk states.
This can be investigated independently of replacing Elmahdy's global engineering
approximation. Physical section count is set by the circuit; numerical refinement
must occur within that circuit, not by changing its number of longitudinal groups.

Dry constant-property and uniform-source heat transport have independent stream
integration references. The partial-wet radial/cold-zone averaging layer remains
unqualified as a topology-error reference. A large wet duty or condensate
inversion must therefore retain that limitation rather than be described as a
verified physical effect. Engineering replay outcomes and confidential numerical
evidence are kept outside the public source tree.
