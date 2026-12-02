# Phase-change section coupling — development status

Target 0.9.12 is **NO-GO**. The authoritative version remains 0.9.11.1.
The mandatory default-provider acceptance is incomplete. This development
branch implements a reusable, explicitly qualified subset.

## Supported domain

| Combination | Status |
| --- | --- |
| Existing dry equal-UA AUTO topology | Unchanged |
| Outside Bulk-Mean condensation, sensible coolant, exact physical row partition, N=2 or 3 | Opt-in section Simulation |
| Compatible external wet provider declaring `supports_crossflow_sections=True` | Same section network; local applicability and independent balances required |
| Section Rating with known mass flows and outside outlet temperature | Inverts the same forward network within installed area |
| Default Elmahdy active multi-section AUTO | Rejected: native counterflow source-profile contract |
| Rating requiring more than installed thermal area, or derived coolant flow | Explicitly unsupported in this first provider composition |
| Tube-side steam condensation/evaporation, both sides active | Existing AUTO guard retained |
| Nonexact physical row partitions, SHIFTED lattices, common fin sheets | No authoritative partition contract; rejected |
| Bulk-Mean compositions above three sections | Guarded after realistic-budget acceptance failures |

Explicit legacy arrangements retain their existing paths and applicability.
Bulk-Mean still has no native whole-exchanger Rating operation; section Rating
uses only its forward Simulation. No fallback to a different thermal provider
or pressure provider is performed. Native pressure-scope or constitutive
convergence failures remain failures.

## Physical geometry and states

`physical_thermal_sections()` partitions longitudinal circuit groups, keeping
the original tube and fin objects, physical rows and row parity. Installed
inner/outer/fin areas and tube populations must sum to the original bank.
CONTINUOUS parity can produce unequal section populations and surface areas.
Each section retains the existing effective parallel-tube approximation for
its own transverse passes; an exact individual tube circuit map is not inferred.
Frontal/minimum gas flow areas keep the established periodic geometry.
Neither serial mass flow is divided by section count.

`SectionState` records T, p, mass and specific enthalpy. Wet gas uses
`kg_dry_carrier`, with invariant dry-carrier mass, updated water-vapour mass,
total remaining gas mass, humidity ratio and immutable mole fractions.
Gas enthalpy uses the existing configured dry-carrier backend plus the
IAPWS water datum. Every local condensate stream is drained at its provider's
surface enthalpy; no carryover is introduced. Liquid h uses the native provider,
or an explicitly identified cp-integral datum if native h is unavailable.
The reusable steam-state constructor accepts a resolved authoritative state,
including h and quality. It does not enable a steam section model.

Thermodynamic pressure remains constant on each side under the established
0D pressure contract. Reported pressure loss is diagnostic and is not silently
subtracted before the next section or linked inlet.

## Coupling and acceptance

Gas marches in physical section order. Liquid inlets at the opposite end are
prescribed; other liquid interfaces are unknown enthalpies. A complete forward
march evaluates the selected provider on local crossflow geometry and updated
gas states. Bounded Anderson iteration with Aitken fallback updates residuals, with
bounded steps and a fixed iteration ceiling. The final accepted output comes
from one complete converged march. This is a boundary-value solution, not an
uncoupled serial gas calculation.

All calls reuse the operation's timeout. Interface tolerances derive from both
the global energy and temperature controls. Local Bulk-Mean engineering
iteration controls are tightened before use; they do not replace independent
acceptance of liquid duty, gas energy minus drainage, and water/species mass.
The global balance separately checks integrated gas, liquid and drainage.
Failure raises a diagnostic; partial physical results are not returned.

Local conductance is determined by the unchanged selected physical model.
There is no imposed `UA_total/N`, HTC multiplier or new condensation correlation.
Bulk-Mean retains its uniform-source crossflow and native 0D wet-area/radial
approximations within each section. Resolving section interfaces does not turn
those local approximations into an experimentally validated distributed model.

## Reporting and hydraulics

Results expose `section_diagnostics` and `resolved_outside_outlet_state`.
Diagnostics retain physical rows, tubes, installed/thermal areas, inlet/outlet
states, local duty, sensible/latent split, drainage, HTC, fin efficiency,
regime, independent residuals and provider diagnostics. States are ordered in
gas-flow direction; the liquid runs in the reverse direction.

A unique wet whole-bank U/UA/EMTD/F is not established by this composition.
Their numeric scalar fields are NaN, F/LMTD are None, and a standard warning
explains the limitation. Local values remain authoritative. Film summaries are
area-weighted diagnostics. Surface overdesign is installed area / required
thermal area - 1; the Rating UA margin is undefined. Simulation `Q_full` is
computed separately when thermal surface is reserved.

Rating reuses nearby converged enthalpy interfaces as initial guesses. Each
trial still passes the unchanged physical and global acceptance gates. This
reduces repeated full-provider work without accepting an interpolated process.

One full installed-bank dry-reference hydraulic evaluation supplies the reported
pressure results. Section pressure losses are not summed. Resolved inlet/outlet
gas masses feed the existing acceleration contract; mean-flow dry-reference
drag is qualified explicitly. There is no validated wet pressure correlation.
Independent provider policy, authorization, strict-source and variable-mass
guards remain authoritative, including rejection where the selected pressure
provider has no variable-mass scope.

## Why the default source-profile provider stays guarded

`solve_production_coil()` accepts a configured crossflow label, but constructs
the counterflow source-profile kernel and reports `global_flow_assumption`
as `counterflow`. Its moisture/drain profile and partially wet boundary are
coupled to that transport law. Reusing the call as a mixed-crossflow cell
would misidentify its physics. Changing only wet equivalent-UA reporting or
removing the guard cannot fix this. A separate verified transport adapter is
needed while retaining the existing surface and saturation kernels.

For supported default-provider dry AUTO operation, an established dry screen
can return the unchanged dry result when condensation is not possible.
Condensation capability alone does not force an active wet model.

## Verification

Public cases are independently synthetic. The network is compared with a
simultaneous linear all-node solution and a separate nonlinear wet all-node
balance, including drainage and water conservation. Physical provider checks
cover humid air and a non-condensable combustion carrier, unequal section
areas, one-section equivalence, countercurrent ordering and independent Rating
round trips. These checks are numerical verification, not experimental validation.
Earlier larger-network and inverse trials exceeded the shared 300-second
budget. Larger built-in networks are now guarded; inverse performance remains
a release acceptance requirement. A passing small-case balance does not
establish convergence throughout the full provider domain.
Private engineering acceptance and its blockers are recorded outside the
public tree. See the [synthetic example](../examples/phase_change_sections.py).
