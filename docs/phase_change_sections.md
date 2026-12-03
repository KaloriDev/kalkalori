# Phase-change section coupling — development status

Target 0.9.12 is **NO-GO**. The authoritative version remains 0.9.11.1.
The mandatory default-provider acceptance is incomplete. This development
branch implements a reusable, explicitly qualified subset.

## Supported domain

| Combination | Status |
| --- | --- |
| Existing dry equal-UA AUTO topology | Unchanged |
| Outside Bulk-Mean condensation, sensible coolant, exact physical row partition | Opt-in thermal-only section transport; 2, 3, 6 and 12-section numerical coverage |
| Compatible external wet provider declaring `supports_crossflow_sections=True` | Same section network; local applicability and independent balances required |
| Section Rating with known mass flows and outside outlet temperature | Inverts the same forward network below or above installed thermal area |
| Section Rating with unknown sensible coolant flow and prescribed outlet temperatures | Joint area/flow inverse with full wet enthalpy, species and drainage closure |
| Default Elmahdy active multi-section AUTO | Rejected: native counterflow source-profile contract |
| Tube-side steam condensation/evaporation, both sides active | Existing AUTO guard retained |
| Nonexact physical row partitions, SHIFTED lattices, common fin sheets | Exclusions detailed below |

Explicit legacy arrangements retain their existing paths and applicability.
Bulk-Mean still has no native whole-exchanger Rating operation; section Rating
uses its forward thermal transport. No fallback to a different thermal provider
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
Sensible water search bounds stay below saturation in the configured backend.
Backend-specific PT ambiguity near saturation is handled by probing a valid
search endpoint; accepted temperatures are never clipped or moved.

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
In particular, the circular-fin global cold-zone fallback and an ordinary wet
radial section can use different wet-area averaging branches. Their difference
cannot be attributed solely to topology. This unresolved partial-wet aggregation
limitation is a release gate; see the [targeted closure audit](wet_topology_closure_audit.md).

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

The final installed-bank dry-reference hydraulic snapshot supplies reported
pressure results. The combined report snapshot is refreshed with authoritative
endpoint gas masses; neither operation runs during local/interface/inverse
iteration. Section pressure losses are not summed. Resolved inlet/outlet
gas masses feed the existing acceleration contract; mean-flow dry-reference
drag is qualified explicitly. There is no validated wet pressure correlation.
Independent provider policy, authorization, strict-source and variable-mass
guards remain authoritative, including rejection where the selected pressure
provider has no variable-mass scope.

## Local transport and Rating

Bulk-Mean exposes an optional `create_section_transport()` factory returning
an operation-local `SectionTransport`. Its `solve()` accepts an independent
positive `thermal_area_scale` and returns `LocalTransportResult`, retaining
the native dry wall/onset and wet interface/radial closures. It evaluates no
pressure losses and constructs no public whole-exchanger result. Existing
external providers may continue using their original Simulation interface.
Area expansion requires this independent thermal-area contract.

Rating trials retain `SectionThermalSolution`, run both local and global
acceptance gates, and defer installed hydraulic/report assembly until the
required process converges. Unknown coolant mass and area are solved jointly
against both prescribed outlet temperatures. The condensation/drainage duty
bound is an initial guess only. Infeasible or conflicting target states raise;
no coolant flow is prescribed to bypass the inverse.
Safeguarded Newton/Broyden steps backtrack inadmissible forward trials; rejected
states never supply accepted residuals or an interpolated process prediction.

`A_required` scales thermal area uniformly at installed flow geometry and
native local HTC. It is an area demand, not a reconstruction of another tube
bank or tube length. `A_o` and pressure losses describe installed geometry.
Surface overdesign may be negative for insufficient installed area.
`include_simulation=True` independently solves the installed geometry with the
resolved coolant flow, keeping required and installed duties separate.

Within section operations only, bounded caches reuse exact IAPWS states and
the same configured HEOS gas PT states. There is no state rounding,
interpolation or backend substitution. Other calculations retain their
original property path. Anderson history retains more independent interface
modes for larger networks. The former built-in section-count cap is removed;
the shared execution budget and all physical tolerances still apply.

## Remaining geometry exclusions

Nonexact row partitions have no allocation of complete physical rows to the
declared longitudinal groups. The dry equal-UA approximation does not supply
that missing allocation. Explicit row/module maps are needed before extension.

Unresolved SHIFTED lattices do not supply physical site coordinates. Resolved
SHIFTED lattices do supply them, but the current partition adapter does not
slice/rebase those offsets, and built-in circular-tube HTC dispatch does not
establish a compatible SHIFTED wet domain. Coordinate availability alone is
not provider applicability; support needs both contracts and verification.

Common-sheet fins can conduct across row/module boundaries. Independent local
bundles would implicitly cut those sheets and change their thermal boundary
conditions. A compatible sheet conduction/partition operator is required.
Existing circular individual-fin row partitions retain their native radial
closure; no sheet or circuit map is invented.

## Why the default source-profile provider stays guarded

`solve_production_coil()` accepts a configured crossflow label, but constructs
the counterflow source-profile kernel and reports `global_flow_assumption`
as `counterflow`. Its moisture/drain profile and partially wet boundary are
coupled to that transport law. Reusing the call as a mixed-crossflow cell
would misidentify its physics. Changing only wet equivalent-UA reporting or
removing the guard cannot fix this. A separate verified transport adapter is
needed while retaining the existing surface and saturation kernels.
See the [focused source and transport audit](elmahdy_crossflow_audit.md).

For supported default-provider dry AUTO operation, an established dry screen
can return the unchanged dry result when condensation is not possible.
Condensation capability alone does not force an active wet model.

## Verification

Public cases are independently synthetic. The network is compared with a
simultaneous linear all-node solution and a separate nonlinear wet all-node
balance, including drainage and water conservation. Physical provider checks
cover humid air and a non-condensable combustion carrier, unequal section
areas, one-section equivalence, countercurrent ordering and independent Rating
round trips. A separate case starts condensation downstream of a dry section;
native annular-fin surface balances are retained. Bare crossflow area means
are checked against extrema of the same uniform-source transport field;
the former two-point wet-area proxy is not an extremum bound. Inconsistent
native transport states remain rejections. These checks are numerical
verification, not experimental validation.
Native wall-envelope failures carry their actual mean/minimum/maximum values
as diagnostics. Such a failure excludes the candidate; it does not by itself
prove that the prescribed engineering process is physically impossible.
Earlier larger-network and inverse trials exceeded the shared 300-second
budget. Thermal-only transport, exact property reuse and larger bounded
Anderson history now permit representative six- and twelve-section runs.
Inverse performance remains a release acceptance requirement. A passing balance does not
establish convergence throughout the full provider domain.
Private engineering acceptance and its blockers are recorded outside the
public tree. See the [synthetic example](../examples/phase_change_sections.py).
