# KalKalori — Heat Exchanger Open Engine

**KalKalori** is an open-source computational core for **thermal and hydraulic
design of heat exchangers**, with a strong focus on engineering correctness,
clear physical assumptions, and long-term extensibility.

The project is designed to serve:
- engineering and R&D teams,
- academic and student projects,
- as a reliable computational core for commercial tools.

KalKalori deliberately separates **physics and numerics** from **UI, APIs,
and serialization**, enabling both open collaboration and commercial adoption.

---

## Project Scope

### What KalKalori *is*

- A **numerical engine** for heat exchanger calculations
- Focused on:
  - heat transfer,
  - pressure drop,
  - geometry-driven modelling
- Built around **explicit physical assumptions**
- Intended as a reusable **core library**, not an end-user application

### What KalKalori *is not*

- Not a UI or GUI tool
- Not a complete process simulator
- Not a replacement for CFD
- Not a monolithic “all-in-one” application

---

## Current Capabilities (v0.10.0)

v0.10.0 adds an explicitly authorized, post-convergence
[Condensate Management & Wet Hydraulics assessment](docs/condensate_management.md).
It calculates geometry-qualified film drainage/inventory, attached-drop surface
motion, specified-neck edge release, released-drop settling/transport and
analytical capillary helpers. A compact engineering preset and alternative
scenarios expose size, wettability and aerodynamic sensitivity. Separately
selected wet-pressure scenarios preserve the native dry-reference result.
Rating and installed Simulation retain distinct area/state scopes. Default
thermal and hydraulic behavior is unchanged; no outlet carryover percentage
or universal industrial validation is claimed. See the
[verification record](docs/validation/v0.10.0_condensate_management.md).

v0.9.12 adds explicitly selected BulkMean condensation section transport as an
**ENGINEERING_ESTIMATE** for bare circular tubes, sensible coolant and exact
physical row partitions. Known/unknown coolant-flow Rating, required thermal
area below/above installed area, linked wet states and independent installed
Simulation are retained. The necessary internal pinch preflight rejects
incompatible prescribed temperature pairs before nonlinear inversion.

Elmahdy remains the default. Active multi-section wet AUTO requires the separate
`allow_wet_counterflow_approximation=True` authorization for a **global
counterflow thermal approximation**. It retains installed geometry/hydraulics
and reports requested/effective topology separately. Dry AUTO is unchanged.
Circular-fin wet sections separately require
`allow_experimental_wet_sections=True`; partial-wet topology accuracy remains
unvalidated. All provider and hydraulic authorization checks still apply.
See [scope and limitations](docs/phase_change_sections.md) and
[release verification](docs/validation/v0.9.12_engineering_preview.md).
Distributed wet-surface research and its prototype are retained for future
2.x development. The qualified local 0D condensate assessment is separate from
that distributed research.

v0.9.11.1 preserves the caller's outside hydraulic provider policy during
native and legacy wet-coil refreshes, including nested phase-change calculations.
Physical models, provider defaults and applicability limits are unchanged.

v0.9.11 extends [Genić solid-fin hydraulics](docs/genic2006_finned_hydraulics.md)
with explicit, unvalidated linear-taper geometry options and primary-source
equation verification. The [synthetic comparison and validation record](docs/validation/v0.9.11_extended_surface_hydraulics.md)
documents their pressure predictions and fin-pitch sensitivity. Thermal
correlations remain unchanged. [STAGGERED hydraulic AUTO](docs/finned_hydraulic_auto.md)
now selects Genić within its supported domain; engineering extensions require
explicit authorization. Robinson–Briggs remains an explicit reference.

v0.9.10 adds [independent external outside providers](docs/external_airside_providers.md)
for physical film HTC and pressure results with declared scope. The core retains
fin efficiency and the resistance network. This API does not introduce or
validate a public SHIFTED correlation; built-in model defaults and source guards
are unchanged.

The same release adds [elliptical roughness and reference reporting](docs/elliptical_roughness_and_reporting.md):
intrinsic rectangular-fin metadata, separate thermal/hydraulic states, and
independent opt-ins for engineering rough-wall friction and smooth-wall HTC
approximation. Rough elliptical friction remains an unvalidated engineering
extension; the zero-roughness model is preserved.

v0.9.9 completes water/steam Rating API consistency: unknown tube-side water
flow can be derived from an independent duty and an explicit outlet state,
with the resolved flow propagated through the existing calculation and optional
Simulation. See the [API audit](docs/validation/v0.9.9_water_steam_rating_api_audit.md).

v0.9.8 completed Bulk-Mean dry/wet closure, bounded enthalpy/phase-state
handling and native inverse-Rating robustness within existing physical models.
The original 300-second deadlines and accuracy gates are retained. See the
[implementation and validation record](docs/validation/v0.9.8_wet_closure_numerical_patch.md).
Elmahdy–Mitalas remains default; `BulkMeanAnalogyWetCoilProvider` is explicit.
Independent experimental predictive validation remains incomplete. The
[release metadata correction](docs/validation/release_metadata_reconciliation_v099.md)
records these already implemented versions without adding a functional release
or asserting a tag/publication date.

Continuous plate-fin support adds [finite geometry and a research-only dry
profile](docs/continuous_plate_fins.md). Wang source/experimental validation is
incomplete; its experimental profile is not promoted to validated design physics
by these numerical/API updates.

v0.9.5 adds [serrated helical-fin geometry and explicit STAGGERED physics](docs/serrated_fins.md)
for untwisted constant-thickness welded I-foot fins. Phase A geometric volume,
mass and area remain unchanged. Phase B combines separate Holfeld source flow
area/film HTC/native-Eu pressure loss with Hashizume serrated efficiency through
an explicit source-bounded profile. Serrated AUTO, complete INLINE, wet operation
and solid-fin fallback remain unavailable. Independent matched hydraulic
validation remains incomplete; no release has been published.

Round individual solid-finned INLINE banks now select ESCOA thermal HTC
(as reproduced by Frass) and native Frass Eq.191 hydraulics automatically.
Mean fin temperature is coupled to the physical film coefficient. Hydraulic
drag uses mean gas state with separate acceleration and external losses.
This is qualified non-strict engineering support: heated normalization is
unapplied, source ranges and loss decomposition remain partial, and strict
mode rejects unresolved required conditions. Staggered Briggs–Young remains
unchanged. Robinson–Briggs now also permits 1–3 rows with an explicit
unvalidated short-bank extrapolation warning; results for at least four rows
are unchanged. See the [thermal guide](docs/inline_round_finned_thermal.md)
and [native hydraulic guide](docs/inline_round_finned_hydraulics.md).

Staggered round solid-fin banks can explicitly select
[`FrassEscoaStaggeredSolidFinProvider`](docs/staggered_round_finned_thermal.md)
using `finned_heat_transfer_provider="frass_escoa_staggered_solid_fin"`.
It reproduces Frass's ESCOA Eqs.(60)–(62), with mean-fin-temperature coupling
and explicit source/property qualifications. Staggered thermal AUTO remains
Briggs–Young; hydraulic AUTO follows the v0.9.11 rules below.
See the [v0.9.4 release validation](docs/validation/v094_release_validation.md)
for the final provider matrix, public regression coverage and release qualifications.

Optional [Genić 2006 solid-fin hydraulic providers](docs/genic2006_finned_hydraulics.md)
are explicitly selectable with `genic2006_staggered` and `genic2006_inline`.
They retain their native equivalent-diameter and pressure-drop basis, with
source-domain and calibration-coverage diagnostics. From v0.9.11, staggered
hydraulic AUTO uses Genić under the [documented selection rules](docs/finned_hydraulic_auto.md).
The separate `_tapered` selectors use exact linear-taper geometry with explicit
engineering authorization; strict source mode rejects this extension.

The explicitly selected public [Chakroun–Al-Fahed 1995 twisted-tape provider](docs/twisted_tape_chakroun1995.md)
supports paired laminar liquid heat transfer and distributed friction using
actual tape-width blockage and coupled wall viscosity, with source-domain
diagnostics and explicit Fanning-to-Darcy conversion. Cooling remains an
extrapolation; arbitrary-clearance validity is not established.

- Rectangular-finned elliptical baseline: `RectangularIndividualFin` composes with
  `EllipticalTube` through `RectangularFinnedEllipticalTube`. Exact physical
  surface components and deterministic `ThinPlateFinEfficiency2D` conduction
  feed effective area into the common thermal resistance network for a
  physical film coefficient. Normal dry Rating/Simulation can select the
  Zhao-2017 engineering baseline, with explicit inferred diameter, reconstructed
  passage velocity, source-domain pressure estimate and source-geometry warnings.
  The source fit covers N=6–10; other positive row counts calculate with
  extrapolation warnings, or reject in optional strict mode. The current
  internal ellipse path automatically selects laminar H1 or turbulent Yang T
  from Re, with an explicit unsupported transition interval. General elliptical
  walls use numerical conduction automatically; confocal walls admit the exact
  solution. Yang source-Re exceedance calculates with a warning by default.
  Fin width is transverse and height streamwise (a pre-release API correction). See the
  [geometry, physics and limitations guide](docs/rectangular_finned_ellipse.md).

- Smooth mathematical `EllipticalTube` geometry with exact perimeter and
  hydraulic diameter, explicit fully developed laminar Darcy friction and H1
  internal heat transfer, turbulent Yang T, and automatic numerical/exact wall selection.
  These are standalone foundation calculations; automatic bare-ellipse-bank
  Rating/Simulation remains unsupported. See [elliptical tubes](docs/elliptical_tubes.md).

- Independent inside/outside thermal fouling resistances [m² K/W] on the
  exchanger, with omitted/`None` values resolving to zero. Rating and
  Simulation include them in the solved dry/wet thermal circuit, including
  finned and tube-side phase-change paths. Installed hydraulic geometry
  remains unchanged; see [thermal fouling](docs/thermal_fouling.md).

- Rating and Simulation expose a common surface-margin result contract:
  `UA_actual` is the full actual exchanger UA, `UA_process` is the UA required
  or consumed by the reported process state, and
  `overdesign_factor = UA_actual / UA_process - 1`. Simulation keeps
  `surface_margin` as its backward-compatible input derating.
- Rating can derive the required tube-side pure-steam mass flow from an
  independently known duty (explicit `Q`, or a fully specified opposing-side
  temperature program) and a requested steam outlet state, defaulting to
  complete condensation (`quality_out=0.0`) when no outlet target is given.
- Pure-water heating and evaporation inside tubes with a dry outside surface,
  including liquid
  preheating, partial or complete evaporation, and optional vapor
  superheating through Simulation and Rating. Rating can derive an unknown
  tube-side water mass flow from an independent duty and an explicit outlet
  target using `m_dot = Q / (h_out - h_in)`. Complete vaporization requires
  an explicit target such as `quality_out=1.0`. The IAPWS-backed model uses
  Shah (1982) saturated flow boiling with a self-consistent inside-area heat
  flux; see
  [`docs/property_models.md`](docs/property_models.md#17-v063--pure-water-heating-and-evaporation-inside-tubes)

- Pure water/steam cooling inside tubes with a dry outside surface, including superheated steam,
  saturated or wet-steam inlets, partial/complete condensation, and optional
  condensate subcooling through the public Simulation and Rating APIs. The
  IAPWS-backed model includes gravity-aware low-mass-flux Shah (2009)
  condensation; see
  [`docs/property_models.md`](docs/property_models.md#16-v062--pure-watersteam-cooling-inside-tubes)
- Partial H2O condensation from a water-containing gas mixture either
  inside tubes with a dry outside surface or outside a bare or circular-finned
  tube bank, with automatic detection
  (`PhaseChangeMode.AUTO`) and a dry-only override
  (`PhaseChangeMode.DISABLED`); see
  [`docs/property_models.md`](docs/property_models.md#15-v061--wet-gas-water-condensation)
- Bare tube heat exchangers
- Circular-finned-tube exchangers. `CircularFinnedTube` composes a `BareTube`
  core and supports constant or linearly tapered annular fins,
  welded or continuous-root construction, ideal contact by default, and
  either a practical dimensionless `fin_contact_efficiency` or the advanced
  physical `fin_contact_resistance` for non-ideal fin/root contact,
  Briggs--Young dry outside heat transfer, source-bounded Genić hydraulic AUTO
  and explicitly selectable Robinson--Briggs for staggered banks, the qualified
  INLINE models linked above,
  Simulation, Rating, and the established inside-side phase
  change paths when the finned outside surface remains dry. The unchanged dry
  Briggs--Young heat-transfer provider accepts every positive bank row count;
  one- to
  three-row results carry an explicit unvalidated-extrapolation warning and
  have no row-count correction. See
  [`docs/finned_tube_model.md`](docs/finned_tube_model.md). For outside H2O
  condensation from a non-condensable carrier gas, the same geometry supports
  a nonlinear radial annular-fin calculation with independently condensing
  primary and fin surfaces, typed dry/partially-wet/fully-wet diagnostics,
  separate sensible/latent duties, drained-condensate balance, Simulation,
  Rating and `PhaseChangeMode.AUTO`.
- Tube-side forced convection
- Outside forced convection (mass-flow driven)
- Multi-pass tube bundles
- Thermal analysis using ε–NTU method:
  - counterflow
  - cocurrentflow
  - crossflow (outside mixed, inside unmixed)
  - topology-aware AUTO: equal-UA countercurrent series of crossflow sections
- Three-state variable-property tube-side pressure change:
  - distributed straight-tube friction
  - signed acceleration pressure change
- Three-state variable-property outside tube-bank pressure change:
  - irreversible crossflow bank drag
  - signed inlet-to-outlet acceleration pressure change
- Outside reference-velocity, Euler-number, and inlet/midpoint/outlet
  hydraulic diagnostics
- Public inside/outside inlet, midpoint, and outlet fluid-property
  diagnostics on `HXResult`, `HXSimulationResult`, and `HXRatingResult`
- Explicit geometry modelling:
  - tube dimensions
  - effective vs total length
  - bundle layout
- Complete result snapshot (`HXResult`):
  - inputs
  - geometry
  - thermal performance
  - hydraulic performance

Outside pressure-change support includes the calculated plain or dry
circular-finned tube bank and an explicitly reconstructed Zhao source-domain
estimate for rectangular-finned ellipses. The latter is not a validated
bank-only irreversible loss. During active wet-finned condensation the
reported finned-bank value is explicitly a dry pressure-drop reference, not an
actual wet-bank pressure drop. Duct, plenum,
casing-transition, screen, louver, damper, fan, and external-piping losses are
not included.

### Tube circuit topology

`TubeBundle.n_passes_tube` is the total number of tube-side passes, while
`n_passes_transverse` is the number of passes grouped within each longitudinal
section of the outside bank. The latter must divide the former, and
`n_sections_longitudinal` is their quotient. Rows need not divide exactly
between those sections: `n_rows_per_section_effective` reports the possibly
non-integer effective 0D average, while `rows_partition_is_exact` indicates
whether the physical partition is exact.

With the default `flow_arrangement="auto"`, a single longitudinal section
resolves to global `crossflow`, and one transverse pass per section with more
than one tube-side pass resolves to global `counterflow`. Intermediate
circuits containing both multiple transverse passes and multiple longitudinal
sections use an internal N-section counter-crossflow model: each section has
`UA_total/N`, outside mixed / inside unmixed crossflow, and complete mixing
between sections. This restricted dry model retains full serial capacity
rates and countercurrent section coupling. An explicit `crossflow`,
`counterflow` or `cocurrentflow` value, including a method-level override,
always overrides AUTO resolution. No additional public arrangement string is
needed. The compatibility `flow_arrangement_resolved` label stays `crossflow`
for this branch; dry results expose the actual `thermal_topology_model`,
`n_thermal_sections`, and `inter_section_mixing`.

The opt-in wet section path partitions physical rows and installed surface,
then computes every local conductance from the selected provider. It does
not use the dry `UA_total/N` assumption. Its section states retain humidity,
gas composition, mass flow and explicitly based enthalpy, including drainage.

`row_parity_mode="reset"` (default) preserves repeated physical row modules
at exact section boundaries and the legacy global fallback for nonexact row
partitions. `"continuous"` numbers alternating rows across the whole bank,
independently of thermal boundaries. For 6 rows in two 3-row modules with
10/9 tubes per row, reset gives 58 tubes and continuous gives 57. Areas and
tube-side flow geometry use that physical count; transverse frontal geometry
retains its periodic row average.

See [the thermal topology guide](docs/thermal_topology.md) for equations,
public provenance, reachability limits, diagnostics and dry-only scope.

---

## Modelling Philosophy

KalKalori prioritizes **trustworthy results over model complexity**.

The development path follows this principle:
1. Accurate 0D calculations
2. Well-documented applicability limits
3. Incremental physical extensions
4. Segmentation and distributed models only when justified

This mirrors proven industrial practice rather than academic novelty.

---

## Architecture Overview

High-level structure:

- `geometry`  
  Defines exchanger construction (tubes, bundles, layout, flow arrangement)

- `heat_transfer`  
  Correlations for heat transfer, pressure drop, and thermophysical behaviour

- `models`  
  Orchestrates geometry and correlations into usable exchanger models

- `core/tests`  
  Automated validation and regression tests

The core contains **no UI code, no JSON serialization, and no external I/O**.

---

## Licensing

KalKalori is released under the **GNU General Public License v3 (GPLv3 only)**.

This ensures:
- openness of the computational core,
- freedom for academic and collaborative development,
- clear separation from proprietary extensions.

Commercial usage is possible, including:
- internal engineering tools,
- external services,
- proprietary extensions (as separate modules).

---

## Roadmap

The development roadmap is documented in detail in:

➡️ [`docs/roadmap.md`](docs/roadmap.md)

- **0.9.x** — Extended Tube Systems
- **0.10.x** — Thermo-Hydraulic Model Consolidation
- **1.0.0** — Production-ready 0D Engineering Engine
- **1.x.x** — Continued production 0D engine development
- **2.x.x** — Distributed Thermo-Hydraulic Engine

Future backlog items are candidates subject to source audits and validation,
not guaranteed capabilities. Repository cleanup, confidentiality audit and Git
history remediation remain mandatory before 1.0.0.

---

## Getting Started

KalKalori is intended to be used as a Python library.

Typical usage:
1. Define geometry (`BareTube`, `CircularFinnedTube` or a supported
   `RectangularFinnedEllipticalTube` configuration, then
   `TubeBundle`)
2. Define energy streams
3. Solve using a heat exchanger model
4. Inspect results from `HXResult`

For the tube-side enhancement API, including public Yang2020 and Rossi2017
twisted-tape models, the released Inaba1994 wire-coil model, and external
providers, see
[`docs/tube_side_enhancements.md`](docs/tube_side_enhancements.md).
The current package version is v0.10.0 (qualified 0D engineering assessment). The completed v0.8.8 work retains
shared tube-enhancement deadlines, independent required wall states and
explicit provider failures during endpoint probes, together with
[thermal fouling resistance support](docs/thermal_fouling.md) and the
[BareTube wet numerical performance improvements](docs/wet_numerical_performance.md).
Smooth laminar flow with a supplied
heated length now includes [thermal development](docs/internal_laminar_thermal_development.md).

For wet coils, Elmahdy-Mitalas is the default for Simulation and thermal-area
Rating. Legacy bulk-mean Simulation and external provider objects are explicit
selections. Hydraulics use installed geometry. The separately selected
[wet-pressure engineering scenarios](docs/condensate_management.md#wet-hydraulic-scenarios)
retain the original pressure result; no automatic wet correction is applied.
See [the wet-coil provider guide](docs/wet_coil_providers.md).

---

## Project Status

KalKalori is **actively developed**.

The API is stabilizing but may still evolve until `v1.0.0`.
Feedback, validation studies, and contributions are welcome.

---

## Contributing

Contributions are welcome from:
- industry engineers,
- researchers,
- students.

Please see `CONTRIBUTING.md` for guidelines.

---

## Disclaimer

KalKalori is provided **without any warranty**.

Results must always be validated against:
- engineering judgment,
- applicable standards,
- experimental or vendor data where required.

The authors assume no liability for the use of results in real-world designs.


## Property Model Selection

Before selecting a property provider, see:

[`docs/property_models.md`](docs/property_models.md)
