# 🧭 KalKalori — Development Roadmap DRAFT
# KalKalori — Roadmap

This document describes the planned development path of the **KalKalori** (Heat Exchanger Open Engine) computational engine.

The roadmap reflects a deliberate engineering-first approach:
**numerical accuracy and trustworthiness precede model complexity**.

---

## Versioning Philosophy

KalKalori follows **Semantic Versioning (SemVer)**:


Interpretation in KalKalori:

- **PATCH** — bug fixes, refactoring, documentation, calibration
- **MINOR** — significant extensions within the same physical paradigm (0D)
- **MAJOR** — new physical paradigm (e.g. segmentation, iterative solvers)

### Meaning of major versions

- **0.x** — incubation phase  
  Models are usable, but correlations and assumptions are still being refined.
  API may evolve.

- **1.0.0** — production-ready **0D engineering engine**
  Stable API, validated results within declared applicability limits.

- **1.x.x** — continued production **0D engine development**
  Further capabilities within the declared 0D modelling scope.

- **2.x.x** — **distributed thermo-hydraulic engine**
  Fundamental change in modelling approach.

---

## Current Status

**Current version:** `v0.10.0` — Condensate Management & Wet Hydraulics
**Completed development line:** `0.8.x` (final planned release: `v0.8.8`)
**Active public line:** `0.10.x` — Thermo-Hydraulic Model Consolidation
**Model level:** MVP_0D  
**Scope:** Bare/circular-finned exchangers and the explicitly reconstructed dry
Zhao rectangular-finned-ellipse baseline, forced external flow,
0D sensible/phase-change balance and source-profile wet-coil approximation,
tube-bank hydraulic balance,
local nozzle/chamber/tube-sheet/return losses, unified surface-margin reporting,
alternating staggered-row tube counts, tube-side enhancement providers and
smooth laminar thermal development and independent inside/outside thermal
fouling resistances. An opt-in post-convergence condensate assessment supplies
local film, drop, edge, transport and capillary estimates with separate qualified
wet-pressure scenarios. Universal wet-finned pressure-drop validation and
distributed thermal resolution remain future work.

---

## Roadmap Overview

| Version line | Development scope |
| --- | --- |
| 0.9.x | Extended Tube Systems |
| 0.10.x | Thermo-Hydraulic Model Consolidation |
| 1.0.0 | Production-ready 0D Engineering Engine |
| 1.x.x | Continued production 0D engine development |
| 2.x.x | Distributed Thermo-Hydraulic Engine |

Future backlog items are research and implementation candidates subject to
source audits, applicability assessment and validation. They are not guaranteed
model capabilities or scheduled deliveries.

### Existing regression limitation (retained)

- The v0.10.0 comparison records 3,152 passing public cases, 35 inherited failures
  and eight inherited setup errors, with identical completed baseline outcomes.
  Four cases sharing an existing explicitly unlimited fixture remain uncompleted
  after a practical setup limit. No guards or tolerances were widened. See the
  [verification record](validation/v0.10.0_condensate_management.md#regression-and-release-limits).
- The complete v0.9.12 public collection retains 35 failures and 12 fixture
  errors at five unchanged finned hydraulic applicability/authorization gates.
  Representatives reproduce on the preserved starting HEAD. Review fixture
  geometries and explicit policies without widening source ranges or adding a
  fallback. See the [release verification](validation/v0.9.12_engineering_preview.md).
- The previously isolated wet-provider freeze fixture also violates the Genić
  open Reynolds interval `550 < Re_de < 130000` in its dry reference. Keep this
  source boundary and its prior evidence; wet hydraulic policy propagation
  does not authorize an out-of-domain correlation.

### v0.9.11.1 — Wet Hydraulic Policy Propagation (implemented)

Native and legacy wet hydraulic refreshes retain the caller's provider policy,
including explicit authorization and rejection in nested calculations. Physical
models, public defaults and applicability limits remain unchanged. Independent
synthetic regressions cover dry and condensing operating regimes.

### v0.9.11 — Extended-Surface Airside Hydraulics (implemented)

Primary-source verification closes the existing Genić hydraulic equations and
definitions. Explicit engineering selectors extend their geometric groups to
actual linearly tapered solid fins, without changing fitted coefficients.
Strict source mode rejects this unvalidated extension. Genić becomes staggered
hydraulic AUTO within its supported domain; Robinson–Briggs remains an explicit
reference. Thermal correlations are unchanged. Nir awaits sufficient source
closure; ESCOA STAGGERED hydraulics is archived.
Restricted formulations and experimental implementations remain outside public
core. See the [comparison and validation record](validation/v0.9.11_extended_surface_hydraulics.md).

### v0.9.10 — External Outside Providers (implemented)

Completed follow-up: intrinsic rectangular-fin geometry metadata, separate
thermal/hydraulic reference states, and independently authorized engineering
elliptical rough-wall friction / smooth-wall HTC approximation. See the
[method and limitations](elliptical_roughness_and_reporting.md).

Independent typed providers supply physical film HTC and complete-bank pressure
results, retaining native geometry and declaring applicability, provenance and
pressure scope. Fin conduction and the resistance network remain in the core.
Engineering estimates require explicit authorization. This extension provides
no public SHIFTED correlation or experimental validation.
See the [integration guide](external_airside_providers.md).

### v0.9.9 — Water/Steam Rating API Consistency (implemented)

- Derive unknown tube-side water flow from independent duty and an explicit
  outlet target, preserving canonical inlet states and caller inputs.
- Propagate resolved flow through existing zones, mass flux, heat transfer,
  energy balance, reporting and optional Simulation.
- Preserve known-flow behavior, condenser defaults, physical/provider guards
  and the lack of complete two-phase hydraulics or outside-water phase change.

See the [capability audit and 2916-test historical receipt](validation/v0.9.9_water_steam_rating_api_audit.md).

### v0.9.8 — Wet-Coil Closure & Numerical Robustness (implemented)

- Closed the selected Bulk-Mean dry/wet transport and caloric limit with
  analytic topology-aware uniform-source area means.
- Bounded enthalpy/humidity and coolant phase states, with conservation checks,
  backtracking, residual fallback and classified failures for inadmissible states.
- Reused exact native inverse-Rating states and continuation while retaining
  the original 300-second deadline and physical accuracy gates.

All three workstreams were completed before v0.9.9. The original evidence
reconciles 2876 unique public tests; historical failures and private caveats
remain in the [implementation record](validation/v0.9.8_wet_closure_numerical_patch.md).
Matched independent experimental validation remains a separate need.

### v0.9.7 — Wall/surface-temperature consistency (implemented and user-approved)

- Topology-compatible 0D envelopes, separate representative means and explicit
  metal, exposed, fin and interface definitions.
- Physics-active Bulk-Mean wet-area/equilibrium temperature corrections and
  preserved native Elmahdy profile ownership; Elmahdy remains default.
- Complete provider API/identity replacement by
  `BulkMeanAnalogyWetCoilProvider` without a compatibility alias, and compatible
  case-study/table/spreadsheet diagnostics.
- Source/regression-supported bounded consistency acceptance; no general
  experimentally validated predictive-accuracy or provider-superiority claim.
  Spatial resolution, wet continuous-fin applicability and wet hydraulics are
  unchanged. The closure/domain and inverse-performance issues recorded at
  that cutoff were subsequently addressed within the v0.9.8 model scope.

See the historical [v0.9.7 final acceptance](validation/v0.9.7_final_acceptance.md).
Current release identity and reconstruction are recorded in the
[metadata reconciliation](validation/release_metadata_reconciliation_v099.md);
publication and tagging remain separate manual actions.

### v0.9.3 — Chakroun–Al-Fahed 1995 twisted tape (implemented)

- Explicit public laminar provider, paired Eq.16 friction and Eq.17 heat transfer.
- Actual finite-width Ac(W), bulk properties and existing coupled wall viscosity.
- Native Fanning conversion and equivalent axial hydraulic normalization.
- Source-domain diagnostics and optional strict mode; cooling is extrapolated,
  source Pr bounds remain unknown and thickness has one tested ratio only.
- No universal arbitrary-clearance validation, calibration or default dispatch change.

See [the provider guide](twisted_tape_chakroun1995.md).

---

### v0.9.2 — Rectangular-finned elliptical engineering baseline (implemented)

- Individual rectangular transverse fins on an existing elliptical tube.
- Exact physical surface accounting and deterministic 2D fin conduction.
- Physical h -> eta(h) -> effective area in the common resistance network.
- Zhao-2017 Eq.20 physical h and Eq.19 f with inferred diameter and explicit
  reconstructed passage normalization. Dry Rating/Simulation uses the common
  network and a finite source-domain pressure estimate, not a certified
  bank-only irreversible loss. No circular fallback or hidden calibration.
- Source N=6–10; other positive counts calculate with extrapolation warnings.
  Optional strict mode rejects out-of-domain cases. Simplified-fin warnings
  and one neutral h/pressure correction hook retain visible provenance.
- Explicit FD laminar H1 and confocal wall models support the internal ellipse
  path. Turbulent/developing internal ellipse and tube-sheet loss models remain
  outside the supported normal path.
- Contact resistance, outer-edge convection, nonuniform h, variable k,
  radiation, 3D conduction and wet rectangular fins remain future variants.

See [the public foundation guide](rectangular_finned_ellipse.md).

---

### v0.7.6 — Parallel Air-Side Steam-Zone Coupling

**Delivered scope:**

- sequential steam/condensate thermodynamic zones coupled to geometrically
  parallel crossflow-air branches with one common outside inlet;
- bounded iteration between required zone area fractions and outside-air
  flow fractions, with explicit convergence and energy-closure diagnostics;
- preserved whole-bank face velocity, outside correlation and existing local
  steam-side heat-transfer correlations;
- energy-consistent mixing of the branch outlets into the global outside
  outlet state.

This remains a global multi-zone 0D model; it does not add falling-film,
drainage-hydraulic, row-wise or longitudinal 1D resolution.

---

### v0.7.5 — Wet Circular-Finned Outside Condensation

**Delivered scope:**

- H2O condensation from a gas mixture with a non-condensable dry carrier on
  the exposed primary/root cylinder and circular annular fins;
- a deterministic nonlinear radial finite-volume fin field with dry,
  partially wet and fully wet states, both faces and the physical fin tip;
- independent primary/fin sensible duty, latent duty and condensate splits,
  with authoritative whole-side mass and energy closure;
- preserved welded-fin and continuous-root/contact topology, including the
  v0.7.2 contact-input precedence and unchanged legacy dry route;
- Simulation, Rating and `PhaseChangeMode.AUTO`, with the existing
  `PhaseChangeMode.DISABLED` dry-result warning behavior;
- typed wet-surface state, temperature, wet-area, iteration, residual,
  assumption and warning diagnostics;
- an explicit dry/reference-only finned-bank pressure drop during active
  condensation; wet pressure-drop support remains false;
- a regime-independent `PhaseChangeMode.AUTO` result contract: dry and
  near-onset are valid converged regimes (`active=False` is not a failure),
  the returned `Q_sensible`/`Q_total` always equal the real exchanger duty,
  and a wet-fin solve that converges to zero net condensate near onset
  returns the exact dry result with a diagnostic warning instead of raising.

This is a global 0D extension. It does not add row-wise, longitudinal or
circuit-wise thermal marching, and `n_passes_transverse` is not thermal
segmentation. A cold endpoint / dry bulk-mean mismatch uses the declared
linear 0D endpoint wet-zone fallback, not a spatial temperature map. Formed
condensate is assumed to drain completely from the modelled gas phase. The
v0.10.0 post-convergence assessment estimates local drainage, retention and
release independently; it does not feed inventory back into this thermal
balance. Universal flooding/bridge rupture, outlet carryover, re-evaporation,
frost/ice, acid dew point, multiple condensables, flow maldistribution and
condensate-film thermal resistance remain excluded.

---


### Further research scope

Qualified local condensate management and wet-pressure scenarios are implemented
in v0.10.0. Their unresolved mechanisms and other topics in this section remain
unassigned to a release number or implementation order.

#### Condensate management

- dynamically coupled film retention and drainage
- outlet carryover mass fraction and re-entrainment after impacts
- re-evaporation
- bridge formation/rupture, film-wave shedding and local re-deposition

These effects are strongly geometry-dependent (bundle layout, fin joints and
drainage path) and require a dedicated liquid-inventory model beyond the
implemented wet thermal surface response and the independent v0.10.0 local
engineering scenarios.
The current 0D model continues to explicitly assume full condensate drainage
where that assumption is documented.

#### Freezing / frost / ice

- freezing and solid-water deposits remain deferred
- implementation can be before or after the 1.x line
- current explicit `unsupported` diagnostics remain the intended behavior

#### Acid dew point and multiple condensables

- keep acid-dew and multiple-condensables scope visible in the roadmap
- diagnostic acid-dew-point evaluation can be performed outside KalKalori
  core (for example in a separate tool or orchestrator)
- KalKalori may later accept an externally computed limiting temperature and
  compare it against wall temperature
- full acid condensation, liquid-phase chemistry and corrosion are outside
  current planned core scope

#### Phase-change hydraulics

- two-phase pressure-drop modelling and further hydraulic-accuracy upgrades
  remain future work
- no release number or order is assigned; implementation can be before or
  after `v1.0.0`
- dedicated hydraulic models remain separate from the thermal core
- KalKalori should provide thermodynamic states needed by hydraulics, including
  phase, vapor quality, mass flux, pressure and enthalpy
- coupled thermal-hydraulic iteration should be managed by an orchestrator
- absent two-phase pressure-drop support remains explicit. Active wet-finned
  condensation may expose the existing dry-bank value only when labelled as a
  reference, never as an approximate actual wet pressure drop

**Out of scope for the whole v0.6.x line:** corrosion and material
selection remain outside the solver's scope.

**Outside planned scope:** pure-steam condensation outside tubes.


---

### v0.8.x — Tube-Side Enhancement / Turbulators (complete)

The `0.8.x` development line is complete with `v0.8.8`. Its delivered scope
includes:

- the tube-side enhancement provider architecture and public/open models;
- the wet-coil provider architecture and wet Simulation/Rating;
- the optimized BareTube wet numerical path;
- independent inside/outside thermal fouling resistance;
- a generic external/private provider boundary with a shared operation
  deadline, independent wall requirements and explicit fatal failures.

Private implementations remain outside the public distribution. Direct
distributed pressure-gradient results remain deferred until a demonstrated
need cannot be met by documented equivalent friction/reference normalization.

**Included in v0.8.0:**

- a coherent tube-side enhancement provider for distributed heat transfer
  and friction, with provider-owned reference geometry and wall corrections;
- classical continuous, full-length twisted-tape inserts in circular tubes,
  based only on independently reproducible, freely accessible literature;
- single-phase Rating, Simulation, thermal iteration, hydraulic diagnostics
  and applicability reporting;
- externally supplied enhancement providers without proprietary equations
  in the GPL core.

The public source freeze selects the laminar single-tape specialization of
Yang et al. (2020) for liquid heating only; see
[the source audit](twisted_tape_manglik_bergles.md).
The [provider guide](tube_side_enhancements.md) describes usage, external
integration and the narrow geometry/operating limits of the public model.
Transition, turbulent, gas and liquid-cooling support are outside this
selected model.
Paywalled literature, manufacturer data,
proprietary correlations and licensed software belong in external/private
providers, supported by the open generic interface.
Insert-specific local losses, phase change inside enhanced tubes and
proprietary implementations are excluded from this stage.

This provider scope is specific to tube-side enhancement devices.
The generic clearance-composition API is included; a verified built-in
finite-width clearance correlation remains future work.

**Included in v0.8.1:**

- **Public open-secondary twisted-tape comparator.** Implemented the
  paired correlations reproduced by [Rossi et al. (2017)](https://doi.org/10.1088/1742-6596/923/1/012033)
  through the existing generic enhancement contract. Rossi is the implementation
  authority; Agarwal & Raja Rao (1996) is historical attribution. This release
  replaces the pychemqt backend proposal following its implementation review.
  Thermal properties use the existing fluid backend at the mean of bulk and
  iterated wall temperatures; hydraulic states retain local bulk properties.
  See [provider semantics](twisted_tape_rossi2017.md).
  Selection is explicit, with source and extrapolation diagnostics and
  no AUTO activation. The correlations represent nominal-tape sensitivity;
  real width and clearance are not represented by these correlations.

**Included in v0.8.2:**

- **Inaba1994 wire-coil insert.** The public release includes the coherent
  primary-source `P/e > 10` subset: Eq. (7) distributed friction and Eqs.
  (10)/(11) heat transfer, with film properties, source hydraulic diameter,
  Fanning-to-Darcy conversion and source-area normalization. No second model
  is included. García 2005/2007 remains pending source completion; Bas &
  Özceyhan remains pending source-definition closure; Zimparov remains pending
  methodological closure.

**Included in v0.8.3: wet-coil providers:**

- Elmahdy-Mitalas is the public default for Simulation and area-based Rating.
  Rating sizes `A_required` / thermal area scale only; installed hydraulics
  always use installed geometry.
- `BulkMeanAnalogyWetCoilProvider` restores the historical bulk-mean model
  through explicit Simulation-only selection; it does not support Rating.
- Selection uses direct provider objects. `wet_coil_provider=None` retains
  the Elmahdy default. Unsupported explicit selections raise a controlled
  error; provider failures never trigger silent fallback.
- External implementations may use the public contract without registration,
  discovery or string-based selection and are outside the distribution.
  See [the provider API](wet_coil_providers.md).

The v0.8.3 validation passed all 1487 public tests and 17 required engineering
cases in seven notebook representatives. Model applicability and wet
pressure-drop limits remain as documented.

---

### v0.8.7 — Thermal Fouling Resistance

**Delivered scope:**

- independent inside/outside area-specific thermal fouling resistance inputs;
- dry and wet Rating/Simulation, bare and circular-finned thermal circuits,
  Legacy wet Simulation and tube-side condensation/evaporation support;
- explicit resistance and area-basis diagnostics, with installed geometry
  retained for heat-transfer correlations and hydraulics.

Missing, `None` and zero inputs retain the clean thermal circuit. Deposit
growth, roughness changes and hydraulic blockage remain outside this model.
See [thermal fouling conventions](thermal_fouling.md).

---

### v0.8.8 — Generic External Provider Hardening

**Delivered scope:**

- optional immutable tube-enhancement operation context with one monotonic
  deadline shared by repeated/nested Rating and Simulation evaluations;
- optional `requires_wall_state` independent of property-reference selection,
  including representative wall properties at hydraulic quadrature nodes;
- fatal selected-provider failures propagate through endpoint probes;
- separate-package synthetic contract coverage, retaining direct objects,
  absolute HTC, normalized friction and private session/configuration state.

No new physical correlation or proprietary integration is included. Optional
numerical wall-envelope nonconvergence keeps its diagnostic policy. See
[the public provider guide](tube_side_enhancements.md).

---

### v0.9.0 — Smooth elliptical tube foundation (implemented)

The first regular non-round family provides a true mathematical ellipse with
independent inner/outer semi-axes, exact perimeter/area/hydraulic diameter and
crossflow projection. Supported standalone physics comprises fully developed
smooth laminar Darcy friction, fully developed H1 internal heat transfer and
explicit exact confocal wall resistance. Model diagnostics retain assumptions
and public provenance; circular-only paths reject ellipse geometry explicitly.

Automatic bare-ellipse-bank Rating/Simulation remains unsupported because
validated outside HTC and hydraulic models are unavailable. This milestone
does not enable fins, inserts, phase change, wet ellipse, T/H2, or
developing/turbulent ellipse flow. See [the foundation guide](elliptical_tubes.md).

### v0.9.1 — Topology-aware dry counter-crossflow (implemented)

Canonical integer AUTO pass groups use equal-UA crossflow sections in
countercurrent series, with full serial capacity rates and complete mixing
between sections. Explicit legacy arrangements remain authoritative. Physical
row numbering is separately selected by `row_parity_mode`; `reset` preserves
legacy geometry and `continuous` follows the whole bank. Dry results report
the selected law, section/mixing assumptions and derived equivalent F.
See [the thermal topology guide](thermal_topology.md).

Weighted / unequal-section counter-crossflow is future scope: specify
`UA_j = weight_j * UA_total`, `sum(weight_j) = 1`, solve connected port
balances, and numerically invert that same forward solver for Rating.
Weights must follow an explicit section-UA map, with independent matrix and
forward/inverse verification. No fractional-N or averaged-F heuristic is
planned. Wet coupling is now covered by the qualified v0.9.12 physical-section
path below; exact individual tube circuit maps remain a separate extension.

### v0.9.12 — Phase-change counter-crossflow (engineering preview)

Physical section geometry/state propagation, countercurrent interfaces,
thermal-only local transport, exact property reuse, known/unknown coolant-flow
Rating, required area below/above installed area, independent installed
Simulation and linked-state reporting are retained. Bare-tube BulkMean sections
are ENGINEERING_ESTIMATE. Circular-fin partial-wet sections require separate
experimental authorization; validated wet topology accuracy is outside scope.

The necessary passive/drained internal-pinch preflight rejects impossible
compatible temperature targets before inversion. Elmahdy remains the default;
its global counterflow thermal approximation for active multi-section AUTO
requires `allow_wet_counterflow_approximation=True`. Exact dry AUTO, explicit
legacy paths and all hydraulic/provider policies remain in force.
See [scope](phase_change_sections.md) and
[verification](validation/v0.9.12_engineering_preview.md).

### Later v0.9.x — Further regular non-round models

Candidate milestones, subject to complete public provenance and validation:

- T and H2 internal thermal boundary conditions;
- developing and turbulent internal flow;
- a restricted standalone isolated-ellipse outside provider;
- validated finite tube-bank HTC and pressure-drop models;
- additional explicitly defined non-round families.

An isolated-cylinder provider cannot establish bank applicability. Each model
must retain its own geometry, reference dimension/velocity and validity limits.
These milestones have no promised dates or selected production correlations.

---

### Later v0.9.x — Non-Standard Tube Geometries (Empirical / Provider-Based)

**Goal:**
Enable geometries whose performance cannot be described by the regular smooth
tube families and must be supplied through empirical or provider-based data.

**Intended for:**
* flattened and other non-standard tubes
* proprietary tube profiles
* externally supplied empirical correlations or performance data

**Scope:**
* generic tube-performance provider interface supporting both integrated and
  externally supplied data
* support for externally computed, tabulated or curve-fitted heat-transfer
  and/or pressure-drop performance as an alternative to internal correlations
* applicability/validation boundaries for externally supplied data
* continued separation between the open-source core (interfaces, mechanisms)
  and optional commercial modules (licensed datasets)

---


## v0.10.x — Thermo-Hydraulic Model Consolidation

Consolidate existing 0D models and their thermal/hydraulic interfaces before
production release. v0.10.0 implements the qualified local condensate assessment
described below. Distributed wet-surface transport belongs to 2.x development.

### v0.10.0 — Condensate Management & Wet Hydraulics

Explicit opt-in and engineering authorization add an assessment after accepted
Rating/Simulation convergence. Independent mechanisms cover planar-film loading,
signed shear and drainage branches; contact-line motion with directional gravity;
specified-neck release; separately selectable settling drag laws and transport;
and static capillary/bridge helpers. Geometry-aware presets supply declared
dimensions and compact sensitivity alternatives. Qualified pressure scenarios
change a separate irreversible-loss estimate while preserving native pressure
and signed acceleration. Thermal duty, coefficients, vapor removal and energy
accounting remain unchanged. See [model scope](condensate_management.md) and
[verification](validation/v0.10.0_condensate_management.md).

Automatic bridge formation/rupture, normal sessile lift-off, film-wave shedding,
an outlet carryover fraction and universal wet-bank pressure validation remain
unclosed. Missing geometry produces controlled unassessed mechanisms.

Further research and implementation candidates, subject to source audits:

- Fouling-layer thickness and roughness.
- Effective fouled flow geometry and pressure drop.
- Consolidation of existing 0D wet-surface models.
- Validation and broader geometry coverage for wet-surface hydraulics.
- Coupled condensate film and drainage.
- Condensate outlet carryover and post-impact re-entrainment.
- Normal detachment and film-shedding velocities.
- Bridge formation, stability and rupture between fins.
- Numerical robustness, performance and validation.

Each candidate requires documented assumptions, source applicability and
independent verification before implementation can be claimed. These items
are not guaranteed model capabilities. Current unsupported diagnostics,
provider defaults and model qualifications remain authoritative.

---

## v1.0.0 — Production-ready 0D Engineering Engine

Mandatory release preparation before v1.0.0 includes repository and
private-workflow cleanup, a confidentiality audit and Git history remediation.
This work remains outstanding; it was not part of the completed v0.9.7–v0.9.12
implementation and verification or the v0.10.0 assessment. Existing private evidence must be preserved
through that preparation.

This release marks the **maturity of the 0D modelling approach**.

**Declaration:**
> KalKalori 1.0 provides reliable, validated 0D heat exchanger calculations
> within documented applicability limits.

**Characteristics:**
- stable core API
- documented assumptions and limitations
- validated correlations
- suitable for academic, engineering, and commercial use

---

## v1.x.x — Continued production 0D engine development

Continue maintaining and extending the production 0D engine within documented
applicability limits, with API compatibility, numerical robustness, performance
and validation considered for each change.

---

## v2.x.x — Distributed Thermo-Hydraulic Engine

**New physical paradigm.**

**Scope:**
- axial segmentation
- local temperature and property variation
- dry/wet coil regions
- series, parallel, and longitudinal arrangements
- iterative solvers (row-wise / segmented industrial heat-exchanger capability)

**Impact:**
- breaking API changes
- fundamentally new solver architecture

### Distributed wet-surface research

Develop a common local radial-surface response coupled to conservative heat,
moisture and coolant transport, with its own explicit provider identity. The
complete independent prototype and diagnostic evidence are preserved separately
for future 2.x development; they are research evidence, not v0.9.12 production
physics.

Required research and verification:

- Crossflow mixed/unmixed and counterflow opposite-end boundary conditions.
- Local condensation onset and integration over actual surface temperatures.
- Moisture depletion, latent feedback and local condensate drainage enthalpy.
- Variable thermophysical properties with consistent enthalpy references.
- Mass-transfer basis, humidity-ratio versus mass-fraction normalization,
  Lewis analogy and Stefan-flow audit.
- Adaptive wet-front integration, mesh convergence within a fixed physical
  circuit and independent numerical references for both topologies.
- Independent experimental validation and quantified applicability/uncertainty.

A frozen dry-field condensation quadrature is insufficient: heat and moisture
feedback must update the bulk states from the same fluxes. The conservative
prototype closes balances and approaches the dry reference, but near-onset
condensation remains sensitive to spatial refinement. No offsets, fitted
coefficient changes or forced topology ordering are proposed. Existing
BulkMean and Elmahdy physical coefficients remain unchanged in v0.9.12.

---

### v2.x.x — Supercritical Fluids

Initial target: **pure supercritical CO₂ inside smooth circular tubes**.
Supercritical water may follow later using the same architecture.

Full sCO₂ exchanger rating is intentionally deferred until the segmented
solver is available. Thermophysical properties can vary very strongly near
the pseudocritical temperature, and an accurate property backend (e.g.
CoolProp/HEOS, with optional REFPROP) can give accurate properties at an
individual state — but that does not solve the limitation of representing
a whole exchanger with one 0D mean state. A heat exchanger may cross the
pseudocritical region while its mean bulk temperature remains far from it,
and dedicated supercritical heat-transfer correlations require meaningful
local bulk and wall states. Local `p-h-T` states, wall temperatures and
property evaluation are therefore handled segment-by-segment rather than
as a single 0D approximation.

**Expected scope:**
* local `p-h` thermodynamic state tracking
* CoolProp/HEOS property backend, with optional REFPROP
* pseudocritical-temperature detection and pseudocritical crossing
* local bulk/wall properties
* dedicated public supercritical smooth-tube correlations
* adaptive refinement/segmentation where property gradients are large
* later consideration of acceleration and buoyancy effects

---

## Summary

KalKalori development prioritizes:

1. **Trustworthy numbers**
2. **Clear physical assumptions**
3. **Extensible architecture**
4. **Clean separation between open core and commercial extensions**

The path from `v0.x` to `v1.0.0` is about **accuracy and confidence**.  
The `v1.x.x` line continues production 0D development.
The `v2.x.x` line adds **distributed thermo-hydraulic modelling**.
