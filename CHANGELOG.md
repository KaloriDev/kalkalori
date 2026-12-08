# Changelog

All notable changes to KalKalori are documented in this file.

The project follows **Semantic Versioning (SemVer)**:
`MAJOR.MINOR.PATCH`.

## [0.10.0] - Unreleased: Condensate Management & Wet Hydraulics

- Corrected automatic vertical bare-tube drainage to use a declared full
  effective axial-length hypothesis for either axial sign. Explicit path
  overrides remain authoritative; horizontal paths and fin-face drainage are
  retained, while unresolved/inclined bare paths need independent inputs.
- Qualified normal STAGGERED circular solid-fin banks with two to four rows
  for an explicitly authorized Genić unity-row engineering approximation.
  Original row-law uncertainty, non-conservative status and combined taper
  limitations are reported. Strict source use, one-row banks and changing gas
  mass remain rejected; N>=5 numerics and INLINE AUTO are retained.
- Added an explicitly selected and authorized 0D condensate assessment after
  accepted Rating/Simulation convergence, with separate required/installed area
  semantics. Disabled behavior and native thermal, composition, drainage-energy
  and pressure results remain unchanged.
- Added planar-film loading, signed shear, drainage branches, geometric capacity
  and qualified steady inventory; contact-line motion with directional gravity;
  specified-neck whole-drop edge release; and independent released-drop transport.
- Added declared capillary-size/wettability/exposure presets and compact
  alternatives, measured overrides, geometry/physical-orientation adapters and
  explicit missing/inapplicable-mechanism results. Scenario extrema are not
  confidence intervals or safety bounds.
- Preserved separately selectable Schiller–Naumann Re<1000 transport and the
  extended-sphere branch. Transition gaps, creeping-flow eligibility and
  reference-air rain restrictions are explicit. Added analytical capillary,
  specified-bridge and projected-blockage helpers.
- Added separate opt-in fixed-K area, qualified ideal laminar-channel and
  explicit extra-loss pressure scenarios. Only resolved irreversible loss is
  changed; native signed acceleration and pressure-scope contracts are retained.
- Added public `core.condensate` input/result contracts, assessment helpers and
  pure reporting fields. Rating and Simulation accept optional condensate
  selection and separate engineering authorization; existing calls keep the
  disabled path. Selected wet pressure remains a separate qualified scenario.
- Added pure report fields, a manufactured example, 71 initial independent synthetic
  test cases and the [model guide](docs/condensate_management.md) with
  [verification and mechanism decisions](docs/validation/v0.10.0_condensate_management.md).
- Added 34 focused synthetic pre-merge cases for axial drainage and qualified
  short banks; see the [correction checks](docs/validation/v0.10.0_premerge_corrections.md).
- Included the public test reference data in distributions and declared
  GPL-3.0-only package metadata; runtime dependencies are unchanged.
- Normal sessile lift-off, automatic bridge formation/rupture, film-wave shedding,
  outlet carryover fraction and universal wet-bank validation remain unresolved.
  Existing hydraulic fixture limitations and the mandatory confidentiality/Git
  history cleanup before v1.0.0 remain open. No new runtime dependency is added.

## [0.9.12] — 2026-12-04 — Phase-change counter-crossflow engineering preview

- Added physical longitudinal-section partitioning, explicit caloric boundary
  states and countercurrent enthalpy-interface iteration with independent
  local/global water and energy acceptance gates.
- Added opt-in outside-condensation section composition for Bulk-Mean and
  compatible external wet providers, with representative 2, 3, 6 and 12-section
  verification. Explicit legacy arrangements keep their
  existing execution paths. The dry equal-UA topology is unchanged.
- Added thermal-only local transport, exact operation-local property reuse,
  required-area inversion below/above installed area and coupled unknown
  sensible-coolant flow Rating on unchanged hydraulic geometry,
  section diagnostics and a resolved gas outlet state. Undefined wet scalar
  U/UA/EMTD/F quantities are identified explicitly.
- Qualified explicit bare-tube BulkMean section transport as ENGINEERING_ESTIMATE.
  Circular-fin sections require separate experimental authorization and retain
  the partial-wet aggregation limitation.
- Added `allow_wet_counterflow_approximation=True` for eligible active Elmahdy
  multi-section AUTO: the existing global counterflow thermal solver, with
  requested/effective topology diagnostics and unchanged installed hydraulics.
  Without authorization the active AUTO guard remains. Exact dry AUTO and
  explicit legacy selections are preserved.
- Added a necessary passive/drained condensation internal-pinch preflight for
  compatible prescribed temperature pairs with native liquid-water coolant.
  Nonoverlapping coolant mass bounds raise PhysicalInfeasibilityError before
  nonlinear inversion. Passing the bound does not establish feasibility.
- Preserved whole-bank dry-reference hydraulic provider policies and native
  variable-mass applicability guards; no wet pressure-drop model was added.
- Kept sensible-water interface searches on the configured IAPWS/CoolProp
  liquid domain, including native PT saturation ambiguity; retained wall-domain
  rejections with explicit diagnostic bounds.
- Corrected bare crossflow wall-mean containment to use extrema of its native
  uniform-source transport field, independently verified by local stream
  integration. The two-point wet-area proxy and physical tolerances are unchanged.
- Retained distributed wet-surface research and its prototype for future 2.x
  development with its own future provider identity. Simplified, defensible
  0D closures may be considered in the 0.10.x consolidation backlog, subject
  to source audits and validation. Existing wet physical coefficients are unchanged.
- Engineering preview scope and verification are documented in
  `docs/validation/v0.9.12_engineering_preview.md`; no industrial wet accuracy
  or validated wet topology ordering is claimed.

## [0.9.11.1] — 2026-12-02 — Wet Hydraulic Policy Propagation

- Fixed outside hydraulic provider policy propagation during native and legacy
  wet-coil hydraulic refreshes.
- Preserved explicit engineering authorization and rejection through nested
  phase-change calculations.
- Added regression coverage for dry and condensing operating regimes.

## [0.9.11] — 2026-11-28 — Extended-Surface Airside Hydraulics

- Verified the existing Genić 2006 equations, reference definitions, row
  normalization and explicit limits against the primary publication. Raw
  calibration data and complete joint calibration coverage remain unavailable.
- Added explicit `genic2006_staggered_tapered` and `genic2006_inline_tapered`
  engineering options. Exact linear-taper passage, surface and metal volume
  feed the unchanged empirical equations; strict source mode rejects taper.
  Existing constant-fin selectors and arithmetic remain unchanged.
- Changed circular individual solid-fin STAGGERED hydraulic AUTO to Genić
  within its supported scalar domain. Engineering extensions require explicit
  authorization. If no preferred model is applicable, AUTO raises an error
  without falling back to a reference model. Existing calculations using
  STAGGERED AUTO can therefore produce different pressure losses or require
  explicit authorization. Robinson–Briggs remains explicitly selectable
  with unchanged equations and numerical behavior. INLINE AUTO is unchanged.
- Added requested/resolved hydraulic provenance and corrected known non-air
  source warnings in Briggs–Young and Robinson–Briggs dispatch. Thermal
  equations, separate acceleration and external-loss accounting are unchanged.
- Retained Frass Eq.191 as INLINE AUTO after a targeted source and sensitivity
  review. Corrected its selection metadata to expose unresolved applicability
  and pressure scope even for constant fins; coefficients and pressure results
  are unchanged. Added independent synthetic pitch and geometry sensitivity
  regressions; see the [INLINE guide](docs/inline_round_finned_hydraulics.md).
- Retained Nir as a deferred public candidate after secondary-source recovery
  left normalization, measurement scope and joint applicability unresolved.
  Archived the ESCOA STAGGERED hydraulic candidate. Restricted formulations
  and experimental implementations remain excluded from the public package.
- Added independent synthetic geometry, pressure and Rating/Simulation
  regression checks. See the [method guide](docs/genic2006_finned_hydraulics.md)
  and [comparison and validation record](docs/validation/v0.9.11_extended_surface_hydraulics.md).

## [0.9.10] — External Outside Thermal and Hydraulic Providers

- Standardized fin surface identifiers as `circular_fin`, `serrated_helical_fin`,
  `rectangular_fin` and `continuous_plate_fin`, retaining enum member names and
  legacy string input aliases. Numerical models and results are unchanged.
- Added independent typed dry outside providers to `BareTubeHeatExchanger`,
  Rating, Simulation, wall iteration and dry outside helpers. Requests retain
  the actual geometry, layout, physical dimensions and fluid properties;
  providers own their applicability and reference quantities.
- External thermal results supply physical film HTC before the existing fin
  solver, contact, wall, fouling and overall U/UA resistance network.
- Added explicit bank-only, loss-with-entrance/exit, complete-static and
  unresolved-engineering pressure scopes. Acceleration is added once only to
  declared irreversible losses. Non-bank scopes reject additional local paths.
- Engineering and unresolved-scope estimates require explicit policies and
  visible limitations. Invalid outputs fail without provider substitution.
- Preserved built-in selection and Zhao2017 source restrictions. The generic
  boundary adds no public SHIFTED correlation and validates no private model.
- Added synthetic integration examples and regression coverage. See the
  [provider guide](docs/external_airside_providers.md) and
  [validation record](docs/validation/v0.9.10_external_outside_providers.md).
- Added intrinsic rectangular-fin geometry snapshots, explicit unavailable
  minimum-flow-area reasons, and separate thermal/hydraulic reference states.
  Provider reference flow area/basis remains distinct from frontal/minimum area.
- Added separately authorized elliptical rough-wall distributed friction:
  smooth Jones/Prandtl law times a normalized Colebrook ratio. Exact smooth
  results and regime guards remain. Smooth Yang HTC on a rough wall needs
  its own approximation permission. No rough HTC or ellipse fitting law is
  claimed; see the [assessment](docs/elliptical_roughness_and_reporting.md).

## [0.9.9] — Water/Steam Rating API Consistency

Implemented in `7fed860`, with validation in `e90c941`, and merged to main
by `197c4f1`. Package metadata was subsequently reconciled to this completed
development. No tag or publication date is assigned by this correction.

- Added unknown tube-side water mass-flow closure for heating/evaporation
  Rating from an independent duty and an explicit outlet enthalpy, quality
  or unambiguous temperature: `m_dot = Q / (h_out - h_in)`.
- Propagated a separate resolved input through zones, mass flux, HTC, area,
  energy balance, diagnostics and optional Simulation without mutating caller
  inputs. Known-flow behavior and the condenser's saturated-liquid default
  are preserved.
- Added explicit underdetermination/direction diagnostics, public regression
  coverage and the [capability audit](docs/validation/v0.9.9_water_steam_rating_api_audit.md).
  Existing correlations, provider/orientation guards and physical limits remain.
- Retained the explicit evaporation outlet requirement, known outside flow,
  canonical water-state validation and rejection of effectiveness-only closure.
  No two-phase hydraulics, outside water phase change or new physical regime
  was introduced.
- Recorded the historical full public receipt of 2916/2916 passing tests and
  the two original private boiler checks in the linked audit. This is API and
  numerical evidence within existing models, not experimental validation.

## [0.9.8] — Wet-Coil Closure & Numerical Robustness

Implemented after merged v0.9.7 base `2539094`; production changes were complete
at `c77afe1`, with final tests at `c54edeb` and validation at `a36465d`.
This entry recovers the completed work from Git history and its original
validation records; no release/publication date is inferred.

- Replaced the selected Bulk-Mean arithmetic transport closure with analytic
  uniform-source area means for counterflow, cocurrent and outside-mixed
  crossflow. Shared finite-enthalpy caloric increments and compatible wall
  references recover the dry limit of its coupled wet calculation.
- Bounded wet-gas enthalpy/humidity inversion and coolant phase states, relaxed
  conserved variables before inversion, and added admissible-step backtracking
  and a bounded residual fallback. Classified inversion/stagnation errors retain
  diagnostics; inadmissible historical supersaturated results are rejected.
- Reused exact thermodynamic/property states and safeguarded continuation in
  native finned inverse Rating. Repeated original known-flow and joint
  area/flow tests pass the unchanged 300-second operation budget and accuracy
  gates; no approximate-fidelity model or correlation fit was introduced.
- Added closure, onset, high-NTU, inversion and native-reuse regressions.
  Reconciled 2876 unique public tests to passing evidence after the documented
  corrections, preserving the initial seven failures and later receipts.
- Preserved the default Elmahdy provider and existing physical applicability.
  Uniform-source/0D assumptions, incomplete predictive experimental validation,
  unsupported wet hydraulics, liquid retention/carryover and distributed
  circuitry remain. Archived private validation caveats remain documented.

See the [implementation and acceptance record](docs/validation/v0.9.8_wet_closure_numerical_patch.md),
[test receipt](docs/validation/v0.9.8_test_summary.json) and
[metadata reconciliation](docs/validation/release_metadata_reconciliation_v099.md).

## [0.9.7] — Wall and surface-temperature consistency

- Corrected topology-paired 0D wall/exposed-surface envelopes, independent
  representative means, and fin/contact/fouling temperature semantics.
- Applied compatible interface temperatures to Bulk-Mean wet-area, saturation,
  latent-heat, condensate-drainage and achieved-duty calculations; retained
  provider-specific native Elmahdy profiles and formulations.
- Replaced `LegacyBulkMeanWetCoilProvider` with
  `BulkMeanAnalogyWetCoilProvider`, identity `bulk_mean_analogy`, without a
  compatibility alias. Elmahdy–Mitalas remains the default.
- Updated shared case-study tables and spreadsheet reporting to consume surface
  definitions and provenance while preserving achieved-duty and UA meanings.
- Recorded model-consistency consequences while preserving existing Elmahdy
  regression results. Numerical comparisons do not establish experimentally
  proven improvements or evidence of provider superiority.
- Retained 0D/spatial and geometry limits, unsupported wet continuous fins and
  wet hydraulics, historical Bulk-Mean dry/wet sensible-closure discontinuity
  and high-NTU enthalpy-domain limits. A change in sensible closure must not
  be interpreted as latent heat alone. No correlation, tolerance, timeout
  default or applicability was changed to close a failing test.
- Accepted the reproduced baseline 300-second inverse-Rating failure explicitly;
  the prior full public receipt remains 2739 passed / 1 failed. Experimental
  predictive validation remains incomplete.

Local preparation is user-approved; PR, integration and publication are manual.
See [final acceptance](docs/validation/v0.9.7_final_acceptance.md) and the
[integrated review](docs/validation/v0.9.7_integrated_validation.md).

## [0.9.5] - Unreleased: serrated geometry and explicit STAGGERED physics

- Added separate Holfeld source-equivalent flow-area, Hashizume serrated
  efficiency, Holfeld physical-film HTC and native-Eu bank-loss providers.
- Opened explicit dry-air STAGGERED Rating/Simulation through
  `Holfeld2016SerratedStaggeredModel`, with mandatory source segment width and
  the strict intersection of all component domains. AUTO remains unavailable.
- Preserved Phase A geometry while reporting the native source reference
  surface separately. The normal network applies corrected fin efficiency once.
- Recorded source symbol/normalization discrepancies, calibration conventions,
  measured residuals and a qualified Kawaguchi HTC equation comparison.
  Independent matched DP comparison remains unresolved; no release promotion.
- Retained rejection of INLINE complete execution, wet/phase-change routes,
  unsupported kerf/root/contact mappings and all solid-fin substitution.

- Added distinct `SerratedCircularFinnedTube` geometry and
  `SERRATED_HELICAL_FIN` surface routing for constant-thickness, untwisted,
  HF-welded I-foot fins on round tubes.
- Implemented explicitly idealized radial-sector-cut volume, material-density
  fin mass and external geometric surface components. Segment/slit count is
  explicit; segment and kerf tip arc widths have deterministic closure.
- Reused existing core-tube geometry, validation, contact conventions and
  bundle fin-envelope clearance. External area is derived, with no override.
- Added engineering provenance, diagnostics, geometric invariant/audit tests
  and rejection coverage through direct APIs and Rating/Simulation.
- Declared distinct flow-area bases and serrated-efficiency provider contracts
  in Phase A. No solid-fin fallback or correction multiplier is installed.
  Existing solid-fin physics and numerical behavior are unchanged.

See [the geometry and explicit physics guide](docs/serrated_fins.md) and
[Phase B validation](docs/validation/serrated_physics_v095.md).

## [Unreleased]

- Completed the v0.9.6 continuous plate-fin delta audit and documented the
  distinction between implementation completeness, automated verification and
  pending industrial/experimental validation. The experimental opt-in, source
  restrictions and production-release limitations remain in force. See the
  [final audit](docs/validation/v0.9.6_continuous_plate_fin_delta_audit.md).

- Allow Robinson-Briggs 1966 STAGGERED solid circular-finned banks with 1-3 rows
  using the actual row count and an explicit unvalidated short-bank extrapolation
  warning. Existing results and diagnostics for at least four rows are unchanged.

- Added finite continuous plate-fin bundle geometry and an explicit experimental
  dry Wang/Schmidt profile, with separate HTC/pressure contracts, immutable
  correction snapshots and Rating/Simulation/steam propagation. Source and
  experimental validation gates remain open; AUTO and version promotion remain
  unavailable. See [the feature guide](docs/continuous_plate_fins.md) and
  [implementation record](docs/validation/continuous_plate_fin_implementation_2026-10-31.md).

- Added tube-section-independent `TubeBankLattice` identities and explicit
  per-site SHIFTED offsets, with unresolved phase represented without invented
  coordinates. Legacy INLINE/STAGGERED numerical behavior is preserved.
- Reject SHIFTED in conventional automatic HTC/pressure paths and restrict
  Zhao to its conventional-staggered source family. Recovered source figures
  resolve Pt/Pl and ROW/COLUMN coordinates; a named Zhao2016 COLUMN preset
  records SHIFTED geometry without enabling Zhao2017 coefficients. The audit
  distinguishes source coordinates from legacy helper indexing. Equations
  and coefficients are unchanged.
  See the [layout audit](docs/validation/zhao_layout_audit_2026-10-27.md).

## [0.9.4] — INLINE round-finned support and explicit ESCOA STAGGERED

- Added optional explicit `genic2006_staggered` and `genic2006_inline` hydraulic
  providers with native equivalent-diameter and bank-loss bases, domain checks
  and calibration-coverage diagnostics. Genić does not change AUTO. The
  original raw calibration data were not recovered; independent public access
  to the complete reconstruction remains unverified. See the
  [Genić guide](docs/genic2006_finned_hydraulics.md).
- Added explicitly selected `FrassEscoaStaggeredSolidFinProvider`, reproducing
  ESCOA solid-fin Eqs.(60)–(62) from Frass's legal secondary source, including
  the squared row term. It shares qualified property/geometry mechanics and
  mean-fin-temperature coupling with INLINE while retaining separate factors.
  Staggered AUTO remains Briggs–Young; hydraulics are unchanged by this addition.
- Added `FrassEscoaInlineSolidFinProvider`, implementing the ESCOA 1979 INLINE
  solid-fin Eqs. (96)-(98) from Frass's legally accessible 2015 reproduction.
  Automatic circular-finned thermal dispatch selects it for INLINE banks;
  staggered Briggs-Young equations and applicability remain unchanged.
- Coupled physical film HTC to mean fin temperature using the existing annular
  fin model and contact/fouling resistance network. Fin efficiency remains a
  separate operation after physical film HTC.
- Added explicit supplied-property engineering convention, unresolved-source-range
  diagnostics, strict-domain rejection and the source's single-row caveat.
- Continuous root layers use the explicitly qualified gas-facing root-diameter
  engineering mapping in non-strict mode; the metal core diameter and full
  conduction/contact topology remain separate and auditable.
- Linear fin taper uses an explicitly qualified arithmetic-mean thickness for
  ESCOA thermal empirical terms, preserving actual area, blockage and fin conduction.
- Added native-xi `FrassInlineSolidFinPressureDropProvider` (Eq.191), evaluated
  at mean gas state with Eq.190 row treatment for 2..8 rows, explicit Kz=1
  convention above eight, and one-row rejection. Automatic hydraulic dispatch
  selects Frass for INLINE and unchanged Robinson-Briggs for staggered banks.
- Heated normalization is explicitly NOT_APPLIED; partial normalization/loss
  provenance is diagnosed under the accepted non-strict engineering policy.
  Strict mode rejects unresolved required conditions. Acceleration and external
  losses stay separate; no internal Robinson-Briggs conversion is used.
- Original private ECO Rating/Simulation targets completed using the new providers.
  Version updated after implementation, case validation and public regressions
  completed under the explicit conditional engineering policy.

See [the INLINE thermal guide](docs/inline_round_finned_thermal.md).
See [the native INLINE hydraulic guide](docs/inline_round_finned_hydraulics.md).
See [the explicit ESCOA STAGGERED guide](docs/staggered_round_finned_thermal.md)
and [final release validation](docs/validation/v094_release_validation.md).

## [0.9.3] — Chakroun–Al-Fahed laminar twisted tape

- Added public Chakroun–Al-Fahed 1995 laminar twisted-tape provider with
  finite tape-width geometry, paired heat-transfer/friction predictions,
  source-domain diagnostics, and explicit native-Fanning-to-Darcy conversion.
- Uses actual `Ac(W)` for prediction; the printed nominal Eq.11 reading is
  diagnostic only. Eq.17 uses bulk properties and coupled wall viscosity.
- Explicit selection, optional strict source domain, cooling extrapolation
  warning, single-thickness limitation and unknown source Pr range. This
  does not establish direct cooling or arbitrary-clearance validation.
- Public synthetic equation, hydraulic-basis and Rating/Simulation tests;
  existing Yang2020, Rossi2017 and private provider physics are unchanged.

See [the provider guide](docs/twisted_tape_chakroun1995.md).

## [0.9.2] — Rectangular-finned elliptical baseline and conduction

- **Potentially breaking pre-release v0.9.2 semantic correction:** rectangular
  fin width is transverse and height is streamwise. Swap old width/height
  values (including positional and serialized configurations); the physical
  55x26 mm fin now has width 26 mm / height 55 mm. Zhao, projection, enclosure
  and fin meshes preserve the previous physical orientation.
- Simplified automatic elliptical internal dispatch by actual inner-contour Re:
  laminar H1 below 2300, explicit unsupported transition 2300-4000, turbulent
  Yang T from 4000 with existing shape/smoothness guards. Direct advanced
  `EllipticalFlowAssumptions` remains available; normal STAGES omit it.
- Added `EllipticalTube.from_nominal_wall`: 36x14x1.5 mm gives nominal inner
  33x11 mm, an engineering approximation distinct from exact normal offset.
  Nonconfocal tubes are ordinary inputs and internal flow is contour-only.
- Automatic wall selection uses numerical Laplace conduction for general
  contours and exact conduction for confocal contours; forced incompatible
  exact selection still rejects. No flow dimensions or coefficients change.
- Yang source-Re exceedance within the turbulent regime now calculates actual
  Re with `yang2018_re_extrapolation` (bounds and direction); explicit
  `strict_source_domain=True` rejects. The engineering friction upper cap
  is removed with its approximation warning preserved.
- Shared notebook model/provider overrides move from STAGES to CASE `options`:
  `tube_wall_model`, `airside_model`, optional Yang `strict_source_domain`.
  Options are local and do not mutate shared stages. Zhao remains the normal
  rectangular-fin default; baseline correction factors remain 1.0/1.0.
  See [migration guide](docs/elliptical_api_v092.md).

- Added explicitly selected smooth fully developed turbulent ellipse HTC
  (Yang 2018 Eq.18/Table 4), geometry-adjusted Prandtl friction with an explicit
  engineering extrapolation warning, and P1 Laplace resistance between actual
  nonconfocal elliptical contours. Source bounds, model metadata, mesh
  convergence and limitations are documented in
  [the ellipse extension](docs/elliptical_turbulent.md). Existing laminar H1,
  exact confocal and circular selections retain their previous equations.

- Added optional per-fin `fin_turbulator_count` metadata: omitted/None/0 has
  identical physics, and any nonnegative integer is accepted without an
  automatic enhancement law. Positive uncorrected counts remain executable.
- Added generic `MultiplicativeAirsideCorrection` through the existing neutral
  provider contract, with independent positive h/pressure factors defaulting
  to 1.0. Normalized count and actual correction status are visible in results.
- Added frozen `RectangularIndividualFin` / `RectangularFinnedEllipticalTube`
  composition with explicit enclosure, pitch, dimension and material checks.
  Analytical surface accounting distinguishes exposed tube, both fin faces,
  outer edge, buried contact and the elliptical aperture.
- Added independent `ThinPlateFinEfficiency2D` using NumPy/SciPy sparse P1
  conduction, an isothermal elliptical contact and an adiabatic rectangular
  edge. Deterministic body-fitted meshes, measured refinement, area error,
  residual, heat balance and bounded mesh/solution caches are exposed.
- The existing resistance network now evaluates physical h -> eta(h) ->
  effective area. Fin efficiency reduces only the broad-face contribution;
  the physical film coefficient is preserved and edge convection excluded.
- Added `Zhao2017AirsideModel`: source-transcribed Eq.20 supplies physical
  film h, Eq.19 supplies f, and Eq.18 remains a diagnostic only. An inferred
  4A/P diameter and explicit periodic-volume passage reconstruction produce
  velocity/Re and a finite source-domain inlet-to-outlet pressure estimate.
  Pressure scope is typed separately from irreversible bank losses, without
  duplicate acceleration/entry/exit terms or hidden calibration.
- Integrated this dry baseline into normal Rating/Simulation, with current-state
  h -> 2D eta -> effective area coupling. The initial internal ellipse path used
  explicit FD laminar H1 assumptions and confocal wall selection; unsupported
  tube-sheet losses are omitted with a scope warning.
- Source N=6–10 and geometric/Re bounds are diagnosed; extrapolation (including
  N=2/4) calculates with warnings by default. Optional strict mode rejects.
  Simplified fins always carry a source-geometry approximation warning.
- Added one neutral `AirsideCorrectionProvider` hook with positive physical-h
  and pressure multipliers/replacements, visible base/corrected values and
  provenance. Provider failures propagate without fallback.
- No wet rectangular-fin model, source-specific contact resistance, circular/
  smooth-ellipse outside substitute or additional row correction was added.
  Existing v0.9.1 numerical baselines are retained.
- Added analytical geometry, insulated straight-fin, symmetry, convergence,
  energy and network tests. Implementation references are the freely
  accessible primary CET (2020) and CC BY Energies (2021) publications.
  See [scope and source provenance](docs/rectangular_finned_ellipse.md) and
  [numerical validation](docs/validation/finned_foundation_v092.md).
- The historical [free-source closure](docs/validation/finned_ellipse_source_closure_v092.md)
  is preserved. The 2026-10-20 project authorization accepts supplied equation
  transcriptions and explicitly graded engineering reconstruction for this
  baseline; free full-text access to Zhao 2017 is not claimed. See the
  [implementation validation](docs/validation/zhao2017_v092.md).

## [0.9.1] — Topology-aware N-section counter-crossflow

- Added `RowParityMode` / `row_parity_mode`: `reset` preserves legacy module
  numbering; `continuous` counts alternating rows across the physical bank.
  Physical tube count drives areas and tube-side flow independently of mixing.
- Intermediate AUTO pass grouping now selects equal-UA crossflow sections in
  countercurrent series, with complete mixing between sections. The stable
  shared forward/inverse law covers both physical mixed-side capacity branches,
  exact balanced capacities and finite-N reachability ceilings.
- Applied the law consistently to dry Rating, Simulation, thermal iteration,
  direct solve, single-pass Simulation, derating and comparison bridges.
  Explicit legacy arrangement strings and method overrides retain their laws.
- Added dry topology, section/mixing, terminal countercurrent LMTD and derived
  equivalent-F diagnostics without changing EMTD or surface-margin semantics.
- New AUTO topology rejects wet-model candidates and phase-change zone routes
  explicitly; legacy explicit selection remains available. Fin/contact,
  hydraulic and phase-change constitutive models are unchanged.
- Added independent simultaneous port-balance, limiting-case, numerical and
  dry integration coverage. Integer canonical pass grouping is required;
  unequal section UA and physical circuit maps remain future work.
  See [the topology guide](docs/thermal_topology.md).

## [0.9.0] — Smooth elliptical tube foundation

- Added frozen `EllipticalTube` geometry with independent inner/outer SI
  semi-axes, crossflow orientation, exact elliptic-integral perimeters,
  flow/heat-transfer areas, hydraulic diameter and projected dimensions.
- Added explicit fully developed smooth laminar Darcy friction and H1
  internal heat transfer, with caller-declared assumptions and model/source
  metadata. Standalone distributed pressure drop excludes entrance/exit and
  other local losses; no universal ellipse transition criterion is inferred.
- Added explicitly selected `CONFOCAL_EXACT` wall resistance for confocal
  contours under isothermal-surface assumptions. Arbitrary nested elliptical
  walls and a thin-wall approximation remain unsupported.
- Added a common physical geometry contract, shape-aware internal/friction/
  wall boundaries, and applicability guards for circular-only outside-bank,
  insert, phase-change, wet and fin models. Existing circular constructor
  signatures and numerical models are preserved.
- Added independent geometry, momentum/energy and wall checks, source-value
  regressions, circle limits and excluded-interaction coverage. Area-specific
  fouling uses actual ellipse heat-transfer areas.
- General elliptical-bank Rating/Simulation is not supported. Developing or
  turbulent internal models and T/H2 thermal conditions remain deferred. See
  [the elliptical foundation guide](docs/elliptical_tubes.md).

## [0.8.8] — Generic external tube-side provider hardening

- Hardened the structural tube-side enhancement boundary for external/private
  implementations without registration, discovery, inheritance or new runtime
  dependencies. Absolute HTC and Darcy/Fanning reference normalization remain
  unchanged; provider-owned configuration and session objects are retained.
- Added optional immutable `EnhancementOperationContext`, carried in
  `EnhancementInput.operation_context` and supplied through Rating/Simulation's
  `enhancement_operation_context` keyword. One monotonic deadline is shared by
  repeated thermal/hydraulic evaluations, wall/endpoint probes and nested
  Simulation. Omission remains unlimited; checks occur before and after calls.
  Providers must enforce the remaining budget inside their blocking transport.
- Added optional `requires_wall_state`, independent of thermal/hydraulic
  property reference. Required-wall providers receive backend-evaluated
  representative wall properties during initialization, iteration, snapshots
  and hydraulic quadrature without applying their wall correction twice.
- Added generic fatal provider/timeout errors and explicitly propagate provider
  failures and invalid results from endpoint probes. Unsupported and validation
  errors retain ValueError/TypeError compatibility. Optional numerical envelope
  failures keep warning/nonconverged diagnostics; no physical fallback is added.
- Added separate-package external-provider, session-isolation, deadline,
  wall-state and endpoint-failure regressions. Existing enhancement physics,
  smooth-tube behavior, wet solvers, fouling and pressure-drop equations remain
  unchanged. See [the provider guide](docs/tube_side_enhancements.md).
- Closes the planned `0.8.x` line. The next active public line is the `0.9.x`
  non-round/smooth elliptical tube foundation. Direct distributed-gradient
  results remain deferred.

## [0.8.7] — Thermal fouling resistance

- Added independent optional `fouling_resistance_inside` and
  `fouling_resistance_outside` exchanger inputs [m² K/W]. Omitted, `None`
  and zero values retain the clean circuit; negative and nonfinite values fail.
- Included area-converted fouling in dry Rating/Simulation and the solved
  Elmahdy wet surface circuit, influencing condensation and outlet states.
  Preserved optimized BareTube numerics, strict closure and native fallback.
- Supported the gross-area lumped finned thermal path, Legacy wet Simulation
  and tube-side condensation/evaporation resistance stacks. Installed geometry
  and hydraulics remain unchanged; this does not model deposit growth or blockage.
- Added focused area-basis, zero-freeze, hydraulic, dry/wet Rating/Simulation,
  Legacy, finned and tube-side phase-change regressions. See
  [thermal fouling conventions](docs/thermal_fouling.md).
- Private case configuration now defines `fouling_resistance` [m² K/W]
  independently within each case's `inside` and `outside` dictionaries.
  The shared builders, notebook templates and reporting use the selected
  case values without modifying reusable stage geometry. Private notebooks
  and configuration helpers remain outside the package distribution.

## [0.8.6] — BareTube wet numerical performance

- Substantially improved Elmahdy BareTube wet Simulation/Rating performance
  through an optimized exact wet numerical kernel with property reuse, fused
  IF97 derivatives, cold-start initialization and safeguarded region/front
  continuation.
- Wet BareTube Rating now locates solutions with staged approximate search
  followed by a full strict solve. Final physical equations, closure criteria,
  requested solver tolerances, provider selection and installed hydraulics are
  unchanged.
- Retained internal native/reference numerical paths and domain/safeguard
  fallbacks with the same operation deadline. Circular-finned wet optimization
  is outside this change; finned and Legacy routes retain their accepted behavior.
  See [numerical performance and design](docs/wet_numerical_performance.md).

## [0.8.5] — Wet-gas process phase fractions

- Added derived gas/liquid phase mass fractions at inlet, mean and outlet
  to `PhaseChangeResult`. All states use the total inlet process mass,
  including subsequently drained condensate: `(1 + W) / (1 + W_in)` for
  gas and `(W_in - W) / (1 + W_in)` for liquid.
- Mean phase fractions use the solver's stored `W_mid`. Missing humidity
  returns `None`; fractions are not clipped to conceal accounting errors.
  Humidity ratio and remaining-gas component composition retain their
  separate meanings. Pure-water vapor quality is unchanged.
- Preserved wet-gas thermodynamics, provider selection, Simulation/Rating
  behavior, condensate, duty, outlet temperatures and pressure drop.
- Added focused dry/condensing, complementary-fraction, mean-state and
  solved-process mass-conservation regressions.
- Release preparation: 18 focused phase-fraction/reporting checks passed,
  including one Elmahdy and one Legacy integration case with unchanged
  pre-patch duty, outlet temperatures, humidity and condensate. Pure-water
  vapor quality and exported inlet/mean/outlet fractions remain consistent.
  The full public pytest suite is intentionally deferred to final release
  validation according to project policy.

## [0.8.4] — Legacy thermal surface margin

- Extended the explicitly selected historical/bulk-mean
  `LegacyBulkMeanWetCoilProvider` Simulation path to nonnegative thermal
  `surface_margin`. Active thermal areas and parallel conductance are scaled
  by `1 / (1 + surface_margin)` inside the coupled wet solve, including
  sensible/latent duty, condensation and outlet/surface states.
- Installed tube and bundle geometry continue to govern HTC correlations and
  hydraulics; physical lengths, flow areas and installed outside area are
  unchanged. Pressure drop can respond to the changed solved fluid properties.
- Preserved v0.8.3 zero-margin Legacy numerics, Simulation-only support and all
  unrelated applicability limits. `None` still selects Elmahdy for Simulation
  and Rating. Added focused margin/freeze/hydraulic and radial-network checks.
- Distinguished installed/process thermal areas in Legacy diagnostics and
  documented installed `UA_actual` versus active `UA_process`, with no second
  duty derating.
- Release validation: all 1,502 public tests passed, together with Legacy
  0/5/10% margin and coupled-loop regressions, explicit Elmahdy wet Simulation
  and Rating, and dry/provider-boundary checks.

## [0.8.3] — Wet-coil providers and thermal-area Rating

- Added the production source-profile Elmahdy-Mitalas adaptation for bare and
  circular-finned tubes. It is the public default for Simulation and area-based
  Rating, with DRY / PARTIALLY_WET / FULLY_WET on one process-model path.
  Native profile, radial surface, moisture and drained-condensate diagnostics
  retain their declared applicability and equivalent-U/UA reporting basis.
  See [model applicability](docs/elmahdy_mitalas_production.md).
- Added the public direct wet-coil provider-object contract, with typed operation
  support, applicability, provenance, generic surface diagnostics and shared
  operation context. External implementations need no registration, discovery,
  string selection, inheritance or solver-routing changes.
- Restored `LegacyBulkMeanWetCoilProvider` as an explicit historical,
  zero-surface-margin Simulation-only provider. Its historical physics is
  preserved. Omission or `None` selects Elmahdy for both operations.
  Unsupported explicit operations raise `WetCoilProviderUnsupportedError`;
  selected-provider failures never trigger fallback.
- Rating sizes `A_required` / thermal area scale, not a physical required tube
  length. Installed geometry governs hydraulics, including surface-margin cases.
  Wet-film pressure-drop correction remains unsupported; circular-finned wet
  results identify the existing dry-bank reference correlation.
- Added `WetCoilSolverOptions` for energy, mass and outlet accuracy and one
  whole-operation deadline shared by nested trials, reserve evaluations and
  optional Rating Simulation. Defaults remain 1 W, 5e-7 kg/s, 0.01 K and 300 s;
  unlimited offline validation is available through `timeout_s=None`.
- Final validation passed all 1487 public tests and 17 required engineering cases
  in seven notebook representatives. Precision regressions request explicit
  tighter controls while preserving all existing assertions and inputs.
  Private validation datasets and outputs remain outside the distribution.
  See the [provider API](docs/wet_coil_providers.md) and
  [numerical controls](docs/wet_coil_solver_controls.md).

## [0.8.2] — Inaba1994 wire-coil release

### Added and changed

- Added the public `Inaba1994WireCoilProvider` and `WireCoilGeometry` for the
  primary-source `P/e > 10` subset: distributed Fanning friction Eq. (7) and
  heat-transfer Eqs. (10)/(11), coupled through Rating, Simulation and the
  three-point distributed-friction path.
- Added source-faithful nominal-area velocity, film-property Reynolds/Prandtl
  evaluation, source hydraulic diameter and heat-transfer-area normalization.
  Diagnostics retain source and canonical quantities, exact branch selection,
  applicability, limitations and primary J-STAGE provenance.
- Extended the generic enhancement contract with optional hydraulic property
  references and an explicit native-friction reference normalization. Existing
  providers retain bulk hydraulics and a unity normalization.
- Corrected the exact `P/e > 10` branch boundary and retained independently
  declared wall/film hydraulic reference context through both iterative and
  non-iterative Simulation hydraulic refreshes.
- Clarified the public Yang2020 documentation: the provider supports liquid
  heating only and rejects liquid cooling as unsupported.

---

## [0.8.1] — Rossi2017 comparator and thermal property references

### Added and changed

- Enforced provider-declared thermal references through relative and absolute
  clearance composition as well as direct dispatch. A mismatched bulk/film
  result is rejected instead of bypassing the conductivity-reference contract.
- Corrected the Yang2020 guide to describe supplied roughness and differing
  physical length as diagnostically ignored correlation inputs, consistent
  with existing behavior; the hydraulic path retains its physical length.

- Added `Rossi2017TwistedTapeProvider`: public open-secondary reconstruction
  of Rossi (2017) Eqs.9/10 for paired thermal and Darcy distributed friction,
  with explicit extrapolation and unrepresented width/clearance diagnostics.
  Historical Agarwal attribution is not primary-source verification;
  pychemqt is not a backend. See `docs/twisted_tape_rossi2017.md`.
  Real width and clearance remain unsupported by these correlations.
- Added optional provider-declared bulk/wall/film thermal property references.
  Film properties come from the existing fluid backend at the mean of bulk
  and iterated wall temperatures, never averaged transport values. Hydraulic
  nodes can omit thermal outputs while retaining the same friction model.
  Smooth and existing bulk-reference providers retain their defaults.

---

## [0.8.0] — Tube-side enhancements and laminar thermal development

### Added and changed

- The open twisted-tape provider ignores supplied inner roughness with an
  informational diagnostic because its equation has no roughness term;
  provider-owned distributed friction is not corrected a second time.
  Physical tube length is independent of the correlation's heated length.

- Smooth laminar internal flow now uses Hausen mean thermal development when
  a positive heated length is supplied. The constant-wall-temperature and
  bulk-property assumptions are visible in warnings. Calls without length
  retain Nu=3.66; hydraulic path lengths and enhanced-provider physics remain
  separate. See `docs/internal_laminar_thermal_development.md`.

- Added explicit radial/diametral twisted-tape clearance geometry and optional
  public clearance-provider composition. Relative models require documented
  base-geometry selection and compatible correlation IDs; absolute models
  supply their own thermal/hydraulic result without evaluating the base.
  Provenance, applicability, wall conventions and separate local losses are
  preserved. No built-in clearance correlation or AUTO fallback is enabled;
  source-definition gaps are documented in `docs/twisted_tape_clearance.md`.

- Added the standalone open-source `Yang2020TwistedTapeProvider`, using
  Yang et al. (2020) Eqs.21-22 for conventional continuous tape: laminar
  liquid heating, Re 100..1100, Pr 7..900, H/D 2..4, and the studied
  D=12 mm, thickness=1 mm, L=300 mm zero-clearance geometry. Native Darcy
  friction, reference blockage geometry and viscosity correction are
  explicit. Other regimes/geometries raise unsupported errors.

- Added the generic coherent tube-side enhancement contract, explicit
  half-turn twisted-tape geometry, provenance and provider-owned reference
  states. Private literature/manufacturer providers can implement this
  interface without disclosing equations. Existing solvers select the
  smooth-tube model when no enhancement is configured, including the
  laminar thermal-development correction described above.
- Integrated enhancement selection on `BareTubeHeatExchanger` with Rating,
  Simulation (including `iterate=False`), wall-state evaluation, hydraulic
  quadrature and surface margin. Results expose authoritative thermal
  enhancement diagnostics and separate per-point hydraulic reference states.
  Provider gradients affect distributed friction only; local losses and
  signed acceleration keep their existing definitions. Enhanced phase
  change and unsupported operating states raise controlled errors.
- Built-in correlation source policy now requires legally and freely
  accessible material; paywalled correlations remain external-provider sources.
- Verified external alpha-only providers through Rating and both Simulation
  modes, including native Fanning conversion, provider-owned hydraulic
  references, opaque typed metadata, provenance, applicability and warnings.
  Inconsistent thermal/hydraulic model identities and unsupported results
  fail explicitly. No proprietary or manufacturer physics is included.
- Documented the public/external provider contract and current open-model
  limits in `docs/tube_side_enhancements.md`. Preserved the positional order
  of existing `HXResult` fields when appending enhancement diagnostics.
- Added call-local `tube_side_enhancement` selection to Rating and Simulation
  for notebook-created external provider objects. Omission inherits the
  exchanger configuration; explicit `None` selects the exact smooth default.
  Selection leaves the original exchanger unchanged and governs all nested
  thermal/hydraulic evaluations, including the Rating-to-Simulation bridge.
- Exposed solver-owned per-tube base flow area, derived base mass flux and
  total hydraulic length in the generic enhancement input. Added the private
  notebook provider readiness audit and tests of authoritative bulk/wall
  inputs and provider-owned correction without a second smooth correction.

---

## [0.7.10] — Alternating tube counts in staggered rows

### Changed

- `TubeBundle.n_tubes_per_row` remains the sole tube-row-count input but now
  accepts `float` and is normalized on construction: to the nearest integer
  for `layout="inline"`, and to the nearest half-integer (`..., 6.0, 6.5,
  7.0, ...`) for `layout="staggered"`. A half-integer value such as `6.5`
  represents a real alternating `7 / 6 / 7 / 6 / ...` tube-per-row pattern
  via two new derived properties, `n_tubes_per_row_odd` and
  `n_tubes_per_row_even`; `n_tubes_per_row` itself remains their periodic
  average, `(odd + even) / 2` -- deliberately not `n_tubes_total / n_rows`.
- `n_tubes_total` is now computed exactly from the alternating odd/even row
  pattern instead of `n_rows * n_tubes_per_row`, so every total
  heat-transfer area and tube-side flow-geometry quantity
  (`n_tubes_per_pass_effective`, `internal_flow_area_per_pass`, etc.) stays
  exact for an odd `n_rows` staggered bank. `frontal_flow_area` keeps using
  the normalized periodic-average `n_tubes_per_row`, unchanged from the
  existing 0D model.
- When rows partition exactly between multiple longitudinal sections
  (`rows_partition_is_exact`, from circuit topology), odd/even row parity
  now resets to "odd" at the start of every section instead of continuing
  globally across the whole bundle -- each exact section is a repeated
  physical module. For example 3 exact sections of 5 rows each at
  `n_tubes_per_row=12.5` gives `13/12/13/12/13` per section (189 tubes
  total), not a single 15-row global sequence (188). Single-section bundles
  (the default) are unaffected. A non-exact row/section partition falls
  back to the pre-existing global-row approximation, now flagged by a new
  `ALTERNATING_ROWS_NONEXACT_SECTION_PARTITION` warning when it actually
  matters (alternating odd/even counts, non-exact partition, more than one
  section).
- A new `TUBES_PER_ROW_NORMALIZED` warning is raised when normalization
  actually changes the declared input, surfaced through the existing
  `bundle.warnings`/`geometry_warnings` contract alongside the pre-existing
  `FLOW_ARRANGEMENT_AUTO_MULTIPASS_APPROXIMATION` warning.
- Legacy integer `n_tubes_per_row` inputs normalize to themselves for both
  layouts, so every pre-v0.7.10 numeric result (areas, hydraulics, Rating,
  Simulation) is unchanged.

---

## [0.7.9] — Unified surface margin reporting

### Changed

- Rating and Simulation now share the canonical surface-margin definition
  `overdesign_factor = UA_actual / UA_process - 1` and expose the same
  result-level `UA_actual`, `UA_process`, and `overdesign_factor` contract for
  standard reporting.
- `HXSimulationResult.overdesign_factor` now reports the exchanger's physical
  UA margin for the simulated process instead of the historical constant
  `0.0`. The existing Simulation `surface_margin` input remains available and
  continues to control UA derating independently of the canonical result.

---

## [0.7.8] — Tube circuit topology resolution

### Changed

- Non-exact row partitions across longitudinal sections are now accepted and
  represented by `n_rows_per_section_effective` as an effective 0D average.
- Automatic flow-arrangement resolution now derives the global 0D
  `flow_arrangement` from the tube circuit topology.
- Explicit `crossflow`, `counterflow` and `cocurrentflow` arrangement
  overrides remain available and unchanged.
- Standard tube-circuit configuration tests were expanded to cover topology
  validation, AUTO resolution and explicit overrides.

---

## [0.7.7] — Tabulated liquid property provider

### Added

- Added `LiquidPropertyPoint` and `TabulatedLiquidProvider` to
  `core.properties` for manually supplied single-phase liquid properties,
  without requiring CoolProp. One supplied point gives constant rho/cp/mu/k
  at every positive temperature; two or more points interpolate rho/cp/k
  linearly and mu log-linearly versus T. Specific enthalpy is derived by
  exact piecewise-linear-cp integration, with `h = 0` at the reference
  temperature (the single point's T, or the lowest supplied T for 2+
  points). A multi-point query outside the supplied table raises
  `ValueError` instead of silently extrapolating.
- `TabulatedLiquidProvider.full_at()` reuses the existing `CoolPropProperties`
  container (`transport`/`h`/`phase`/`fluid`/`warnings`) as the smallest
  backward-compatible full-state type; no new generic full-state dataclass
  was introduced and the CoolProp backend itself is unchanged.

### Notes

- `ConstantPropertyProvider` is unchanged and remains available for fixed,
  temperature-independent properties. `TabulatedLiquidProvider` is simply
  the preferred new path for manually entered liquids because it also
  supports temperature dependency and enthalpy.
- Pressure is accepted by `TabulatedLiquidProvider` only for interface
  compatibility; properties are pressure-independent, matching the existing
  point-property provider contract.
- No new dependency was added.

---

## [0.7.6] — Parallel air-side coupling for steam-heater zones

### Changed

- Steam-heater desuperheating, condensation and subcooling zones now share
  the same crossflow-air inlet state and receive air flow in proportion to
  their converged geometric area fraction.
- Zone outlet air streams are mixed after the parallel zone calculations
  instead of being marched sequentially through tube-side phase zones.
- Multi-zone area allocation is iterated to consistency between zone area
  fraction and air-flow fraction while preserving the whole-bank face
  velocity and outside heat-transfer correlation.

### Notes

- Existing steam/condensate phase decomposition and local heat-transfer
  correlations are unchanged.
- The model remains global multi-zone 0D; no falling-film, drainage or
  longitudinal 1D model is introduced.

---

## [0.7.5] — Wet circular-finned outside condensation

### Added

- Added nonlinear radial wet annular-fin heat and mass transfer for outside
  H2O condensation from a gas mixture with a non-condensable carrier,
  including naturally resolved dry, partially wet and fully wet fin states.
- Added independent primary/root and fin sensible duty, latent duty, total
  duty, condensate, wet-area and temperature diagnostics, together with
  typed wet-finned convergence, residual, assumption and warning results.
- Added a separately named wet effective coefficient on the gross-outside-area
  and bulk-gas-to-core-wall driving-force basis without redefining the
  physical sensible film coefficient.
- Added explicit wet-hydraulic contract diagnostics: the calculated
  finned-bank pressure drop is a dry reference and wet pressure-drop support
  is false.

### Changed

- Integrated active wet circular-finned outside surfaces into Simulation,
  Rating and `PhaseChangeMode.AUTO`; dry onset checks continue to use the
  unchanged v0.7.4 circular-finned result route, and
  `PhaseChangeMode.DISABLED` retains its dry sensitivity and warning.
- Preserved welded-fin and continuous-root/contact topology, authoritative
  primary/fin areas, external-area overrides and v0.7.2 contact-input
  precedence while applying contact and fin effects once in the wet solve.
- Narrowed the wet-finned capability guard to permit the supported outside
  gas-mixture/H2O-condensation case while retaining controlled errors for
  unsupported species, directions and simultaneous phase-change cases.
- `PhaseChangeMode.AUTO` dry/near-onset results now expose a complete
  sensible-only `PhaseChangeResult`: `Q_sensible`/`Q_total` report the real
  exchanger duty (matching `HXSimulationResult.q` / `HXRatingResult.
  Q_required`) instead of `0.0`, so callers no longer need to branch on
  `active` before reading them. `active=False` is a valid converged dry or
  near-onset AUTO result, never a calculation failure.
- Restored Rating closure of a single unknown non-condensing-side mass flow
  or outlet temperature when outside H2O condensation is active.
- Hardened the active wet circular-fin solve against a near-boundary
  collapse: if the dry-baseline onset screen activates AUTO but the
  converged nonlinear radial field (including its 0D endpoint wet-zone
  fallback) finds zero net condensate, the call now returns the exact dry
  AUTO result with a `PHASE_CHANGE_WET_SOLUTION_COLLAPSED_TO_DRY` warning
  instead of raising.

### Notes

- The wet extension remains a global 0D model. It uses a deterministic
  160-cell radial finite-volume field and assumes all formed condensate drains
  from the modelled gas phase. When a cold endpoint activates condensation but
  the bulk-mean radial field is dry, a declared linear 0D endpoint wet-zone
  fallback reconciles onset without adding longitudinal segmentation. The new
  wet-finned whole-HX fixed point uses a bounded relaxation step near thermal
  pinches; bare condensation keeps its existing controls.
- Wet-surface pressure-drop correction is not supported. Active condensation
  emits `circular_finned_tube_wet_pressure_drop_reference_only`; the exposed
  pressure drop must be interpreted only as the dry-bank reference.
- Frost/ice, acid or multiple-condensable condensation, liquid-film inventory
  and resistance, retention, flooding, drainage geometry, carryover,
  re-entrainment, re-evaporation, flow maldistribution and thermal
  segmentation remain outside scope.

---

## [0.7.4] — Briggs–Young small-row applicability

### Changed

- `BriggsYoung1963Provider` now evaluates valid circular-finned banks with
  any positive row count instead of rejecting banks with fewer than four rows.
- One- to three-row banks return the
  `briggs_young_1963_small_row_count_extrapolation` warning because they are
  outside the later recommended range. The uncorrected Briggs–Young equation
  is still used; no row-count correction is applied.
- Existing hard validation for invalid inputs, unsupported geometries and
  unsupported layouts remains unchanged.

---

## [0.7.3] — Transverse tube-pass topology

### Added

- Added `TubeBundle.n_passes_transverse` to describe how tube-side passes are
  grouped into longitudinal sections of the outside tube bank. Its default of
  `None` preserves the interpretation and numerical results of earlier bundles.
- Added the derived topology diagnostics
  `n_passes_transverse_resolved`, `n_sections_longitudinal`,
  `n_rows_per_section`, `n_tubes_per_pass_effective` and
  `pass_partition_is_exact`.

### Changed

- Removed the requirement that the total tube count divide exactly by the
  tube-side pass count. Unequal integer pass populations are represented by
  the unrounded effective average `n_tubes_total / n_passes_tube`.
- Changed `n_tubes_per_pass` from a floored integer to the effective floating-
  point average used for tube-side flow area, velocity, Reynolds number, heat
  transfer and pressure drop. Previously exact divisions retain unchanged
  hydraulic and thermal results within floating-point tolerance.

### Notes

- Hydraulic length continues to use the total tube-side pass count, while the
  complete outside-bank geometry and heat-transfer area remain unchanged.
- The transverse-pass topology does not introduce thermal segmentation;
  `flow_arrangement` still describes one global 0D thermal element.

---

## [0.7.2] — Fin-contact efficiency input

### Added

- Added the dimensionless `CircularFinnedTube.fin_contact_efficiency` input
  (`0 < value <= 1`) as a practical alternative to the physically explicit
  `fin_contact_resistance`.
- Added `contact_input_mode`, `fin_contact_efficiency_input`,
  `fin_contact_efficiency_effective` and
  `contact_resistance_equivalent_areal` diagnostics.
- Documented the contact-input precedence and published engineering guidance
  in `docs/finned_tube_model.md`.

### Changed

- Defined contact-input precedence as explicit `fin_contact_resistance`
  (including `0.0`), then `fin_contact_efficiency`, then ideal contact.
- Resolved the equivalent areal resistance implied by
  `fin_contact_efficiency` at each operating point rather than fixing it at
  geometry construction.
- Simplified ordinary finned-tube examples and validation cases to use
  `fin_contact_efficiency = 1.0` for ideal contact while retaining explicit
  resistance inputs for deliberately non-ideal cases.
- Removed the warning previously emitted when `fin_contact_resistance` was
  omitted, because ideal contact is now the documented default. Supplying both
  contact inputs reports that efficiency is ignored.
- Changed `contact_resistance_used` to report the resolved equivalent areal
  resistance. Existing calculations with explicit `fin_contact_resistance`
  remain numerically unchanged.

---

## [0.7.1] — Steam-heater rating and surface diagnostics

### Added

- Added Rating support for deriving the required tube-side pure-steam mass
  flow from the opposing-side heat balance or an explicit duty and requested
  steam outlet state. When no outlet target is supplied, unknown steam flow
  defaults to complete condensation (`quality_out = 0.0`).
- Added fin-surface temperature diagnostics distinct from the existing
  outside/core-wall network node, including primary-surface, fin-base,
  fin-tip and outside-skin estimates in `FinnedTubeDiagnostics`,
  `WallTemperatureProbe`, `WallTemperatureEnvelope`, Simulation and Rating.
- Added public access to raw per-zone steam results and their driving-force
  diagnostics.

### Changed

- Corrected steam-heater phase-zone driving forces so desuperheating,
  condensation and subcooling are each sized against their own thermodynamic
  driving force over an equivalent 0D series-marched opposing-stream path.
- Used exact terminal LMTD for the isothermal condensation zone and the
  established ε–NTU inversion for sensible zones. Whole-exchanger EMTD remains
  the derived identity `Q_total / UA_total`.
- The corrected driving forces may change required area, UA, EMTD and
  overdesign for the same Rating geometry. Actual area and UA, outside
  correlations, fin efficiency, contact topology, pressure drop and the
  derived steam-flow path are unchanged.

### Notes

- The added fin-surface temperatures are reporting-only and do not change fin
  efficiency, contact topology or thermal results.

---

## [0.7.0] — Dry circular-finned tubes

### Added

- Added `CircularFinnedTube` geometry with constant or linearly tapered
  annular fins, explicit root geometry and fin/root contact resistance.
- Added annular-fin efficiency, topology-aware root/contact thermal resistance
  and an analytical fast path for constant-thickness fins.
- Added Briggs–Young (1963) dry outside heat transfer and the verified-scope
  Robinson–Briggs finned-bank pressure-drop model.
- Integrated dry circular-finned tubes into Simulation and Rating.
- Added deterministic regressions for dry water/air finned banks, geometry,
  efficiency, correlation applicability and supported inside phase-change
  routes.

### Changed

- Clarified the distinction between physical and effective-gross outside
  heat-transfer coefficients for extended surfaces.
- Refined circular-finned geometry boundaries and restricted the built-in
  Robinson–Briggs model to verified equilateral staggered banks.
- Enabled supported inside evaporation and condensation opposite a dry
  circular-finned outside surface.

### Notes

- Wet or condensing circular-finned outside surfaces remain controlled
  unsupported cases.

---

## [0.6.3] — In-tube water evaporation

### Added

- Added pure-water inlet/outlet evaporation states with liquid preheating,
  partial or complete in-tube evaporation, and optional vapor superheating.
- Integrated shared Shah (1982) flow-boiling zone physics into Simulation
  and Rating.
- Added a controlled guard for wet-gas inlets whose composition implies
  unsupported carried liquid water.

---

## [0.6.2] — Steam condensation

### Added

- Added water-steam inlet states based on temperature, enthalpy or vapor quality.
- Added in-tube heat transfer for saturated and wet-steam condensation.
- Added automatic desuperheating, condensation and condensate-subcooling zones.
- Integrated pure-steam condensation into simulation and rating.
- Added superheated-steam cooling and condensate subcooling.
- Added gravity-aware low-mass-flux steam condensation with Shah (2009) applicability diagnostics.

### Changed

- Corrected equivalent steam-side HTC and wall diagnostics for multi-zone results.
- Refined the in-tube steam-condensation model architecture.
- Restored water/steam property compatibility and clarified pure-water phase-change provider support.
- Simplified steam-side integration and final-state diagnostics.

---

## [0.6.1] — Inside wet-gas water condensation

### Added

- Added partial H2O condensation from wet gas inside bare tubes.
- Added inside wet-surface heat and mass transfer with gas-phase composition and flow updates.

### Changed

- Extended automatic phase-change detection to the tube side.

---

## [0.6.0] — Outside water condensation

### Added

- Added automatic partial H2O condensation for water-containing gas outside bare tubes.
- Added sensible/latent heat and condensate mass-balance results.
- Added a dry-only override with condensation warnings.

### Notes

- The model remains 0D and supports one phase-changing side.
- Inside condensation, evaporation, film effects, freezing and two-phase hydraulics are not yet included.

---
## [0.5.x] - Simulation/Rating split, pressure-drop, heat-balance and thermal-model improvements

### Added

- Simulation/Rating split with shared heat-balance closure, NTU inverse
  support, and one iterative thermal state used consistently across both
  driver layers.
- Wall-temperature-aware and length-corrected thermal diagnostics, including a
  four-point 0D wall-temperature envelope and a shared `thermal_state` as the
  authoritative source for corrected coefficients.
- Variable-property hydraulic calculations for tube-side and outside-side
  flow, based on reusable inlet/midpoint/outlet states instead of simplified
  mean-property handling.
- General pressure-drop flow-path architecture with stage-based aggregation,
  separate tube-side and outside-side paths, straight-tube and U-tube support,
  tube-sheet entrance/exit losses, and clearer hydraulic diagnostics.
- Optional tube roughness support for internal pressure drop, plus expanded
  tests, warnings, and notebook coverage for the updated workflows.
- Added explicit local pressure-drop calculations for straight ducts, area changes, elbows, planar obstructions, screens, and user-defined elements.
- Added circular and rectangular fitting geometry, including gradual and sudden transitions, smooth-radius and segmented elbows, and 45°, 90°, and 180° bends.
- Added explicit tube-side and outside-side pressure-drop paths with separate reporting of irreversible loss, dynamic-pressure change, and static-pressure difference.

### Changed

- The previous mean-property rating API was renamed to `Simulation`, while
  `Simulation` and `Rating` now both rely on the same converged iterative
  thermal backbone by default.
- Crossflow NTU handling, corrected heat-transfer coefficients, and notebook
  diagnostics were aligned so reported results come from the production thermal
  state instead of parallel recomputation.
- Tube-side and outside-side hydraulic calculations were upgraded from single
  representative states to universal variable-property methods with clearer
  result separation for straight-tube, tube-bank, local, and total pressure
  drop.
- Pressure-drop modules were moved from `core.heat_transfer` to
  `core.pressure_drop`, while earlier import paths remain available through
  compatibility re-exports.
- Internal roughness now affects distributed straight-tube pressure drop when
  specified, while the previous smooth-tube behavior is preserved when
  roughness is omitted or zero.
- Standard exchanger calculations no longer include local pressure-drop paths; these are now evaluated explicitly by the application layer, while standard bundle and tube-bank results remain unchanged.
- Pressure-drop stage results now provide detailed flow and geometry diagnostics, with separate values for irreversible loss, dynamic-pressure change, and static-pressure difference.

### Notes

- Scope remains 0D, with no condensation or latent-heat modelling.
- Local pressure-drop paths are calculated explicitly and are not included automatically in `solve()`, `simulate()`, or `rate()`.
- Elbow losses currently require a user-defined `K` or `Le/D`; return chambers, nozzles, and general external pipework remain unsupported.
- Flat-obstruction losses use a simplified high-Re blockage-based model.
- Outer tube roughness is stored in geometry but is not yet used in outside heat-transfer or pressure-drop calculations.

---
## [0.4.x] - Property Layer Foundation

### Added

- Added initial property layer for future wet economizer and gas-gas calculations.
- Added PsychroLib-based moist-air helpers.
- Added dew-point, saturation, and condensation-onset helpers for moist air.
- Added IAPWS-IF97 water/steam property provider.
- Added optional CoolProp backend for pure fluids and mixtures.
- Added CoolProp backend availability checks for `HEOS` and optional `REFPROP`.
- Added gas-mixture property provider with mole, volume, and mass composition bases.
- Added gas-phase imposition for gas-mixture calculations.
- Added dedicated dry-air property provider.
- Added common mass-flow / actual-volume-flow helpers.
- Added helper for converting dry gas composition plus water ratio to `GasMixtureSpec`.
- Added property-model selection documentation.
- Added functional test notebooks for moist air, water/steam, CoolProp, dry air, and gas mixtures.

### Changed

- Corrected moist-air enthalpy unit handling.
- Clarified SI unit conventions across the property layer.
- Clarified when to use dry air, moist air, gas mixtures, and water/steam property paths.
- Clarified third-party dependency and licensing notes.

### Notes

- `v0.4.x` focuses on the property foundation, not on full heat exchanger solver refactoring.
- High-temperature humid gas should be represented explicitly as a gas mixture with `H2O` as a gas-phase component.
- Gas-mixture calculations do not model condensation, latent heat, wet-surface heat transfer, or water removal.
- Large-temperature-change gas-gas rating requires iterative mean-property calculation and is planned for `v0.5.x`.


---
## [0.3.x] — Outside Flow Model Accuracy

### Added
- Improved outside-side forced-flow model for bare tube bundles
- Mass-flow-driven outside-side calculations
- Calculation of:
  - approach velocity `V_inf`
  - maximum tube-bank velocity `V_max`
  - Reynolds number based on `V_max`
  - Prandtl number
  - outside heat transfer coefficient `alfa_o`
  - outside pressure drop `dp_o`
- Improved outside pressure drop / Euler-based modelling approach
- Applicability checks for outside-side calculations
- Warning system for model limitations and out-of-range conditions
- Validation cases for outside-side heat transfer and pressure drop
- Support for geometry-dependent outside flow inputs:
  - transverse pitch `S_T`
  - longitudinal pitch `S_L`
  - tube outside diameter `D_o`
  - number of rows
  - inline / staggered layout

### Changed
- Outside heat transfer and outside hydraulic calculations are treated as one coupled model area.
- The original split between:
  - heat transfer accuracy,
  - hydraulic accuracy,
  was removed for the outside side because both depend on the same tube-bank flow description.
- The outside-side model now consistently uses the same geometric and velocity basis for `alfa_o` and `dp_o`.

### Notes
- This stage covers the priority outside-flow scope for the current MVP.
- Internal-side hydraulic refinement is deferred and is not part of the current priority path.
- The outside-side model remains 0D / lumped and does not include segmentation.

---

## [0.2.x] — Bare Tube Heat Exchanger MVP

### Added
- `BareTubeHeatExchanger` model
- Bare tube geometry
- Tube bundle geometry
- Tube-side multi-pass support
- Effective and total tube length distinction:
  - `length_effective`
  - `length_total`
- Flow arrangement stored as a geometry property:
  - `counterflow`
  - `cocurrentflow`
  - `crossflow`
- ε–NTU thermal solver
- Result object designed as a full calculation snapshot
- Basic test notebooks for:
  - NTU counterflow
  - bare tube heat exchanger
  - moist air psychrometric checks

### Changed
- Geometry became the source of flow topology.
- Solver no longer defines flow arrangement directly.
- Heat transfer coefficient naming moved toward `alfa` to avoid confusion with enthalpy `h`.

---

## [0.1.x] — Initial Architecture

### Added
- Initial project structure
- Core package layout:
  - `geometry`
  - `heat_transfer`
  - `models`
  - `psychrometrics`
- Energy stream abstractions
- Initial NTU method implementation
- Basic internal flow helpers
- Initial documentation:
  - `README.md`
  - `CONTRIBUTING.md`
  - `roadmap.md`
  - `THIRD_PARTY.md`
  - `POLICY_CODE_ACCEPTANCE.md`

---


## Versioning Notes

- Versions below `1.0.0` indicate an evolving API.
- `1.0.0` marks a stable, validated 0D modelling core.
- `2.0.0` introduces a new physical modelling paradigm.
- Version numbers are defined by Git tags and this changelog, not by per-file metadata.
