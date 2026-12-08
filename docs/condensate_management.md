# Condensate Management & Wet Hydraulics

This opt-in 0D engineering assessment calculates liquid drainage, surface-motion
onset, specified-edge release and already-released-drop transport after thermal
convergence. Its geometry, surface and aerodynamic assumptions are explicit.
It supplies engineering estimates, not universal industrial entrainment or
wet-pressure validation. It does not predict an outlet carryover percentage.

The existing default thermal and hydraulic calculations are unchanged when
the assessment is disabled. Selecting it does not change duties, HTC, fin
efficiency, vapor removal, gas composition, drainage enthalpy or native pressure
results. It introduces no thermal iteration or droplet tracking.

## Selection and result scope

```python
from core import (
    CondensateManagementOptions, PhysicalOrientation, DrainageAssumptions,
    EdgeAssumptions, TransportAssumptions,
)

options = CondensateManagementOptions(
    orientation=PhysicalOrientation.gas_flow("horizontal"),
    drainage=DrainageAssumptions(),  # zero prescribed downhill gas stress
    edge=EdgeAssumptions(feed_fraction=0.5),  # explicit hypothetical allocation
    transport=TransportAssumptions(fall_height=1.0),
)
result = hx.simulate(
    inside, outside,
    condensate_management=options,
    allow_condensate_engineering_estimates=True,
)
assessment = result.condensate_management
motion = assessment.representative.surface_motion
print(motion.status, motion.values.get("critical_reference_velocity"))
```

The same options work with `hx.rate`. Omission or `condensate_management="disabled"`
bypasses the assessment. The shorthand `"engineering"` selects the documented
preset but does not invent an unspecified physical gas direction or tube axis.
Authorization is checked before thermal work. Invalid input raises a controlled
input error; missing properties, geometry or orientation produce unassessed
mechanisms with reasons. Inapplicable shapes are not clipped to fit a gap.

`assess_condensate_result(accepted_result, bundle, options,
allow_engineering_estimates=True)` assesses an existing accepted result without
rerunning it. `assess_condensate(state, geometry, options, ...)` also accepts the
public `CondensateOperatingState` and `CondensateGeometry` contracts, allowing
independent state/geometry providers. `CondensateManagementProvider` defines the
small assessment interface; `EngineeringCondensateProvider` is the built-in model.

Rating uses the accepted target/required-area condensation state. Installed
area is retained separately and is never substituted for required area to
recalculate loading. An optional nested installed Simulation receives its own
assessment. A raw sensible driver with no phase-change metadata has **unknown**
generation, even when another result reports zero. The assessment does not
repair or force unsupported thermal providers.

## Availability, properties and geometry

Generation can be positive, zero or unknown. Explicit external liquid flow and
pre-existing inventory are separate inputs. Zero generation does not establish
an initially dry bank. Positive generation establishes availability somewhere
on the active surface; it does not establish drop population, edge feeding,
film coverage or bridges. Initial global inventory does not locate a drop at
any particular edge.

Gas density, viscosity and actual reference velocity come from the accepted
native hydraulic state. Their velocity basis is retained. A bank reference
velocity is not a resolved wall velocity. For accepted H2O condensation with a
valid wall temperature, the property adapter can estimate pure saturated liquid
water using IAPWS. This is a declared composition assumption; acid, surfactants
and contaminants require independent liquid properties. Invalid/missing water
states do not get room-temperature fallback properties. Explicit
`LiquidProperties` overrides take precedence.

World z is upward. `PhysicalOrientation` supplies physical gas direction and,
where necessary, tube axis, patch normal and patch angle. It is independent of
thermal counterflow/crossflow arrangement. Existing physical tube orientation
can resolve fin-face gravity: horizontal tubes have vertical transverse fins;
vertical tubes have horizontal transverse fins. Unspecified or only broadly
inclined axes require an explicit direction. Parallel-to-axis gas cannot reuse
a crossflow-bank velocity mapping.

Compatible geometry adapters provide clear gap, a stated clear-ligament
collection path, patch extent, local curvature and fin-edge dimensions:

| Geometry | Supported local scope |
| --- | --- |
| Bare circular tube | Declared upper-quarter/explicit patch and local tangent path; span/radius <=0.1 is an engineering local-flatness screen |
| Bare ellipse | Explicit contour parameter and physical frame resolve normal/curvature; unresolved patches remain unassessed |
| Individual circular fin | Local flat face and radial clear ligament; supplied or half-edge-thickness neck scenario |
| Individual rectangular fin | Local flat clear ligament and outer edge, away from tube roots |
| Continuous plain sheet | Local clear ligament and face orientation; redistribution around collars is unmodeled |
| Tapered, helical, serrated, wavy or custom surface | Explicit `local_geometry` with a justification; no family-wide automatic correlation |

The periodic annular representation does not distinguish an actual helical fin
from a full individual disc; using it as a local condensate scenario must remain
an explicit geometry approximation. Tapered gaps do not qualify for automatic
uniform two-film restriction. On horizontal fin faces, gravity supplies no
in-plane drainage; a shear-driven or perimeter/root path needs its own inputs.

For a horizontal bare tube the representative collection path remains half its
outside perimeter. For a vertical bare tube (either axial sign), it is the full
effective axial tube length. This is an engineering collection-length hypothesis,
not a measurement of the connected wet length. Explicit
`drainage.collection_length` remains authoritative. Inclined or unresolved bare
axes need a supplied physically justified path; missing path/orientation remains
unassessed. Rating required area and installed Simulation generation area remain
separate loading scopes; neither rescales the physical tube length. Transverse
fin faces retain their own paths and gravity projections.

## Compact engineering preset and alternatives

The selectable preset uses equivalent-volume diameter `d_v=0.5*l_c`, where
`l_c=sqrt(sigma/((rho_l-rho_g)*g))`. It uses the manufactured `pinned_high`
surface (advancing/receding 120/60 degrees, cap shape 90 degrees), contact-line
factor `pi/4`, attached Cd=1 and local/reference velocity ratio kappa=1.
These are engineering assumptions, not validated universal or material defaults.

`pinned_low` uses 100/80 degrees and a 90-degree cap. `wetting_film` selects a
film morphology, for which isolated-drop motion is unassessed. `repellent_drop`
is an optional 160/140-degree, 150-degree-cap sensitivity. Material identity alone
does not select exact wettability. Measured angles/shape and explicit dimensions
override the representative preset.

The compact alternative set compares smaller capillary scale, half clear gap,
half gravity-limited footprint, half edge-supported volume, alternate manufactured
hysteresis and weaker/stronger aerodynamic exposure. Shape and angle definitions
remain compatible. An explicit measured surface is not replaced by a manufactured
hysteresis alternative. Scenario extrema are not statistical confidence intervals,
physical bounds or conservative safety limits.

For similar caps without tangent gravity, motion speed scales approximately as
`d_v^-1/2 * Cd^-1/2 * kappa^-1 * hysteresis^1/2`. The force balance identifies
only `Cd*kappa^2` from reference-speed onset. `AerodynamicAssumptions` therefore
accepts either that combined factor or separate Cd/kappa, never conflicting
values. A combined factor alone cannot identify local velocity, Re or We;
those local diagnostics remain unavailable. No independent coefficient fitting
to a desired velocity is performed.

## Equations and distinct physical events

All inputs and outputs use SI. `w` is footprint diameter, `d_v` is free
equivalent-volume diameter, `s` is clear gap and `Delta_rho=rho_l-rho_g`.
`spherical_cap` independently integrates the cap volume and transverse silhouette;
obtuse caps use the bulging span rather than their smaller contact footprint.

**Surface motion.** Use `R=k*sigma*w*(cos(theta_R)-cos(theta_A))`, tangent
weight `W=Delta_rho*V*g_t` and drag `D=rho_g*Cd*A_p*(kappa*U_ref)^2/2`.
Under an explicitly isotropic tangent force-capacity assumption, with direction
cosine `c` between gravity and gas force:

`D_crit=-W*c+sqrt(R^2-W^2*(1-c^2))`.

If weight already exceeds retention, the unforced drop is gravity-mobile;
onset is zero. Zero hysteresis gives zero modeled pinning. This is first loss
of a static state, not subsequent motion under opposing gas. Normal attachment
is assumed. Tangential motion can drain liquid or feed an edge; it is not
airborne detachment. Bo uses footprint diameter; We and Re use the declared
local speed. Order-one Bo/We expose frozen-shape uncertainty without supplying
a universal cutoff. Contact-line coefficients and assumptions are discussed in
[Stern et al., *Furmidge Equation Revisited*](https://pmc.ncbi.nlm.nih.gov/articles/PMC12080332/).

**Characteristic dimensions.** The gravity-limited self-similar cap satisfies
`Delta_rho*V*g_t=k*sigma*w*Delta_cos`, giving
`w_max=sqrt(k*sigma*Delta_cos/(Delta_rho*g_t*C_V))` for `V=C_V*w^3`.
It has no finite tangent-gravity bound at `g_t=0`. Capillary/gap fractions and
edge-supported volume are competing assumptions, never automatically minimized.
Cap height reaching an opposing surface invalidates the isolated cap; two
opposing caps being geometrically able to touch does not predict bridge formation.

**Film drainage.** With downhill positive, signed interfacial shear `tau`,
excess gas-pressure gradient after removing gas hydrostatics, and
`G=Delta_rho*g_t-dp_excess/dx`:

`u(y)=[G*(delta*y-y^2/2)+tau*y]/mu_l`

`Gamma=rho_l*[G*delta^3/(3*mu_l)+tau*delta^2/(2*mu_l)]`.

This is the integrated planar laminar momentum balance, corroborated by
[Reitze et al., Eqs. 21–25](https://d-nb.info/1234508958/34).
Loading is `Gamma_out=(M_liquid/A_generation)*L_collection/f_wetted`.
No-shear uniform generation gives mean thickness `3*delta_out/4`, inventory
`rho_l*A_generation*f_wetted*mean_delta`, and residence time `inventory/M_liquid`.
These estimate a specified steady drainage topology, not observed bank inventory.
Inventory with arbitrary prescribed shear/pressure gradient is not supplied.

The default stress is explicitly zero. A signed stress can be supplied directly.
Alternatively, an explicit `interfacial_friction_factor` defines the engineering
stress scenario `tau=0.5*Cf*rho_g*U_ref^2*c`, using physical tangent directions.
It is not a bank pressure coefficient or a source-validated fin shear correlation.
Unknown path direction or zero tangent gravity does not invent a stress projection.
The cited source's empirical interfacial factor has a stated ReL>2360 domain
and is not imported for low-loading films.

All positive cubic branches are retained, but only a unique ascending-flux
branch is selected. That selection is not proof of dynamic/wave stability.
For fixed thickness and positive G, surface reversal occurs at `tau=-G*delta/2`,
zero net flux at `-2*G*delta/3`, and the entire profile becomes uphill at
`-G*delta`. These are distinct conditions. No root within the geometric gap
means the specified steady path cannot drain that loading; it is not a validated
flooding velocity. Inviscid film-wave onset and nonlinear shedding are not
production release models.

**Edge release.** A specified pendant drop uses net neck capacity
`R_n=eta*sigma*2*pi*r_neck`, full weight and quadratic aerodynamic loading.
Loss of an isotropic resultant neck capacity is an engineering approximation;
whole-drop release is assumed. Neck pressure/shape effects are represented by
explicit efficiency eta, not a universal Tate correction. Radius can be supplied
or assumed as half local edge thickness. Edge aerodynamic force factor can be
overridden independently of attached-drop exposure. Confined drops and freely
hanging external-edge drops have different geometric limits: finite neighboring
fins do not form infinite plates below their perimeter.

For supplied feed and active-edge count, empty-edge filling time is
`rho_l*V_max*N_edges/M_feed`. Geometry counts candidate edges, not actively fed
ones. Unknown feed/inventory stays unknown; zero feed alone does not establish
an empty edge. A source-selected drop already present at an edge can be screened
independently of ongoing feed. No residual/satellite mass or release fraction is
calculated.

**Released-drop transport.** Solve
`Cd(Re)*Re^2=4*rho_g*Delta_rho*g*d_v^3/(3*mu_g^2)`.

| Selector | Exact chosen domain/closure |
| --- | --- |
| `stokes` | Creeping limit; conservative Re<=0.1 eligibility |
| `hadamard_rybczynski` | Clean mobile-interface viscosity-ratio correction; same creeping screen |
| `schiller_naumann` | `Cd=24/Re*(1+0.15*Re^0.687)`, strictly Re<1000 |
| `sphere_extended` | Same SN through Re=200, then `Cd=.28+6/sqrt(Re)+21/Re` for 200<Re<4000 |
| `oblate_area` | Extended sphere with fixed-volume oblate area factor; shape-area sensitivity only |
| `atlas_reference` | `9.65-10.3*exp(-600*d_v)` for selected 0.6–5 mm reference rain; separate explicit reference authorization |

The SN benchmark at d_v=1 mm, rho_l=1000, rho_g=1.2 and mu_g=1.8e-5 is
3.872668456 m/s; the extended branch gives 3.844095850 m/s. They are different
declared drag laws, not two numerical answers to one law. The small discontinuity
at Re=200 produces an explicit `DRAG_TRANSITION_GAP` when neither branch has a
root; no artificial interpolation or hidden domain extension is used.
[van Wachem et al., Eq. 3.6](https://doi.org/10.1017/jfm.2025.10526) restates SN;
the extended formula is reproduced in
[Sommers et al., Eq. 18](https://ceclnx01.cec.miamioh.edu/~sommerad/ETFS_article%20(July%202012).pdf).
Interface limits are described in [Ervik and Bjoerklund](https://arxiv.org/abs/1712.01567).
The [Chen et al. rain-fit application](https://doi.org/10.1175/JTECH-D-18-0026.1)
does not authorize arbitrary-property hot-gas use. Reference rain results therefore
do not calculate operating-state transport or Reynolds scaling.

With upward gas component `U_gz`, net downward terminal speed is `U_t-U_gz`.
If positive and fall height H is supplied, settling time is `H/(U_t-U_gz)` and
horizontal distance is horizontal gas speed times that time. Terminal motion
and gas following omit finite acceleration, impacts, evaporation, turbulence
and re-deposition. A surface threshold or free-drop range does not determine
net outlet carryover.

**Capillary retention/bridges.** A reservoir-connected wide slit has
`Delta_p=2*sigma*cos(theta)/s` and head `Delta_p/(Delta_rho*g)`.
A specified cylindrical bridge of radius a between 90-degree-contact plates
has `V=pi*a^2*s`, projected area `2*a*s`, `Delta_p=sigma/a`, and net axial
tension `2*pi*a*sigma-pi*a^2*Delta_p=pi*a*sigma`.
The pressure term must not be omitted. Approximate two-contact-plane tangent
movement is separate from deformation, finite pinned-bridge stability and rupture.
`projected_bridge_blockage` accepts known non-overlapping projected bridge areas
and an actual passage area; retained volume fraction is never substituted.
Incompletely recovered pin-fin/retention coefficients are not built-in defaults.

## Wet hydraulic scenarios

The separately selected `WetHydraulicOptions` keeps the original dry-reference
result available. It supports:

- `fixed_resistance_area`: explicit projected blockage beta, or an explicitly
  declared uniform two-sided outlet-film assignment, gives irreversible ratio
  `(1-beta)^-2` at fixed bank resistance coefficient.
- `laminar_channel`: a resolved ideal wide parallel-channel reference, matching
  `12*mu_g*L*U_dry/s^2`, is replaced by `(1-beta)^-3`. Actual tube-bank loss cannot
  be relabeled as channel friction. Re based on `2*s` must not exceed the declared
  conservative eligibility screen of 1000; this is not a universal transition law.
- `additional_loss`: separately supplied irreversible wet loss with provenance;
  it cannot be combined with overlapping area/channel corrections.

For bank area scenarios, only resolved irreversible drag is changed. Original
signed acceleration, gas gravity and other static contributions remain separate.
Complete static pressure is never multiplied and then given acceleration again.
Zhao source-total estimates, unresolved compact-HX pressure scopes and unknown
decompositions cannot be corrected as bank drag. Zero blockage reproduces the
native pressure total exactly. Gas acceleration is not recalculated from an
arbitrary local restriction: any changed endpoint/flow-path contract needs its
own resolved model. Interfacial shear already represented by channel friction
is not added again.

## Results, verification and unresolved mechanisms

`CondensateManagementResult` contains availability, representative scenario,
compact alternatives, named event spreads and controlling conditions. Each
mechanism has status, SI quantities, assumptions and limitations.
`condensate_reporting_fields` exposes pure fields for downstream reports and
Excel adapters; the core performs no file I/O. Native pressure remains separate
from `additional_irreversible` and `corrected_pressure` scenario fields.
Report fields retain the assessed gas/liquid properties and surface tension.
Assumptions include the selected angles, contact-line factor, transport/topology
qualifications and any supplied pressure-scenario provenance.

`condensate_drop_We_local` uses the footprint diameter and the hypothetical
surface-motion onset speed, rather than the operating gas speed. That diagnostic
may remain available for a candidate rejected by a geometry guard; interpret it
with `condensate_surface_motion_status` and its limitations. It does not establish
an admissible operating drop or a release event.

Public tests use independently constructed synthetic fixtures, force/volume
quadrature, cubic/profile integration, gravity reversal, drag-law domains,
pressure decomposition and thermal-result parity. Numerical verification and
source equation reproduction are distinct from independent industrial validation.

GO: qualified local motion, stated film paths, specified-neck release,
released-drop transport and analytical capillary helpers. Qualified wet hydraulic
scenarios are opt-in. Automatic bridge formation/rupture, normal sessile lift-off,
viscous-film shedding and a universal outlet carryover fraction remain unclosed.
Distributed droplet tracking and local re-deposition belong to future 2.x research.
