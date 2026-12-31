# Candidate protocol for finite-interior source-constrained static BVP

Planning only. Do not execute before separate reviewed 754-zone cache
qualification and root approval of this protocol. This is a prescribed
composition/heating finite interior, not historical MESA evolution, not a
full star or photosphere. No actual 1/3-Msun MESA track gate closes.

## Mass and boundary

Use pinned archived r24.08.1 profile. Zones25–777 complete, inner half
of zone24. Center R=L=0 and mass=0. Boundary mass physically at actual
zone24 midpoint, with recorded archive mmid*Msun and independently
summed stable source dq×Mstar cell masses compared as representational
consistency (≤1e−12 relative to total; no hidden mass renormalization).
Use the stable cumulative mass coordinate from known source dq widths;
record any difference from stored rounded absolute archive mass. Half
zone24 width is exactly half original dq×Mstar. Actual P,T at midpoint24
are explicit outer FACE boundary inputs. Invert independently qualified
zone24 source EOS for boundary ρ with strict q,t guard. No archive radius,
L or any interior P/T/ρ input used as solver target. The half-cell center
is not an observed original center; don't compare it to zone24 archived
center. Zones1–23 and exterior half zone24 not solved.

Prescribed source heating in each cell = original archived eps_nuc−
non_nuc_neu, same fixed parent composition and energy generation at all
mesh refinements, independently integrate Lface=Σ dm*heat from zero at
center; no correction for previous observed historical energy remainder,
no assertion eps_grav physical zero (unavailable historical dedt terms),
no normalization to archived L. Compare integrated heat against separate
fsum high precision sum ≤1e−12. L is a prediction of prescribed source
integral only, not internally solved nuclear heating or evolution.

Coarse 754 cells, tripled equal-mass subcells (2262), same parent source
coordinates, composition and heating; all original complete cell
midpoints preserved as middle thirds, half-cell midpoint preserved for
refinement compare, exact same finite mass/boundary. Compare derived
fields at common original complete cell midpoints and faces, and boundary
radius/L at identical coordinate; no comparison of boundary P/T as
prediction. Retain any refined source rejection or non-convergence.

## Unknowns, equations and conditional physical laws

For each cell i center unknown q_i,t_i, outer-face log(volume_i), where
volume=4πr³/3 and density=10^(q+2t−12). Strict cache source support only;
anchor box from reviewed cache. Source EOS and old high opacity evaluated
only via reviewed cache, all thermodynamic/source validity checks, no
clamping other than explicit qualified old conductive clamp. Require
volume>0 and strictly increasing outward on every accepted trial.

N mass-volume equations V_i−V_{i−1}=dm_i/ρ_i (V_0=0). For every
internal face i between centers i and i+1: original old mass weights,
face P,T,κ,ρ,Cp,chi and ∇ad from source center values. Stable physical
hydrostatic face dP/dm=−Gm/(4πr⁴), dT/dm=T/P ∇·dP/dm. Center spacing
0.5(dm_i+dm_{i+1}); finite differences ΔP and ΔT/Tface. Radiative slope
∇rad=3κ P L/(16π a c G m T⁴). Conditional Schwarzschild if ∇rad≤∇ad:
∇=∇rad, no convective contribution. Else solve verified stable Cox
positive cubic with source Q=chiT/chiRho, dynamic mixing length Λ=2
min(P/(gρ),sqrt(P/G)/ρ) (conditional old alpha=2 and alternate scale
height, no archive Λ in modeled interior), require κ_effective ρ Λ≥10,
independent source mathematical stable gradient based on Γ and δ;
no historical TDC or velocity criterion, no optically thin extension.
Preserve separately checked old explicit-expression negative and raw
velocity negative. Lconv/L and Lrad/L from stable source transport,
nonnegative and sum 1 within 1e−10. Polynomial residual ≤1e−12.

Outer face physical boundary at given P/T, source-inverted density and
all source properties evaluated at boundary, radius from last volume,
face gravitational mass and independent integrated L. One-sided
center→boundary spacing dm_last/2; same hydro/thermal equations. Central
point not a singular evaluated hydro face: exact V_0=L_0=0; central
cell has positive finite density/P/T and regular mass-volume condition;
first hydro/thermal face at positive mass/radius. Count 3N unknowns and
N volume +2(N−1) interior +2 boundary equations. Scaling residuals:
volume difference divided by dm/ρ, hydro by |hydro target|, thermal
fraction ΔT/Tface by |∇hydro target/Pface|. No fitting archive data in
objective or changing source heating/boundaries.

## Numerical protocol to freeze before actual execution

Independent n=1.5 Lane–Emden polytropic seed: K=Pout/ρout^(5/3), cutoff
at outer density; solve regular dimensionless Lane–Emden via DOP853
with analytic central series (start dimensionless ξ=1e−6), compare known
n=1.5 zero and mass coefficient from verified M1; solve central density
ratio bracket log(ρc/ρout) ∈ [1e−8, log(1e12)] to match fixed finite
boundary mass. Interpolate independent enclosed mass to each source
model midpoint. For each resulting density and prescribed polytropic
P=Kρ^(5/3), invert actual anchored source EOS for T inside fixed box, no
clip or fitting, reject if outside. Distinct archive-initialized control
uses archive original source q,t for each parent, last half cell uses
same parent numerical initial guess, volume cumulative independently
from dm/ρ; boundary inversion fixed and no archive radius seed.

Sparse local Newton: residual dependencies per rows volume(q_i,t_i,V_i,
V_{i−1}), hydro/thermal(q_i,t_i,q_{i+1},t_{i+1},V_i), outer boundary
(q_last,t_last,V_last). Six color finite differences (field×index parity),
central derivative h=1e−6 q,t, logV cap=min(1e−6,.01×neighbor relative
volume margins); only strictly valid ±trial evaluations; fail if need
under predetermined h floor 1e−10, no out-of-domain evaluation. Use
sparse linear solve, damp 1,1/2,…,1/1024 while accepted state source-valid,
strict monotone volume, radiative/convective physical bounds and residual
L2 decrease Armijo1e−4. Max30 accepted Newton iterations, max500 residual
evaluations per mesh/seed, one CPU and wall bound; explicit failed solver
if no accepted trial or cap exceeded. No fallback, restart, source-box
widening, heat adjustment or target fit. Exact physical residual max
≤1e−7 and independent residual/source parity ≤1e−7 (independent source
opposite-axis eval, mass-volume recomputed, separate luminosity fsum and
stable gradient independent high-precision root on selected source states).
All source guard margins positive, all source closures qualify, successful
termination required. Distinct coarse and tripled residual qualification,
mesh convergence separately compare common R,P,T,ρ and L, ≤1e−3 relative
for nonzero fields; never force archive proximity with objective. Archive
comparison of internal complete cell P/T/ρ/r versus actual and modeled
L residual report; optional predeclared comparative 1% gate distinct from
physical residual qualification, actual historical unknown terms prevent
claiming matched MESA evolution. Report original source cache domain
limits, independent seed failure if any, archive initialization separately
and no independent model claim from archive-only convergence.

Root-approved refinements before execution: independently audit six-color
Jacobian against uncolored central differences on a small manufactured
local-dependency system; audit regular center, one-sided outer half-cell
and prescribed flux integration independently. Tripled mesh only runs
from a qualified same-boundary coarse physical solution, with parent
composition/heat and linear source-coordinate interpolation in regular
m^(2/3) from solved coarse centers plus fixed outer boundary, centerward
linear continuation from first two coarse centers only as numerical seed.
Any refined seed outside cache rejects. Archive-initialization half-cell
center (unobserved midpoint) is fixed linear q,t interpolation from
archive zone25 midpoint to source-inverted outer boundary at known mass;
no new fitted value. Actual historical 1/3-Msun tracks remain open. For
each solve, pressure/T strictly decline outward, volume strictly increases,
source identity≤1e−3 on each evaluated state; evaluate invalid trial only
as rejection (no physical residual from inadmissible states). Independent
source final audit repeats each point against opposite-order source
interpolation and original clamped conductivity, independent high-
precision stable Cox root; direct shell difference and separate heat/mass
sums. 500 residual evaluations/30 accepted Newton cap, bounded wall time
20min per source/installed full analysis, one CPU. No retries based on
archive agreement. Cache authentication mandatory.

Source cache compatibility correction retains byte-identical cache
`3e0e41bd7871511934a6657e8d81b619c2c241f9e888167da0eff8a395be4958`,
corrected source-only proof
`b6a63c736d4e70151dc095c796d14757cde4919072c482851d1154739c612f86`;
use only after exact new #87 compatibility review and installed parity.
Original proof preserved separately. Source interpolation and all scientific
admission gates unchanged. Five synthetic BVP controls pass, including
separate manufactured sparse nonlinear solve from perturbed known state.
Checkpoint partial progress after each seed/coarse/refined run, print
accepted solver iterates, retain coarse result if refinement rejects.

## Actual frozen computation: coarse archive-initialized control qualifies; overall false

Executed only after corrected reviewed #87 (source cache proof unchanged).
Source report SHA256 `27c3088c9e5e0bfa29f38e108bea7d8c1777a3de94e77ca27eb083710f187abc`.
Frozen script SHA256 pre-execution
`e56d0b34ab9f5d5e88bed40603d4c4aa459e7df0dbc9029225c08b9692f8c911`.
Fixed finite boundary source inversion P=135301.66631716935 dyn/cm²,
T=7595.317972983442 K, ρ=2.7887690714720816e−7 g/cm³. Boundary mass
1.9869898328127324e33 g versus recorded 1.9869898328127327e33 g, relative
−1.1102230246251565e−16 (no renormalization). Independent prescribed
luminosity sum 3.3771633166792684e33 erg/s (not matched to archive L).

**Independent n=1.5 seed rejects, before Newton.** Verified dimensionless
solution ξ_surface3.6537537362206707, μ_surface2.7140551201049377 against
M1 reference 3.653753736229361 and 2.714055120139556. Fixed boundary
polytrope K1.1366206876563896e16, central density 8.738768791938246e−5,
density ratio313.3557698, mass-relative error2.22e−16. 751/754 actual cell
seed states reject: 740 density outside fixed q/T box, 11 pressure outside
strict source inversion bracket. Three seed cells admissible; no clipping,
no BVP under this seed. This is genuine broader independent source coverage
limitation, not a failure of the dimensionless mass solve.

**Separately labeled archive numerical initialization:** coarse754-cell
physical Newton converges in two accepted full steps, 27 residual calls.
Initial max residual0.02532342366374186, after step1 2.7151304004947143e−5,
step2 8.936500057638834e−10. Independent final source/physical audit max
8.910347910073304e−10, independent residual parity2.328756992207279e−10,
source field parity1.5862866575844237e−12, thermodynamic identity
7.320379990016779e−5. Conditional cubic scaled max1.15463e−14, independent
4.44089e−16, flux closure1.02141e−14 (independent6.66134e−16). Boundary P/T
relative −1.66533e−15/−4.44089e−16, exact independent mass/heat sums.
No rejected coarse trial. Outer finite boundary radius6.657736737925077e10
cm, innermost cell center P1.9514534162073203e17, T14764889.250851186 K,
ρ118.70292001470465 g/cm³. The numerical model has 509 convective faces.
Held-out complete-cell archive comparative maxima: P0.134963% (zone591),
T0.058991% (532), ρ0.107570% (592), outer face radius0.034400% (568),
prescribed L0.065882% (777). The separate 1% comparative diagnostic
passes; archive initialization and prescribed composition/heating and
outer P/T limit interpretation. Do not describe as an independent new
star, genuine main-sequence evolution or a photosphere.

**Tripled2262-cell control rejects.** Initialized only from qualified
coarse solution (same boundary and source, no archive re-seed). Initial
physical max residual0.7185012287477959, L2=4.385911367571396. Centered-
difference evaluation at overall call6 rejects `nonmonotone physical
volume, pressure or temperature`; no accepted refined iteration. As
frozen, no post hoc perturbation reduction/seed correction. Original
coarse result preserved and report remains `qualified=false`; no
demonstrated mesh convergence and no independent initial model. Exact
field/face and derivative perturbation rejection need separate
observational localization before any mathematically equivalent retry.
No change to source bounds, damping/gates, heat, P/T boundary, or existing
historical M3 energy/velocity/geometry failures. No production/default
route or M3 issue closure. Five offline synthetic tests passed.
