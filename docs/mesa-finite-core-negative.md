# Finite outward core IVP: converged strict negative and conditioning control

Research-only #16/#17/#18 follow-up to the genuine
[held-out EOS](mesa-core-reference.md) and
[opacity layer verification](mesa-layer-opacity.md). Accurate local numerical
microphysics is **not** sufficient to claim an accurate stellar structure or
main-sequence evolution. A fixed outward coupled finite-core integration
was attempted, reproducibly failed the original strict support, and was not
rescued by broadening source support or adjusting the initial conditions.

## Predeclared independent reference and input interval

Use the exact same independent original MESA r24.08.1 1M profile and frozen
217 pure radiative source-compatible zones; source and profile provenance
are in the linked reports. Restrict **cell midpoint enclosed mass** to
1e−4..0.9 M☉ (finite inner point, margin from outer source limits), choosing
183 consecutive original zones582..764 and exact comma-joined zone-ID SHA256
`bccbc712e7fe6415c25b2740ce56203cba5307f2dbfe358d4d211ea0c8571964`.
Include no new target-dependent choices. Integrate outward zone764→582,
starting at midpoint m=.00018278468087628986 M☉ and targeting
m=.8976262496719599 M☉. The interval is pure radiative (mix_type=0, reported
gradT=gradr, no velocity or rotation correction). Actual logQ−1.0614..−.2650,
logR−1.6537..−1.3519, logT6.5922..7.1681; all originally declared source bounds.

The original profile face m,r,L and cell midpoint m,P,T,ρ,opacity,composition
must not be confused. Exact older MESA `profile_getval.f90` specifies m and
r,L at faces and `mmid` at the half mass; `star_utils.f90` exact source
`set_rmid` uses half shell volume, rmid³=(r_inner³+r_outer³)/2 for this
non-RSP case. Initial archived midpoint P0=1.937204874344336e17 dyn cm⁻²,
T0=14726469.568255091 K, r0=902162977.1803479 cm, L0=5.662141390958125e30
 erg/s (initial inner face L plus prescribed half-cell heating, not
fitted outer luminosity). Original constants G=6.67430e−8, profile header
M☉=1.9884098706980504e33 g, R☉=6.957e10 cm and L☉=3.828e33 erg/s.

Prescribe the actual archived cell composition (total X/Z numerical MESA
source convention and verified charge moment) and actual recorded net heat
ε=ε_nuc+ε_grav−ε_non_nuc_ν per cell, with face discontinuities explicitly
respected. The source explains ε_nuc **already** excludes nuclear neutrino
loss; do not subtract it again. Reported ε_grav=0 here. This is a
**prescribed-composition/heating structure control**, not independent
nuclear evolution or an evolved mass/radius/temperature prediction from
initial stellar parameters. No archived P,T,r,L beyond the initial boundary
are fed into the ODE. Actual values are used for independent parity checks
and comparison, not state recovery. No original inlist is claimed.

## Coupled source model and strict support

Use the already independently validated MESA numerical EOS and original
OPAL version38 F8.3 preprocessing plus conditional source default
conductivity (not the exact physical isotope EOS). Generate a bounded
rectangular original-source support before integration, only the 12 source
X/Z composition nodes needed by prescribed input, 50×53 Q/T lattice points
=31,800 source nodes. Sparse external EOS grid SHA256
`859b0c2360ff1da0144ada31add86b58790f39642020d407744cc3329f31b225`.
Generate 2,142 original quantized OPAL source nodes (3×714) on the required
R/T rectangle. The entire original MESA global table is not generated;
all source outputs must be valid and no missing/fallback node admitted.
EOS inversion uses strict original research domain logT6.5..7.3, logρ−.25..2.3,
logQ−1.25..−.18, original X/Z restrictions; opacity logR−2..−1.1,
logT6.5..7.3, pad8. Slight inward ɛ=1e−10 on bracket endpoints only avoids
roundoff crossing domain edges; it does not broaden source support. Solve
ρ(P,T,X,Z) by monotone positive local EOS pressure on the stated bracket,
without EOS clamp or fallback. If pressure has no bracket, opacity is
outside support, or ∇rad ≥ ∇ad (no longer pure radiative), stop; no transition
or substitution is defined for this experiment. The optimized interpolation
combines composition weights before the same linear tensor spline, and is
independently checked against the reviewed reference method: actual fixed
layer EOS parity ≤5.422e−13, independently evaluated opacity ≤4.441e−16;
36 fresh isolated native source-grid checks maximum scaled change1.982e−16.

Integrate the continuous Newtonian equations in cell mass coordinate:

\[
\frac{d(r^3)}{dm}=\frac{3}{4\pi\rho},\quad
\frac{d\ln P}{dm}=-\frac{Gm}{4\pi r^4P},\quad
\frac{dL}{dm}=\epsilon,\quad
\frac{d\ln T}{dm}=\nabla_{\mathrm{rad}}\frac{d\ln P}{dm},\qquad
\nabla_{\mathrm{rad}}=\frac{3\kappa LP}{16\pi acGmT^4}.
\]

Scale r³ by R☉³, L by L☉ and independent coordinate by M☉; derivatives include
exact mass-unit factors. Predeclared RK4 substeps1,2,4 per half cell with piecewise
constant input composition/heat and comparison at original cell midpoints
plus original face radius and luminosity. Same boundary and data for every
refinement. No selecting a more favorable run.

## Actual fixed archive equation/mesh audit (no solver stepping)

The exact old source versions and source default temperature form are
pinned in the verifier. Independent actual cell density from dm and shell
volume agrees ≤1.635e−12 relative; MESA midpoint mass identity ≤2.221e−16 M☉.
Face-centered hydrostatic secant between adjacent actual midpoint pressures
against −Gm_face/(4πr_face⁴) agrees ≤2.274e−12 relative. Total pressure equals
Pgas+Prad exactly; actual Prad=aT⁴/3 ≤6.662e−16; rotation factors fp/ft=1,
velocity=0. No detected radius/mass placement, unit, pressure convention or
hydrostatic sign error. Old MESA standard temperature discrete form uses
weighted face T and P; the actual (ΔT/Tface)/(ΔP/Pface) agrees gradr
≤2.903e−12 relative. The independent local radiative formula with the same
weighted face P,T,κ and actual face L,m agrees gradr ≤1.888e−15. The independent
continuous identity dPrad/dm=−κL/[c(4πr²)²] agrees combined hydrostatic/radiative
algebra ≤7.772e−16. A simple log-pressure/temperature secant or alternate
radiative pressure discrete form does not reproduce the exact source
mesh convention; the experiment intentionally integrates the continuous
physical equations, not the converged MESA discrete residual equations.

Archived integrated luminosity increment minus prescribed net heat differs
by +0.02030% relative over the selected complete original cells; weaker
heating cells can have local sign/magnitude mismatches (max local scale
1.994). No correction made to force the prescribed heat to match actual
luminosity. Report model internal prescribed-heating integral separately.

## Actual strict negative and refinement

Every predeclared resolution failed the same original opacity support at
zone598. All have 166 completed midpoint states; no output beyond failure
and no candidate refinement crosses or widens support. Exact coarse replay
reproduced rejection, not an attempt to find a successful altered boundary.

| RK4 substeps per half-cell | Rejected mass M☉ | Rejected logR | Last/completed maximum P drift | Completed maximum T drift |
|---|---:|---:|---:|---:|
| 1 | .8439734718907215 | −2.001159065817383 | 39.7462% | 38.5808% |
| 2 | .8439734718907215 | −2.0012488830621677 | 39.7688% | 38.5936% |
| 4 | .8437185729270699 | −2.000385242036117 | 39.7703% | 38.5945% |

Finest partial r max relative1.1224%, L max.0631%. Internal prescribed
heat integral matches predicted midpoint and face L within5.663e−15
relative, and independent midpoint-density shell mass/volume diagnostic
≤1.140e−4 relative (cell-midpoint quadrature, not exact integral).
Finest completed face radius relative drift1.1272%, face L .0631%. At coarse rejected trial P
2.223537325945174e15, T6391601.352378841 K, ρ2.6041738530164773; finest
P2.228853622335452e15, T6392578.70387603 K, ρ2.610015034050267. Original
archive zone598 is within source support, actual T~4.57 MK, so this is a
real coupled-trajectory failure rather than failure to assess the observed
source data. Common accepted midpoint max relative changes 1→2 r3.446e−6,
P1.617e−4, T9.266e−5, L1.78e−15; 2→4 r2.305e−7, P1.082e−5, T6.195e−6,
L6.67e−15, consistent with RK4 refinement, not a step-size explanation for
large drift. No full boundary solution, no successful reconstruction claim.

## Separate fixed conditioning diagnostic

Only after preserving failed 1/2/4 runs, use symmetric ±1e−5 in initial lnP
or independently initial lnT, same exact density/opacity support and two
RK4 substeps per half-cell, same initial r/L and
source inputs. These are fixed tiny perturbations; stop at fixed original
zone625 midpoint m=.7005962754044673M☉ and report response vs unperturbed
at zones673 (m=.4985254219867513M☉),625. Do **not** vary target conditions,
select any perturbed candidate or evaluate them for final matching.

All four reach the interior diagnostic endpoint. At zone625 response of
lnT to initial lnT +241.40..+245.82, lnP to initial lnT +191.68..+193.19;
lnT to initial lnP −53.13..−52.92 and lnP to initial lnP −41.35..−41.28.
At zone673 lnT response to lnT0 +77.09..+77.52, lnT to lnP0
−16.72..−16.69. Prescribed L exactly unchanged. Strong outward shooting
conditioning is a genuine scientific numerical issue despite nearly exact
local microphysics and source mesh equations. This is not a proof of a
unique continuum solution or cause of all drift, and no fitted correction
or domain widening follows. A separately frozen boundary-value or multiple
shooting control could use archived endpoint quantities explicitly as
inputs and compare other dependent fields; it would not erase this result
or certify a whole-star forward evolutionary track.

## Reproduce

Reuse the exact original external profile, original authenticated old/new
source checkouts, independently compiled pinned FreeEOS and formatted OPAL
wrappers from the linked reports. Do not distribute original source data,
external grids, binaries or captured profile arrays. The optional existing
external finite-core source grid must match the known SHA exactly; if absent,
generate only the bounded grid from input chemistry and predeclared bounds.

```sh
python scripts/verify_mesa_finite_core.py --new MESA_26_SOURCE \
  --old MESA_24_SOURCE --profile 1m_ms_profile.data \
  --driver ./freeeos_builder_driver --opal-driver ./opal_driver \
  --raw GS98hz --grid finite-core-source.json --report finite-core-report.json
```

Offline tests exercise volume midpoint, RK4 convergence and strict failed
step preservation. The generated fail-visible report includes original
fixed archive equation audit, independent source checks, partial comparisons,
energy/mass midpoint diagnostics and all fixed sensitivities. Actual
source report SHA256
`034818c87d848ab8297391b31d4be319c0dff737a381b0df1449d09d04855f03`. The full M3
scientific acceptance (including evolving network/EOS, cool envelope and
matched MESA26.4.1 1M/3M tracks) remains open. No production evolution
route or default is changed.
