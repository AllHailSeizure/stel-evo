# Manufactured static mixed native-EOS hydrostatic shell control

This opt-in research diagnostic connects a pressure-confined finite volume to
self-gravity without claiming any actual star, radiative structure, convection,
network evolution or MESA equivalence. No change to default EOS or source bounds.

## Frozen protocol (before native execution)

Take exact physical 8-isotope elemental reference and explicit analytic bare
D seed from authenticated MESA r24.08.1 archived zone 764; only the single local
composition, rho=117.8114904 g/cm3 and T=14.726469568 MK seed are used. Native
atomic-reference mapping produces initial fixed specific entropy s0 and Pext;
no archived interior profile targets. Use Newtonian gravity of baryonic matter
with G=6.67430e-8 cgs; M=0.001*1.98847e33 g. No gravitational-mass/GR feedback,
heating, transport or burning. Fixed X and s0 everywhere. Choose the independent
source-valid log-density bracket relative to seed [-.01,+.05], log-temperature
margin ±.04, original absolute hot physical and atomic source restrictions.
Weak constant-density pressure contrast estimate, ΔP/Pext≈.5 G M rho0/(R0 Pext),
sets scales beforehand. No source/domain relaxation if any solve leaves bounds.

Normalize V by V0=M/rho0, radius by R0=(3 V0/4π)^(1/3), gravity energy by
Egrav=GM²/R0. In equal baryonic mass shells dm=1/N and cumulative inner
volume U, the normalized exact binding energy is

```
Ω_j = -dm ∫_0^1 (j*dm + dm*x) / (U + x*v_j)^(1/3) dx
∂Ω_j/∂v_k = dm/3 ∫_0^1 (j*dm + dm*x) w_jk(x) / (U + x*v_j)^(4/3) dx
w=1 for k<j, x for k=j, 0 otherwise.
```

Closed-form integrals from u=(U+x*v_j)^(1/3) are compared to independent
quadrature in x and central finite differences h=1e-5*v_j. Exact uniform
sphere Ω=-3/5 in normalized units and homogeneous-volume virial identity
3 Σv_i∂Ω/∂v_i+Ω=0 are offline controls. At fixed shell entropy/composition,
stationarity requires P_j=Pext+(Egrav/V0)∂Ω/∂v_j. Solve the N=3,6,12 shells
separately with a uniform-gravity/source-centre Γ1 initial predictor, exact
native entropy root (12 Newton updates max, 2e-13 scaled tolerance), bounded
least squares with 30 evaluations and 1e-12 optimizer tolerances. Independent
Brent T inversions, independent gravity pressure residual, native thermodynamic
FD checks dlnP/dlnrho=Γ1 and de/dlnrho=P/rho, exact mass-volume and global
virial 3Σ(P-Pext)V+Ω=0. Pressure, entropy, independent root, mass and virial
scaled residual ≤1e-8, independent gravity/FD and thermodynamic derivatives
≤1e-7. 5000 native evaluations per control, no fallback.

Independent continuous hydrostatic model uses separate 17,33,65 native-source
isentropic logρ grids and Brent entropy inversion; monotone PCHIP inverse
lnρ(P) and neutral e(P) without extrapolation. Check held-out midpoint
inverse lnρ≤1e-5. Integrate from r/R0=1e-5 with center series, shooting central
pressure in [1+.25β,1+.75β]*Pext, β=Egrav/(V0 Pext), surface at P=Pext
and mass=M, DOP853 rtol1e-9, atol1e-11, max normalized radial step .025.
Offline ideal-polytrope check exposed numerical shot search extent1.2 below
upper uniform-bound trial sqrt(1.5); use final pre-native extent1.4 (source
support unchanged). No source-dependent tuning. Integrate Ω, internal energy
and pressure-excess volume independently, test virial and mass/surface
residual ≤1e-8. Final 33/65 continuous comparison ≤1e-5. Compare discrete
radii, Ω, internal energy and mass-midpoint pressure against independent
fine continuous reference. Require declining errors across 3/6/12 for radius,
Ω and pressure; fine global quantities within 1e-3, pressure max absolute
error ≤.05 times actual continuous centre-to-surface pressure contrast.
These are manufactured-control acceptance bounds, not real-star tolerances.

## Actual frozen native source evidence

Original pre-native script SHA256
`910e2412ed8dbb83cc2a19821630ec69fecf0363174253c38bcc7bae4f94b371`;
frozen protocol before result append SHA256
`b167495a5f82e3a850eb55c84f4f8a5f70cd28883be24d26b5d6fe95fb01cd97`.
Native seed target Pext=1.9488481403999552e17 dyn/cm² and s0=
1.0534065306845461e9 erg/(g K), R0=1.5912836279429784e9 cm, uniform pressure
contrast estimate .0252090702165. Fine independent continuous centre P/Pext
1.0255688922038257; R/R0=.9979776852715373, Ω/Egrav=-.6017381000794876.
Every frozen control qualified.

| Equal-mass shells | 3 | 6 | 12 |
|---|---:|---:|---:|
| native calls |90|179|353|
| max pressure residual / Pext |1.528e-14|3.878e-14|4.602e-14|
| independent pressure residual |1.528e-14|3.878e-14|5.153e-14|
| virial relative |9.882e-13|1.913e-12|2.083e-12|
| independent gravity rel |1.307e-15|6.923e-15|1.130e-14|
| gravity FD relative |8.250e-10|2.023e-9|2.651e-9|
| independent isentropic energy derivative |3.551e-10|3.547e-10|3.535e-10|
| radius rel vs 65-node continuum |4.7024e-10|1.2013e-10|3.1988e-11|
| binding energy rel |1.1472e-4|3.0844e-5|8.1403e-6|
| internal energy rel |1.1615e-6|3.1231e-7|8.2423e-8|
| max pressure error / physical pressure contrast |.01408335|.00894862|.00567468|

Independent native entropy-grid sizes 17,33,65 required 196,382,752 calls;
held-out pressure-to-density inverse errors 1.066e-8,1.332e-9,1.665e-10 in
lnρ. Independent continuum mass relative ≤6.318e-14, virial ≤2.905e-14;
17→33/33→65 refinements 1.038e-11/6.028e-13 max global relative. The fine
pressure profile error is 0.5675% of actual centre-to-boundary pressure
contrast, not 0.5675% of total pressure. The extraordinarily small radius
error belongs to this weakly self-gravitating, nearly uniform confined
control, not a prediction of radius accuracy of a real star.

Report SHA256
`5675a75ccd75855499a1435e60d966211745b8e30063d3c15e94d2b37fdb0235`.
Reproduce `scripts/verify_native_hydrostatic_shells.py` with the same
pinned external profile, MESA source/author archive, mass table and native
source driver as the preceding mixed EOS controls. No external source files
or raw archive profile are committed. Original unsupported real-source
mixed-table composition derivative and matched full track gates remain open.
