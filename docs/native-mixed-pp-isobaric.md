# Manufactured mixed native pp-I isobaric pressure/work control

Research follow-up to [the native fixed-volume control](native-mixed-pp.md)
for #14/#16/#17/#18. The earlier [numerical source composition derivative
0.1% gate](mesa-composition-energy.md) remains **failed**. This separate
original native exact supported isotope mixture route tests a bounded
quasi-static constant-external-pressure **one-zone** energy/work equation,
not coupled hydrostatic/mass-coordinate stellar structure, self-gravity,
complete burning, screening, physical weak rates or MESA-equivalent evolution.
No production default, release, or M3 completion.

## Frozen inputs and model

Use exactly the previously frozen original zone764 baryonic density
117.81149043792583 g/cm³, T=14,726,469.568255091 K, supported 8-isotope mixture
and analytic bare pp/pD equilibrium D seed; original profile, zone, native
FreeEOS source archive and wrapper, AME2020 and stored REACLIB source hashes
as in the previous experiment, authenticated again. No observed/fitted
stellar pressure is imposed. **External pressure Pext is the direct independent
physical native EOS initial pressure** at those coordinates and mixture.
Pressure stays constant in this manufactured control. The original archived
MESA numerical EOS pressure differs in composition convention and is not the
boundary target. Neither the previous fixed-volume output nor any observed
final state enters the objective.

Only original bare pp, pD, He3He3 rates, candidate pp reaction neutrino
separately, exact same source H2-to-neutral atomic reference correction
proportional to H nuclei Y_p+Y_D, exact changing mass factor C and atomic
density conversion. All other isotope inventory fixed, including CNO and
Ne/Mg spectators. This is not physically complete pp burning; no pep,
pp-II/III, CNO, screening, thermal neutrinos, mixing, stellar heat transport,
photosphere or changing gravitational potential. Explicitly retain source
hot EOS support for baryonic and atomic densities and source bare-rate
bounds at every numerical trial. Duration1e11 s, independent scaled-time
BDF max steps .25 and .125 and Radau .125, rtol1e−7/atol1e−9, identical
reduced dynamic D and reaction-extent coordinates from the fixed-volume
experiment. No alternate seed or retuned physical support.

## Pressure/neutral enthalpy and first law

At constant external pressure, total specific enthalpy with the physical
neutral-atomic gauge is `H=E+Pext/ρ_b`. At each evolving composition solve
simultaneously

`P(ρ_b,T,Y)=Pext`, `H(ρ_b,T,Y)=H0+Q·ξ−ν·ξ`.

The fixed initial lnρ and lnT±.02 bounds are imposed on both coupled
unknowns, in addition to original source thermodynamic domain and bare-rate
bounds. Newton uses native χρ, χT, ∂E/∂lnρ and Cv; at each fixed composition
its physical Jacobian (log-density and log-temperature) for residuals
`ln(P/Pext)` and `(H−H_target)/H0` is

```
[ χρ,                              χT        ]
[ (E_lnρ − Pext/ρ_b)/H0,           Cv T/H0   ]
```

Native responses positive, no zero/negative Cv or compressibility. Exact
source changing molecule gauge and conversion computed at every state;
at fixed composition their density and temperature derivatives have the
proper factors C, not an additional nuclear or electron rest term. Frozen
initial log-coordinate guess for each inversion, internal residual tolerance
1e−13, cap12 Newton iterations, damping1,1/2,...,1/128 only if valid source
support and physically decreasing residual; unsupported trial never
passed to the native evaluator, no clamp, new bracket, or fallback. Native
source evaluation failure within support is fatal. Per-solve cap5000 native
state calls includes independent endpoint checks.

Independent nested monotone native pressure inversion over fixed density
bracket, and enthalpy inversion over predeclared narrower T±.005 log aperture
centered at *original* T0 (not candidate endpoint; avoids invalid opposite
rectangle corners). Independent rho/T endpoint comparison; native source
batch parser and finite-difference Cp along independently pressure-inverted
T±1e−4 log states. Constant-pressure work must agree independently:
`W=Pext(1/ρ_final−1/ρ_initial)` and `ΔE+W=Q·ξ−ν·ξ`. Also integrate native
pressure samples along the variable-volume trajectory with composite
trapezoids of P d(1/ρ), separately from analytic fixed-Pext work, and compare
17/33 samples; integrate reaction extents by independent Simpson quadrature.
Neither quadrature is an independent complete rate model.

Frozen gates: same absolute baryon, charge, extent ≤1e−12 and neutral
mass-release ≤1e−6 relative; fixed metal inventory exact; accepted
pressure/enthalpy residual ≤1e−10 and scaled heat closure ≤1e−6 (E0×1e−6
floor for very tiny initial accepted heat), final first law and enthalpy
relative to actual deposited heat ≤1e−6. Independent inversion density/T
≤1e−9, native parser and separate scalar rate parity ≤1e−12, Cp FD≤1e−5.
Independent Simpson flux and native-pressure work quadrature plus refinement
and BDF/Radau endpoint comparisons ≤1e−4. Every accepted reaction extent
nonnegative/monotone; no state clipping, renormalization or source-bound
adjustment. Prior fixed-volume exact report SHA256
`a9baada89453c1184e47a103e8cfc50ee412022b57ef870f6defe56e1d9ebe49`
opened only after new solves (for comparison, not used to choose Pext or
initialization). This compares two manufactured physical constraints, not
observed stellar gravothermal behavior.

## Actual result: all three frozen source solves qualify

Independent original physical native initial pressure is
**1.9488481403999552e17 dyn/cm²** (not forced to the archived numerical
source EOS). In the finer BDF control, density117.81149043792583→
117.78040879439081 g/cm³ (−0.0263825%), temperature14,726,469.568255091→
14,730,433.942612153 K (+3,964.374 K). Native C changes from
1.0040531833065822→1.0040531820504173. p/H mass fraction change
−2.295526282e−7; molar He3 +2.775443059e−8, He4 +3.657233411e−8,
D −2.396772531e−22. Fixed CNO and Ne/Mg exact at all accepted states.

Fine BDF source energy/pressure-work ledger (erg/g):

- Gross neutral rest-mass release from integrated reaction Q:
  1.128984667636427e12.
- Candidate pp neutrino separately: 2.597373520352967e10.
- Deposited heat: 1.1030109324328972e12.
- Neutral internal energy difference: 6.664737241655e11.
- External pressure work: 4.365372082691919e11 (positive expansion work,
  **39.57687%** of deposited heat).
- Neutral enthalpy difference: 1.103010932435e12.

| Frozen control | BDF Δτ≤.25 | BDF Δτ≤.125 | Radau Δτ≤.125 |
| --- | ---: | ---: | ---: |
| Accepted steps | 27 | 29 | 12 |
| Original native state calls | 376 | 384 | 394 |
| Maximum Newton updates | 2 | 2 | 2 |
| Final T (K) | 14730433.9426110 | 14730433.9426122 | 14730433.9426187 |
| Final baryonic ρ (g/cm³) | 117.780408794401 | 117.780408794391 | 117.780408794340 |
| Final ΔE+PdV vs heat relative | 9.720e−13 | 1.628e−12 | 3.855e−12 |
| Final ΔH vs heat relative | 8.712e−13 | 1.907e−12 | 4.051e−12 |
| Neutral mass-release relative | 9.641e−12 | 1.508e−10 | 1.368e−10 |
| Independent Simpson extent relative | 5.097e−9 | 4.433e−9 | 6.483e−12 |

Accepted paths maximum baryon absolute4.441e−16, charge1.722e−16,
stoichiometry4.765e−17, pressure relative7.106e−15, enthalpy residual per
H0 7.902e−14, energy scaled1.317e−7 (small initial heat floor). Native
source thermodynamic identity maximum4.885e−15. Endpoint independent
nested density/temperature inversion agrees ≤2.655e−15 relative;
independent native batch parser parity exactly zero; native Cp vs independent
isobaric finite difference ≤1.785e−9, independent scalar bare-rate parity
≤7.193e−15 (including initial). Native-pressure path work relative to
analytic Pext work ≤5.593e−16; 17/33 work refinement ≤8.389e−16;
Simpson extent quadrature refinement ≤4.298e−13. BDF step refinement
maximum1.538e−9 and BDF-vs-Radau maximum1.221e−8 (including molar abundance
changes, extents, source pressure work, T/ρ, heat). All source domains and
bounds remain fixed; no line-search or native call limit reached.

Compared, only after the isobaric solves, to exact independently verified
fixed-volume source report: same starting density, T, physical composition,
reduced reactions and duration; fixed-volume T rise +6,531.868 K, deposited
heat1.1040139204109512e12 erg/g, zero volume work. Constant pressure permits
expansion; resulting T rise is +3,964.374 K and heat is slightly smaller
because the evolving density/T change the bare reaction rates. The difference
is not an observational fit, source substitution, or validation of real
stellar gravothermal behavior. It verifies a nontrivial pressure/work and
neutral internal-energy conservation path in an explicit different reduced
native EOS model. Original numerical table composition derivative gate
remains false; the actual mixed stellar envelope/full network/matching
MESA 26.4.1 tracks remain unresolved.

## Reproduce

Run `scripts/verify_native_mixed_pp_isobaric.py --new … --old … --profile …
--driver … --author-archive … --author … --mass … --volume-report …
--report …` on the exact provided external sources. No author source or data
bundled, no default coupling. Full JSON preserves all three accepted or
rejected outcomes, pressure/energy/work and independent method evidence.

Source and independently installed complete reports byte-identical SHA256
`e04bbc7595e46f5f29189b465ba784b54c7111da9f7a0e2cbb446ad3f7b6bf9e`.
Full installed suite **243/243 passed** (four new independent manufactured
analytic controls for the pressure/enthalpy inversion/Jacobian, nested
validation, strict bracket rejection and work/energy constraint). Passing
these controls does not close the open M3 scientific acceptance criteria.
