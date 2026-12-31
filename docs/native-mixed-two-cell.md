# Manufactured native mixed two-cell common-pressure exchange and pp-I

Research-only follow-up to [native fixed-volume](native-mixed-pp.md) and
[isobaric](native-mixed-pp-isobaric.md) controlled energy evolution. Earlier
[numerical MESA composition derivative](mesa-composition-energy.md) 0.1%
gate remains **failed**; the original X interpolation accounts for nearly
all the mismatch. This uses an explicitly separate direct physical native
FreeEOS source on supported isotope states. It is a manufactured **two equal
baryonic-mass common-external-pressure conservative exchange operator**,
not convection, spatial gravity, stellar structure, diffusion coefficient
model, full reaction network or matched MESA evolution. No production route,
release or M3 issue closure.

## Frozen manufactured initial states and source support

Exact earlier archived profile zone764 reference, baryonic ρ117.81149043792583
and T14,726,469.568255091 K. Compute common Pext from that original
physical native state with the same independently defined bare D seed, not
from the prior result or numerical MESA EOS. Two equal unit baryonic masses:
perturb H1↔He4 by +/−1e−4 and lnT by +/−.001, all other isotope fractions
bit-for-bit fixed. Calculate each cell's bare pp/pD analytic initial D
balance using its own perturbed T (only a seed), preserve individual H
baryons. Invert each initial density from the exact common Pext through the
independent fixed pressure bracket; initialize native neutral atomic
enthalpy at these explicit states. No observed/fitted endpoint, pressure,
composition or heat. Both cells must remain inside all original hot source
EOS and candidate rate bounds, fixed lnρ/T0±.02 relative to the original
reference, same native source guard/positive responses, pressure/enthalpy
Newton cap12 and residual 1e−13 with fixed damping, independent nested
T±.005 validation bracket; no source table or physical fallback.

Active nuclear model explicitly and only pp, pD, He3He3 bare REACLIB, with
candidate pp reaction neutrino separately, exact same stored source/mass
hashes and original authenticated native FreeEOS author source files as prior
studies. No pep, CNO, pp-II/III, hep, screening, thermal neutrinos, full
network or convective physics; other isotope inventory fixed and supported
by the native elemental interface. Recompute C, atomic density, native
specific internal energy and remove the source molecular H2 reference by
`H2_GAUGE_PER_MOL*(Y_p+Y_D)` at each changed isotope composition. No
neutral/electron rest mass or weak loss term double-counted. Each specific
enthalpy `H=E_neutral+Pext/ρ_baryonic`, pressure law fixed.

## Exact exchange, then concurrent reduced burning

Manufactured exchange factor λDURATION=1 (λ=1e−11 s⁻¹ for DURATION=1e11 s,
not a physical transport or convective timescale). For two equal baryonic
masses, molar abundance and specific neutral enthalpy exchange are exactly
antisymmetric. For cell i with other j, use

```
dY_i/dt = S f_i + λ (Y_j - Y_i)
dH_i/dt = (Q - ν)·f_i + λ (H_j - H_i)
```

For pure mixing only set all f=0. Independent analytical solution for each
species or enthalpy: mean constant, cell difference decays as
`difference(t)=difference(0) exp(−2λt)`; hence explicit initial and time
endpoint analytic targets independent of numerical method or EOS. This is
mathematical conservative exchange, not an assumption of real convective
transport. Then solve concurrent reduced source rates and mixing, not a
sequence of separately adjusted postprocessing steps. Native physical
pressure/enthalpy inversion supplies each changing cell's density and
T. Log D variable remains dynamical; evolve scaled He3/He4 changes (scale
1e−4), H change (scale1e12 erg/g), and **all three separate** reaction
extents (scale from initial source flux×duration). H1 follows the exact
individual baryon budget, not a renormalization; fixed other species remain
unchanged. Near balanced D nuclear derivative uses stable expm1 as before,
not enforced equilibrium after initialization. Mix and nuclear flux each
enter the explicitly declared molar/enthalpy differential.

Predeclared pure-mix BDF and Radau max scaled-time step .125; concurrent
burn+mix BDF .25 and .125, Radau .125. Tighter fixed rtol1e−9, atol1e−11 on
scaled states before numerical outputs, 5,000 native source calls per solve
including endpoint checks; no retries/looser tolerances. Each accepted
abundance positive, reaction extents nonnegative/monotone, fixed inventory
exact (source errors reject explicitly). Pure mixing independent analytic
checks on all accepted time points, final analytic composition/enthalpy
fed into an independent nested native pressure/enthalpy inversion (output
rho/T not fitted to numerical solution).

## Frozen independent gates

- Per-cell baryon; global summed species vs nuclear extents; global charge
  change plus total pp extent, and independent per-cell species/charge
  versus both reaction and mixing ledgers: absolute ≤1e−12. Exact fixed
  isotope inventory, positive/monotone accepted state and total
  antisymmetric mixing transfers.
- Global neutral mass-release relative vs integrated Q ≤1e−6; global
  enthalpy change and summed internal-energy change + independent PextΔV
  work vs deposited heat ≤1e−6. For tiny or zero heat (pure mixing) scale
  by max(|heat|, initial global E/H×1e−6, 1 erg/g), separately report raw
  Q, ν, heat, ΔE, work, ΔH. Per-cell ΔH and ΔE+work vs heat and independent
  incoming mixing enthalpy ≤1e−6 on same explicit physical scale. Native
  pressure/source enthalpy residual ≤1e−10.
- Independent Simpson 65/129 dense-solution integrals for each cell's
  nuclear flux, molar exchange and enthalpy exchange; independent native
  pressure path trapezoids of P dV, compared with constant PextΔV. Flux,
  work and quadrature refinements ≤1e−4; per-component molar exchange
  refinement uses a fixed 1e−12 mol/g floor only for tiny exchanges, with
  raw relative also reported and independent absolute species ledger still
  ≤1e−12. Antisymmetric total molar transfer absolute ≤1e−12, total enthalpy
  exchange exactly zero. Per-cell incoming exchange and heat conservation
  independent energy gate unchanged. Separate component and global gates
  reported even if a completed solve fails any threshold.
- Pure analytic Y relative ≤1e−7 and absolute ≤1e−12, H exchange relative
  ≤1e−7 with initial H×1e−6 floor for tiny initial exchange, analytic native
  final rho/T independent inversion ≤1e−8. Numerical BDF/Radau and time
  refinement ≤1e−4 across endpoint densities, temperatures, enthalpies,
  compositions, reaction extents, heat, energies and work; molar-change
  scale floor1e−18 alongside direct final molar comparison. Independent
  endpoint native pressure/enthalpy inversion ≤1e−9, Cp finite difference
  ≤1e−5, native parser and separate scalar bare-rate parity ≤1e−12.

Sums refer to two equal unit baryonic masses, not a specified stellar
shell mass. These are controlled energy and conservative exchange checks
inside the reduced model, not a radiation or actual stellar source
validation. Original M3 gates stay open irrespective of results here.

## Actual result: four component controls qualify; joint control fails

The original frozen source report explicitly recorded overall `qualified=false`,
SHA256 `6a6a8815690212be6e81a910f05c4550a7b98d29ff112866b3ae92152d2cc703`.
Both pure exchange and both coupled BDF cases qualified, but the independent
coupled Radau case exhausted the predeclared 5,000 native call budget. The full
required independent-method comparison therefore **does not qualify**. Neither
changing cap nor silently accepting the available BDF results is permitted.
Original four completed cases used exact identical physical external pressure
1.9488481403999552e17 dyn/cm²; initial densities117.6849865315604 and
117.93812202782237, T14,741,203.403513156 and14,711,750.459467823 K. The separate
analytic pure exchange control is a math check, not real convective mixing.

| Frozen case | Native calls | Accepted steps | Case qualified |
| --- | ---: | ---: | --- |
| Pure BDF, max Δτ=.125 | 2696 | 85 | yes |
| Pure Radau, max Δτ=.125 | 4960 | 104 | yes |
| Burn+mix BDF, max Δτ=.25 | 2903 | 90 | yes |
| Burn+mix BDF, max Δτ=.125 | 2903 | 90 | yes |
| Burn+mix Radau, max Δτ=.125 | **5000** | incomplete | **no**, fixed cap |

Two coupled BDF endpoints and reported numerical values identical, including
step count; this is not independent time-refinement evidence when the
adaptive histories agree. Pure BDF vs Radau max4.220e−9, but there is no
coupled BDF vs Radau result. Preserve the failed case; do not infer coupled
independent-method convergence or change the scientific gate.

Pure exchange: endpoint analytic Y error≤3.714e−13 absolute (relative
≤1.120e−12), enthalpy exchange relative≤7.511e−9, independent analytic
native endpoint ρ/T relative≤3.920e−12. Reaction heat/extent identically zero.
Independent per-cell species ledger ≤7.758e−13, charge≤3.879e−13 absolute;
energy/exchange ≤8.971e−9, global scaled energy≤1.642e−7, exact antisymmetric
mixing enthalpy/species. Independent Simpson exchange refinement≤4.970e−9,
native-pressure work quadrature≤1.430e−15. Thermal exchange is substantial
(±3.87899064e12 erg/g into the two unit masses) but the total source
composition/enthalpy exchange is conservative and not an actual convection
simulation.

Completed coupled BDF controls: final densities117.76318498867357 and
117.7974929893033; final T14,732,440.387130246 and14,728,445.86608851 K.
Deposited candidate reduced bare pp-I heats1.106878604046899e12 and
1.099176617339102e12 erg/g respectively. Specific mixing enthalpy transfers
−3.881636246604221e12 and +3.881636246604221e12 exactly antisymmetric.
Individual work −1.099627464762613e12 and +1.972707749849946e12 erg/g,
internal energy differences −1.675130143233e12 and +3.008105079549e12;
both per-cell exchange+burn energy ledgers qualify, and summed pressure work
plus internal energy equals total heat within7.857e−12. Work sign depends
on cell contraction/expansion, not a gravitational or convective model.

| Completed coupled control maxima | Actual | Gate |
| --- | ---: | --- |
| Per-cell baryon | 4.441e−16 | pass |
| Global charge | 2.693e−16 | pass |
| Global species vs reaction extents | 9.157e−17 | pass |
| Independent per-cell species | 7.731e−13 | pass (1e−12) |
| Independent per-cell charge | 3.865e−13 | pass |
| Independent per-cell energy/enthalpy | 8.904e−9 | pass |
| Global accepted energy scaled | 4.723e−9 | pass |
| Global accepted neutral rest ledger scaled | 1.098e−7 | pass |
| Global final first law | 7.857e−12 | pass |
| Global final neutral mass release | 1.611e−10 | pass |
| Accepted pressure | 7.106e−15 | pass |
| Accepted source enthalpy | 9.621e−14 | pass |
| Independent reaction flux quadrature | 6.207e−11 | pass |
| Independent mix quadrature refinement | 2.405e−8 | pass |
| Independent native-pressure work quadrature | 1.777e−15 | pass |
| Endpoint native inversion | 3.541e−15 | pass |
| Endpoint native parser | exactly zero | pass |
| Endpoint Cp finite difference | 1.786e−9 | pass |
| Fixed species/spectators | exact all accepted states | pass |
| Independent coupled Radau within cap | **no result, 5000 calls** | **FAIL** |

Thus the physical conservation checks in completed cases are encouraging,
but no complete independent coupled solver certification within the bounded
protocol. Original derivative gate and actual M3 full-star/full-network,
weak-rate, stellar-envelope and matched MESA acceptance remain open.
Do not relax the native budget or choose a different seed to manufacture a
pass. Investigating the actual cause of the Radau cost requires a separate
reviewed bounded computational diagnostic, not a physics model switch.

## Observational-only instrumentation of the fixed cap failure

A second source run adds only counters, stage labels, exact underlying
cache-hit count and accepted time-step history hash. Removing those new
metadata fields reproduces **every original numerical field and all original
gate values exactly**. No change to solver, tolerance, reaction model,
source interpolation or cap. Instrumented report SHA256
`3733802a47aac3773f7b49e1c006d4cfa5ae36cfff4da1c431e8438c3424a0a8`.
All five setups (including incomplete Radau) computed exact identical Pext;
only four completed. Original `common_external_pressure_exact` qualification
flag remains false because it required all cases completed; new separate
initialized-pressure equality is true.

| Case | RHS calls | ODE cumulative native calls | Total native calls | Exact source point cache hits |
| --- | ---: | ---: | ---: | ---: |
| Pure BDF | 258 | 1506 | 2696 | 1001 |
| Pure Radau | 786 | 4072 | 4960 | 2082 |
| Coupled BDF .25 | 279 | 1577 | 2903 | 924 |
| Coupled BDF .125 | 279 | 1577 | 2903 | 924 |
| Coupled Radau | 841 | **5000 (failed in ODE)** | 5000 | 556 |

Incomplete coupled Radau consumed the entire native cap **during ODE
integration**, before accepted-state audit/quadrature/endpoint, maximum RHS
*trial* τ=.5738154750074747 (not an observed accepted time); 1,588 requested
local thermodynamic inversions and 5,557 point requests, 556 exact cache
hits. Both completed coupled BDF controls have identical *entire accepted
scaled-time history* SHA256
`acb30227a06c52a1926989d4b0219f561487e66180453ca0b72fd59fc863da16`,
maximum accepted Δτ=.02184545169532559, so both prescribed maximum step caps
were inactive. The zero difference is explicitly **not** a refinement
certificate. Pure BDF and Radau did have distinct time histories and the
analytic comparison, which passed. This locates computational failure in
the independent coupled implicit solver, not the expensive independent
post-solve audit, and motivates a separately reviewed Jacobian/efficiency
control while keeping the original failed cap, quadratures, source state
and solver tolerance unchanged. No conclusion from an unreached endpoint.

## Reproduction

Run `scripts/verify_native_mixed_two_cell.py --new … --old … --profile …
--driver … --author-archive … --author … --mass … --report …` with the
existing exact authenticated external sources. The complete instrumented
source and independently installed reports are byte-identical SHA256
`3733802a47aac3773f7b49e1c006d4cfa5ae36cfff4da1c431e8438c3424a0a8`.
Original uninstrumented report SHA256
`6a6a8815690212be6e81a910f05c4550a7b98d29ff112866b3ae92152d2cc703`;
the observational-only metadata extension leaves original scientific result
and prior fields exactly unchanged. Full installed suite **248/248 passed**
(5 new offline analytic, counter/cache, stoichiometry and fake EOS controls).
The complete bounded native method-control gate nevertheless remains false.
