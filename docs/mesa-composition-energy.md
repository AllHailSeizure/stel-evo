# Mixed-core composition energy: native source and numerical table derivative

Research-only evidence for #14/#16/#17/#18, following the
[finite-volume core control](mesa-finite-bvp.md). Accurate static P, T, and
source EOS values do not establish accurate evolving composition derivatives.
This bounded experiment compares two explicitly different composition
conventions and **fails the frozen numerical-table/native derivative gate**.
No production EOS, evolution route, or milestone closure is introduced.

## Source energy and rest-mass convention

The original MESA r26.4.1 `star/private/eps_grav.f90`, pinned SHA256
`9f76d4460b067e0dd485628664cf5d63afc6ea4bee52287a5c967d611be89726`,
computes the composition term as
`−[e(ρ,T,X_new) − e(ρ,T,X_old)]/dt` evaluated at end-state density and
temperature; when the time-centered option is selected it averages this
change at both thermodynamic endpoints. The exact source default controls
pin in the verifier sets both `include_composition_in_eps_grav` and
`use_time_centered_eps_grav` true (the latter disabled in relax). The separate
mechanical/thermodynamic terms are not included in this fixed-density,
fixed-temperature composition derivative. The archived profile's original
inlist remains unknown.

MESA's numerical FreeEOS table-builder source uses scaled-solar numerical
X/Z and fixed elemental atomic weights. Its source energy already includes
radiation and internal plasma energy, not the neutral rest mass. The
independent original FreeEOS2.2.1 source `free_eos_detailed.f` explicitly
adds `0.5*(c2*cr)*h2diss*eps(1)` to the internal energy to choose diatomic
rather than monatomic H ground-state zero. `ionization.h` fixes
D=36118.3 cm⁻¹; `constants.h` supplies exact original h,c,N_A (2002 CODATA).
Thus the molecular-reference energy exceeds neutral-atomic reference energy
by 0.5 hcD N_A Y_H per gram. The exact source offset is
**2.1603540811853767e12 erg per mol H nuclei**, not a fitted coefficient.
The original `fermi_dirac.f` defines thermal/kinetic electron energy through
Fermi integrals, not a separate electron rest energy. Preserve ionization
energy in the neutral atomic gauge; subtract only the indicated molecular
reference shift when accounting with the neutral atomic mass Q convention.
Do not add electron rest mass, subtract weak neutrinos, add nuclear mass
energy, or subtract radiation a second time within the EOS. Independent
source file hashes and original archive hash are enforced in the script.

For the physical isotope route, use the archived full eight isotopes
H1, He3, He4, C12, N14, O16, Ne20, Mg24, all representable by the original
FreeEOS elemental interface. Actual mass and electron moments were checked
in the preceding profile study. With fixed baryonic fractions, the existing
neutral atomic mapping supplies C = ΣYᵢ mᵢ/u and element moles `eps` per
atomic reference gram. On each perturbed state, use ρ_atomic=Cρ_baryonic,
`e_baryonic=C e_atomic`; C changes with composition, so a frozen-composition
conversion cannot be reused without differentiating it. Neutral atomic energy
is `C e_atomic−H2_GAUGE_PER_MOL Y_H1` for this eight-isotope control. The separate
MESA numerical source energy offset uses X divided by its original H atomic
weight; it is not asserted to be exact baryonic isotope thermodynamics.

The AME2020 neutral mass ledger for a purely stoichiometric 4H1→He4
exchange gives gross 6.447865906752275e18 erg/g per consumed ΔX_H. Sum of
2 pp + 2 pD + 1 He3He3 Q values agrees exactly. The derivative from the
independent neutral mass correction C gives 6.447865908980516e18, relative
3.456e−10 (different conventions for u versus N_A per gram). The candidate
pp-I neutrino term would be 1.2871143305249555e17 erg/g per consumed ΔX_H;
it is separately identified, **not** used as a verified weak rate, actual
trajectory, or gravothermal correction. This is an endpoint stoichiometry
ledger only. The composition perturbation does not run the reaction network,
introduce missing intermediate Li/Be/B species, or justify ignoring them.

## Fixed source protocol

Start from exactly the same 183 archived radiative core cells, independently
held-out r24.08.1 profile, source pins and grid of [the IVP
experiment](mesa-finite-core-negative.md). Profile hash
`1a04ac50da99d9d6727ba75638a3433296dd2d841907cb4d32feecfeb7d6d52b`,
core zone hash
`bccbc712e7fe6415c25b2740ce56203cba5307f2dbfe358d4d211ea0c8571964`,
external EOS grid hash
`859b0c2360ff1da0144ada31add86b58790f39642020d407744cc3329f31b225`.
Keep original ρ,T, Z and all isotopes except one equal baryonic ΔX exchange
between H1/He4 (reduce H1, increase He4 or reverse). This changes no total
baryonic fraction and neither samples observed evolution nor generates
nuclear heat. Original 183 numerical source cells span X=.4768155..699992,
Z=.020000..0205724. Symmetric ±δX=1e−4, 5e−5, 2.5e−5 are frozen before
candidate outputs. Admit only exact existing source stencil support:

| Symmetric δX | Admitted | Rejected (original X upper bound) |
| --- | ---: | ---: |
| 1e−4 | 158 | 25 |
| 5e−5 | 164 | 19 |
| 2.5e−5 | 171 | 12 |

Largest-step 158 zone-order SHA256
`3bfb978d549dd10e8601a13dd432b010e813ca363998aa346e32f2ea7f0be0bc`;
other step IDs in the script/report. Only these common 158 enter refinement.
The remaining rows enter their own admissible step summaries, and all
predeclared exclusions are retained. The true atomic-density evaluations
also obey source hot thermodynamic bounds. No X/Z/ρ/T domain widening,
missing source stencil, fallback, or parameter fit.

Three different derivative routes at identical input coordinates:

1. Exact same numerical MESA source convention, **direct** original
   native FreeEOS at arbitrary X and fixed Z/ρ/T, no X-grid interpolation.
2. The existing numerical MESA source table reference; use its independently
   implemented original X blended quadratic / Z linear weights and local Q/T
   source interpolation. Compute analytic derivative of lnE by product rule
   on the two blended quadratics; multiply by E. Independently compare with
   public package centered finite differences. The derivative weights sum
   to zero and the source value reconstruction agrees with public EOS.
3. Exact archived physical isotope mapping to the original native evaluator,
   converting density and specific energy separately for each composition,
   comparing both H2 and neutral-atomic gauges. Independently evaluate the
   derivative at fixed atomic density and apply the analytic chain rule at
   **fixed baryonic ρ**:
   `d(C e)/dX = C (∂e/∂X)_ρatomic,T + C′ (e + ∂e/∂lnρatomic)`.
   Native source provides ∂e/∂lnρatomic. For neutral atomic energy subtract
   `H2_GAUGE_PER_MOL` from this derivative. C′ is determined by atomic mass
   H1 minus one quarter He4, not fitted or held constant across perturbations.

Predeclared maximum symmetric step change and physical chain-rule mismatch
≤1e−5, analytic vs public table centered derivative ≤1e−6, same-numerical-
convention table vs direct native derivative ≤1e−3 (0.1%). The physical
isotope convention and numerical MESA approximation are not equal models;
report their discrepancy without imposing convergence to the same value.
No relaxed derivative tolerance or inferred alternative composition.

## Actual outcomes

3,300 independent native source states, maximal original thermodynamic
identity residual 5.1071e−15. Both native and table symmetric step controls
converge, and true changing-mass conversion passes; the table vs direct
same-convention derivative does not.

| Control | Actual maximum relative/scale-aware error | Gate |
| --- | ---: | --- |
| Reconstructed table energy vs public package | 1.4281e−14 | pass |
| Table analytic derivative vs public finite differences | 7.442e−9 | pass |
| Common158 step refinement, table | 5.593e−9 | pass |
| Common158 step refinement, native routes | 3.990e−11 | pass |
| True atomic mass factor finite difference vs analytic | 7.574e−10 | pass |
| True physical neutral chain rule vs finite difference | 5.207e−11 | pass |
| True molecular-to-neutral derivative offset | 4.081e−9 | verified |
| Same numerical convention table/native derivative | 2.5362e−3 | **FAIL**, threshold 1e−3 |

The source numerical **energy value** error vs direct native is only
−2.1433e−5..+2.5652e−5 relative. Yet the composition derivative differs
−0.12616%..+0.25362% (with neutral gauge correction
−0.12629%..+0.25386%). A high-accuracy value is not evidence of high-accuracy
composition derivative. It remains necessary to distinguish original X/Z
source interpolation from approximate local Q/T interpolation, not tune to
force the derivative agreement. In exact isotope neutral gauge, direct
native dE/dX is **+1.2230..+1.22955%** versus approximate numerical neutral
source at same nominal baryonic-profile inputs; both are useful independent
results, not interchangeable EOS models or a known exact MESA profile energy.

Common158 largest-step physical neutral derivative range
7.7008246678125e14..2.325986473070e15 erg/g per X, numerical source H2 gauge
7.62904948315625e14..2.2998784595375e15 erg/g per X. For illustrative
δX=1e−4 decrement and fixed dt=1e12 s, native physical neutral composition
term 0.07700824..0.23259847 erg/g/s; native physical molecular gauge
0.07722428..0.23281450. The difference is the known gauge change
2.16035408e−4 erg/g/s, not new nuclear power. At fixed ρ,T the source
endpoint and time-centered composition formula coincide. No moving-state
first-law, composition mixing or predicted stellar duration is tested.

## Reproduction and scope

Run `scripts/verify_mesa_composition_energy.py` with `--new`, `--old`,
`--profile`, `--driver`, `--grid`, `--author-archive`, `--author`, `--mass`,
`--report` paths to the pinned external source archive and data, existing
original wrapper and sparse grid. Every source derivative state uses original
native executable; no author source/data redistribution. Report retains
admitted counts and rejected IDs, all comparison ranges and gate outcomes.

**M3 remains open**: this work does not define a complete evolving mixed
EOS, physically include intermediate unsupported elements, match a full
stellar envelope or run either MESA 26.4.1 track. No source-table derivative
bypass or silent physical-model substitution.

Actual source and independently installed report files are byte-identical,
SHA256 `d4969d4fd38450595601e54e66167d3975bb6ad1e315b801794484f8e781d5e5`.
Full installed suite **225/225 passed**, including six offline controls for
quadratic derivative reproduction across source X cells, weight rejection,
changing atomic density chain rule and neutral mass/gauge accounting. The
scientific derivative gate remains false despite passing software tests.
