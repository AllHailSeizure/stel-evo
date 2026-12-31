# Frozen conditional hot-core stationary burning source audit

This follows the finite-interior numerical structure study (#88–91) without
any further mesh-only retry. No complete stellar evolution, network,
historical abundance, energy partition or MESA 26.4.1 validation is claimed.

Use the authenticated earlier independent public r24.08.1 1-Msun snapshot
(profile SHA256 1a04ac50da99d9d6727ba75638a3433296dd2d841907cb4d32feecfeb7d6d52b,
age 3.0453032647866011e9 yr, zone 1 exterior/777 center). Freeze all
777 inputs, and select zones only by original independent numerical
T=5–40 MK, density 1–200 g/cm³. The precomputed actual selection is
171 contiguous zones 607–777, comma-separated zone digest
92fe0458022284d69b84beb5213084fe94322b09ecde162d531359df61703874.
606 unsupported zones cannot be assumed negligible; report their actual
archived eps_nuc integral with original dm=10^logdq × Mstar, not a
candidate omitted-channel bound. Old profile_getval source authenticated
(2f5a5d3a843d278494676d1115c112f36d64b5aa32d1e2ddbcea7d5493c3cf7f):
category columns are eps_nuc_categories, eps_nuc maps s%eps_nuc.
Exact old historical net/inlist and category neutrino conventions are
not known. Raw archive category sum and signed comparisons are diagnostic,
not same-physics accuracy gates. Do not calibrate to any archive value.

Use exact existing 20-reaction candidate pp-I/II/III, pep, hep, cold
CNO-I/II graph, REACLIB20250330 source file SHA256
24e1f37c502cf8521109b7dd91cb73d2d4acf38f94ffd1fe1fb1e4beec3ba862,
manifest SHA256 1d8e7f4089be4f2ad907aa975ef7b2133b073a514e2e45b60a0e92cbd889a3ad.
Independent raw selection parses fixed-column data and compares every
selected coefficient. AME2020 neutral atomic masses authenticated SHA256
2f202b6407b9c47bcf390445c663d783280fb4636d44891ad8f902fe91f68959,
verify all reaction atomic mass-excess Q, baryon and weak charge change
(0 strong, −1 weak), constant candidate neutrino losses separate.
No additional d+d, hot CNO, leakage, helium, thermal neutrinos, mixed
plasma corrections or temperature-dependent weak/neutrino validation.
No new code or data path in production, no source redistribution.

Observed p/He3/He4/C12/N14/O16 fixed reservoir relative composition
with Ne20/Mg24 explicit inert spectator masses and charges, not silent
dropping. Frozen measured fraction sum and archived charge check.
The absent D,Li7,Be7,B8,N13,C13,O15,N15,F17,O17 are *hypothetical*
stationary traces, never inferred historical quantities. Solve each
production = destruction at fixed observed parent reservoirs: D from
pp+pep/pD, Be7 from He3He4/(ec+p), Li7 from ec/parent capture, B8
from Be7p/decay; N13→C13 from C12p, O15→N15 from N14p, F17→O17
from O16p. He3 remains an observed reservoir, not a stationary unknown.
Use separately derived independent stoichiometric affine matrix solve.
Trace funding modes: proportional draw from all eight measured fractions,
or draw solely from proton reservoir. Include trace-dependent charge
and electron density in rates via fixed-point iteration, max100, relative
change ≤1e−10 with trace floor1e−30; final trace sum X≤1e−3, nonnegative
and total baryonic mass 1±1e−10, trace residual ≤1e−10 relative to
sum absolute source terms (floor1e−40), explicit/linear trace parity
≤1e−10. Destruction time of every trace no longer than .01 archived
age (Julian year 31557600s), not a claim of local time-history validity.

Three explicit candidate choices: bare REACLIB, bare plus authenticated
MESA26.4.1 S13 HDF5 SHA256 d7a4c9e995eda50a568be968a5b3fa953711e09f695b12c71370d07b1f40b5ef
(all3672 original numeric grid already compared to CDS VizieR in #32),
and classical weak Debye plus the same S13 only when every graph
pair is admitted at |h|≤.2. Do not exploit zero initialized traces
to skip reachability. HDF exact log-source grid converted to ephemeral
TSV canonical digest db0cdd842b2099e737947de32a94842d89380a3b67ec50ba2e76be63afc59245
using actual sequestered file, not raw VizieR transport bytes; independent
SciPy log-bilinear in source coordinates, no double rho×Ye for Be7.
Pep charge-pair factor −1, Be7ec zero. This is source-convention
numerical comparison, not validation of full physical plasma rates.

Independent 60-digit Decimal thermal coefficient evaluator, separate
rho/density powers, weak electron density, stoichiometry, factorial
symmetry, charge moments and chemical potential. Candidate vs independent
coefficients and flux ≤1e−6, original net RHS and energy (gross, ν, pp,
CNO, total heat) ≤1e−5; floors rate1e−300, flux/RHS1e−40, heat1e−20.
Separately report term-scaled RHS and preserve literal net-RHS cancellation
failures. Normalized baryon and weak charge ledger ≤1e−12.
Allocation heat sensitivity ≤1% at exact paired zones for robustness,
not statistical uncertainty. No source uncertainty bands or actual
physical equilibrium inferred. Compare raw pp/CNO/eps_nuc signed local
and integrated values for both all evaluated and separately qualified exact
matching zone sets (zero denominators explicit), no agreement threshold.
No fallback, missing source claims, omitted chemistry certification,
historical dedt reconstruction or M3 #13/#14/#16/#17/#18 closure.

## Actual strict negative and first-state localization

Source/installed original report byte-identical SHA256
fca3450688671ccbf8669a8719da30fcb90f0f08f091919ef5644ffc7845d953.
All 171 zones × both allocations rejected in each of bare and bare+S13
because stationary trace mass exceeds 0.001. All 171 × both allocations
of weak+S13 rejected for reachable |h|>.2. **Zero actual candidate
evaluator/heat states**, no local flux/energy agreement or archive
comparisons claimed. For all 777 original archive cells,
eps_nuc integral 3.3771633194757337e33 erg/s, supported spatial subset
3.376997079001017e33, excluded 1.6624047471696253e29 or 0.004922488%
of the original archive heat. This is not a bound on candidate missing
network energy. Raw category integrals sum exactly to total archive
eps_nuc; pp 3.356043660487594e33, CNO 2.111965898813935e31, tiny other
categories. Historical category assignments/weak energy partition unknown.

Separately replayed the exact first zero-trace input and first rejected
proposals (same under both allocation modes). Original report hash
required, independently reproduced all six route/allocation rejection
lists; no new fixed-point iteration or evaluation past the cap. Separate
localization report SHA256
0df18f35a7aeaac152be6cfffb670839e208303c5ada0bf4ab78d58876ae921a,
also source/installed byte-identical. Bare first trace X sum
0.010699207797010932–0.01848784785057337; S13
0.010699207797283854–0.01848784785057337. O17 dominates all171
(first hypothetical X 0.010693152322888061–0.017320302591326425).
Independent affine matrix maximum relative 4.15375e−16 bare,
4.72382e−16 S13. **O17 destruction time is 29.5492–3.1201930e15
times archived stellar age** in all171, far beyond 0.01 age. This is
an invalid imposed stationary approximation, not a missing historical
abundance measurement. No valid trace state, heat or weak regime.
Reachable max |h| 0.3610635605141618–0.43833473574260245;
C12p,C13p,N14p,N15pa,N15pg,O16p,O17pa reject all171, Be7p,
He3He3,He3He4 reject124; no screened result or alternate fit.
Never relax the trace, age or screening caps to get an output.
