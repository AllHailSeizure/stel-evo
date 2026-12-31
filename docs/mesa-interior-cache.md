# Frozen source-only finite interior cache (754 zones, no BVP)

After reviewed #86, authenticate exact actual archived r24.08.1 profile
and old/new source versions, previous outer/inner EOS and opacity proofs,
old native high-T Type1 preprocessor and raw input, author FreeEOS native
builder and source archive. Freeze zones24–777 inclusive (754), same actual
mass/composition and pure FreeEOS, high-T opacity route only; zones1–23
explicitly excluded, so not photosphere or entire star. Old high-T formatted
GS98 Zbase=.02 source convention conditional as previously validated; actual
logged composition Z varies and is used in source-defined numerical
FreeEOS X/Z interpolation, not a true physical isotope EOS. No change to
historical energy/geometry/velocity rejected controls.

For every zone freeze q=logρ−2logT+12, t=logT at actual input, exact source
X/Z weights and pad4/6 original q,t stencils. Old high-T opacity R=q−t+6,
T stencils anchored pad6/8, source X brackets .35,.5,.7, original old
F8.3 formatting verified. Cache only original required nodes, exact
source keys/hash computed and recorded before native outputs; no new
external downloads, one CPU. Candidate domain q±one original EOS step
(.03), t±one original step (.02), intersect t≥3.88 and original opacity/
conductivity source bounds, strictly inside both anchored source tables.
No extrapolation, clipping or resizing after output. Derivative of pure
high-T source evaluated only as local mathematical table derivative;
no physical continuation below lower high-T domain. Stable conditional
Cox gradient subsequently justified by reviewed independent high precision
identity #86; unresolved velocity not a historical closure criterion.

Use source native batches and same numerical composition interpolation,
source node logPg/logE/logS/µ; add radiation pressure once. Precompute
optimized tensor not-a-knot spline and clamped-conductivity tensor, compare
against independent opposite-order source reconstruction at every center
and predeclared off-grid points: ±.25 original q step axial, ±.25 T
step axial, and four diagonal ±.75 q/T steps. Explicitly exclude only
points below frozen original high-T lower boundary; any other rejection
is a source/cache failure. Source spline value/derivative parity ≤1e−9,
centered source derivative FD ≤1e−7 (prior normalized EOS and log opacity
definitions); source thermodynamic identity and pad4/6 (EOS), pad6/8
(opacity) differences ≤1e−3, archived fields and prior independently
qualified source-center reference parity ≤1e−3. Conductivity optimized
clamped tensor parity ≤1e−9, derivative FD≤1e−6, original documented
low density clamp only. Source direct native spot checks on fixed every
17th zone starting24, plus24,532/533,560/561,777, at the same eligible
off-grid probes only; no independent target selection based on result.
Direct native at separate source X/Z nodes, reconstruct logs and
thermodynamic derivatives with same source composition approximation,
compare local pressure/energy/entropy/Cv/Cp/chi/gradad and other numerical
fields ≤1e−3. Old unrounded direct high preprocessor interpolation at
same off-grid points, source X interpolation: effective opacity relative
comparison ≤0.5% (new independent off-grid control; formatted table
runtime archived gate remains ≤1e−3). Do not confuse direct raw evaluation
with quantized source runtime. Freeze plan identities and hash before
native output. Explicit report every rejected/failed point, no qualification
if any retained probe fails. Synthetic optimized spline vs independent
polynomial/FD, strict extrapolation rejection, clamped conductivity tensor
parity using invented fixture, zone/probe identity controls. Full cache
artifact remains local, hash in reproducible report; no external source
tables or archive bundled to repo. No actual BVP, heating/evolution,
photosphere/full-star claim or M3 issue closure. A subsequent separately
approved BVP can only consume a hash-authenticated, fully qualified cache.

Frozen input-only plan produced before any native evaluations: canonical
SHA256 `7539ecfb93498e09f4d46b8e4b3ecdb7081e2257d73bef5cb3e86be6cd3e3ece`,
formatted plan SHA256 `5ab488fb7ae37a2ef41e4bfe32ad40c3081ea83374bc97ad9443fc850a3d2047`.
34796 original EOS nodes, 4884 original high opacity nodes, 3176 direct
native EOS states and 794 direct native opacity states. 754 zones, 50
fixed direct-control zones, 6786 total center/off-grid requests, 6781
admitted, five prospectively excluded pure high-T boundary probes (zone24
IDs3/5/7 and zone25 IDs5/7). All identities hard-pinned before execution.

## Actual source-only cache qualification

All 34,796 necessary original FreeEOS source nodes and 4,884 old high-T
opacity nodes generated; no native EOS source rejects. Independently
3,176 direct native EOS states and 794 unrounded old opacity states across
397 predetermined eligible off-grid probes. **754/754 zones and
6781/6781 admitted center/off-grid probes qualify**, five explicit
high-T lower-bound exclusions exactly unchanged. Source cache SHA256
`3e0e41bd7871511934a6657e8d81b619c2c241f9e888167da0eff8a395be4958`;
source report SHA256
`81ee2b02d94d809b786538912ac59592f53af88c021822f86c1c9ccbac28158c`.

| Independent/other control | Maximum error |
|---|---:|
| optimized EOS source spline parity | 1.66478e−12 |
| independent source EOS opposite-axis spline | 9.10716e−13 |
| EOS derivative FD | 2.43384e−9 |
| optimized opacity spline parity | 1.59095e−13 |
| independent old opacity spline | 1.39000e−13 |
| old opacity FD | 1.09210e−8 |
| clamped conductivity tensor parity | 3.61933e−14 |
| conductivity FD | 5.41766e−10 |
| effective opacity derivative FD | 1.51180e−8 |
| EOS padding convergence | 1.96166e−5 |
| opacity padding convergence | 2.20619e−6 |
| source thermodynamic identity | 7.89066e−5 |
| archived EOS maximum | 8.26168e−5 (Cv, zone52) |
| archived old effective opacity maximum | 1.18242e−7 |
| prior independent source EOS parity | 1.40532e−12 |
| prior independent source opacity parity | 1.01030e−14 |
| direct native off-grid EOS fields | 7.48574e−5 (Cv, zone24) |
| direct unrounded high-opacity off-grid approximation | 0.0038611062172745347 (0.38611%, zone279, below frozen 0.5%) |

These verify the fixed numerical mixture and high-T source cache on the
frozen localized domain, not actual whole-source/global MESA tables, true
isotope-mixture thermodynamics, dynamic physical structure, or a matched
stellar track. Three independent synthetic tests passed. No BVP executed;
future finite-interior structure trial must authenticate this cache/proof,
remain strictly inside fixed source box and satisfy separate center,
boundary, physical, numerical, refinement, and independent initialization
criteria. Outside candidate state is a rejection, not a reason for
extrapolation or reanchoring. Previously failed historical MESA energy,
geometry, explicit-Zeta gradient and velocity gates unchanged. No M3
closure, exterior photosphere or complete stellar model claim.

### Compatibility correction (Codex review P2)

The initial qualified implementation used `NdBSpline`, introduced after
this package's declared SciPy 1.11 minimum. Do not raise the dependency
for an optional research script. Apply the exact same clamped tensor
interpolation by evaluating the second-axis vector B-spline on the
first-axis coefficients, then a public vector-valued `BSpline` on the
first axis, including analytic derivatives. Both APIs and their axis,
coefficient and clamped boundary behavior are documented for SciPy 1.11.0:
[BSpline](https://docs.scipy.org/doc/scipy-1.11.0/reference/generated/scipy.interpolate.BSpline.html),
[make_interp_spline](https://docs.scipy.org/doc/scipy-1.11.0/reference/generated/scipy.interpolate.make_interp_spline.html).
No actual SciPy 1.11 environment was locally available; synthetic and
actual independent source validation run on existing SciPy 1.17.0, without
claiming minimum-version runtime testing. Original qualified report and
cache preserved, all frozen node/probe/domain criteria unchanged; no
BVP execution before compatibility review.

Before compatibility-rerun outputs, require exact plan and cache bytes,
identical admitted/excluded identities and all qualification flags; new
source/installed compatibility reports byte-identical. The solely replaced
conductivity tensor should preserve source effective/radiative opacity and
conductivity scalar values to 1e−12 relative and analytic derivatives to
1e−9 absolute against original qualified report. Original scientific
thresholds remain unchanged; report differences in numerical diagnostics
without using agreement to select the implementation or retune gates.

Corrected source run: exact plan and original cache bytes unchanged
(`3e0e41bd7871511934a6657e8d81b619c2c241f9e888167da0eff8a395be4958`),
all 6,786 identities and eligibility/qualification flags unchanged
(6,781 pass, five predeclared exclusions), every EOS field byte-for-byte
identical. Corrected source report SHA256
`b6a63c736d4e70151dc095c796d14757cde4919072c482851d1154739c612f86`.
Compared to the earlier qualified report, max effective opacity relative
2.22045e−16, raw radiative opacity exactly unchanged, conductivity
pot/cond relative 1.64313e−14, conductivity derivative absolute
1.55432e−14 and whole effective derivative absolute 1.33227e−15.
All predeclared compatibility and scientific gates remain satisfied; no
source domain or dependency-minimum change. The original qualified report
is retained separately, not silently replaced.
