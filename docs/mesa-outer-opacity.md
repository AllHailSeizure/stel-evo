# Actual archived outer-layer opacity: old high-T and conditional current low-T

Frozen before actual source opacity evaluation. Previous exact source EOS
report SHA256 `075100de98a641eda63a86fc5d4dfc8c7145cc3b8ff90c659b97db5171408b29`
qualifies all 560 outer actual r24.08.1 archived layers, original profile
SHA `1a04ac50da99d9d6727ba75638a3433296dd2d841907cb4d32feecfeb7d6d52b`,
zone hash `fc49ed1e75ec3fa381fde01869e611da4cade67faf8888a7181fe6af50e498da`.
Same exact frozen 560 outer layers; archive original opacity fractions:
1–12 pure low-T, 13–23 blend, 24–560 pure high-T. Type2/Compton/OP-mono
fractions zero. Actual X strictly .5<X<.7 (range .69999922–.69999999),
Z=.02 within 2e-12. This is original source prescribed numerical GS98
opacity convention, not replacing actual physical eight-isotope mixture.

## Independent numerical source controls

Cached exact original MESA `kap_input_data.tar.xz` bytes SHA256
`148124653fa74bb54fe0d919df7f3ee6beb617d8f6b153401e3e3b86a0efa3a3`
match both authenticated old/current LFS OID. Original GS98 high-T raw source
already pinned from prior 217-layer high-T preprocessor comparison. Ten
Ferguson author raw files authenticated directly inside original cached MESA
archive against pinned author SHA; extract only these small local files into
a temporary directory, no source archive/code redistribution or network.

Old high-T native source preprocessor driver SHA
`6af3ed62402b9af2e631d7ae63e3a982ba37ecbe298ade18fbc61001a741113a`.
Original old 37 logR nodes ×138 logT nodes, original source X=.5,.7
Z=.02, native raw vs native wrapper and exact F8.3 formatting, no masked
invalid/fallback source cells. For all actual high-T/blend states generate
only original required source-grid nodes, 2/4/6/8 pads. If symmetric pad
would cross true original table boundary, shift fixed-width contiguous
window to that true original edge (not extrapolation); still require actual
query strictly inside original table and pad. Same approach low-T.

The exact old Ferguson preprocessor is unavailable in the locally cached
older source. **Low-T branch deliberately reconstructs the conditional current
26.4.1 preprocessor**, with original raw author data whose archive bytes
are identical across versions; this is not proof of exact old low-T code
identity. Current source logT_points_lowT_2.7 (105) and inlist 46 logR nodes
−8..1. Authenticate current original `ferguson.f90`, `bipm_sg.f90`,
`interp_1d_pm_sg.f90`, `interp_1d_def.f90`, formats, input axes/inlist.
Author's LGPL modules are used externally, not copied into project.
`ferguson_outer_probe.f90` is a minimal independent wrapper, using original
native Steffen coefficient routine at full raw R rows and local four T
points like documented current `bipm_sg`. Original single-precision
coordinate conversion, exact source boundary epsilon and original ten
smoothing passes only below logT3.3 at high R; original F8.3 preprocessor
formatting. Independent Python Steffen safe slopes + Hermite evaluation,
float32 axis/smoothing/coordinate handling and current source native result
agreement ≤1e-6 in logκ; reject mismatches, no fallback. Native wrapper
compiled using cached user-space GNU Fortran 14.2.0-19 (no system changes):
`gfortran -O2 -cpp -I <source>/utils -c <source>/interp_1d/public/interp_1d_def.f90 <source>/interp_1d/private/interp_1d_pm_sg.f90`,
`gfortran -O2 -c ferguson_outer_probe.f90` then `gcc` linked only these
objects with `-l:libgfortran.so.5 -lm -lquadmath`. Actual exact external
driver SHA256 `74a4f6e6195cb04ba8c4aa85ef06bb3bf8bf5a81b45cc516f0bba2413b30cab0`.

Freeze original 4,822 unique source-grid node keys
SHA256 `c608e728635e26e7ad18c75d38ae1c3d7d266b1ea014abd9b307ef0c66da76e0`:
high-T 2,015 each X, conditional low-T 396 each X. At most64 queries per
batch, no source retry loop; a malformed/nonzero source batch rejected.
Additional 12 independent first/middle/last single-point source-order
checks across four source/X groups, exact native value and raw agreement
≤1e-10 absolute. Preserve rejected source keys and repeat failures.
Each local tensor spline independent dual-axis derivatives/FD from prior
old high-T source control, exact linear X source interpolation, original
old runtime log-opacity quintic blend (3.80–3.88) and derivative of blend
weight; check actual logged high/low fractions ≤1e-12. Original old
`condint` table and conditional default Blouin correction, independent
clamped cubic source table, conductivity interpolation in log ionic Zbar.
**78 actual photosphere layers below logρ−6** use explicit old source
boundary-clamp of conductivity lookup; original actual density retained
in conversion to κ and correction, clipped table derivative zero. Exact
source-convention reproduction, not claiming a physical low-density
conductivity extrapolation. Record clamp flag per layer. No density outside
upper original source domain, no arbitrary clamp of radiative source.

Record raw author radiative interpolation (and explicit unavailable/masked
raw cases) separately from numerical processed radiative source and harmonic
combination with old conditional conductivity. Original archived measured
column `opacity` is effective opacity, not raw radiative. Check independent
whole effective derivative at h=1e-5 in logρ/T and independent conductivity
FD, fixed layer stencil; per-layer effective relative archive gap≤1e-3,
pad6→8 change≤1e-3, derivative/independent gates≤1e-6 (underlying original
local spline source derivative checks stricter). No changing gates after
actual outputs. Preserve all 560 inputs/provenance, missing/rejected nodes
and rows; no inference of true stellar evolution, no default route, no M3
closure.

Offline analytic controls: original-axis anchors/outside rejection, Steffen
monotonic/linear tests, source blend derivative, explicit conductivity clamp
actual density, invalid old native cells rejected. Five tests pass. Cached
original Steffen wrapper vs independent Hermite on synthetic nonmonotone
input points max6.1e-8 logκ, no actual author opacity evaluation yet. Initial
offline conductivity tensor test identified wrong independent array axis,
corrected before actual data; source physical/numerical gates unchanged.

## Actual frozen negative and exact old high-T component result

Pre-native script SHA256
`e4c8b13ae8452bb4498c4dc024890edeab3192c7430844b6871fc583407b0a27`;
protocol before result SHA256
`2b3a6c411e9fd27d620172e8429d9c7c8bc2e5712a87169bd7d1562f2c4a991a`.
Actual source report SHA256
`4858e9ce9a6e76c9732e9985971f34fe1ec40fc17a406adb21b5ed64a117530b`,
same installed native result. **Overall qualification false; all 23
low-T/blend layers unqualified.** All 4,030 old high-T source nodes pass,
all 6 independent high-T repeats pass, all **537/537** pure high-T actual
outer layers (24–560) individually qualify. Archived effective relative
κ −4.857e-8..+5.168e-8; fine pad6→8 max1.234e-6; independent local tensor
spline ≤1.126e-13, local FD≤1.269e-8, whole effective FD≤1.457e-8,
conditional conductivity FD≤3.069e-10. 55 of those qualified high-T
layers use explicitly original old source conductivity boundary clamp;
23 remaining photospheric layers unqualified before conductivity evaluation.
Raw author radiative/effective conditional controls remain available on
all560, raw effective difference −2.846..+4.608%, not processed source
parity. No physical low-density conductivity accuracy claim.

Conditional current low-T: **385/792 rejected source nodes** because
independent Steffen comparison 1.0013e-6..3.9150e-6 exceeded 1e-6; no
format-only rejects. 190 X=.5,195 X=.7, two independent low-T repeats
reject. All low-T/blend layer stencils intersect rejected nodes; no
fallback, none qualify. All original source node keys and rejection reason
retained. Actual source grid SHA256
`9cfcd85b598d7312694b3e56f5a51e088c9b1e64eaa54ab7db7b952d640f1329`.

### Observational-only current low-T coordinate diagnostic

Separate `ferguson_outer_diagnostic_probe.f90` retains identical native
source math, exposes actual native single precision lr/lt, interval IDs,
four intermediate R values and final T-polynomial coefficients only;
compiled with same cached original source modules/flags, exact executable
SHA256 `c7d9a0b86941fab7d5eac9707c273c5ba64547e197aaf1e9e98aa40951a9280a`.
Actual diagnostic on the same 792 low-T nodes compares against original
wrapper for every new output and verifies all exact 385 originally rejected
key+error pairs. Every original node outcome and original report unchanged;
no source fallback, no threshold or old acceptance change. Original NumPy
float32 log10 coordinate calculation differs from actual native Fortran
coordinates: max |ΔlogR|2.38419e-7, |ΔlogT|4.76837e-7. Actual interval IDs
match independently. **At identical actual native coordinates**, independent
Hermite evaluation max1.53785e-7 across all792 points, including all385
original rejects; original independent source threshold 1e-6 would be met
on matched coordinate input. R intermediate max2.38419e-7, same-R T-only
max1.53785e-7, native final polynomial float64 recompute max1.25428e-7.
This isolates coordinate calculation mismatch rather than failure of
conditional current raw source or Steffen coefficients. Do not accept
original rejected points on a diagnostic; a separately approved independent
source-compatible coordinate implementation must reproduce exact native
coordinate identities before a new candidate run. Old low-T version
uncertainty remains; no true stellar evolution or M3 gate closure.

Diagnostic source and installed SHA256
`0aed6f8a49933ce4dfdf709bfe8b5dd07340674864f29ee1371217f6b9ac8526`.
