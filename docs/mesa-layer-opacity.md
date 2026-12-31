# Original source high-temperature opacity and conduction, held-out profile

Research-only follow-up to [the sparse mixed-core EOS reference](mesa-core-reference.md)
and #16/#18. This evaluates the same previously frozen 217 original zones
561–777 of the independent real r24.08.1 1M profile, not a new selected
subset. It reproduces source high-temperature opacity preprocessing,
conditional conductive opacity and local interpolation; no production opacity
routing, EOS coupling, full table, or matched stellar evolution claim.

## Original source and coordinate rules

Exact original MESA 24.08.1 commit
[`5c166bf174b477823a2ca0031c4f57210c8e67a8`](https://github.com/MESAHub/mesa/tree/5c166bf174b477823a2ca0031c4f57210c8e67a8),
older and current pointer identities and profile provenance as established in
`mesa-core-reference.md`. The frozen zone ID SHA256 is
`8e28cfafc654e8cd19461925ca488a65871a71f89fed8148cedf256a608d50f1`.
Raw original GS98 source `GS98hz` SHA256
`dbb0ebb9a231e30201f7347f2033c72783ed8acc1f6abcaa57bb89f2df0b2ca3`
(previously authenticated 47 MB original source archive, byte-identical LFS
pointer between versions). Original source `opal_type1.f` SHA256
`4fb8030815b007dab7a2cdfc246808246f8135f291373c792561c7581c104cc8`.
Old MESA preprocessor uses version38, GS98 scaled-solar composition, Z=.02,
logR −8..1 with .25 spacing, 138 logT points from `logT_points_highT_8.7`,
X axis 0,.1,.2,.35,.5,.7,.8,.9,.95,1−Z. Only the needed X=.35,.5,.7 and local
R/T cells were generated. Old source defaults X-linear interpolation;
local nonuniform R/T not-a-knot tensor splines imitate the corresponding
native global table (not the native global spline coefficients). Original
source `fixed_metal.f` explicitly writes each preprocessed **log10 κ** in
Fortran **F8.3** format; thus original single-precision OPAL smoothing
and this .001 dex quantization are genuine source processing, not fitted
adjustments to match the profile.

Original MESA `eval_opal_type1` can retry at higher T for unavailable
source values. The separate project-native driver calls both direct
`opacgn93` and the original wrapper on unchanged source, compares direct and
wrapper outputs exactly, rejects source-invalid/fallback discrepancies, and
uses the same original `T6=T*1e−6`, R=ρ/T6³ and native F8.3 formatting.
An independent decimal formatting comparison is performed on **every** node.
No original upstream source or binary is redistributed. The small project
shim supplies only IEEE nonfinite checking and fatal source-error behavior;
it is not the MESA utilities implementation or evidence of a full MESA
executable. Exact old original source hashes are in the verifier. Original
source object SHA f78122fe65c16b017b6494b4e8bcc19b2223b6fc7e78cd06f1527e65755e5a05;
isolated compiled formatted wrapper SHA
`6af3ed62402b9af2e631d7ae63e3a982ba37ecbe298ade18fbc61001a741113a`.

## Conductive opacity and default assumptions

Actual profile field `opacity` is radiative **plus electron conduction**,
not just highT radiative opacity despite logged pure highT component fraction.
Old defaults `include_electron_conduction=.true.`, `use_blouin_conductive_opacities=.true.`,
`use_Type2_opacities=.true.`, `use_Zbase_for_Type1=.true.` and GS98 are
source-authenticated. Original inlist unobserved, so Zbase=.02, default
conduction/correction and X-linear interpolation are conditional assumptions,
not claims of actual recorded configuration. The actual profile logs no
Type2/Compton/monochromatic contribution at all selected zones.

Original small Cassisi/Potekhin source `condtabl.d` SHA256
`d5774685ffaae8ecbc7ad10bb360f53bac25520577c1ae5c5874223239219a61`,
byte-identical in 24.08.1 and 26.4.1. It holds 15 average ionic charges,
71 log-density and 29 log-temperature nodes (log thermal conductivity).
Reconstruct exact table interpolation convention: zero endpoint first
slopes, bicubic logK in logρ/logT, linear logZbar, and the published Blouin
et al. (2020) [conductivity correction](https://ui.adsabs.harvard.edu/abs/2020ApJ...899...46B/abstract)
in original source `condint.f90`. Inputs are actual full eight-isotope
moments, verified against profile zbar. Combine `κ_eff=(1/κ_rad+1/κ_cond)⁻¹`
with independently checked derivative chain rule. No extrapolation, clamping,
unknown mixture substitutions or hidden source defaults.

## Actual layer comparison

Predeclared original pad widths2,4,6,8, with p8 only as boundary-sensitivity
check; pad10 would cross original logR domain and is rejected. 1,476 original
source evaluations, 9 fresh-process isolated repeats zero differences,
direct vs original wrapper bit-equal, native F8.3 vs independent formatting
exact throughout, no rejected/missing/filled source cell. At 351 matching
original raw-source coordinates logκ differences unrounded preprocessing
−.0067926..+.0097306, quantized −.007..+.010; expected source smoothing and
formatting are distinct from the raw opacity. Independent raw parser array
parity, exact source-linear interpolation cross-check and original
conductive table cross-check included. Original raw radiative vs **total**
comparison is not treated as a matched observable.

| Effective opacity comparator | Relative range vs actual 217 archived layers |
|---|---:|
| Raw GS98 trilinear + identical conditional conduction | −1.6686% .. +1.4982% |
| Original unrounded native preprocessing + local spline + conduction | −.0610002% .. +.122839% |
| Original F8.3 preprocessed local pad-6 spline + conduction | −6.854e−7 .. +1.002e−6 |
| Original F8.3 preprocessed local pad-8 spline + conduction | **−1.183e−7 .. +7.663e−8** |

Center actual effective opacity1.373002071741603 cm²/g, original preprocessed
pad8 plus conditional source conduction1.373002152322194 cm²/g. Raw source
trilinear plus same conduction1.373962920902354; unrounded native pad8
1.373831372188073. Center original conductive κ1188.1733399479392, Potekhin
(no Blouin)1195.211915454069. The actual source raw vs total residual was
preserved as a negative baseline, not ignored. Original preprocessing and
F8.3 data precision account for most of the previously unexplained difference
without fitting opacity or stellar profile parameters.

Preprocessed quantized pad2→4 max1.674e−4, 4→6 max1.951e−5, 6→8 max9.652e−7
relative effective-opacity changes; this is explicit local interpolation
boundary sensitivity, not a rigorous full global table bound. Opposite-axis
independent spline values/derivatives ≤1.111e−14, finite differences
≤2.012e−9 absolute in log coordinates. Conductivity independent values and
derivatives ≤3.051e−14, conductive finite difference ≤3.104e−10. Actual
profile does not independently report the log partial derivatives and those
are separately numerical consistency checks, not observed derivative parity.

## Reproduce (original source remains external)

Use original exact source checkout, user-space gfortran, minimal project
shim and caller-provided original raw data, no original source code or
raw source data included. For example (gfortran can be a separately supplied
user-space compiler; no system installation required):

```sh
gfortran -O0 -c scripts/opal_type1_utils_shim.f90
gfortran -O0 -cpp -ffixed-line-length-none -std=legacy \
  -fallow-argument-mismatch -I /path/to/old/mesa/utils -I . \
  -c /path/to/old/mesa/kap/preprocessor/src/opal_type1.f -o opal_original.o
gfortran -O0 -c scripts/opal_type1_probe.f90
gfortran opal_type1_probe.o opal_original.o opal_type1_utils_shim.o -o opal_driver
python scripts/verify_mesa_profile_opacity.py --new MESA_26_SOURCE \
  --old MESA_24_SOURCE --profile 1m_ms_profile.data --raw GS98hz \
  --driver ./opal_driver --report opacity-report.json
```

Actual report generated in isolated research workspace, no archive, profile,
source array, native binary or report committed. Source and separately installed-wheel executions produced byte-identical
report SHA256
`a52533da05fec83338fc9b238a57f3a7c95c66b0cfc89b34667b331c3761ae05`. Offline tests independently exercise
source direct/wrapper/rounding rejection, local polynomial derivatives and
bounds, Blouin and harmonic derivatives. This is compelling independent
layer-scale corroboration of the specific MESA numerical microphysics
conventions, not evidence that all EOS/opacity/network couplings or forward
stellar evolution are solved. M3 acceptance and #16/#18 remain open.
