# Archived MESA core constraints and mixed table-builder source comparison

Research-only, related #16/#18 and [published MESA source
evidence](published-mesa-reference-evidence.md). A direct source
component comparison to actual archived MESA central reports, not
an executed MESA EOS, exactly recovered cell, realistic stellar
track, or frozen M3 acceptance.

## Provenance: two different composition conventions

Exact MESA 26.4.1 source commit
[c8c202662922a22b3efefa824473ad615c623afd](https://github.com/MESAHub/mesa/tree/c8c202662922a22b3efefa824473ad615c623afd).
The audited original [FreeEOS table
builder](https://github.com/MESAHub/mesa/blob/c8c202662922a22b3efefa824473ad615c623afd/eos/eosFreeEOS_builder/src/free_eos_table.f90)
reads `mass_frac_solar.txt` and scales 18 metal mass shares by
the specified total Z. The source `inlist_solar` selects EOS1
(options 3,1,-2) and specifies table version 51, logT 2.1..8.2
with spacing .02 and logQ −10.09..5.69 with spacing .03,
logQ=logrho−2logT+12. Its exact source atomic weights are
parsed from the original Fortran array and converted as
eps=mass_frac/atom_wgt; density is passed unchanged to FreeEOS.
These are MESA's numerical table-builder conventions, not the
physical exact baryonic-to-atomic density mapping established
earlier. The original source solar pattern (C=.171836, N=.050335,
O=.467356, Ne=.104831, Fe=.076433, etc.) is also **not** the
complete exact GS98 elemental pattern. It is deliberately
retained unchanged; no fitted adjustment to match observed
pressure, no relabeling full GS98, no omitted species silently
dropped from a physical mixture.

The direct original upstream FreeEOS 2.2.1 archive SHA256
a0c323a8a735c899db5e71f0286ce82ba262cc56382f5eb0dbe8432dc5b041e9;
GPL, no source/binary redistributed. Use the existing original
source library as built in [freeeos-reference.md](freeeos-reference.md)
and compile the project-native wrapper
`scripts/freeeos_mesa_builder_probe.f90` in place of the older
wrapper; it adds molecular-weight and other native outputs.
This build's isolated library SHA256
f9e861934c24029fa3691a47add80688ea5edb423163415fe29d55651ad093ea
and extended probe SHA256
8ede463d03e13af51b4e956672fb25af4e402fbe6a9227ee2611c8edd5eaf183.
No correction to original EOS source, no MESA table interpolation,
fallback or blend execution. Original MESA builder subtracts
radiation from native total pressure and adds it back when
storing the runtime pressure; the archived `log_center_P` is
the reported total EOS pressure (star/private/micro.f90).
Source entropy conversion to k_B per baryon uses exact MESA
Avogadro and Boltzmann constants; source molecular weight 1/xmu1.

Actual GS98 Type1 raw high-T OPAL file SHA256
dbb0ebb9a231e30201f7347f2033c72783ed8acc1f6abcaa57bb89f2df0b2ca3,
extracted from the previously authenticated single [MESA26.4.1 raw
opacity archive](https://media.githubusercontent.com/media/MESAHub/mesa/26.4.1/kap/preprocessor/kap_input_data.tar.xz)
47,137,640 bytes SHA256
148124653fa74bb54fe0d919df7f3ee6beb617d8f6b153401e3e3b86a0efa3a3.
No bulk LFS hydration. Raw opacity data not redistributed.
This uses the scaled-solar table **according to the same actual
MESA source selection policy**, not opacity for the exact
physical isotope family below.

The separate published SPYRES 1M test history, exact source
`LOGS_to_end_core_h_burn/history.data`, SHA256
7dcd6b5138515506ef55055eef0e13511ed0a8de33539efd27db20ebd871df1c,
31 full rows, from the independently published MESA run as
described in [published-mesa-reference-evidence.md](published-mesa-reference-evidence.md).
Both original start and H-burn-stage inlists and headers, and
17 exact MESA source files underpinning the rules below, are
authenticated by the verifier. The actual inlists use defaults
for EOS, gs98 opacity, Zbase=.02 and Type2 enabled. This archive
is not the frozen matched M3 inlist or 3M holdout.

## Conditional composition family from archived constraints

MESA source default initial `basic.net` contains h1, he3, he4,
c12, n14, o16, ne20, mg24. The archived inlists do not override
network; default adaptive network is off and auto-extension to
advanced network is gated at central H below 1e-10 and He below
.01 with much higher temperature/density. The archived stage
ends at H1 ~1e-4. We use this documented default as the
conditional inventory, not an independently logged proof of
every actual cell's composition.

MESA's `center_value` and `center_avg_x` apply the same
linear innermost mass-fraction 1e-8 averaging (source
star/private/star_utils.f90 and report.f90). With all basic.net
isotopes other than H1 and He3 having A=2Z, source chem_lib
`Ye = sum(X_i Z_i/A_i)` implies the exact conditional identity

```
XHe3 = 6*(Ye - 0.5 - XH1/2)
Z = 1 - XH1 - XHe3 - XHe4
```

No pressure values are used to infer these. The derived He3
range 1.13e-13..1.4436e-4 and total Z=.019878..020571
are actual source-history constraints under the network assumption.
Only H1, He4, C12 and O16 mass fractions are directly recorded
in this history; unlisted N14/Ne20/Mg24 mass fraction
ranges .00717259.. .01594427.

The reported mean Abar is not a linear moment in the mass
fractions. The source uses inverse ion abundance per cell and
then averages the resulting Abar; without per-zone data we only
apply Jensen: average total molar ion abundance >= 1/average Abar.
Subtract known isotope contributions and retain the resulting
inequality on unknown N14, Ne20, Mg24, plus their known total
and nonnegativity. Enumerate simplex intersections, vertices,
pair midpoints and centroid without fitting to pressure or
converting the inequality into an unjustified equality.
Use exact baryonic-to-elemental nuclear count mapping and explicit
Ne20/Mg24 spectator AME2020 masses (the pinned exact source from
hydrogen-reference.md); all species supported by this original
FreeEOS interface. Scale entropy and molecular weight consistently
with the physical density factor. The extrema of sampled nonlinear
EOS values are not rigorous interval bounds, and the complete
per-cell composition has not been recovered.

## Conservative predeclared source region

For the archived defaults, other EOS component off, CMS and PC
off, Skye enabled with polygon blend. The source Skye lower
left vertex is at least (logrho,logT)=(2.4,7.4), with .1 dex
blend width; conservatively restrict paired source comparisons
to reported logRho<=2.3 and logT<=7.3, logT>=6.5 with all other
documented FreeEOS limits satisfied. This gives 23/31 archived
reported states before observing direct source output; remaining
8 outside this conservative region, not asserted to be a
particular EOS blend. Reported central values are averages;
table fallback, exact cellwise EOS fractions and nonlinear
averaging are not known.

Type2 opacity fraction is zero if X>=.001 or dZ=Z−Zbase<=.001.
The actual `kap_eval` then uses min(Z,Zbase) for Type1 when
the archived default use_Zbase_for_Type1 and Type2 switches
are present. All 23 conservative EOS rows have Z>=.02
(with source precision tolerance) and Type2 off, so the exact
source-selected scaled-solar Type1 .02 table is available. Six
of the remaining eight rows also require another Z source.
No relabeling those rows as .02. Actual central opacity is not
recorded in this archive, so the opacity check is independently
reproduced source evaluation and physical derivatives, not a
comparison to a measured archived kappa or actual MESA opacity
interpolator. The EOS and opacity conventions are separately
explicit MESA approximations, not a proof that their elemental
distributions are the same.

## Actual source component results

All 23 paired source states accepted, independent original
FreeEOS direct EOS1 builder recipe compared to reported MESA
central averages:

| Quantity | min source/archived - 1 | max source/archived - 1 |
| --- | ---: | ---: |
| Total P | -6.4320e-10 | 2.4858e-5 |
| Entropy (k_B/baryon, builder convention) | -7.5852e-10 | 4.5772e-5 |
| Molecular weight (builder convention) | -7.0847e-5 | 1.9866e-9 |

Example final admitted row22: rho168.40774 g/cm3, T16.07670
MK, XH=.293156467, inferred XHe3=5.07058e-6, Z=.020452207;
archived P=2.511883666e17 dyn/cm2, entropy10.235346608,
mu=.903004434. Builder/direct pressure difference +2.4858e-5,
entropy +4.5772e-5, mu −7.0847e-5. Agreement is independent
source evidence consistent with the actual table-builder
approximation, not proof of exact loaded table node or blend.

Across 229 sampled physical nuclear-count states (86 family
vertices, plus deterministic interior points), sampled source
differences versus actual archive pressure +.47177%..+.73482%,
entropy +.42746%..+.67006%, mu −.71907%..−.46194%.
The distinct numerical approximation and physical source
conventions measurably differ; do not tune unrecorded abundances
to conceal this. Native thermodynamic identity maxima
3.553e-15 (builder) and 3.997e-15 (physical family). All
23 direct-source finite-difference checks: pressure log-density
1.7783e-10, log-T 9.8423e-11, Cv 1.4189e-10 relative,
normalized Maxwell residual 1.3679e-10. Actual source opacity
1.236197786..7.008553173 cm2/g, independent raw regex/SciPy
parser versus bounded model max relative 5.5511e-16; independent
physical log derivatives max absolute 3.6902e-10 at all23
states. No source-domain extrapolation or gap filling.

## Reproduction

Caller-owned MESA checkout at exact source commit, separately
published 1M archive directory containing the authenticated
inlists and stage history, original FreeEOS archive and locally
built own probe as described above, raw GS98 Type1 file and
pinned AME2020 source:

```sh
python scripts/verify_mesa_builder_constraints.py MESA_SOURCE \
    ARCHIVED_CASE FREEEOS_ARCHIVE FREEEOS_BUILDER_DRIVER GS98hz \
    AME2020_MASS_TABLE --output report.json
```

Actual source and independently installed-wheel reports byte-identical, SHA256
84ddf8f8ab181a8bc9e1f0d10d687500438a6f4e0d2b853b770e020ad2171df4.
The exact MESA and archive source hashes are in the report and
verifier; no raw tables, external code, native binaries, or
generated arrays committed. This is a source-compatible
mixed-composition component reference, not a production EOS
route, an exact physically matched whole star, or closure of
the frozen 1/3 solar-mass MESA evolutionary benchmark gates.
