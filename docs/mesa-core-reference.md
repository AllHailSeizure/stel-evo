# Sparse mixed-core research EOS and held-out MESA profile

Research only, related #16/#18. Builds on [source-grid validation](mesa-local-eos-grid.md).
The route is explicitly named `MesaCoreReference` and never selected by the
stellar structure/evolution code. It expects an external generated local
grid and caller-supplied exact SHA256. No MESA data, original upstream code,
FreeEOS binary, or published profile is bundled. This is not an independent
implementation of a physical exact isotope EOS, MESA's global table, or a
matched M3 stellar evolution trajectory.

## Independent held-out source and version evidence

The University of Arizona Steward Observatory course ASTR400A (Fall 2026)
[publicly provides a 1M main-sequence MESA profile](https://carlnotsagan.github.io/ast400a/assignments/ica4.html)
under section b. Exact `1m_ms_profile.data` (5,244,806 bytes) from its
[download link](https://carlnotsagan.github.io/ast400a/_downloads/853caea1028ad4b857f2bc62ae962dd5/1m_ms_profile.data),
SHA256 `1a04ac50da99d9d6727ba75638a3433296dd2d841907cb4d32feecfeb7d6d52b`.
Header: MESA **r24.08.1**, gfortran13.3.0, aarch64-macos SDK24.7.1,
20251006, model370, 777 zones, 164 original columns, initial mass1M☉,
initial Z=.02, current mass .9992858425M☉, 3.045303265 Gyr,
central X=.4737455543. The source provides actual local full eight-isotope
fractions, μ, Cv, ∇ad, Pgas, total P, entropy and EOS/opacity component
fractions, not just central averages. No original inlist or compiler binary
is asserted; the profile's evolutionary conditions are not the frozen M3
1M or held-out 3M reference. Do not infer its unrecorded parameters.

Exact original MESA 24.08.1 source tag commit
[`5c166bf174b477823a2ca0031c4f57210c8e67a8`](https://github.com/MESAHub/mesa/tree/5c166bf174b477823a2ca0031c4f57210c8e67a8)
versus 26.4.1
[`c8c202662922a22b3efefa824473ad615c623afd`](https://github.com/MESAHub/mesa/tree/c8c202662922a22b3efefa824473ad615c623afd).
The official EOS archive **LFS pointer**, not hydrated data, is byte-identical
between versions; OID SHA256
`fb7aed3e88b3ed295630f3c3ec8133c19fd3b0cce0580011474f1e5510ee47c1`,
1,386,142,312 bytes. The original raw OPAL archive pointer is also identical
(OID `148124653fa74bb54fe0d919df7f3ee6beb617d8f6b153401e3e3b86a0efa3a3`,
47,137,640 bytes). No bulk LFS hydration. Original EOS builder `inlist_solar`
and `mass_frac_solar.txt` are byte-identical; `rn_all` differs only shebang.
Exact source numerical routines for Z interpolation, X interpolation, local
Q/T table retrieval, bicubic evaluation and spline construction compare
identically under narrow comment/whitespace normalization; `free_eos_eval`
differs by one redundant `implicit none`. This is static source comparison,
not proof of compiler/binary equivalence. Both original versions use the
same constants and source default nonlinear X interpolation. Older source
`star/private/report.f90` converts entropy to k_B per baryon; profile exporter
reports it and actual stored Cv/∇ad. The source `total_energy` column is a
mechanical section energy and **not** compared to this EOS internal energy.
All original source files used for version/provenance checks are pinned in
the verifier. The actual old profile is independent validation of the same
published EOS table **data identity and numerical conventions**, not the
entire matching stellar model.

## Bounds, data and no fitting

Before evaluating candidate values, the conservative previous 23-row source
policy (logT6.5..7.3, logrho−18..2.3, logQ−9.9..5.5, Type1 Z policy) plus
actual pure FreeEOS/high-T radiative opacity component fractions selected
exactly zones **561–777**, 217 consecutive original zones; zone ID hash
`8e28cfafc654e8cd19461925ca488a65871a71f89fed8148cedf256a608d50f1` for
comma-joined indices. Observed domain logT6.50071656..7.16936723,
logrho−.24563856..2.07477518, logQ−1.24707168..−.26395928,
X .47374555.. .69999913, Z .02.. .02057239. These rows extend from center
out to .944168M☉ enclosed mass. Other 560 zones remain untested here.

Research route hard bounds logT6.5..7.3, logrho−.25..2.3, logQ−1.25..−.18,
X .29.. .700000000001, Z .019999999998.. .0206, chosen from the previous
conservative controls and actual held-out input domain (not model agreement).
Even within that box the supplied external data must contain **every**
required original source node in the local padded 14×14 stencil for all
source composition corners. Missing cells, out-of-domain inputs, corrupted
or duplicate data, a nonexplicit source composition convention, or grossly
inconsistent local thermodynamic derivatives fail closed. No extrapolation,
source fallback, composition fitting, or isotope-lumping is performed.
No continuous-box accuracy claim; this is sparse local interpolation.

Use exact source grid original FreeEOS EOS1 evaluation to generate only the
10,612 required nodes from held-out **input** ρ,T,X,Z, never P/S/μ etc.
Independent route implements strict-domain local tensor not-a-knot cubic
splines with reversed-axis piecewise polynomials, source X blend of independent
quadratic Lagrange weights and Z linear weights. Restore MESA radiation
pressure separately and derive Cv, Cp, χρ, χT, Γ1 and ∇ad from derivatives
of the local EOS functions; these are not interpolated native MESA derivative
columns. The source convention remains `mesa-freeeos51-eos1-scaled-solar-numerical`
with total X/Z and original scaled-solar pattern, not the actual local isotope
abundances. The separate physical mapping control uses the eight original
isotope abundances and explicit Ne20/Mg24 spectators, original native
FreeEOS at physically mapped neutral atomic density and baryonic conversion
with original pinned AME2020 mass data. It does not claim an evolving energy
gauge or fit to archived pressure.

## Actual held-out results

| Quantity | Maximum relative difference versus actual archived layers |
|---|---:|
| Total pressure | 4.668e−11 |
| Gas pressure | 4.670e−11 |
| Entropy | 1.622e−11 |
| Molecular weight | 4.149e−11 |
| Function-derived Cv vs stored Cv | 2.511e−5 |
| Function-derived ∇ad vs stored ∇ad | 1.080e−6 |

All eight-isotope sums and actual archived Ye/abar/zbar independently checked;
max absolute moment discrepancy 6.662e−16. Local EOS function-derived
Maxwell energy ≤2.557e−7, entropy vs Cv ≤3.519e−7, Maxwell entropy ≤2.573e−7.
Exact physical isotope mapping vs the recorded MESA numerical convention
is distinctly different: pressure **+0.5990% to +0.7454%**, entropy
**+0.5333% to +0.6691%**, μ **−0.7349% to −0.5859%**. This independent
known-species control is not a reason to alter masses, fit pressure, or
silently replace exact physical composition with the MESA effective pattern.
The numerical source comparison is genuine, but actual evolution coupling
needs separately verified composition energy derivatives and complete physics.

The profile's reported opacity is **radiative plus electron conduction**,
not radiative opacity even when highT opacity component fraction is 1.
A separate source pilot using original Cassisi/Potekhin conductivity and
conditional old MESA Blouin default, not a fitted correction, found effective
raw-table interpolated opacity versus archived −1.6686%..+1.4982%; this
is left as a separate source preprocessor/interpolation research gate. No
claim that this EOS reference closes full opacity or matched evolution.

## Reproduce and use

Caller-owned exact MESA source versions with original LFS **pointer** files,
original independently compiled FreeEOS source wrapper, actual public profile
and original AME2020 source; no large EOS archive download required. The
provided wrapper and source archive pins are documented in
`mesa-builder-core-constraints.md`.

```sh
python scripts/verify_mesa_core_profile.py --new MESA_26_SOURCE \
  --old MESA_24_SOURCE --profile 1m_ms_profile.data \
  --archive free_eos-2.2.1.tar.gz --driver freeeos_builder_driver \
  --mass AME2020_MASS_TABLE --grid local-core-grid.json --report heldout.json
```

The generated report and external grid stay outside the repository. Use an
exact caller-known SHA256 and explicitly label the numerical composition:

```python
from stel_evo.mesa_core_reference import (
    CONVENTION, MesaCoreComposition, MesaCoreReference,
)
ref = MesaCoreReference("local-core-grid.json", expected_sha256=grid_sha256)
comp = MesaCoreComposition(X=0.4737455542790243, Z=0.020548106323585724,
                           convention=CONVENTION)
point = ref.evaluate(118.78871441057545, 14769548.82764607, comp)
```

The reference is not configured as an `EvolutionEOS`, does not support
changing nuclear composition derivatives and cannot supply cells outside
this verified sparse domain. Separate source and installed-wheel executions produced byte-identical
external grid SHA256
`da35534d0631c2f584a49acb608beeac471ddcaa11ad472c2f470f8c3dd1544a`
and report SHA256
`01e1141cfa89547188a489dd8e83e1ff9826514d91a0396245c0b0a18d961e43`. No release or M3 scientific issue closure.
