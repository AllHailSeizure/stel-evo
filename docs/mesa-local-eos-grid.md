# Bounded local reconstruction of archived MESA EOS table interpolation

Research-only follow-up to [the direct source audit](mesa-builder-core-constraints.md),
related #16/#18. This reproduces three reported central quantities in an
actual independent 1M MESA 26.4.1 history using locally generated original
FreeEOS stencils, **not** a full native MESA table, executable MESA run,
recovered physical isotope mixture, or matched stellar evolution track.
The same conservative 23/31 core rows (0–22) are selected by the previous
fixed source policy. Rows 23–30 remain excluded. The 3M holdout is untouched.

## Frozen source rules and distinct approximation

Exact original MESA 26.4.1 source commit
[`c8c202662922a22b3efefa824473ad615c623afd`](https://github.com/MESAHub/mesa/tree/c8c202662922a22b3efefa824473ad615c623afd).
Reuse previous authenticated inlists, history, constants, exact EOS1 source
recipe, original FreeEOS 2.2.1 source archive and independently built wrapper.
Three additional source files are authenticated: `rn_all` lists the actual
X/Z grid for the original version-51 tables, `eosdt_load_tables.f90` sets
not-a-knot bicubic spline edges and transforms gas pressure, energy and entropy
to natural logs, and `eosdt_support.f90` defines second-derivative bicubic
interpolation and analytic derivatives. The exact `eosdt_eval.f90` applies
the X/Z mixing rules and the coordinate chain rule. No data source fetched
anew; hashes are in the verifier. The original FreeEOS source and raw data
are not redistributed.

The original builder grid is logQ = −10.09..5.69, spacing .03, and logT =
2.1..8.2, spacing .02 with logQ = logρ − 2logT + 12. The low-Z X axis is
0,.1,...,.9,1−Z. We use the original source's **actual equal-spaced interior**
X weight formula (blend of two quadratic stencils) and linear Z weights on
its neighboring nodes, independently comparing the X weights with Lagrange
products. Source boundary/fallback interpolation is not implemented and is
explicitly rejected. Only the conservative X/Z interval needed for these
23 rows is allowed. No assumptions about full-domain continuity.

Generate the original native EOS1 outputs at exactly these source-grid
nodes. Each local Q/T cell contains the two bracketing nodes and padding of
2, 4 or 6 nodes in each direction; all three padding widths were fixed
before source evaluation, not chosen to tune agreement. Use nested
SciPy not-a-knot cubic splines, independently checking against piecewise
polynomial `CubicSpline` in the opposite axis order and with centered finite
differences in Q/T. This is a **local approximation** to the global table's
bicubic spline, not the native MESA interpolation source or its exact global
second derivative coefficients. The result retains the original builder's
composition approximation (including assumed effective helium mass), not
physical isotope densities. Source table Pgas is log(Ptotal−Prad);
restore Ptotal using MESA's exact radiation constant, evaluate energy and
entropy in their original EOS1 convention, and use source linear (not log)
μ. The native builder would invoke a separate MESA fallback if invalid;
we instead reject nonfinite, off-grid, source-invalid, or bad derivative
nodes. No replacement values, extrapolation or fallback.

## Actual independent source result

Original FreeEOS builder wrapper SHA256
`8ede463d03e13af51b4e956672fb25af4e402fbe6a9227ee2611c8edd5eaf183`.
10,054 original native evaluations at 22 distinct X/Z compositions, 66
additional fresh-process checks (first/middle/last per composition), no
source-rejected node or substituted EOS. Native fresh vs batched source
max scale-aware change 2.014e−16. Local B-spline vs independent reversed-axis
piecewise spline values and first derivatives maximum scale-aware difference
8.520e−13. Centered finite difference maximum 7.022e−10. Padding 2→4 and
4→6 relative changes respectively ≤4.260e−9 and 4.380e−10 across P,E,S,μ;
this measures local stencil sensitivity, not a certified bound on global
coefficient differences.

| Quantity | Direct original source, maximum relative error vs archived report | Padded local source interpolation, maximum relative error vs archived report |
|---|---:|---:|
| Total pressure | 2.4858e−5 | 8.8829e−12 |
| Entropy | 4.5772e−5 | 2.3162e−12 |
| Molecular weight | 7.0848e−5 | 5.3960e−12 |

Last included point (row22) local P=2.511883666346016e17 dyn cm−2,
E=2.234190219318495e15 erg g−1, S=10.2353466084162 k_B per baryon,
μ=.9030044337332969. This is genuine close corroboration of the **specific
MESA numerical source convention and interpolation** in this archived core
history, without tuning abundances or fitting pressure. It does not show
agreement of the exact isotope mixture or of STEL-EVO's independently
implemented evolving EOS. The source history does not give independently
observed E, opacities or local Eulerian profiles. No claim of same source
binary or complete native global table.

Using derivatives of the local interpolated functions (not copying the MESA
stored derivative fields), max normalized Maxwell energy residual 6.060e−8,
entropy-vs-Cv relative residual 2.521e−7, Maxwell entropy residual 2.595e−7.
These are local sampled consistency checks, not guarantees of global
thermodynamic consistency or an evolving composition derivative/first-law
ledger. Neither source model is routed into production evolution. No M3
acceptance or other open scientific gate is closed by these results.

## Reproduce

Use the same original source and independently compiled native wrapper from
`mesa-builder-core-constraints.md`; arguments reference local original source
files, not generated/fitted reference values:

```sh
python scripts/verify_mesa_local_eos_grid.py \
  --mesa /path/to/mesa-26.4.1-source \
  --archived /path/to/1M_pre_ms_to_wd \
  --archive /path/to/free_eos-2.2.1.tar.gz \
  --driver /path/to/freeeos_builder_driver \
  --output local-grid-report.json
```

Actual report byte-identical under separate source checkout and installed
wheel execution, SHA256
`281b7e790d340d3d4eaed9e3ed6b633a9c53a520a2fd96769488125b28b52394`.
The report is generated, not checked into source; it includes 23 rows,
original source/driver checksums, composition count/source nodes, padding
variation and independent validation. Offline tests separately verify the
source composition interpolation on exact quadratics and linear Z,
manufactured tensor spline and derivative behavior, and domain rejection.
