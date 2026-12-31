# Primary LUNA evaluated carbon proton-capture rates (M3 research)

For #13/#14/#17. This is the primary evaluated **numerical rate table**,
not a threshold S-factor approximation, fitted current rate or a new
production network selection. No full rate snapshot replacement, weak-rate
or nuclear-energy convention change, screening-route change, source
extrapolation, or physical M3 acceptance claim.

## Source authentication and units

Skowronski et al. 2023, LUNA, [PRL 131 162701](https://doi.org/10.1103/PhysRevLett.131.162701),
exact public version [arXiv:2308.16098v1](https://arxiv.org/pdf/2308.16098v1),
actual retrieved 9-page PDF **403,692 bytes**, SHA256
`3d97c43496cf2ccb5ba9e4e81691b2e1570a91efa5676b8ca1a80df86a38eb26`.
The authors' supplementary Table I/II on PDF page 9 give evaluated
R-matrix extrapolation rates for 12C(p,γ)13N and 13C(p,γ)14N with low,
median and high values. 40 source rows per table from 0.007 to 1.000 GK;
only exact 15 nodes 7,8,9,10,11,12,13,14,15,16,18,20,25,30,40 MK enter
this diagnostic. The frozen candidate bare `coefficients()` domain is
5–40 MK; **the published table starts at 7 MK**, and no extrapolation below
that or above 40 MK is allowed in this hot reference. The higher-T source
rows are parsed for completeness, not used to fit the in-domain reference.
The publication reports cross sections measured down to ~68/61 keV and
rates from extrapolated R-matrix, not direct measurement at every solar
Gamow-window energy; source band uncertainty remains. Published low/high
bands are retained exactly; no inferred probability confidence level or
correlation model.

Note a dimensional typo in the supplementary table heading: prints
cm⁻³ s⁻¹ mol⁻¹. Eq.2 defines <σv> from cross section and relative velocity,
so the tabulated `NA<σv>` physically has **cm³ s⁻¹ mol⁻¹**, as in REACLIB.
No change of printed numerical values, no abundance/density/symmetry or
screening multiplier applied. T9 explicitly converted GK→K. Separate pp,
pep, weak capture and energy-convention issues remain unaddressed.

Research script authenticates PDF bytes first and passes those exact immutable
bytes to Poppler, no mutable path re-read by parser. `-raw` extraction
reads both complete 40-row tables without the separate superscript placement
in the `-layout` first row; independent manual checks of first/mid/last hot
rows and independent `-layout` extraction of both columns at T15/25/40MK
verify correct isotope/column assignment and exponent signs. Check complete
row counts, exact in-domain temperature list, strictly ordered positive
finite low/median/high, monotone T dependence. Raw PDF and full tables are
not committed, downloaded automatically or redistributed; caller supplies
exact public publisher file for the diagnostic.

Earlier published #43 audit identified newer REACLIB recommended `sk23`
C12/C13 entries (November 2026). Direct official JINA C13 detail page was
accessible (metadata only), but C12 detail and C13 fit-set links returned
Incapsula access protection despite HTTP200. No coefficient file recovered,
no bypass/retry loop. The actual authors' numerical evaluated tables are
stronger independent source evidence than guessing the inaccessible fit.

## Actual source comparison and interpolation control

At all 15 exact published hot nodes, frozen REACLIB bare rates compared to
LUNA median are **+29.6164–31.6828% for C12p** and **+11.0141–14.1108% for C13p**.
Neither frozen rate enters the respective published low/high band at any of
the 15 nodes. This is an actual evaluation/version discrepancy, not a code
normalization error (frozen bare rate arithmetic independently verified).
The independently transcribed SFIII solar threshold polynomial previously
showed differences in the same direction, but it was not a full evaluated
rate. Unlike that threshold model, this comparison uses evaluated source
rate values directly.

Research-only interpolation uses PCHIP of log(rate*T9^(2/3)) vs T9^(-1/3)
(the standard leading nonresonant charged-particle temperature shape factored
out). Exact source nodes returned unchanged; positive ordered bands and
strict monotone curve verified 1001 geometric T samples. No extrapolation.
Independent leave-one-interior-node-out errors max **.92722% C12p / .41389%
C13p**; alternating withheld rows max **.75317% / .37651%**. Numeric
interpolation gate 1.5% for these withheld controls only, not a physical
rate uncertainty claim. An independent manufactured exact Gamow-like
rate reproduces all interpolation/held-out values and source-node values;
negative/misordered tables, outside-domain T and invalid PDF rejected.

For the fast-13N-decay, local steady 13C approximation in the paper Eq.4,
number abundance ratio n12/n13 = rate13/rate12 (not mass ratio and not a
measured whole-star isotope ratio). Actual source median ratio range
3.68973–3.88824 in 7–40 MK; old frozen ratio lower by 12.306–15.551%.
Even the conservative cross-band range (rate13 low/rate12 high, rate13
high/rate12 low; not a statistical uncertainty interval) excludes the
frozen ratio at all 15 exact nodes. Four explicit hot states:

| T MK | evaluated median ratio | frozen bare rate ratio | conservative source cross-band |
|---:|---:|---:|---:|
| 7 | 3.68973 | 3.23566 | 3.34677–4.06114 |
| 15 | 3.80435 | 3.28714 | 3.44948–4.18868 |
| 20 | 3.82749 | 3.29399 | 3.45455–4.21348 |
| 40 | 3.88409 | 3.28008 | 3.51127–4.26187 |

These are local two-rate diagnostics assuming faster 13N beta decay. They do
not prove realistic stellar isotope equilibrium, rate selection or the CNO
bottleneck / total stellar luminosity, which depends on complete graph,
physical weak rates, screening and structure/evolution. Further integration
would require an explicit separate evaluated-source mode, exact authenticated
source/range selection, energy/weak convention and conservative evolution
validation, not a silent change to frozen REACLIB. No extrapolation to the
current candidate's 5–7 MK microphysics gap and no M3 closure on this basis.

## Reproduce

With installed STEL-EVO, optional Poppler `pdftotext` and exact authored PDF:

```sh
python scripts/verify_luna_carbon_rates.py /path/2308.16098v1.pdf --output luna-report.json
```

Actual reproduced report SHA256 `ebe3719790265f4839717f2bc5113beb352d4c4c7ba491f2aa1d16e5389eb8c5`.
Optional `--export-table luna-carbon-table.json` writes the deterministic
caller-owned canonical table artifact (2025 bytes, SHA256
`f347faf824fa6c35c6433d480d11147b2c052d0f822295360cdb5e754fa0fc86`).
It binds the exact source URL/PDF hash, numerical values, and unit/column
labels for a later explicit source loader. No hidden package rate switch.
No generated source array or raw PDF committed. The actual published source
uncertainty and interpolant coverage remain separate from frozen graph/M3
scientific acceptance.
