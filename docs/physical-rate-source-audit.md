# Independent physical rate-source audit (M3 research)

The current candidate network has already been verified numerically against
independent implementations of its pinned REACLIB coefficients. That is not
the same as adopting the latest evaluated rates or matching MESA's chosen
source physics. This audit changes no production coefficients, weak
routing or screening, and does not close #13, #14, #16, #17 or #18.

## Reproducibility and provenance

- Current network snapshot: REACLIB 2025-03-30, SHA256
  `24e1f37c502cf8521109b7dd91cb73d2d4acf38f94ffd1fe1fb1e4beec3ba862`,
  AME2020 atomic masses and source labels in the installed package.
- Acharya et al., [Solar Fusion III](https://arxiv.org/html/2405.06470v2),
  Eqs. 2–4, 8–9, 20–21, Table 1 and corresponding reaction sections.
- Y. Herrera and A. Serenelli, [Astrophysical S-factors for H-burning
  stars](https://doi.org/10.5281/zenodo.13945119), v1.0, CC BY 4.0.
  Numerical S(0), first and second derivative recommendations are transcribed
  from the public text display. Published file MD5
  `77c28e007013f308157dd430d0975143`; direct raw-byte retrieval failed HTTP403.
  **The source bytes have not been authenticated against that checksum.**
  Missing derivatives are not interpreted as zero evidence.
- MESA 26.4.1 commit
  `c8c202662922a22b3efefa824473ad615c623afd`. Official source-only Git checkout
  (no bulk LFS hydration) provides committed upstream numerical output
  `rates/test/test_output`, SHA256
  `107c17cb2301f5910a50ab8c212c84ba5c256d359e586b7bf4865f1c561e7c7a`,
  and documented fixed-width metadata `data/rates_data/reactions.list`,
  SHA256 `3d906f219e836b1631436cd329bfb1d72fb0670f84ae5a48a64929b1d76348c9`.
  Both hashes are checked by the audit. The upstream test source
  `rates/test/src/test_rates.f90` calls `get_raw_rates`. This is **committed
  upstream test evidence, not a locally executed MESA build**.
- MESA source `rates/private/ratelib.f90`, SHA256
  `0a2fee330c11988740fb2f7a903942e5d1311300dcf3c2c4ea2351fed74a9961`,
  identifies historical pp/pep REACLIB handles as CF88
  ([Caughlan and Fowler, 1988](https://doi.org/10.1016/0092-640X(88)90009-5));
  source `rates/private/raw_rates.f90`, SHA256
  `5bf45a46436eb4d83f721e364ee37a4b61f8c8e5ad5fe7f930e50898ff5d53d2` describes the predefined
  raw-rate choices, including NACRE pp and N14p, CF88-type pep.
  Evaluate the historical numerical parameterizations identified there,
  without incorporating MESA source code or claiming direct authentication
  of the original CF88 tables.

With an installed STEL-EVO wheel and an authenticated source-only copy of
the pinned MESA checkout, run:

```sh
python scripts/verify_physical_rate_sources.py \
  --mesa-test-output /path/to/mesa/rates/test/test_output \
  --mesa-reactions-list /path/to/mesa/data/rates_data/reactions.list \
  --output /path/outside/repo/physical-rate-audit.json
```

Omit the two MESA arguments for the SFIII-only diagnostic. Do not download
the full MESA archive or hydrate LFS for this audit. The actual report has
60 threshold controls, 16 electron-capture comparisons and 34 hash-checked
committed MESA raw-rate comparisons. Independently installed Python 3.12
wheel reproduced the complete JSON byte-for-byte on this environment
(SHA256 `7ba69226a04cabeee35307293e9c61f9c744fd456992687daf9fcc14f638975c`;
SciPy 1.17.0, NumPy 2.3.5). Three beta-decay channels (N13, O15,
F17) are not included in that upstream predefined raw-output set. The Be7
raw coefficient is not the optional Vescovi total tabulated plasma rate,
which must be tested separately under identical conditions.

## S-factor controls: source versions, not production errors

Use the Maxwell–Gamow integral, without screening, with S(E) represented by
the reported threshold polynomial up to an explicit 100 keV cutoff.
Nuclear masses are estimated using AME2020 atomic masses less electron
rest masses; small atomic binding corrections are neglected at this
diagnostic accuracy. The exponential is rescaled at the Gamow peak for
stable adaptive quadrature. The neutral constant/linear/quadratic analytic
integrals and separate direct charged quadratures test normalization;
tightening quadrature from 1e−11 to 1e−13 changes the actual results by
<=2.67e−15 relative. The 60/100/150 keV cutoff and adjacent polynomial order
are separate sensitivity controls, not uncertainty estimates for missing
higher derivatives or resonances. Only seven reactions have complete
second-order threshold coefficients in the selected data. Others explicitly
report lower-order controls; these are not full evaluated rates.

At 15 MK the existing bare REACLIB / second-order SFIII control minus one:

| Reaction | Discrepancy |
|---|---:|
| pp | −1.599% |
| He3+He3 | +0.161% |
| C12p | +25.275% |
| C13p | +9.664% |
| N15pg | −11.026% |
| N15pa | −3.268% |
| O16p | −5.568% |

For all seven complete polynomials at 15 MK, 60 vs 100 keV changes the
integral by <=5.02e−6 relative; adjacent first-order vs second-order differs
by up to 5.98% (N15pa). At 40 MK, the 60 keV truncation changes O16p by
41.53% and 100→150 keV most affected complete rate by 0.178%. Those are
explicitly out-of-fit-window sensitivity indicators: the near-threshold
polynomial is **not** certified up to 100 or 150 keV, and an apparently
converged integral is not a complete physical cross section.

The current C12p and C13p source labels are ls09 and nacr. The LUNA
collaboration's newer [Skowronski et al., 2023](https://arxiv.org/abs/2308.16098)
evaluation reports substantially lower measured cross sections than much
older literature. JINA lists newer recommended sk23
[C12p](https://reaclib.jinaweb.org/detail.php?rateindex=303436) and
[C13p](https://reaclib.jinaweb.org/detail.php?rateindex=303439) entries,
both modified November 13, 2026, after our frozen snapshot. This supports
an evaluated-source explanation, not an established implementation bug.
A newly selected complete rate and exact source hash are required before
replacing them; the diagnostic polynomials must not become production fits.

## Electron capture and screening

SFIII Eq.20 (pep/pp) and Eq.21 (Be7) explicitly restrict their recommended
expressions to 10 < T6 < 16. This audit evaluates T6=10.1,12,14,15.9; no
extrapolation. H=.7, He=.3, rho=1,10,100,200 g/cm³, uses the network's
complete electron fraction. Candidate bare pep/pp after dividing by rho*Ye
exceeds Eq.20 by 23.76–30.68%. Weak-screened candidate ratios exceed the
same expression by 4.33–28.62%; the actual screened/bare ratio is
0.79834–0.99197. The comparison with the published solar expression is
not a verified identification of its plasma-screening convention.
The historic CF88 pep rate agrees with the pinned REACLIB pep fit to
0.0874% on these states, and its pep/pp ratio itself is discrepant with
Eq.20 by +22.64–28.82%. This points to source-version differences, not
a missing symmetry factor or density power. The bare REACLIB Be7
coefficient differs from Eq.21 by −1.254% to +0.196% in this narrow
temperature window; it is not a density-dependent plasma-rate validation.

The existing candidate weak screening treats pp and pep as separate
+/- charge pair exponents (cf. [Kushnir, Waxman & Chugunov 2019](https://doi.org/10.1093/mnras/stz904)).
The pinned MESA reaction metadata assigns both pp and pep the same
two-ion h1/h1 screening pair. Its pp exponents are rho¹ Ye⁰, pep rho² Ye¹,
consistent with the candidate bare density powers; its default screening
mode is chugunov (star/defaults/controls.defaults). A numerical
same-physics MESA comparison must specify no screening on both sides or
use a separately validated custom screening interface with consistent
coefficients. Merely selecting MESA's Salpeter option would not match the
candidate pep suppression. The existing physical screening route is not
relaxed or retuned to obtain a MESA agreement.

## Committed MESA raw-rate evidence

Two in-domain temperatures, 10 and 31.6227766 MK, have 17 common raw
channels in the pinned upstream output. Selected REACLIB / committed MESA
raw minus one:

| Rate | 10 MK | 31.6228 MK |
|---|---:|---:|
| pp | +1.824% | +2.996% |
| pep | −0.012% | −0.020% |
| pd | +13.347% | +8.932% |
| He3+He4 | +9.064% | +8.182% |
| C12p | +27.324% | +18.177% |
| C13p | +4.418% | +0.266% |
| N14p | −39.411% | −41.633% |
| N15pa, N15pg, O17pa | near zero | near zero |

MESA's predefined raw test route selects NACRE N14p, while the candidate
uses im05 (Imbriani 2005), so the CNO bottleneck strongly differs. These
are actual source differences of the compared configurations, not a claim
that one code is wrong. Exact matching requires a common frozen network,
explicit identical rate and weak-energy sources, density and screening
conventions, species abundances, EOS/opacity and boundary/mixing choices.
Neither the complete MESA microphysics build nor its required 1/3 solar
mass core-depletion tracks have been run. The M3 gates remain open.
