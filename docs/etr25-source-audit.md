# Independent ETR25 laboratory rate and oxygen-branch audit

Related #13, #14, #17. Research-only comparison against the frozen
2025-03-30 REACLIB coefficients. This does not replace any default
rate, add a network reaction, change screening/stellar energy
conventions, admit trajectories, or close M3.

## Primary source and conventions

Christian Iliadis et al., The 2025 Evaluation of Experimental
Thermonuclear Reaction Rates, ApJS 283:17 (2026),
[DOI 10.3847/1538-4365/ae2bdc](https://doi.org/10.3847/1538-4365/ae2bdc).
Exact author manuscript [arXiv:2601.20059v1](https://arxiv.org/pdf/2601.20059v1),
3,338,661 bytes,
SHA256 dc2bd1e5ca5e957da0aeff63b90e84a9f4aa43cd38e62a5f6f6b33d9148cc68e.
This authenticates the arXiv manuscript actually parsed, not the
publisher's final PDF bytes. The source uses ground-state target,
nondegenerate/nonrelativistic Maxwell-Boltzmann interacting nuclei,
bare laboratory N_A<sigma v> in cm3 mol^-1 s^-1 (Section 2 and
Appendix E.2). Appendix C.2 discusses removing laboratory electron
screening from measured inputs. Plasma electron screening and
thermally excited target corrections are distinct stellar physics,
not included or changed here. Low/median/high are the **actual**
16/50/84 percentiles; f.u. is the separately tabulated lognormal
approximation, not a way to reconstruct asymmetric actual percentiles.

Tables 6 D(p,gamma)3He (Moscoso et al. 2021), 11
3He(3He,2p)4He and 12 3He(alpha,gamma)7Be (Iliadis et al. 2016),
21 16O(p,gamma)17F (Iliadis et al. 2022), 23 17O(p,gamma)18F,
24 17O(p,alpha)14N. The latter is present in STEL-EVO; Table 23
gamma product is omitted from its truncated cold CNO-I/II network.
The 17 exact published T nodes in current 5--40 MK interval are
5,6,7,8,9,10,11,12,13,14,15,16,18,20,25,30,40 MK; select only the
unparenthesized experimental-source columns (not high-T statistical
model rows). Parse both pdftotext -layout and -raw output using
different decimal row parsers; require exact agreement for all
102 rows including all four columns. Independently evaluate frozen
REACLIB coefficients in 60-digit Decimal using the exact frozen data
and compare to installed package values, no refitting.

The source's [Zenodo data record](https://doi.org/10.5281/zenodo.17610211)
contains non-Bayesian outputs only (CC0). Direct author
[Duke TUNL data page](https://astrodata.tunl.duke.edu/build/html/ETR25.html)
explicitly excludes the Bayesian files. Direct exact machine-readable
outputs downloaded for both competing oxygen reactions:
- [TMatch_17O_pa.out](https://astrodata.tunl.duke.edu/build/html/_downloads/56e9c9b661a554edd63fac57da0d7337/TMatch_17O_pa.out):
  4,239 bytes, SHA256 277f3dac5d2b2b529a4ff2849423abd4b76e743b2adc2fd7d8a3b068c5cf587e,
  RatesMC 2.2.2, 50,000 samples.
- [RatesMC_17O_pg.out](https://astrodata.tunl.duke.edu/build/html/_downloads/74c74864043d775f80e0fc1d862450af/RatesMC_17O_pg.out):
  4,254 bytes, SHA256 3f5c6ab60629b79eb0e15d97a939a89b94195f4e5942e9c3d184bc742e703d90,
  RatesMC 2.2.2, 50,000 samples.
Both machine outputs agree exactly with the manuscript on the 17
covered nodes and all four columns each. Do not claim independent
execution of RatesMC, access to joint sampling correlations, or
machine-readable Bayesian outputs for the four other reactions.

## Measured coefficient comparison

Frozen rate / source median - 1 (not model heat or abundance error).

| active reaction | frozen source label | range relative to ETR25 median | inside 16th–84th bands |
|---|---|---:|---:|
| pd | de04, de04n | -1.0740% to +.28295% | 17/17 |
| he3he3 | nacrn | -.32119% to +.04784% | 17/17 |
| he3he4 | cd08n | -.83584% to +.09375% | 17/17 |
| o16p | ia08n | -5.19802% to -3.59320% | 2/17 |
| o17pa | il10r, il10n | -56.94913% to +16.23419% | 14/17 |

Maximum independent coefficient relative difference 1.91e-14.
These are differences between independent evaluations; the exact
old coefficients are reproduced, not erroneous numerical sums.
Source percentile bands are actual provided single-reaction
coverage intervals, not a validation acceptance threshold.
At 15 MK frozen o16p is 4.85081% low; frozen o17pa is 1.39263%
low relative to median but within its broad source interval.
The latter has interference-sign sampling and asymmetric
percentiles. In this temperature interval reconstructing low/high
from median/f.u. can differ from actual source percentiles by
up to 27.112% for o17pa; preserve actual tabulated percentiles.

Independent withheld-node diagnostic for shaped PCHIP in
Gamow coordinate -T_MK^(-1/3), log rate (no extrapolation).
Maximum relative over internal withheld nodes and all three
percentiles: pd .06847%, he3he3 .14447%, he3he4 .11780%,
o16p .15270%, o17pg **19.2831%**, o17pa **18.9841%**.
Sparse oxygen source resonance transition makes this interpolation
unvalidated for routing O17 rates; no interpolation used in exact
node comparison or in any production path. This is a withheld-node
diagnostic, not an actual interpolation error bound. No adoption.

## Fixed reservoir and omitted branch

Separate manufactured fixed rho=100 g/cm3, Xp=.7, Y4=.07 mol/g,
Ye=.85; p+p and pep unchanged, bare unscreened coefficients.
Algebraic D source equals pp+pep, D sink pd. He3 source equals
that D flux; He3 balance 2f33+f34=production, f33=(1/2)rho
lambda33 Y3^2, f34=rho lambda34 Y3 Y4. Solve stable positive
quadratic and independently check normalized scalar root.
O17/O16=rate16/rate17alpha in truncated steady chain with no
other O17 channels (hypothetical fixed reservoir). Make all
2^5 actual percentile-corner combinations for varying source
rates; no joint probability or confidence interval asserted.
This approximation does not evolve abundances or enforce
fixed-reservoir normalization; at 5 MK steady He3 X~.0795
would not even be trace, explicitly flagged as a failed
trace-reservoir approximation, not a star. At 15 MK median
source changes D equilibrium +.26512%, He3 -.06868%, relative
ppII/III feed fraction +.10581% (absolute .0801744 to .0802592).
O17/O16 alpha-only steady ratio changes +3.63449% at 15 MK;
over nodes -55.34457% to +22.56580%. At 15 MK bare o16p/o17pa
e-fold times are 47.1055/51.1453 Gyr frozen vs 44.8205/50.4330
Gyr evaluated median, so steady state is not implied for the Sun.

The actual omitted gamma-capture branch is conditional on an
O17 nucleus capturing a proton. Compute lambda_gamma /
(lambda_gamma+lambda_alpha) from genuine ETR25 author outputs.
Median across exact 5–40 MK nodes .00415720.. .35658350
(0.4157%..35.6584%); independent percentile corners
.00239202.. .49169304. At 15 MK gamma/alpha medians
4.873e-21 / 8.976e-21 cm3 mol^-1 s^-1, giving conditional
gamma fraction .35186656, corners .19994234.. .48922028.
These are intentionally independent percentile corners, not a
joint confidence range (the resonances can be correlated).
They do not establish total omitted heat or actual O17 abundance.
A tiny instantaneous whole-network omitted heat audit cannot by
itself validate isotope topology over a long CNO trajectory.
Need evaluate O18/F18 chain, reaction rates/Q/weak neutrino,
conservation and actual abundance/energy impact before any
network expansion or acceptance. Do not add a missing sink
alone or tune alpha rates to absorb it.

## Actual unmatched MESA history postprocessing

Reuses exact previously validated published SPYRES MESA26.4.1
1M_pre_ms_to_wd/LOGS_to_end_core_h_burn/history.data
SHA256 7dcd6b5138515506ef55055eef0e13511ed0a8de33539efd27db20ebd871df1c,
author source/manifest and limitations described in the earlier
actual history audit. 31 sparse recorded center states, 17
within 5–40 MK (age 5.349827 Myr to 9.262910 Gyr), only eight
intervals with both endpoint densities in retained 1–200 g/cm3
range. Not the frozen matched M3 track; never reproduce the
author's result by claiming local execution.

Diagnostic dimensionless unscreened center O16 encounter exposure
H = integral rho X_H lambda16 dt, sampled only across covered
temperature nodes. This uses actual source T, rho and X_H but not
actual plasma screening, mixing, transported fluid elements or
O17 abundance. Interpolate ETR O16 low/median/high for history
only (withheld diagnostic above); do not bridge uncovered
temperatures. All-temperature exposure includes densities outside
our current bare-burning domain and is explicitly not a candidate
stellar calculation. Compare trapezoid-in-age to alternative
log-linear-in-age positive hazard integral; sparse source
resolution cannot certify convergence.

| diagnostic | ETR25 median | frozen bare |
|---|---:|---:|
| all T-covered trapezoid | .78194822 | .74276551 |
| all T-covered log-linear | .74676669 | .70936293 |
| density endpoints inside trapezoid | .09432642 | .08969762 |
| density endpoints inside log-linear | .08795087 | .08364248 |

ETR low/high trapezoid all T-covered .75047176/.81407606;
inside endpoint density .09054358/.09821579. Actual model
center O16 mass fraction drops .009380527645 to .003879959001,
but O17 is not recorded and O17 gamma leakage cannot be inferred
from this alone. Source median conditional gamma branch over
recorded center T from PCHIP about .20244.. .35658, alternative
log-linear in Gamow coordinate .19337.. .35618, max absolute
interpolant change .01327. Given ~19% withheld-node uncertainty
for O17 rates, this is only a sparse interpolation diagnostic.
The exact tabulated branch fractions above remain the primary
source evidence. No physical source routing or M3 gate closure.

## Reproduce

    python scripts/verify_etr25_sources.py /path/2601.20059v1.pdf /path/author-oxygen-output-directory /path/history.data --output report.json
    python -m pytest tests/test_etr25_sources.py

Requires pdftotext for the caller-owned source audit, not for
offline manufactured controls. No generated outputs, third-party
raw source or external data bundled. Source and separately installed report byte-identical SHA256
377fe15414eeceef4151d1b52c59a69b3d3deae36ec891acf9232275d7cb4471.
191 installed-package offline tests passed locally.
