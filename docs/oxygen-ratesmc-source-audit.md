# Bounded author RatesMC O17 source comparison: failed combined gate

Related #13/#14/#17. This records a genuine negative result for
cold strong-rate interpolation feasibility after the exact-node
[ETR25 source audit](etr25-source-audit.md) and
[CNO alternate graph control](cno-alternate-source-control.md).
No dense rate table, source substitution, production routing,
screening, stellar evolution or M3 acceptance.

## Provenance and unavoidable historical ambiguity

Original published author output files and SHA256 in the ETR25
source audit, also checked exactly against the manuscript:
`RatesMC_17O_pg.out` computed 2023-09-05 21:25:34,
`TMatch_17O_pa.out` 2023-09-06 13:49:19, both RatesMC 2.2.2
and 50,000 samples. No embedded Git hash or original RNG seed.
The current author [RatesMC GPL-3.0 repository](https://github.com/rlongland/RatesMC)
has a 2.2.2 version bump Aug31 2023, followed by
[`7f6e1b8cffd6dfa4471e40a69dc3d3c97a5b7147`](https://github.com/rlongland/RatesMC/commit/7f6e1b8cffd6dfa4471e40a69dc3d3c97a5b7147),
Sep5 07:32 EDT, the most recent public date-compatible commit.
It changed interference handling; a later Sep25 commit changed
interference sign. The date-compatible commit is a candidate
not proof of the author's exact original binary.

The official [ETR25 author input repo](https://github.com/TUNL-Reaction-Rates-Group/2025-rates-evaluation)
provides both O17 input files at immutable main commit
3f6feda6e045056c0aa078311dcc0a2969c5565b, path
`RatesMC_Input_Files/RatesMC_17O_{pg,pa}.in`. Their raw bytes
match the older public July27 2025 commit 62eb8100a0154218279820fffbab1944e17e69d,
when the files were at repository root, but no contemporaneous
2023 input checksum exists. The November 2025 vETR25 tag
actually contains README only and is not a usable input snapshot.
The 2025 input-repository interference-sign correction changed
O18(p,alpha), not O17. Do not relabel either available input
as proven exact historical bytes.

| Caller-owned original input | SHA256 |
| --- | --- |
| RatesMC_17O_pg.in | cce46e96f63151c81522bec368cc681c1507e002ef2d07f2e2a2ea2654d6720c |
| RatesMC_17O_pa.in | d4c5e5741c73a9245f65fb8b0b6c15805ab10f9d6bc16749635195f52afb2a8b |
| Author source mass_1.mas20 | e8599c6d7f724fac91934e59f1b9de8fb8f63e820f4b39456b790665ed2a3307 |
| Author source nubase_3.mas20 | 87c17e1d7113c68f4fe1c65b5174f36fbc51d8dc7befe105f31df0eaf97b67c4 |

Isolated original C++ source compiled with g++ -O2 -std=c++14
and GSL runtime version 2.8. Official Debian libgsl-dev_2.8+dfsg-5_amd64.deb
SHA256 001b4c5106aa74fcfa39acc1bd193cf045591eb48b2660a8835a82577be2830e,
extracted as caller-owned development headers, no system install.
Original executable SHA256
184dbad09e363bffd9847103c1de2b9ea62cb945ca064d3a411826b928492451.
GPL source, source inputs, binary, generated sample arrays and
logs are not redistributed in STEL-EVO.

## Bounded pilot and predeclared published-node validation

The source hardcodes the temperature list in defineTemperatures
and overrides the environment's initial RNG seed with random_seed.
In the isolated source copy, change only that temperature list
and the seed value (compiler-defined RESEARCH_SEED), not reaction
physics or numerical integration. Each channel's original input
is unchanged except sample count 50,000 -> 2048.
Run with GSL_RNG_TYPE=mt19937, seeds 2026123101 (gamma) and
2026123102 (alpha), 17 exact original cold nodes
5,6,7,8,9,10,11,12,13,14,15,16,18,20,25,30,40 MK.
The source-edit patch SHA256
2182ef6625c3f0080da080510a953cbfb031a0de241585b539a44624c5b26311
is recorded for provenance, not redistributed.
The initial 256-draw six-node pilot was a feasibility check,
not an acceptance criterion: gamma 14/18 and alpha 18/18
published q values within diagnostic 99% sample order-stat intervals,
chosen for that diagnostic; no subsequent seed selected by agreement.

Predeclare the combined comparison before observing the 2048-draw
results: 102 q16/q50/q84 values (2 channels x17 temperatures x3).
For each reported original quantile, obtain its two bracketing
order-statistic ranks from the GSL interpolation convention
q*(M-1), M=50000. For continuous distributions the CDF of the
k-th order statistic is Beta(k,M+1-k), and the count below the
published value in an independent sample of size n=2048 follows
the beta-binomial predictive mixture. Conservatively use lower
and upper bracketing ranks, with simultaneous family alpha=.05
via Bonferroni across all 102 comparisons. Compare the rank
interval of the rounded published number (half last decimal unit).
No independence across the temperature comparisons is assumed.
A distribution compatibility test under these assumptions is
not proof of exact historical RNG, code, inputs, or physical
truth; failure does not identify which difference caused it.
Require all 102 compatible before any dense inference.
Reject missing/nonpositive/nonfinite total samples or actual
source integration error/infinity. Threshold energy crossings
and Anderson-Darling diagnostic warnings are recorded explicitly.

Gamma single-thread runtime 153 s, alpha 512 s, sequential only,
with max 360 s/720 s and 200 MB per-file cap. The original
program intentionally returns status 1 after closing its files
and printing Farewell; verify actual completed sample counts and
source logs instead of interpreting status 1 as successful or
failed in isolation. All 34 x2048 total samples valid positive
finite, both original-node runs completed, no integration error
or infinity reported.

## Results: keep the gate failed

Gamma 29/51 compatible, 22 misses:
* q16 at 5,6,7,8,9,10,11,12,13,14,15,16,18,20 MK;
* q84 at 8,9,10,11,12,13 MK;
* q50 at 20,25 MK.

Gamma medians −1.71899% to −0.46641%, worst absolute q difference
2.48617%. The q16 predictive ranks in the new sample are [270,388],
q50 [944,1104], q84 [1660,1778]; many q16 observed ranks ~400–406.
Alpha passes 51/51, median −2.31919% to +1.18990%, worst absolute
q difference 3.05109%. Both channels report subthreshold resonance
crossing 4 times at each node; alpha logs three additional
Anderson-Darling diagnostics. The misses are correlated across
temperature, not 22 independent failed physical measurements.

Combined 80/102, **predeclared gate fails**. No alternate seed,
no source version tuning, no dense temperature grid or new route.
The earlier ~19% withheld-node interpolation problem is still
open; even small relative quantile differences cannot override the
declared statistical criterion. Alpha alone is compatible, not
certified exact or physically validated.

## Reproduction / evidence

The research-only statistical script takes caller-owned published
machine outputs and completed original-source run folders called
published-pg and published-pa:

```sh
python scripts/verify_ratesmc_oxygen_source.py PUBLISHED_OUTPUT_DIR RUN_ROOT --output report.json
```

SHA256 of the frozen analysis script before source outcomes:
9a257110bbb683284ac33e63d2052167293f540306c4b13e8ee903ac8790ddcf.
Its parameterized verifier reproduces the frozen output byte for
byte, report SHA256
dbb258df7bac672ae3518178d0e39d1f600a3184780cd5f8dc19a9896afa73d9.
Full numerical details for every percent/rank/miss preserved by
that verifier rather than raw samples committed to Git.

| Actual local source run artifact | SHA256 |
| --- | --- |
| pg research input | f4b9beab956d97ad0aa00fd32179cf342188b8154959bd34ed9fc9f975d76526 |
| pa research input | 630d8eb66138885ade0cf39e8215ef06c397bbbc321048cd9e02c1fc623439fe |
| pg research binary | bcaf16ddd1ea55302880ae1cd51035ec6ffdae7924684226dd2c1b37c76544e0 |
| pa research binary | 744e6d5944f9597d5c5e1b8ba762346700d9d2f5384113b4766f9fa69edf766c |
| pg RatesMC.samp | 15de9671aa7acbf34ab2f009527fa169da8a090042faec147e330f5910d0eb0b |
| pg RatesMC.out | b41d8f4a7e4a127b3897df84ad71fb62ed1fcb2bee82251b7625fb64bbabe42c |
| pg RatesMC.log | 8f8a7bc6acd2d367ec00cd8050bb767f6d0184440eaf7a353cbbf4ae97c3495d |
| pa RatesMC.samp | 3a8f18f484b9ad6718fc7d4626a85257e3863edfde6abe78bfa32e4373c9a5a3 |
| pa RatesMC.out | 8846d3d295519b1b2cccb492dbc25f97c24704d52e6c5818f90a652247131fc1 |
| pa RatesMC.log | b6030c6c8ef471f78f0425fc6f4edb2044ea5815fa392a1f50a2c8f301547efb |
