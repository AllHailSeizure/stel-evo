# Cold CNO alternate recycle/leakage source control

Research-only continuation of [ETR25 source audit](etr25-source-audit.md).
Related #13/#14/#17. Not a production rate switch, entire hydrogen
network, stellar evolution track, or milestone acceptance.

## Source and weak energy conventions

* Exact pinned JINA REACLIB 2025-03-30 and AME2020 source data from
  pynucastro commit bca1eaabf8aac1baa10a014aed6f54a44c56caa2, hashes
  as in [hydrogen-reference.md](hydrogen-reference.md). REACLIB SHA256
  24e1f37c502cf8521109b7dd91cb73d2d4acf38f94ffd1fe1fb1e4beec3ba862,
  Git blob a5c649c0ca5b1555323c7a5fa27a144eee056cff. AME2020 SHA256
  2f202b6407b9c47bcf390445c663d783280fb4636d44891ad8f902fe91f68959.
  Numerical coefficients evaluated in independently parsed 60-digit
  Decimal over the exact fixed temperature nodes; the existing
  retained frozen REACLIB rates must agree to 1e-12.
* Exact ETR25 arXiv manuscript [2601.20059v1](https://arxiv.org/pdf/2601.20059v1),
  SHA256 dc2bd1e5ca5e957da0aeff63b90e84a9f4aa43cd38e62a5f6f6b33d9148cc68e.
  Two independent PDF text parsers agree at all 119 exact source
  rows for tables 21,23,24,25,26,30,31. Both graphs use the same
  evaluated O16(p,gamma)F17 and O17(p,alpha)N14 to isolate topology.
  The expanded graph adds exact published median rates for gamma
  and alpha channels at the fixed source temperatures; other new
  F19+p rates use exact pinned JINA coefficients. No ETR interpolation,
  plasma screening, or thermally excited state correction.
  Independently checked four new machine-readable author outputs
  (all 17 exact covered rows and all four columns, exact equality
  with manuscript; 50,000 samples), via the official
  [Duke TUNL ETR25 listing](https://astrodata.tunl.duke.edu/build/html/ETR25.html).
  Reproduce this third-source check with the existing
  `verify_etr25_sources.parse_author_output` and the exact filenames,
  headers and table numbers:

  | Table | Author output and header | SHA256 |
  | --- | --- | --- |
  | 25 | [TMatch_18O_pg.out](https://astrodata.tunl.duke.edu/build/html/_downloads/cb84921354960a7f0cce8e18b63a3ce6/TMatch_18O_pg.out), 18O(p,g)19F, RatesMC 2.2.2 | 9b87e7f2f35b92b7d68fd75efb83981f44a59f0e0dddf2625e7bb49ad7a24047 |
  | 26 | [RatesMC_18O_pa.out](https://astrodata.tunl.duke.edu/build/html/_downloads/9861916ad8257a27edc13f18923e3099/RatesMC_18O_pa.out), 18O(p,a)15N, RatesMC 2.2.2 | db76a31850c9c8beb140cc76df881dffd32d2b6d55dc82747aff08348756522d |
  | 30 | [TMatch_18F_pg.out](https://astrodata.tunl.duke.edu/build/html/_downloads/3315702d584e96b344f04697743a08c5/TMatch_18F_pg.out), 18F(p,g)19Ne, RatesMC 2.2.5 (9aa334c1dc) | c090b30f28a99e483ac7077181e84709036014dc79d1f8c6f2ecb82e81984106 |
  | 31 | [TMatch_18F_pa.out](https://astrodata.tunl.duke.edu/build/html/_downloads/dbe99e59a5b5b312d4f8ac4d948c6417/TMatch_18F_pa.out), 18F(p,a)15O, RatesMC 2.2.5 (9aa334c1dc) | ce406e6f2a4c7c4bcf6cb19671e7487a4670c7f58608c1d7768556ffa9177f9b |

  No RatesMC execution or joint uncertainty samples are claimed.
* Original MESA 26.4.1 tracked `data/rates_data/weakreactions.tables`
  at commit c8c202662922a22b3efefa824473ad615c623afd
  ([source directory](https://github.com/MESAHub/mesa/tree/c8c202662922a22b3efefa824473ad615c623afd/data/rates_data)),
  SHA256 269726fdbeff2227579d98b6dc58cc2667dd664bde7fec605cf15fc2464596f8,
  Git blob e1340ac9eb0da3341dc295133b72b089e972981d.
  Original OHMT F18 -> O18 and Ne19 -> F19 tables include separately
  logged positron emission, continuum electron capture, and summed
  neutrino loss rates. The actual default is non-bicubic
  (`rates/public/rates_def.f90`); `rates/private/weaklib_tables.f90`
  uses bilinear log-rate interpolation in *linear* T9 and
  log10(rho*Ye). Recover lambda=10^logbeta+10^logcapture,
  neutrino energy-loss rate per nucleus 10^lognu and mean Qnu=loss/lambda.
  Reproduce this numerical interpolation with SciPy and independent
  Decimal corner evaluation. This is not an execution of MESA or a
  claim that OHMT is physically exact. Strictly reject below T=10 MK
  or outside source density range; MESA's table-edge clipping is not
  adopted. Fixed T=10,15,20,30,40 MK and instantaneous evolved
  Ye=Z*Y at rho=20 or 100 g/cm3. Earlier weak beta constants for
  N13/O15/F17 are unchanged and their documented limitations remain.

Q from neutral atomic mass-excess balance; includes the appropriate
electron rest-mass convention. The OHMT tables include continuum
capture and its escaping neutrino energy without inserting an extra
plasma screening factor. MESA's `eval_weak.f90` explicitly handles
electron/ion chemical potential terms elsewhere. We do not claim
those terms, a gravitational energy balance, or a MESA heat match.
Separate cumulative positron emission and electron capture extents
for the two new weak transitions, charge ledger includes one unit
of reduced nuclear charge per weak transition, baryons conserved.
No neutrino energy charged twice.

## Scope and matched fixtures

The retained CNO-I/II network is a control (no pp burning). Expanded
recycle includes O17(p,gamma)F18, F18 weak decay/capture to O18,
O18(p,alpha)N15, O18(p,gamma)F19, F18(p,alpha)O15,
F18(p,gamma)Ne19, Ne19 weak decay/capture to F19, F19(p,alpha)O16,
and F19(p,gamma)Ne20. The Ne20 inventory is explicitly tracked as
breakout sink rather than hidden catalyst disappearance. Further
Ne20 burning and other omitted channels are **not** included; their
sampled bare REACLIB event exposures along actual trajectories
are reported. This is a specifically expanded recycle/escape
graph, not proof of entire physical-network closure.

Initial normalized Xp=.7, XHe4=.28, XC12=.003, XN14=.004,
XO16=.012, XO17=.001 (deliberate seeded oxygen tracer; not a
model of the Sun). Separately, zero-O17 precursor control with
XO16=.013 and same other fractions, T=15 and 40 MK and rho=100.
Constant thermodynamic state; proton and alpha abundances evolve
along with catalysts. Duration set before branch comparison:
min(1e16 s, 0.02/(4*sum(initial catalyst Y)*rho*initial Yp*lambda_N14)).
The latter is a nominal N14-limited exposure, not a target fit or
real-star age. Integrated extents, neutral rest mass, escaping
neutrino, heat, baryons and nuclear charge ledger all recorded.
Independent explicit species-update Radau RHS and candidate
stoichiometric-matrix BDF RHS, plus tighter BDF tolerance;
no clipping or renormalizing accepted solutions. Inspect
negative numerical traces separately.

For omission scope enumerate source REACLIB channels with reactants
in the explicit species set that contain at least one active
CNO/heavier nucleus and are outside the selected graph, including
reverse strong rates. Sample integrated absolute event extents
along the actual solution, compare subsampled quadrature with
endpoints retained, list unresolved omitted weak channels. This
is not a continuous mathematical bound, cannot account for
abundances of absent products, and is not the total omitted heat
or stellar lifetime. No acceptance gate is relaxed to admit
these results.

## Reproduction

Caller-owned source inputs, no upstream data/code bundled:

```sh
python scripts/verify_cno_alternate.py REACLIB AME2020 ETR25_PDF MESA_WEAK_TABLES --output report.json
```

The ETR25 source must be readable by pdftotext. Tests use only
synthetic sources for numerical arithmetic and rejection checks;
the source invocation above is required for the actual external
comparison.

At initial rho=100 g/cm3, Ye*rho=84.99705882352941, the actual
OHMT source values for F18 beta+ are 9.74989638e-5/s; continuum
capture is 4.35327217e-7, 3.90034824e-7, 3.13096716e-7/s at
10/20/40 MK, respectively, and total source mean neutrino energy
0.38943040/0.38905513/0.38825175 MeV. The constant JINA F18
weak coefficient is about 1.052e-4/s (not substituted);
the `weak_info.list` MESA fallback Qnu=.5561278 MeV is a
different thermodynamic condition (logT=7.5, logRho=4, Ye=.5).
For Ne19, initial beta+ is 0.03845918/s; capture
4.06337043e-6/3.63037726e-6/2.89789364e-6/s, mean Qnu
1.25300879/1.25302290/1.25304676 MeV at the same temperatures.
These source-state results quantify why a single fallback
neutrino mean should not silently replace the actual source table.

The new exact AME2020 neutral atomic Q values (MeV) are
O17pg 5.607106864, F18weak 1.6559163, O18pa 3.979800794,
O18pg 7.993599864, F18pa 2.881555194, F18pg 6.410021064,
Ne19weak 3.2394951, F19pa 8.113612194 and F19pg 12.843458164.
Every graph row is checked for exact integer baryon and nuclear
charge balance before integration (nuclear charge decreases by
one in weak transitions; tracked emitted/captured leptons).

## Measured independent results

Ten seeded cases and two zero-O17 precursor cases completed. Reused
frozen coefficients reconstruct to 1e-12; the independent Decimal and
SciPy weak source interpolation differs at most 3.109e-15. At
rho=100 the final O17 abundance and integrated heat comparison
(expanded vs truncated, both use the same O16p and O17pa evaluation):

| T (MK) | Initial O17 X | Truncated final X | Expanded final X | Integrated heat relative change |
| ---: | ---: | ---: | ---: | ---: |
| 10 | .001 | .001000006304 | .001000006056 | +0.00008629% |
| 15 | .001 | .001083166578 | .001079635284 | +0.0712544% |
| 20 | .001 | .001668191606 | .001614379922 | +0.442422% |
| 30 | .001 | 4.837406800e-5 | 4.809389041e-5 | +0.0448089% |
| 40 | .001 | 1.357474831e-5 | 1.351826845e-5 | +0.0380043% |
| 15 | 0 | 9.687222395e-5 | 9.670741008e-5 | +0.00305294% |
| 40 | 0 | 1.471093935e-5 | 1.464972266e-5 | +0.0334090% |

At 15 MK the integrated conditional O17 gamma capture fraction is
0.35186656 (same exact-source ratio as the fixed-reservoir #58
diagnostic). Small *whole CNO-only* heat differences do not imply
that this alternate branch is unimportant for the O isotope inventory.

At 20 MK/rho=20, the largest seeded heat difference is +0.442450%.
At 40 MK/rho=100, the seeded expanded graph tracks 2.40370119e-12
Ne20 mass fraction, 3.15023746e-9 mol/g F18 electron capture and
9.83292774e-7 mol/g positron emission. Ne19 has 8.39365e-18 mol/g
capture and 1.11656e-13 mol/g positron emission. The 110 sampled
omitted strong channels contribute at most 4.145e-7 of integrated
active event counts (including the precursor cases). Dominant
omission is N13(p,gamma)O14; in the seeded 40 MK/rho=100 case,
6.74902e-9 mol/g, whereas subsequent Ne20(p,gamma)Na21 is
5.65954e-17 mol/g. Largest top-channel sampled quadrature sensitivity
0.06781%. Unresolved omitted weak source records within the enumerated
reactant inventory: zero. This is not a bound on downstream absent
species, instantaneous or total heat, or a globally complete network.

Independent BDF/Radau max absolute final X=3.070e-13,
relative integrated energy=3.710e-11; BDF tightening 2.390e-13
and 2.897e-11. Maximum accumulated baryon ledger=1.688e-14,
nuclear charge ledger=7.456e-15, reconstruction from independently
integrated extents=2.771e-15, weak split ledger=2.118e-21,
and neutral rest-mass relative agreement=1.443e-10. Smallest accepted
numerical molar trace -6.476e-48 (not clipped). The actual 19-reaction
graph closes its explicit particle and energy bookkeeping, not all
physical reaction pathways.

Source and separately installed wheel invocations produced byte
identical JSON reports, SHA256
10a2af4f6dcc9344eadac1d4a2c58607deefc0c865c0ad43bf0bbe342271d780.
Continuous O17 strong-rate interpolation may not be used without
new validation (the prior withheld-node ~19% source gap is still
open). No screening, mixed EOS, full coupled track, or M3 acceptance
is claimed.
