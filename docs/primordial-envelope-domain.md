# Actual Model S envelope inventory and matching primordial opacity

Research-only toward #16/#18; no new production EOS/opacity route and
no change to the frozen 1/3 solar-mass MESA acceptance. Model S is an
aged calibrated solar model, not the frozen (unavailable) initial
MESA 26.4.1 comparator. A separate manufactured Z=0 plane-parallel
slab exercises matching H/He EOS and low-temperature opacity but is
not a stellar track or complete atmosphere.

## Sources and exact composition

- Author-corrected Christensen-Dalsgaard et al. Model S, direct
  [FGONG file](https://phys.au.dk/~jcd/solar_models/fgong.l5bi.d.15),
  SHA256 7882c788a9263f97fff3fc652a1024c2ed50c3a38c389feece82622cfd021570
  (1,005,638 bytes), version 210, 2,482 mesh points, 15 global and 25
  local values. [Author format](https://phys.au.dk/~jcd/solar_models/file-format.pdf)
  gives 16-character fields and radius (cgs), ln(m/M), temperature,
  pressure, density, X, opacity, Gamma1, adiabatic gradient and Z.
  Four separate C/N/O isotope fractions are supplied, not all metals;
  report Z minus the sum of these four, not an inferred missing
  composition. Source outermost radius extends just beyond its
  reference photospheric R, and ln(m/M) rounding gives m/M slightly
  above one by less than 9e-11; retain source values, not clip the star.
- Ferguson et al. (2005), ApJ 623, 585, direct [author WSU data
  page](https://www.wichita.edu/academics/fairmount_las/physics/Research/opacity.php)
  and [actual GS98 archive](https://www.math.wichita.edu/~ferguson/f05.gs98.tar.gz),
  SHA256 f8f840ce018215b93ba1e7168d8e2216fdbe93c6783a00d26a69a02bbafbfa19
  (582,788 bytes, 155 members). Contains **ten genuine Z=0 source
  compositions** (X=0,.1,.2,.35,.5,.7,.8,.9,.95,1.0; Y=1-X).
  Files g98.<X label>.0.tron are authenticated by archive and distinct
  per-table SHA256s in primordial_opacity.py. The archive also contains
  ten Z=.02 GS98 tables, all exact SHA matches against the previously
  verified MESA-input Ferguson source (lowt_opacity.py); use only as
  explicit source contrast. Original fixed-width formatting matters:
  rows contain 6-character logT followed by nineteen 7-character
  log-opacity fields, including adjacent values such as
  -10.407-10.406. Whitespace splitting fails on real primordial data.
  Source range logT=2.7..4.5, logR=-8..1 with R=rho/(T/1e6)^3.
  No extrapolation, no missing-metal substitution or relabeling
  existing GS98 Z=.02. Source interpolation is trilinear in log space,
  cell-local slopes, not MESA's actual interpolant.
- The original LLNL OPAL Type 1 website was inaccessible; independent
  academic archive CITA GS98hz (provider MD5
  be14d37571c57ea6a84324f11508eff8) returned HTTP403 once. No repeat
  downloads or bulk MESA LFS hydration. We have genuine low-T
  primordial opacity, not a matched full high-T opacity extension.
- Exact NATA author source and Barklem/Collet partition files are as
  pinned in dilute-molecular-reference.md; no source/data redistributed.

## Model S inventory, strict composition distinction

Numeric EOS rectangular boxes:
- molecular 1e-10..1e-6 g/cm3 and 2000..8000 K (additional actual
  classical/weak-coupling guards apply);
- ideal H/He Saha/Fermi 1e-10..200 g/cm3 and 5000..40 MK
  (additional ion classical guard, no pressure ionization, Coulomb,
  metals, H2 or other molecular chemistry);
- hot Coulomb 1..1000 g/cm3 and 5..40 MK (additional ion coupling,
  quantum and relativistic guards, fully ionized explicit species);
- current bare rate control 1..200 g/cm3 and 5..40 MK, separately
  subject to further physical rate/screening restrictions.

These rectangles cover all 2,482 Model S states numerically:
61 molecular-only T=4348..4999.7 K at r/R=1.000194..1.000713;
87 molecular/Saha overlap T=5031.6..7993.85 K, r/R=.999851..1.000185;
1,602 Saha-only middle points T=8038.75..4.98882 MK,
r/R=.409868.. .999849, m/M=.802682..1;
732 Saha/hot-Coulomb overlap points T=5.00093..15.66788 MK,
r/R<=.408944, m/M<=.801512803. The hot/bare T threshold
therefore excludes nearly 20% of stellar mass and 59% of radius.
This is coverage of numerical input rectangles only, not verified
availability of actual stellar material EOS. Actual Z spans
.01806088833.. .02032758166. Unlisted metal mass fraction is
.003690741.. .006028413. Exactly **zero** Model S states have Z=0;
the H/He-only local references are not composition-matched. Even
the hot actual isotope-dependent Coulomb calculation cannot claim
a full exact Model S mixture from incomplete FGONG composition.

For diagnostic composition projection only, remove *all* Z and
normalize X'=X/(1-Z), Y'=1-X'. This is not an exact physical model
of Model S and is not used to evolve the star. Evaluate molecular
reference in the 148 numeric cool points; 145 accepted, 3 rejected
by weak-coupling guard. Numerical H/He projection pressure differs
from Model S by +2.4383..+2.5730%, Gamma1 by -0.7307..+1.0276%,
adiabatic gradient by -1.5180..+1.6853%. Projected primordial
opacity is only .060594.. .838016 times actual Model S opacity.
At same X',rho,T the authentic Z=.02 table gives 1.34786..20.07950
times the primordial source; median 3.76420. At source photospheric
R, T=5777.503 K, rho=1.997972903e-7, X'=.750825618,
kappa_Z0=.179824471, kappa_Z02=.430416732, source Model S=.336519155
cm2/g. Neither source is a full exactly matched Model S EOS/opacity.
The reported Model S mu_e^-1 field is .890175 at the coolest
surface; do not use it as an independently validated free-electron
fraction for the near-neutral gas (it is retained only as a source
field, not an ionization target).

The 84 accepted projected common states (after 3 guards) compare
molecular and Saha/Fermi Helmholtz models with the same fixed
baryonic X',Y', neutral-atom energy zero, and radiation once.
Both are independent reference ideal approximations. Molecular
fraction .00011858.. .00126299, normalized F disagreement up to
2.50855e-5, pressure disagreement .058309%, but Cv up to +3.90672%
and Gamma1 down to -1.10676%; entropy difference .02124%, delta U
up to .004753 kT per baryon, electron ratio .999337.. .999910.
Even small H2 fraction and F difference do not guarantee smooth
derivatives. No hard switch or separate P/U blend is justified.
A future physical blend must use one thermodynamic potential with
explicitly aligned composition/gauge, track derivative terms and
validated overlap, not hide this source difference. 80 sampled
projected middle Saha states yield up to +6.88106% pressure and
-6.01546% adiabatic gradient discrepancy vs actual Model S.
Missing nonideal partial ionization and metals thus remain real
physics blockers; expanding the rectangular bounds alone cannot
complete M3.

## Independent opacity checks

All 16,150 raw primordial nodes parsed independently by decimal
regex (apart from the model fixed-width method) and compared to
physical-coordinate queries, max log10 opacity discrepancy
1.1103e-16. 300 deterministic mid-cell derivative probes with
independent SciPy RegularGridInterpolator and finite differences
in physical density/T at fixed X: maximum absolute log slope
difference 3.095e-10. Tabulation validity or stellar accuracy
is not established by interpolation parity.

## Bounded grey slab design

For an actually matched *primordial* research fixture, fixed
X=.725, Y=.275, Z=0, constant gravity 5 cm/s2 and T_eff=2600 K;
impose outer boundary P=3000 dyn/cm2 at tau=10, integrate to tau=20.
The boundary is manufactured; never call it a whole atmosphere.
Use the gray Eddington LTE relation T^4=(3/4)T_eff^4(tau+2/3)
only in this optically thick segment, no convection, scattering
spectrum, metal, stellar luminosity or geometry assertions.
Inward optical depth and vertical thickness increase with inward
column. Candidate integrates dP/dtau=g/kappa, dz/dtau=1/(rho*kappa)
via DOP853; independent native route integrates dtau/dm=kappa,
dz/dm=1/rho with Radau and exact hydrostatic P=P0+g*m. Both
invert pressure at fixed temperature using independent EOS.
Use actual NATA native input/source, no fallback; log pressure
interpolated on progressively refined native 12/24/48 node axes,
separate actual source withheld states test interpolation. Physical
mass convention matches native neutral-atomic species inventory;
Ferguson Z=0 table has exactly the elemental X,Y but may have
different molecular equilibrium details. Candidate T/tau,
integrated column, thickness, independent spatial quadrature and
radiative flux finite differences are compared over refinement,
not fitted to native results.

Actual three mesh/ODE refinements (12/24/48 native pressure-grid
axes; 97/193/385 output points). Each native pressure grid uses
actual executable source calls and four withheld true source
evaluations, finest maximum relative holdout 7.978e-9.

| fine result | candidate | actual native |
|---|---:|---:|
| inward column (g/cm2) | 2210.798046810 | 2210.835867399 |
| thickness (cm) | 9.181825167e10 | 9.182329116e10 |
| final P (dyn/cm2) | 14053.990234 | 14054.179337 |
| end density (g/cm3) | 4.157790394e-8 | 4.157734961e-8 |
| independent optical-depth integral residual | 2.61682e-5 | 2.61659e-5 |
| independent hydrostatic mass integral residual | 1.56700e-5 | 1.56690e-5 |
| interior flux finite-difference residual | 8.87472e-4 | 8.87482e-4 |

Fine candidate/native combined refinement errors <=2.101e-9 /
3.838e-9 respectively. Fine candidate vs native maximum relative
comparison disagreement 5.48826e-5 (thickness); column 1.7107e-5.
The independent optical and hydrostatic quadratures converge under
roughly fourfold refinement reduction; retain finite-difference
flux residual explicitly (largest due to source cell-local slopes).
Candidate actual temperature 4372.661..5158.890 K, density
1.047074e-8..4.157790e-8 g/cm3, kappa .000925313.. .019831577 cm2/g.
Native comparison remains within same explicit density/T bounds.
This establishes one **reduced** composition-compatible local
transport control, not a full-star atmosphere, nonideal mixed EOS,
real solar accuracy, or evolution. No M3 gates close.

## Reproduce

    python scripts/verify_primordial_envelope_domain.py /path/fgong.l5bi.d.15 /path/f05.gs98.tar.gz /path/partitions --output domain.json
    python scripts/verify_primordial_grey_slab.py /path/f05.gs98.tar.gz /path/partitions /path/NATA-EOS/src --output slab.json
    python -m pytest tests/test_primordial_envelope.py

As in the molecular-source verifier, optionally specify native compiler
path and repeated --compiler-arg GCC search paths. Tested GNU 14.2.0.
Source and installed domain report identical SHA256
aa328a398a37ed27dbea0f8510bdd3998ea06d5e63cc105cb94dc6882c129b6b.
Source and installed slab report identical SHA256
5210e845b97330074a867040560fc74e2fb6c79b7f46b56a632635fd61e61c7f.
No generated report or external raw source is bundled.
189 installed-package offline tests passed locally.
