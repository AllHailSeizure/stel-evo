# Narrow primordial EOS / opacity bridge and reduced multilayer structure

Research-only increment toward #16 and #18. Not a physical unique
EOS, stellar model, complete atmosphere, or evolutionary network.
All M3 gates remain open. This deliberately fixed H/He, Z=0 case is
not a composition-matched solar or MESA 1/3 solar-mass track.

## Independent source-compatible high-temperature opacity

The original LLNL OPAL site was unavailable and CITA's GS98
source returned HTTP403 once during earlier work. Do not retry
or bypass these denied endpoints. A separate documented public
[MPI-AMRVAC OPAL source directory](https://github.com/amrvac/amrvac/tree/574fc6e3f76be669bcb066fd2ea10accfa06ab90/src/tables/OPAL_tables)
provides the original GN93hz Type I file (Iglesias & Rogers, ApJ
464, 943, 1996). Exact pinned commit
574fc6e3f76be669bcb066fd2ea10accfa06ab90, Git blob
988fc366d82ef2a1a034130c2fdf4318d7626bb9, 1,228,356 bytes,
SHA256 8c69ef83dd70936a3df4cd87375309bf90e92c8c48515583f4f16de5dac95053.
The file's MD5 is **exactly** the academic Boothroyd archive's
[published MD5](https://www.cita.utoronto.ca/~boothroy/data/kappa/OPALmd5sum.txt)
32c29813fda00e37fc2411d3cd6cb1f6. This authenticates the actual
source bytes; no bulk MESA LFS or retry of denied download.
Only the ten exact Z=0, dXc=dXo=0 tables are used. Because these
are explicitly metal-free, they are composition-compatible with
the previous genuine Z=0 Ferguson tables, not an assertion that
GN93 and GS98 compositions are interchangeable at nonzero Z.
The source opacity (absorption/scattering laboratory theory)
may have different equilibrium microphysics from either EOS;
matching elemental X/Y is not a stellar accuracy guarantee.

Molecular Ferguson source SHA256
f8f840ce018215b93ba1e7168d8e2216fdbe93c6783a00d26a69a02bbafbfa19,
from the [author WSU archive](https://www.math.wichita.edu/~ferguson/f05.gs98.tar.gz).
See primordial-envelope-domain.md for exact per-table provenance.
C2 quintic smoothstep in log10 opacity over log10 T=3.80..3.88,
same source boundary span as MESA documentation, not MESA's
actual interpolation or a newly fitted opacity. Include the
derivative of the weight multiplied by difference in log opacity.
Use both sources throughout closed overlap, reject if any cell
corner unsupported; no filling, extrapolation or vacuum.

Independent numeric verification: separate source parser and
SciPy interpolator match entire 10x70x19 OPAL array, including
12,852 finite and 448 missing nodes. Exhaustive interior cell
midpoints: 10,772 accepted, 406 unsupported rejected, max
log10 opacity difference 1.777e-15. No unsupported point silently
filled. 10,693 jointly valid overlap points (X=.1.. .9,
logT=3.80..3.88, logR=-8..1), independently computed blend
difference <=8.882e-16 dex, 300 independent finite difference
derivative probes max 8.833e-9. Raw source discrepancy
log10(OPAL/Ferguson) min -.104, median -.0032, max +.0128;
it is not interpolator error and no fit or threshold adjusted.

## One thermodynamic potential in a predeclared dilute overlap

Fixed baryonic X=.725, Y=.275, Z=0. Both existing references
use isolated neutral atomic energy zero and ion translational
masses A*m_u. Radiation explicitly once. The allowed numeric
rectangle is rho=1e-10..1e-8 g/cm3, T=4300..20500 K;
T_LO=10^3.80, T_HI=10^3.88. Outside the closed interval use
existing molecular (cool) or Saha/Fermi (warm) local references,
not a new global stellar EOS. Source-specific classical fugacity
and conservative actual-charge weak exponent guards apply;
additional overlap agreement guard 1e-3 on each relative
pressure/Cv/Gamma1 and scaled F/U difference. Neither ground-state
Saha nor dilute ideal mixed species is a pressure-ionization
or general nonideal plasma EOS. The particular smooth blend
has no unique physical status; it exercises a bounded derivative
consistent transition in a dilute regime where original EOSs
nearly agree, not a proposed replacement for existing codes.

Let l=ln T, w(l) be quintic smoothstep, a,b be molecular and
Saha/Fermi EOS states; D=F_b-F_a, D_u=U_b-U_a. Define one
Helmholtz potential F=(1-w)F_a+wF_b. Then
- P=(1-w)P_a+wP_b (w independent of density);
- U=(1-w)U_a+wU_b-w_l D;
- S=(U-F)/T;
- dP/dl=(1-w)P_a chi_Ta+wP_b chi_Tb+w_l(P_b-P_a);
- dP/dlnrho=(1-w)P_a chi_rhoa+wP_b chi_rhob;
- Cv=(1-w)Cv_a+wCv_b+[2w_l D_u-(w_ll+w_l)D]/T
  from F_l=F-U. Compute Gamma3-1, Gamma1 and adiabatic gradient
  from these consistent pressure and Cv derivatives. Do not blend
  P/U/Cv separately without weight derivative terms.

Actual 153-point overlap grid max source disagreement .000292010
(< predeclared .001). 37 direct independent thermodynamic checks
include both transition boundaries, just below/above them,
and radiation-off: max relative/normalized free-energy P 7.3001e-10,
entropy 1.4374e-8, Cv via U 3.0893e-7, Maxwell identity 2.1633e-9,
isentropic Gamma1 5.4090e-8. Rejected actual dense/out-of-T
boundary points. Additional broad-grid failure: candidate
rho=1e-8 g/cm3 at 12000 K yields conservative weak exponent
about .0566 (> .05), even inside nominal rectangle.
The nominal rectangle is not valid everywhere. Pressure
interpolation grid for the subsequent actual reduced slab was
therefore narrowed to rho=1e-10..6e-9, still requiring every
true EOS query to pass the existing physical guard (at rho=6e-9,
near 12000 K actual exponent .0464). This narrowing responds
only to source-domain physics, not candidate/reference agreement.
Boundary conditions unchanged. Strict reject instead of widening
the existing weak guard or filling a missing table cell.

## Native exact number-density mapping

Native NATA source (exact author commit and file hashes already
pinned in dilute-molecular-reference.md) uses neutral atomic
m_H=1.6735575e-24g and m_He=4.002602 m_u, whereas candidate
uses baryonic masses A*m_u. Compare exact nuclear number
densities per physical volume by mapping the candidate's rho,
X,Y to source rho'=s rho, X'=X*m_H/(m_u*s),
Y'=Y*m_He/(4*m_u*s); s is sum of the two mass factors.
Pressure unchanged; multiply native U,S per source gram by s to
get per baryonic gram and subtract X*D0_NATA/(2*m_u) from U
to shift fully molecular source zero to neutral atomic zero.
D0_NATA=4.478073 eV from the actual source; do not force equality
to candidate's independent 4.478007 eV. F=U-TS on mapped native
state. These transformations preserve exact H and He number
densities; do not merely use same fractions with different mass
conventions or multiply pressure by a mass ratio.

## Multi-layer gray hydrostatic control

Frozen manufactured boundary from a coarse geometric-domain
preflight, BEFORE physical refinement comparison: fixed
constant gravity g=.1 cm/s2, T_eff=2600 K, P0=1000 dyn/cm2,
tau0=10, final T=20000 K (tau1=4/3*(20000/2600)^4-2/3).
Fixed H/He baryonic composition. Gray LTE relation
T^4=(3/4) T_eff^4 (tau+2/3), optically thick segment, constant
gravity no convection/curvature or physical star radius.
This is **not a whole star, realistic atmospheric extent or
radiative transfer spectrum**, especially with the very low
manufactured gravity. A reduced spatially coupled multilayer
test across molecular, overlap, and ionization domains.

Generate candidate pressure from thermodynamically verified
source blend and actual native pressure from independent
executed NATA with exact mapped elemental counts. Pressure
table interpolation ONLY used for pressure inversion in this
hydrostatic control; no synthetic pressure table used to
infer U/S/Cv or declare thermodynamic consistency. Source
grid axes refined (9/17/33 density nodes; three T segments
outside/within/above overlap; independent actual withheld P
evaluations per grid and monotonic pressure checks).
Candidate solves dP/dln tau=g*tau/kappa, dz/dln tau=tau/(rho*kappa)
with DOP853 plus exact candidate-opacity formulas.
Native solves dtau/dm=kappa, dz/dm=1/rho with Radau and exact
P=P0+g*m plus independently implemented opacity source parser
and blending polynomial. Match profiles via optical depth.
Independent thickness-space trapezoidal checks integrate rho
and kappa*rho to recover mass column and optical depth, and
finite-difference dT^4/dz checks radiative flux. Record actual
density/T trajectories, reject unsupported source pressure/opacity
cells or any sample outside the tightened physical domain.

Actual native mapping s=1.005862803286652, X'=.7264250287406451,
Y'=.2735749712593549, molecular zero subtraction
1.5662478079969353e12 erg/baryonic gram. 21 actual independently
executed native state comparisons across layers and both boundaries
(three densities, seven T), with native finite-difference pressure
and energy derivatives: maximum candidate vs mapped native
relative P .19808%, U .19402%, F .059543%, Cv .39635%,
Gamma1 .059599%. These are retained source differences, not fitted
parameters or proof of physical accuracy.

Actual three mesh refinements: 9x25,17x49,33x97 pressure grid;
513,1025,2049 output samples. Final source candidate/native
holdout pressure differences 2.11544e-6 / 2.06142e-6 relative.
All exact true EOS table points satisfy the narrowed physical
guard. Fine candidate physical density range
5.333760e-10..4.475998e-9 g/cm3, native
5.335681e-10..4.475985e-9. All within pressure-grid cap 6e-9,
and both pass actual opacity source cells. Fine sample counts:
506 molecular, 248 in F-level blend, 1295 Saha. Both independent
solutions cross both opacity and EOS boundaries, not just a
single source or tune-point agreement.

| fine result | candidate | actual native comparator |
|---|---:|---:|
| final tau | 4667.703955277009 | 4667.703955277009 |
| inward column (g/cm2) | 8105.901451023 | 8105.347296245 |
| manufactured plane thickness (cm) | 4.134385978e12 | 4.132339683e12 |
| final P (dyn/cm2) | 1810.590145102 | 1810.534729625 |
| independent optical-depth quadrature relative | 4.16295e-6 | 4.52571e-6 |
| independent hydrostatic column quadrature relative | -1.52064e-7 | -1.51936e-7 |
| max interior flux finite-difference relative | 7.09237e-4 | 5.80854e-4 |

Fine candidate/native max refinement changes 3.36931e-5 /
3.35667e-5 (endpoint density). Fine cross-source max relative
difference 4.95191e-4 (thickness), column difference 6.83691e-5.
These three refinements support the numerical independent
coordinate comparison in this **manufactured fixed-composition
optically thick segment only**. The very extended constant-g
plane thickness is not a predicted stellar atmosphere or valid
spherical geometry. The full mixed GS98 composition,
pressure ionization/nonideal partial ionization, opacity for
evolving detailed isotopes, general source compatibility,
nuclear/energy evolution and actual matched MESA acceptance
remain unresolved. No M3 gate closes.

## Reproduce

    python scripts/verify_primordial_bridge.py /path/f05.gs98.tar.gz /path/GN93hz /path/partitions --output bridge.json
    python scripts/verify_primordial_multilayer.py /path/f05.gs98.tar.gz /path/GN93hz /path/partitions /path/NATA-EOS/src --output multilayer.json
    python -m pytest tests/test_primordial_bridge.py

As in earlier verifiers, optionally provide --compiler and repeated
--compiler-arg paths for user-space GNU Fortran; actual test used GNU 14.2.0.
Source and installed bridge report byte-identical SHA256
db989ee1634b0957ccc6f505637e7b445e77c5e6049820d97817510d391824a6.
Source and installed multilayer report byte-identical SHA256
c6096db5eaf20d7d8cc55fc2bfe480d80369e5caf6e381bd2a5f8c478894d12d.
Neither external source/data nor generated reports are redistributed.
194 installed-package offline tests passed locally.
