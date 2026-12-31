# Independent fixed-mass truncated hot convective sphere

Research progress toward #16/#17/#18 (not the required physical 1M / held-out
3M main-sequence evolution). Uses the local [Coulomb Helmholtz candidate](hot-coulomb-reference-evidence.md)
from #50, exact external native [PC author EOS reference](pc-eos-reference-evidence.md)
from #49, and two independent hydrostatic radial integration formulations.
No default/evolution/nuclear network/stellar-atmosphere route or M3 closure.

## Manufactured configuration

Uniform explicit **baryonic mass** fractions H1 .05, He4 .93, C12 .006, N14
.004, O16 .006, Ne20 .003, Fe56 .001 (the last two explicit spectators).
No nuclear reactions, opacity, radiation pressure, luminosity transport,
mixing evolution, mass loss, atmosphere, or changing composition. Assume
a fully convective isentropic region at these hot states; this is not
asserting an actual late-solar-mass-star core is convective. Source anchor
rho_c=564.157 g/cm³ and Tc=18.8223 MK chosen from representative published
MESA end-core-H-burn density/T as a numerical control, **not** matched
source H fraction/profile. Source native EOS isentrope to matching density
150 g/cm³ gives common finite boundary P=8.048636789395714e16 dyn/cm²,
T=7,869,532.704916457 K. Candidate boundary density=149.99030130485292 g/cm³
at exact same P,T (not forced to same boundary density), each EOS uses its
own entropy reference at boundary. Isentrope temperature root uses respective
EOS entropy. Fine native reference central rho defines the fixed total mass
2.3030314567138413e32 g (~.1158 solar mass of truncated computational region,
not a physical isolated main-sequence star). Match this mass with each EOS,
32/64/128 uniform log-density grid tables through rho900, solve for central
density instead of comparing same central density at different masses.

The native source is supplied by caller as the exact versioned author
`eos26.f`, SHA256 `ff9d5c2b4368a39d203fe900124ddc5ba68361731cc8bac4f9c38dab4bd13bf1`.
Unmodified source compiled locally with GNU Fortran14.2.0 in isolated
temporary directory; no external source distributed. The native EOS density
is explicitly inverted to exact returned density as in #49; candidate is
independently implemented from published math, not a wrapper of external
source. Both same declared isotope composition; the positive trace cutoff
of author MELANGE9 is not encountered in this manufactured uniform mixture.

## Independent radial formulations

Candidate log-density formulation with pressure scale P_c, density rho_c,
r_0=sqrt(P_c/(4πG rho_c²)), m_0=4πrho_c r_0³, x=r/r_0, v=m/m_0,
u=ln(rho/rho_c), p=P/P_c; integrate DOP853

```
v' = x² exp(u)
u' = -v exp(u)/(x² Γ1 p)
```

Gamma1 obtained by differentiating the isentropic log-pressure interpolant,
not assuming n=1.5 ideal gas or reusing constant 2/5 adiabatic gradient.
Native independent enthalpy form first integrates H(rho)=∫(dP/rho) along
its own isentrope, then interpolates rho(H), rescales by H_c,
r_0=sqrt(H_c/(4πG rho_c)), m_0 as above and w=H/H_c; integrate Radau

```
v' = x² rho/rho_c
w' = -v/x²
```

Both use regular-center series at x=1e−5, root event at their matching
surface, integration rtol1e−10/atol1e−12, max step .05, monotone cubic
log-pressure/log-T/log-thermal-energy interpolation without extrapolation.
Derivative-stage evaluations at the root-bracketing boundary use exact
endpoint value, not an accepted extension beyond boundary. Newtonian
integrated thermal energy ∫U dm, gravitational energy −∫Gm dm/r and ∫P dV
from the spatial solutions. The finite surface pressure term is indispensable;
normalized virial residual `|3∫P dV + W −4πR³P_b|/|W|`. Separately measure
source/candidate interpolant derivative vs known local EOS Gamma1; do not
silently assume native source total thermodynamic fit is exact. Independent
manufactured n=1.5 truncated Lane–Emden tests solve theta/mu equations with
RK45, not either radial formulation, including radius/mass, fixed mass
root, both virials and strict nonmonotone/outside-table rejection.

## Actual native and candidate comparison

Fine 128-node result, with target mass and P,T fixed on **both** sides:

| Quantity | native external author EOS | candidate | candidate/native −1 |
|---|---:|---:|---:|
| central rho g/cm³ | 564.1570000 | 564.0558388 | −1.79314e−4 |
| central T K | 18822300.001 | 18820817.993 | −7.87369e−5 |
| radius cm | 5.83664783516e9 | 5.83689198353e9 | +4.18302e−5 |
| mass g | 2.3030314567144e32 | 2.3030314567178e32 | +1.46e−12 |
| integrated thermal U erg | 2.92560701795e47 | 2.92562349452e47 | +5.63184e−6 |
| grav. W erg | −3.98117309481e47 | −3.98097164293e47 | −5.06011e−5 |
| integrated P dV erg | 1.99740738254e47 | 1.99742435772e47 | +8.49861e−6 |

Independent relative mass target residual finest native2.44e−13,
candidate1.70e−12 (actual mass cross comparison above). Native virial
residual1.7162e−11, candidate2.9724e−10. Max isentropy node relative residual
across all grids and methods <2.2e−14. Fine table Gamma1-vs-source relative
residual1.935e−6 native, 5.073e−8 candidate; difference source vs candidate
thermodynamic conventions/source fit is not treated as zero. At identical
fixed target mass, 64→128 refinement maximum relative central rho/T,
radius, energy or pressure integral change 2.004e−8 native,1.350e−9
candidate. Native central-rho change from 32→64 ~2.77e−7 and 64→128
2.00e−8; numerical table convergence is independently tracked and much
smaller than observed cross-EOS differences. Report script gates local
mass/virial/entropy1e−8/1e−6/1e−9, 64→128 refinement1e−5 and fine cross-**reference**
state/energy1e−3; not new physical M3 acceptance thresholds.

## Reproduce

With exact authenticated author source (no bundled binary), installed
STEL-EVO and GNU Fortran/GCC Linux toolchain:

```sh
python scripts/verify_hot_coulomb_sphere.py /path/eos26.f --output sphere-report.json
```

Optional `--compiler` and `--compiler-arg=-B/path` support isolated tools.
Actual report SHA256 `8ce6499524f059bc8a0684493956868bd7672c48a9cf6fcd5cbdb080685547c6`.
Independent numerical source convergence and energy model can support later
variable-EOS coupling, but not a realistic hydrogen-burning trajectory,
partial-ionization envelope, physical screening/weak rate or required
matching finite-mass full-star models. No M3 gate is closed.
