# Independent Potekhin–Chabrier fully ionized EOS reference

Research evidence for #13/#14/#16/#17/#18. This does not add a runtime EOS,
relax any validated domain, adopt a licensed external library, or certify a
matched M3 stellar evolution track. The 3M holdout remains untouched.

## Exact source and numerical wrapper

[Author distribution](https://www.ioffe.ru/astro/EIP/eipsubr.html) of
Potekhin & Chabrier's [2013 EOS](https://doi.org/10.1051/0004-6361/201220082),
with reference list and updates through December 17, 2026. Official source
[`eos26.f`](https://www.ioffe.ru/astro/EIP/eos26.f), accessed from the author
site, **96,932 bytes**, SHA256
`ff9d5c2b4368a39d203fe900124ddc5ba68361731cc8bac4f9c38dab4bd13bf1`.
Source changelog explicitly includes Nov26, 2026 liquid electron screening
pressure-density derivative fix and Dec17 low chemical-potential bound
relaxation (older header still says 09.06.22). It contains MELANGE9 for
fully-ionized arbitrary mixtures, relativistic ideal-electron EOS, explicit
ion-ion, electron-ion, electron exchange/correlation and nonlinear mixing
corrections. We use it as an independently executed external scientific
reference only; no explicit redistribution license found in the source,
so do not redistribute, bundle, relicense or use as a runtime dependency.
Only our independent drivers are in this repo. No automatic download.

Unmodified fixed-format Fortran compiled with GNU Fortran Debian 14.2.0-19
and local GNU linker/runtimes, not MESA SDK or code; no system install. Exact
caller-provided source bytes authenticated before compile. The supplied
MELANGE9 total EOS routine recomputes DENS from an approximate chemical
potential fit. We convert returned electron atomic-unit density using the
source-defined 6.7483345e24 cm⁻³ per atomic unit and explicit mean A/Z to
baryonic density; use 315775 K per Hartree/k and k_B/m_u cgs. We independently
solve requested input rho to obtain exact returned actual density (max
relative residual 4.97e−12, largest input correction .19990%). The total
reference **rejects** any positive number fraction below source MELANGE9's
1e−7 skip threshold; no silently omitted positive species. It permits only
liquid states and finite positive pressure/Cv/pressure derivatives. Radiation
is excluded from matter comparisons (source returns it separately); energy
and entropy use the source thermal convention; no absolute energy zero match
assumed. Input domain intentionally bounded for the audit 0.9–1100 g/cm³
and 4.9–41 MK, including finite perturbations. This is not a new physical
validity domain: source itself excludes bound states/other particles, and
full ionization of high-Z species cannot be assumed everywhere in a star.

## Independent author CMS source comparison

Actual 45 states (15 each of pure H, pure He and interacting Y=.275 H/He),
exact source CMS nodes T=10^6.75,10^7,10^7.55 K, rho=1,10,100,10^2.75,1000.
Reference CMS19/CD21 archive previously authenticated in
[cms-eos-reference.md](cms-eos-reference.md). The hot Fermi-only EOS's
separate original 27-point audit is [here](hot-fermi-reference.md). Largest
absolute relative pressure discrepancy from CMS, **no fitting**:

| composition | ideal Fermi at original 27 | PC at same 27 | PC extended to rho1000 |
|---|---:|---:|---:|
| pure H | 3.6697% | .77391% | .99356% |
| pure He | 4.7767% | .06827% | .07956% |
| Y=.275 | 3.7514% | .65946% | .79413% |

The maximum absolute Gamma1 differences at those original nodes are
.00069327, .00044127, .00098638 respectively. Native source's total
thermodynamic consistency checked via central log steps 1e−4 at each of
45 exact-density nodes: pressure from dF/dlnrho max .08662% relative,
entropy from -dF/dT max .02047%, Cv from dU/dT max5.57e−9 relative,
chi_rho max7.36e−5 absolute, chi_T max4.03e−8. Source numerical thermal
consistency is not exact; density inversion and ideal-electron source fit
can matter. These bounds do not identify the sole error cause. This
substantial independent source agreement supports investigating nonideal
Coulomb free energy, rather than extending the current Fermi-only EOS by
simply ignoring correlation corrections. CMS source is itself a model,
not observational truth or full matched MESA mixed EOS/opacity.

## Excess Helmholtz and positive-pair screening reference

In a **separate** native source wrapper, take exact baryonic molar abundances
Y_i=X_i/A_i, rho, T and charge neutrality n_e. Use direct density (no fitted
chemical potential needed), native EOSFI22 `FC1/UC1/PC1` for classical OCP,
electron-ion/electron-electron excess terms; its `FC1` excludes the separate
quantum-liquid correction included in `FC2`, so call native LIQUBC to add
that term explicitly. Also native CORMIX gives nonlinear mixing. Sum each
component's per-ion contribution weighted by its exact Y_i and the mixing
term by total Y. All positive species retained by direct subroutine calls;
this is not MELANGE9's trace-skipping total wrapper. Define dimensionless
excess free energy per baryon `f = F_ex/(N_b kT)` and excess pressure/energy
per baryon in same normalization. Finite derivatives yield p_ex=∂f/∂lnrho,
u_ex=-∂f/∂lnT. In all 24 manufactured explicit mixture states, max abs
residuals **1.742e-10 and 5.545e-10** respectively. The source's nuclear
screening estimate is a separate fixed T,V excess chemical-potential test:
perturb molar abundance by `Y_i -= d, Y_j -= d, Y_(Ai+Aj,Zi+Zj) += d`,
conserve total baryonic and electron counts exactly. Evaluate `h=-df/dd`
with five-point one-sided differences (the compound may initially be absent).
The ion-ion charge-sum compound (including temporary A2,Z2 pp compound) is a
screening thermodynamic test, **not** the actual nuclear reaction product or
a rate network. Positive-ion pairs only; no pep/electron capture prescription.

Actual 120 pair tests across six states each with H=.7/.5/.2/.05, He=.98-H,
C=.006,N=.004,O=.006,Ne=.003,Fe=.001. States (rho,T MK): (1,40),(20,10),
(114.186,14.6307),(200,5),(564.157,18.8223),(1000,20).
Not a matched MESA profile, including the two representative source-history
central rho/T states. Ion coupling mean gamma .00672–.62641, pair screening
h .000945–1.34365. Three independent perturbation sizes 1e−5/1e−6/1e−7,
maximum absolute h change **3.191e−8**. Source thermodynamic positive-pair
factors differ from native MESA 2007 form by max12.0312% over these 120,
and from composed CD09+PC12 diagnostic by max9.6799% over the subset inside
that candidate's domain. Factor discrepancy measured as |exp(h_PC-h_other)-1|.
Representative manufactured H=.5 at rho114.186, T14.6307 MK:

| initial nuclei | classical weak h | native MESA 2007 h | PC thermodynamic h | previous composed h |
|---|---:|---:|---:|---:|
| p+p | .048313 | .029370 | .04261809 | .043466 |
| p+C12 | .289876 | .220627 | .21475218 | .182629 |
| p+N14 | .338188 | .258360 | .23919743 | .203986 |
| p+O16 | .386501 | .295550 | .26067642 | .225099 |
| He4+He4 | .193251 | .149012 | .16158836 | .149852 |

These real computations offer a consistent excess-free-energy comparator
for a later independent candidate EOS and screening model, not physical
permission to route unsupported mixed-ion/weak-electron rates. Compared
models demonstrably differ, despite mathematical source parity. Still need
physically validated partial ionization/cool envelope and opacity, weak
rates/pep/electron capture conventions, independently validated candidate
nonideal EOS/energy derivatives, and exact matched 1M and held-out 3M MESA
track. Do not close M3 gates, start M4 or change release/defaults on this basis.

## Reproduce

Obtain source bytes from author website and previously pinned CMS archive.
With installed STEL-EVO and GNU Fortran/GCC Linux compiler and runtime:

```sh
python scripts/verify_pc_eos_reference.py /path/to/eos26.f /path/to/DirEOS2021.tar.gz --output pc-eos-report.json
```

Optional `--compiler` and repeatable `--compiler-arg=-B/path/` allow isolated
compiler toolchain. Actual full report SHA256
`41e9a4b58b340c6ed31cd9f490e71711a08e88de87076e6ba182ea2068e38b1c`.
Source/driver execution uses a temporary isolated directory, no installation
or raw/generated artifacts committed. Numerical tolerance controls, not
cross-compiler byte equality, are used; unit tests reject invalid source
hash, source trace truncation, invalid composition and verify known
polynomial pair chemical-potential derivative independently.
