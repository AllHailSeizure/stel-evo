# Local hot Coulomb Helmholtz reference candidate

M3 research progress toward #13/#14/#16/#17/#18. **Local fixed-composition
model and positive-ion chemical-potential diagnostic only**, independently
implemented from published equations. No runtime evolution or nuclear-rate
route, default changes, physical M3 acceptance claims, releases, or M4 work.
The independent external author-code comparison in #49 is reproducible but
not used by the runtime model; no nonredistributable author code copied.

## Candidate and assumptions

- Complete explicit isotope inventory Y_i=X_i/A_i (positive active and
  spectator isotope contributions); no inferred bulk metal composition,
  up to Z=26 only. Fully ionized classical nonrelativistic ions, unit
  internal degeneracy; relativistic ideal Fermi electrons without pairs,
  no bound-state formation, molecules, or nuclear/rest/binding energy in
  thermal energy. Local photon contribution is an explicit bool. Existing
  bare-rate and weak-screening network routes unchanged.
- Excess free energy from [Potekhin & Chabrier 2013](https://arxiv.org/abs/1212.3405)
  App. A.1 (Ichimaru et al electron exchange/correlation), B.1 classical OCP,
  B.3 lowest Wigner-Kirkwood quantum term, C.1 electron polarization;
  nonlinear mixture correction Eq.34–38 from the [2009 addendum](https://arxiv.org/abs/0909.3990).
  This is independent implementation of published math, not a translation
  or incorporation of external Fortran. Unlike newer author `LIQUBC`, uses
  only leading Wigner correction, hence strict quantum limit. Source fits
  are approximations rather than exact plasma simulation; deviations remain.
- Electron phase-space integrals use dimensionless kinetic energy q=E/kT,
  real relativistic factor sqrt(1+tau*q/2), tau=kT/(m_ec²), 192 fixed
  Gauss-Legendre nodes in sqrt(q), eta in [-50,12]; neutrality root and
  exact ideal Helmholtz energy. Independent direct momentum-coordinate
  adaptive quadrature gives computational oracle (not same quadrature).
- Local numerical rho 1–1000 g/cm³, T5–40 MK, and **stricter actual**
  ion quantum Tp/T<=.15 for every positive species, individual ion
  coupling gamma<=80, electron Fermi momentum/m_ec<=.2, classical fugacity
  <=.01, and finite positive thermodynamic stability. All derivative
  stencil evaluations satisfy fit bounds. Not all compositions admit
  the entire rectangle: e.g. manufactured Fe-bearing mixture at rho1000,
  T5 MK is correctly rejected; pressure inversion brackets the lower of
  numerical cap and composition-dependent fit/stencil constraints, rather
  than evaluating unsupported endpoints. No model extrapolation beyond
  domain. Full ionization is an explicit physical approximation even inside
  these bounds; cool envelope excluded, not a validation of trace ionization.

Specific thermal Helmholtz f_total combines ideal-ion, relativistic
ideal-electron and optional photon free energies with dimensionless excess
`φ=F_ex/(N_b kT)`. In x=lnrho,y=lnT, denote partials of φ with subscripts:

- P_ex=rho*kT/m_u φ_x, U_ex=−kT/m_u φ_y;
- S_ex=−k/m_u (φ+φ_y), Cv_ex=−k/m_u (φ_y+φ_yy);
- dP_ex/dx=rho*kT/m_u (φ_x+φ_xx),
  dP_ex/dy=rho*kT/m_u (φ_x+φ_xy).

Energy and pressure derive from the **same** potential. Centered fourth-order
finite differences with a fixed .001 logarithmic step provide excess first
and second partials (independent half/double step comparisons below).
Photon P=aT⁴/3, U=3P/rho and standard F/S/Cv. Near-zero nonlinear mixture
correction is zeroed only when indistinguishable from floating-point
roundoff on its moments (delta<5e−15); all explicit isotope contributions
otherwise retained, including positive traces rejected by MELANGE9's total
source driver. Pressure inverse uses one monotone fixed-composition root;
strict finite stable evaluations and no clamping of unsupported requested
pressures, apart from relative 2e−12 endpoint numerical agreement.

Positive-pair screening diagnostic uses same excess potential, at fixed
T,V perturb Y_i,Y_j downward by d and compound Y_(Ai+Aj,Zi+Zj) upward by d,
exact baryon and charge conservation. Five-point forward derivative
h=−dφ/dd with explicit perturbation bounds, no absent-reactant or negative
abundance fallback. Compound represents a virtual charged pair, not actual
nuclear weak reaction product. It does not model pep or electron capture, or
apply to production rates. The source eigenvalues and full stellar weak
route remain gated; no relaxation of weak=.2 cutoff.

## Actual independent numerical controls

117 relativistic electron moment probes, eta −45..12 and T5/15/40 MK:
independent adaptive *momentum* coordinate quadrature maximum relative error
**2.598e−14**. 40 local mixed states (H=.7/.5/.2/.05, He=.98−H, C=.006,
N=.004,O=.006,Ne=.003,Fe=.001), rho/T combinations (2,6MK),(20,10MK),
(114.186,14.6307MK),(564.157,18.8223MK),(800,25MK), photons off/on:

| independently evaluated identity | max error |
|---|---:|
| pressure from dF/dlnrho relative | 9.17e-11 |
| entropy from −dF/dT relative | 2.30e-9 |
| Cv from dU/dT relative | 2.45e-9 |
| normalized Maxwell U_rho identity absolute | 3.65e-10 |
| chi_rho / chi_T absolute | 5.91e-10 / 6.43e-10 |
| isentropic shooting Gamma1 relative | 2.93e-10 |
| pressure inverse relative | 3.81e-13 |
| half/double excess stencil max abs derivative | 7.85e-10 |

Numerical reference tolerances in the script are 1e−11 momentum, 1e−7
local identities/derivatives, 1e−9 inversion. They are not physical M3
acceptance thresholds. Explicit pure H and nonzero trace tests, rejected
unsupported charge/temperature/density/quantum states, unchanged production
screen routing, independent reaction-pair symmetry test. This candidate's
numerical ideal gas includes relativistic corrections; previous Fermi-only
model is not modified or expanded.

## Actual independent external source comparisons

[Earlier author-source audit](pc-eos-reference-evidence.md) pins exact external
PC `eos26.f` bytes and independently compiles full total native EOS, separate
excess source and nonlinear mixture/quantum terms. Repeat comparison with
actual source executable, exact source-returned density, fixed composition,
no code incorporation. Original 45 H/He/Y=.275 exact CMS nodes extending
through rho1000, plus **24 additional actual mixed native total EOS states**
(the same explicit mixtures as screening-reference audit, six rho/T states
including representative 1M-history rho564.157/T18.8223MK and numerical
rho1000/T20MK):

| max relative difference vs actual PC author EOS | 45 H/He | 24 mixtures |
|---|---:|---:|
| matter pressure | 2.530e-4 | 2.383e-4 |
| thermal U | 2.608e-4 | 2.445e-4 |
| Cv | 5.783e-4 | 8.759e-4 |
| chi_rho | 2.217e-4 | 3.797e-4 |
| chi_T | 3.868e-4 | 7.177e-4 |
| Gamma1 | 4.720e-5 | 6.524e-6 |
| specific entropy (source convention not equated) | .001824 | .003690 |

Pressure/energy differences include distinct ideal electron quadrature and
source fit, source thermodynamic residual, actual quantum-liquid correction
vs our leading term, numerical constants and formula fit; no tuning or
exclusive attribution. Entropy source reference separately reported, no
identical entropy zero claim. Measured physical-source comparison against
independent CMS19/CD21 pure H, He and Y=.275 nodes (not a fit target):
maximum pressure errors through rho1000 **.99313%, .09204%, .79402%**;
max absolute Gamma1 differences .00080389/.00042413/.00098639. Original
27-node hot box candidate pressure error .79409%/.07668%/.66484%, compared
previous ideal Fermi only 3.6697%/4.7767%/3.7514%. This is local external model
agreement, not physical star or mixed-opacity acceptance.

For all 120 independently executed author excess positive-pair perturbations,
max difference **4.9004e−5 absolute h**, **4.9003e−5 relative factor**, candidate
perturbation step variation max2.2713e−9, excess F relative max4.8842e−4.
The native reference includes its full LIQUBC quantum term; our candidate
uses only lowest Wigner correction. Agreement is bounded to stated controls;
no guarantee of pep, weak channels or ionization physics. Local reference
script sets numerical comparison tolerance .001 for native state P/U/Cv/chi/Gamma1,
.0001 factor/exponent, .001 excess F and 1e−6 pair derivative resolution;
not full matched M3 stellar acceptance. No production coupling added.

## Reproduce

Supply exact authenticated author PC and CMS archives as documented in #49:

```sh
python scripts/verify_hot_coulomb_reference.py /path/eos26.f /path/DirEOS2021.tar.gz --output hot-coulomb-report.json
```

Supports isolated `--compiler` and repeatable `--compiler-arg`. Actual full
report SHA256 `570f5300e408f3ec219db5565eed11cae8655f0c40d450e6ba393fb638a172c8`.
No source, tables, generated arrays or production data committed. Remaining
requirements: physical full ionization/domain validation, true cool envelope
with matched evolving composition/opacity, independent weak rates/capture/pep,
conservative fully coupled tracks and exact matched MESA 1M/held-out3M still
indispensable. This candidate now supports the expected **hot central density**
range, but a physically matched stellar evolution model is not yet available.
