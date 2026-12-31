# Dilute molecular H/He reference: local research, not a stellar EOS

Related issues #16 and #18 remain open. This comparison is a bounded
fixed-composition equilibrium prototype, not a new production route,
atmosphere, opacity, stellar evolution model or acceptance comparator.
Neither the frozen 1/3 solar-mass MESA gates nor any threshold are changed.

## Independent sources

- Barklem & Collet (2016), A&A 588 A96, DOI
  [10.1051/0004-6361/201526961](https://doi.org/10.1051/0004-6361/201526961),
  author [public data at exact commit](https://github.com/barklem/public-data/tree/cd2f54ed46687659017b343763e95478ed93653e/partition-functions_and_equilibrium-constants).
  Use the Nov 2022 corrected **atomic** table rather than superseded version.
  Raw input SHA256s:
  - table1.dat: 08387a4d0ae4bf0fc0ee6cee8e8e1ad9d47ca434ebe85f85da57d2d5ad0848dd
  - table6.dat: 2fa8cf81dc27d0492cbf27ec482bd5187212a42beb3259bef5d8e8bce0f5281f
  - table8_vNov2022.dat: 64f355c9447247417a068358ee0b4390ef86e05b0b1372238204b6f2d3e134b5
  - independent table7_vNov2022.dat: 3e5844e25d50d2d175b2b59d751aee47d2a933e2de27995972037a8dbe340000
  - ReadMe: 31cd701028aa7957554f96e765957023d764d180bdf1c83db90d33593ba63078
  - ReadMe_Bug_fix_Oct-Nov2022: 4f7eab690c3ffe8eb5c4a503588f75ce9ff7e2eea5f41e2e4d98890add8d5c21
  The deposited table normalizes out nuclear spin statistical weights.
  In particular H2 ground-state Q=0.25 and H_I Q=2; do not multiply
  the molecular partition by a separate nuclear spin factor. Adopted
  H2 D0=4.478007 +/- 0.000004 eV. Atomic H, He ionization energies
  follow the existing NIST isolated-state reference (ionization_reference.py);
  H electron affinity 0.754195 eV is from [NIST Chemistry WebBook](https://webbook.nist.gov/cgi/cbook.cgi?ID=C12184882&Mask=28).
- Ivanova, ApJ 1009:38 (2026), DOI
  [10.3847/1538-4357/ae984c](https://doi.org/10.3847/1538-4357/ae984c).
  Actual independent author source [NATA-EOS first commit](https://github.com/nataivanova/NATA-EOS/tree/1f9b73e78600d4085a7e2cf45313aa6aef9afa2a).
  Author identifies initial source as corresponding to the source
  directory in their Zenodo record 20914774 (archive 160.5 MB, MD5
  489df71bb2ca6da3845f90baceaebef9); exact archive download returned
  HTTP 403. The Git source bytes below are independently pinned;
  do not claim archive byte authentication, MESA executable access,
  or access to the author's same-release MESA comparator arrays.
  - nata_eos_module.f90: 160f0cd03e8461bf0676a2519687b7fb9ce0f8d3a8ccce4f0fc215f812babfa0
  - nata_eos_driver.f90: 7b0f12018263e7028acbe7f5f619bc2694730f28eba5bf9b412d4495ca41d50b
  - Nata_eos.input: ee5b02d2a0c7d00f8a27c83b9ac29aa5b7521cef29655dff051a170209425151
  Author source is for academic use; neither it nor any raw data are
  redistributed here. Compile caller-owned files unchanged. The original
  harness initializes the supplied namelist and calls the public
  species-resolved fd_saha_partial_state with explicit XH, XHe, C=O=0,
  binding included and source component pressures. No native fallback
  or source tuning.

## State and energy convention

H, H2, H+, H-, He, He+, He++, e- are classical ideal species with
partition energies; masses of each ion stage equal the element mass,
molecular translational mass equals 2 mH. Electrons are explicit;
tiny ionization/rest-mass differences are neglected in translation.
Use fixed baryonic masses mH=mu, mHe=4mu or explicit NATA-comparison
neutral atomic masses 1.6735575e-24 g and 4.002602mu. No metal species,
H2+/HeH+/He2+, density-dependent molecular binding, continuum lowering,
pressure ionization, Coulomb free energy, degeneracy, or other molecular
chemistry. All are omissions, not assumed to be identically zero.

At fixed X,Y the model differentiates one stationary ideal Helmholtz
potential. Let A encode hydrogen nuclei, helium nuclei, charge; lambda
denote the three Lagrange multipliers. For species s with translational
thermal wavelength L_s, energy E_s and partition Q_s(T), use
n_s=exp(log Q_s-3 log L_s-E_s/kT+A_s.lambda).
H2 equilibrium uses the exact positive quadratic for neutral H with
charged populations at a given n_e; helium fractions use normalized
Boltzmann weights; solve scalar log-electron neutrality. The independent
verifier solves all three chemical potentials simultaneously and does
not reuse that quadratic or scalar neutrality solve.

F/rho=sum n_s[kT(log(n_s L_s^3/Q_s)-1)+E_s]/rho minus
radiation pressure/rho if explicitly enabled. Internal energy uses
epsilon_s=1.5kT+E_s+kT*dlogQ_s/dlogT. E_H2=-D0, E_H-=-EA;
neutral isolated H/He atoms are zero. For the native comparison choose
the fully molecular H2 zero, adding X*D0/(2mH) to both F and U only.
At X=.725 this offset is 1.5540412212186064e12 erg/g.
This is a composition-dependent offset, not permitted to be silently
dropped in an evolving model. Radiation is explicit (aT^4/3 pressure);
native comparison includes radiation. The 0.000066 eV difference in
source molecular D0 and different partition/interaction treatments
are not fitted away.

The species implicit derivatives derive from the positive equilibrium
matrix A diag(n) A^T with conserved H and He totals and charge. Analytic
Cv, pressure derivatives, Maxwell and adiabatic derivatives are
checked against independent potential/energy finite differences and
an entropy-fixed temperature root. C2 cubic logQ/logT interpolation
uses the surrounding 1000–10000 K nodes; withheld-node diagnostic is
separate. This is only a local 2000–8000 K, 1e-10–1e-6 g/cm3
numerical box, with 0.1<=X,Y<=0.9. Strict reject if maximum
classical fugacity >=.01, neutral packing >=.001, or conservative
Debye 4e^2*kappa/kT >=.05, computed with actually charged species
rather than bare nuclear charge. These guards do not certify pressure
ionization or excited-state truncation. No extrapolation or automatic
transition to a different EOS.

The independent equilibrium table records log10 pressure mass-action
constant. Reconstructing kT times the number-density constant with
cgs constants and dividing by 10 (dyn/cm2 to Pa) matches the table;
the unconverted cgs value differs by one dex. The Pa convention is
inferred from this independent numerical relation, not imposed on the
runtime (which uses partition functions and cgs number densities).
No table7 interpolation is used in the model.

## Reproduce

Caller supplies the exact source directory containing native .f90/input
files and the author partition directory. Use gfortran and gcc (tested
GNU 14.2.0); native harness links the open runtime libraries. If using
a user-space SDK, pass the compiler path and GCC search paths explicitly.

    python scripts/verify_molecular_reference.py /path/to/NATA-EOS/src /path/to/partition-functions_and_equilibrium-constants --output report.json
    python -m pytest tests/test_molecular_reference.py

Compare candidate source and separately installed wheel reports.
No external data or generated report is placed in Git.

## Actual results

37 genuine native code comparisons (36 interior, one exact paper
Table 2 pressure/density point). Another point (density=1e-6,
T=8000, X=.725) in the nominal rectangle explicitly rejects the
weak-interaction guard. The accepted candidate f_H2 range is
2.597e-8 to .984618; maximum charge residual 1.10e-13,
nucleus residual 3.33e-16; maximum electron/heavy classical
fugacity 1.584e-7 / 3.332e-9; packing 5.807e-8,
weak interaction exponent .047004. Maximum native residual hydrogen
and helium isotope fractions outside the explicitly returned atomic
and H2 species are 8.319e-9 and 5.907e-10 respectively (subtraction
residual, not an independent certification of all possible omitted
molecules).

Ten published equilibrium constant nodes agree to 2.89842e-4 dex;
withheld molecular interpolation maximum relative error 7.454e-4.
Across 36 derivative controls, maximum candidate relative/normalized
residuals: free-energy pressure 2.837e-10, free-energy entropy
1.474e-8, energy Cv 3.057e-7, Maxwell identity 7.952e-10,
isentropic Gamma1 2.033e-8, independent log species density
1.137e-13. Molecular/atomic gauge offset recovers U and F to
6.662e-16 and leaves Cv unchanged.

Candidate vs actual native maximum relative differences (diagnostic,
not fit or pass threshold): pressure .70427%, internal energy
1.45779%, entropy .33614%, Cv 3.34295%, Gamma1 .59414%, and
absolute H2 nuclear fraction .0128312. Native derivative step refinement 1e-4 to 5e-5 in log state changes
Cv by up to .17839%, Gamma1 .07691%, chi_rho .01106%, chi_t
.00661%. Maximum native own normalized Maxwell residual at the finer
step is .00244262 (coarser .00128630, maximum change .00232153);
this near-cancellation is not a converged native thermodynamic identity.
Largest cross-source Cv/Gamma1 discrepancies stay at 3.34296%/.59414%.
No claim that
the native model or separate partition interpolation exactly
represents all thermodynamic derivatives.

At X=.725 Y=.275, rho=1e-6 g/cm3, T=10^3.55 K:

| quantity | candidate | actual native source |
|---|---:|---:|
| f_H2 | .3819359014 | .3691047301 |
| P (dyn/cm2) | 191959.5787 | 193321.0767 |
| U molecular-zero (erg/g) | 1.311170502e12 | 1.326170156e12 |
| Cv (erg/g/K) | 1.195608278e9 | 1.205694946e9 |
| Gamma1 | 1.161540118 | 1.161429037 |

The paper's rounded native Table 2 values (.369, 1.933e5,
1.326e12) reproduce. Published CMS19/CD21 comparison (.402,
1.898e5, 1.280e12) is a distinct source, not an executed third
solver. Pressure/energy disagreement is retained without tuning.
The author paper reports problems with MESA low-T fallback and
energy-zero seams; exact MESA source/executable comparison remains
unavailable. The author's "gs98" shorthand is explicitly only a
H/He/C/O representation (all non-carbon metal mass assigned to
oxygen), not the full GS98 isotope mixture. None of these models
completes the composition-dependent stellar EOS/opacity gate.

Source and installed reports byte-identical SHA256
fe79e7e0b490b1662d0075fd00b022980f23c58dbb4c760588439d93c0e1ae3a.
