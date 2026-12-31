# Fixed-composition ideal H/He ionization and Fermi reference

Research microphysics, not a validated stellar EOS or a new production
evolution route. The existing equilibrating burn/structure models and their
strict domains are unchanged. This implementation explicitly selects either
equilibrium ground-state ionization or a fixed fully-ionized control.
It does not automatically decide which approximation is physically valid.

## Inputs and conventions

Only baryonic H1 and He4 fractions X+Y=1 are accepted. At a fixed mixture
the number of nuclei per volume is rho*(X+Y/4)/m_u. A common translational
mass A*m_u is used for all charge states of an isotope, i.e. small
atomic/nuclear mass-difference corrections are neglected in this prototype.
The ground-state statistical weights (2,1) for H/H+ and (1,2,1) for
He/He+/He++ and ionization energies 13.598434599702, 24.587389011,
54.4177655282 eV are from [NIST ASD H I](https://physics.nist.gov/cgi-bin/ASD/ie.pl?at_num_out=on&e_out=0&format=0&order=0&sp_name_out=on&spectra=H-Ar+I&units=1)
and [He I/II](https://physics.nist.gov/cgi-bin/ASD/ie.pl?biblio=on&e_out=0&format=0&shells_out=on&sp_name_out=on&spectra=He&unc_out=on&units=1)
(2024). Physical constants use modern cgs SI-based values.

Classical ideal atoms and ions occupy charge stages j with probabilities
proportional to g_j exp(−I_j/kT−j*eta), where I_j is the cumulative
ionization energy and eta is the electron chemical potential divided by
kT, excluding electron rest mass. The electron pressure and number density
use nonrelativistic ideal Fermi–Dirac integrals, normalized by Gamma(j+1):

n_e = 2/lambda_e^3 F_(1/2)(eta)

P_e = 2 kT/lambda_e^3 F_(3/2)(eta)

lambda_e = h/sqrt(2 pi m_e kT)

Charge neutrality is solved explicitly. The fixed fully-ionized mode
instead occupies only the highest charge states; no changing ionization
or interpolation between those modes. Radiation is an explicit bool,
adding P_rad=aT^4/3, u_rad=aT^4/rho and f_rad=−P_rad/rho when selected.
The model is numerically restricted to rho=1e−10–200 g/cm³ and T=5,000–40 MK,
and each species' classical translational fugacity must be <=0.01.
The bounds are not a certification of physical validity.

Thermal internal energy per baryonic gram uses

u = [3(P_ion+P_e)/2+3P_rad]/rho + sum(n_j I_j)/rho.

The zero is isolated neutral atomic ground states in the fixed composition,
not fully-ionized nuclei, molecular ground states or nuclear rest-mass
energy. Nuclear mass Q and composition changes are excluded. The positive
ionization terms must not be silently discarded or double counted in a
future changing-composition energy ledger. Absolute energy or entropy
reference alignment to the blended MESA EOS is not established.

The Helmholtz potential is the sum of the classical stage mixture,
Fermi electron chemical term n_e*kT*eta minus P_e, and explicit
radiation potential. For classical stage number density n_j and
translational wavelength lambda_i, the contribution per volume is
n_j[kT(ln(n_j lambda_i^3/g_j)−1)+I_j]. Entropy is (u−f)/T. Charge-stage
variances and charge/energy covariances provide implicit derivatives of
eta from neutrality; differentiating the same pressure and energy gives
chi_rho, chi_T and Cv. Gamma3−1=P chi_T/(rho T Cv),
Gamma1=chi_rho+chi_T(Gamma3−1), grad_ad=(Gamma3−1)/Gamma1.
No adiabatic derivative is imported from an unrelated EOS.

## Independent numerical checks

The 14 targeted tests verify:
- normalized Fermi integrals via direct x quadrature and the Fermi
  derivative relation, plus direct momentum-space electron n and P;
- dilute pure H Saha quadratic and a separately solved mixed H/He
  classical neutrality root;
- six model states spanning equilibrium and fixed ionization, with
  independent centered density/temperature perturbations of pressure,
  energy and free energy (thermodynamic identities and first law);
- independently solved nearby constant-entropy states for Gamma1 and
  the actual adiabatic gradient, rather than just reusing their algebra;
- explicit photon pressure, energy, Helmholtz and entropy differences;
  positive fixed fully-ionized energy above the neutral atomic zero;
- unsupported elements, numerical-domain boundaries, classical ion
  fugacity and malformed/unauthenticated committed reference rejection.

No new production EOS selection or burner coupling exists.

## Exact upstream MESA output comparison

Authenticated source-only MESA 26.4.1 commit
`c8c202662922a22b3efefa824473ad615c623afd`,
`eos/test/test_output` SHA256
`fb6ed316e61b3da257cc3f2923317a82c9d413e902646051fa237d705be6769a`.
The code that generated the committed DT test values is
`eos/test/src/test_eos_support.f90` SHA256
`68d56ae3f74784210acf0d8bd64bf77693fc301d1eef890134c60b3a78f5d6c9`;
it explicitly prints total P=Pgas+Prad, energy from lnE, entropy from
lnS, electron fraction lnfree_e and derivatives from eosDT_get.
The exact input mixtures are defined in
`eos/test/src/eos_support.f90` SHA256
`716dd844230f2c0ffaa9652beb338cebda2e0680c8906f0f339568bf26946e23`.
The two metal mixtures have explicitly declared C12/N14/O16/Ne20 and
remaining Mg24, not an arbitrary GS98 substitute. The committed output
has 16 DT cases. **No MESA executable was run here.** The hash-checked
source output is an upstream committed reference, with richer blended
physics, not a matched local execution or a realistic stellar track.

Six pure H/He cases are evaluated at the source thermodynamic coordinates.
Eight metal cases are explicitly rejected since this prototype has no
metal ionization; two pure H/He cases at 200 MK are outside the 40 MK
numerical domain. No missing species are lumped or silently ignored.

| Fixed composition | rho (g/cm³) | T (K) | Equilibrium P relative to MESA | Fixed-ionized P relative to MESA | Equilibrium electron fraction absolute difference |
|---|---:|---:|---:|---:|---:|
| He4 | .01 | 1e6 | +0.772% | +0.850% | −0.000172 |
| He4 | .1 | 1e4 | −11.324% | +342.717% | −0.0000999 |
| He4 | .1 | 1e5 | +6.355% | +97.018% | −0.104539 |
| H1 | .01 | 1e6 | +1.088% | +1.235% | +0.004889 |
| H1 | .1 | 1e4 | +20.362% | +362.531% | −0.000359 |
| H1 | .1 | 1e5 | −6.038% | +38.909% | −0.296265 |

Pure H at 100 kK has Gamma1 absolute error −0.19465. At 10 kK
its adiabatic gradient absolute error is +0.17087. A fixed-density
internal-energy difference 10 kK→100 kK cancels a common additive
energy zero; equilibrium model vs MESA difference is −5.282% for H
and −3.867% for He. Absolute energy/entropy errors are **not** claimed
because their reference zeros are not aligned.

The ideal equilibrium model also gives physically unsuitable residual
neutral H at a dense hot stellar-core-like state: X=1, rho=100 g/cm³,
T=15 MK yields electron fraction 0.74514, while the explicitly fixed
fully-ionized model gives 1.0. This is the expected limitation of an
isolated-atom ideal equilibrium model without pressure ionization,
not evidence that such a real stellar core is only partly ionized.
The fixed fully-ionized mode has no low-temperature physical adequacy.
Neither mode includes pressure ionization, Coulomb free energy,
molecular/negative ions, excited-state occupation, metal ionization,
electron relativity or pair creation. The cool dense reference errors
are substantial and must be resolved before any physical stellar
envelope EOS or evolutionary coupling claim. No full MESA gate closes.

## Reproduce

With an independently installed wheel and the authenticated, pinned
source-only MESA file (not the full build or LFS tables), run:

```sh
python scripts/verify_ideal_hhe_reference.py /path/to/mesa/eos/test/test_output \
  --grid --output /path/outside/repo/ideal-hhe-grid.json
```

The optional grid records centered derivative evidence and all strict
rejects for 150 numerical states; raw arrays are not committed. Source
and independently installed Python 3.12 wheel generated byte-identical
JSON SHA256 `aa2fd09ecf2a68874a7851bba87a1f448b5688ee396c852877751e093a1034c6`
(NumPy 2.3.5, SciPy 1.17.0).

Actual grid: X=0,.7,1; rho=1e−6,.01,.1,10,199 g/cm³;
T=10 kK,100 kK,1 MK,15 MK,39 MK; both explicit ionization modes,
radiation on. Of 150 cases, 137 accepted and 13 strictly rejected for
classical ion/atom fugacity >.01. Zero other failures. Charge-neutrality
relative residual <=1.104e−13. At centered log step 2e−5, maximal
relative chi_T discrepancy 7.56e−10, Cv 2.31e−9, pressure from Helmholtz
6.23e−10, entropy from Helmholtz 1.07e−9; Maxwell density-energy identity
scaled by P/rho <=1.99e−10. Chi_rho relative discrepancy reached 8.19e−6
at an extremely radiation-dominated state (rho=1e−6 g/cm³, 39 MK,
fully-ionized He) because the pressure derivative is small; maximum
absolute chi_rho discrepancy in the entire grid was 3.20e−11. Numerical
consistency does not resolve the substantial cross-EOS physical
discrepancies above.
