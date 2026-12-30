# Bounded hot interior EOS and opacity reference extensions

This is partial progress on M3 (#16), not a realistic stellar-track or
observational validation. The frozen #13/#14/#16/#17 and #18 gates remain open.
The old ideal-gas controls are still supported, unchanged by default.

## Gas plus radiation

The optional eos="gas_radiation" in solve_mass_structure and initialize
treats a fully ionized monatomic gas plus LTE blackbody photons.
P_g=rho*k_B*T/(mu*m_u), P_r=a*T^4/3, P=P_g+P_r, and
u=(3*P_g/2+3*P_r)/rho in erg/g. With beta=P_g/P, the fixed-composition
adiabatic temperature gradient is nabla_ad=(8-6*beta)/(32-24*beta-3*beta^2),
derived using du+P*d(1/rho)=0. Gas pressure, density and u are derived from the
same EOS. Radiation energy is not added to the baryonic mass in the Newtonian
hydrostatic equation. A near-singular density inversion beta<1e-8
fails explicitly; no density floor. The mass-coordinate BVP, Schwarzschild
criterion and shell mixing, step gravothermal source, global first-law
ledger and checkpoint all use the selected EOS. Checkpoint schema 2 introduced the EOS name, retained in schema 3 along with the optional Be7 source; old schema 1 checkpoints are gas-only.

Independent tests solve entropy conservation at perturbed densities using
s_gas=R*(3*log(T)/2-log(rho)) and s_r=4*a*T^3/(3*rho), and compare the
adiabatic derivative to the analytic implementation. A separate DOP853
Lane-Emden n=3 Eddington standard model (constant beta=.8, rho_c=10
g/cm^3, kappa=.34 cm^2/g, truncated at xi=2, prescribed
epsilon=4*pi*c*G*(1-beta)/kappa) checks temperature, density, radius,
luminosity and pressure-ratio profiles with no production EOS in the reference.
This is a finite-pressure benchmark, not a nominal stellar mass prediction.
A manufactured hydrogen-burning hot model also checks the radiation term
in the first-law ledger by independently integrating
u=3*P/(2*rho)+a*T^4/(2*rho). No old gas-only gradient in the radiation case.

Reference derivation: [Eddington model notes](https://www.astro.princeton.edu/~gk/A403/hmsedd.pdf).
No partial ionization, degeneracy, Coulomb or molecular thermodynamics
or calibrated convective transport; radiation assumes LTE.

## Thomson plus free-free opacity

FullyIonizedFreeFreeRosseland(gaunt_factor=1.0) accepts isotope-resolved
composition. At frequency nu, add Thomson scattering to classical
free-free absorption per gram,
3.7e8*T^(-1/2)*n_e*sum_i(Z_i^2*n_i)*nu^(-3)
*(1-exp(-h*nu/(k_B*T)))*g_ff/rho,
then take the Rosseland harmonic mean with Planck temperature-derivative
weights. Do not add separate Rosseland means. Dimensionless x=h*nu/(k_B*T);
the weight is x^4*exp(-x)/(1-exp(-x))^2; its integral is 4*pi^4/15.
128-point Gauss-Laguerre quadrature uses explicit stimulated emission and
constant supplied Gaunt factor. A separate adaptive integral at ten
relative scattering/free-free scales plus exact pure-scattering and
pure-free-free limits check the implementation. The latter uses the
integral 7!*(zeta(6)+zeta(7))/2. See
[free-free coefficient and stimulated emission](https://pages.astro.umd.edu/~mcmiller/teaching/astr601f02/lecture15.pdf)
and [Rosseland definitions](https://pages.astro.umd.edu/~mcmiller/teaching/astr601f21/lecture04.pdf).
All coefficients and formulas are numerical/physical references; no external
opacity tables are redistributed.

Use only the existing numerical candidate box, 5-40 MK, 1-200 g/cm^3.
The model omits bound and molecular opacity, nonconstant Gaunt factors,
degeneracy, relativistic opacity and conduction. A hot local state inside
this box is not necessarily well approximated by the idealized model;
realistic opacity and partial-ionization EOS coverage still require
validated tabulations or richer physical treatments. Cooler profiles
are NOT made valid by this work. The strict H-burning and opacity guards
are unchanged. See [MESA opacity domains](https://docs.mesastar.org/en/26.4.1/kap/overview.html).

## Reproduce

Build and install the wheel into a separate environment, then run
python -m pytest /path/to/repo/tests/test_stellar_eos.py /path/to/repo/tests/test_opacity.py
from outside the checkout. Run all existing tests as usual. Results and
remaining limits recorded on #16 and #18.
