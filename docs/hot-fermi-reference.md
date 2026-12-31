# Bounded hot fully ionized Fermi gas research route

For #16/#17, this is a further bounded composition/structure control, **not** a validated stellar EOS or calibrated main-sequence track. The default ideal gas and gas+radiation models are unchanged. The opt-in `eos="research_fermi_gas"` mass-coordinate route has nonrelativistic ideal Fermi electrons and classical fully ionized nuclei, no photon pressure. The more general local research reference `evaluate_hot_fermi(..., radiation=True)` validates photon thermodynamics but is not routed into evolving profiles, because the transported photon+Fermi adiabatic derivative depends on exact composition. No cool envelope, partial ionization, Coulomb/strong coupling, relativistic electrons or pairs are modeled. The full M3 MESA 26.4.1 tracks and physical rate/opacity/composition gates remain open.

## EOS definition and numerical validation

Fixed composition uses the declared baryonic mass fractions of *all* active and explicit spectator nuclei, `Y_i=X_i/A_i`, `Y_e=sum(Z_i Y_i)`, no inferred bulk-Z or dropped trace abundances. The classical-ion number density is `rho sum(Y_i)/m_u`. With `lambda_e=h/sqrt(2 pi m_e kT)`, `s=2/lambda_e^3`, and normalized Fermi integrals of order -1/2,1/2,3/2, `n_e=s F_1/2(eta)=rho Y_e/m_u`, `P_e=s kT F_3/2(eta)`, `P_i=rho kT sum(Y_i)/m_u`. The electron neutrality root uses a fixed, finite 80-point Gauss-Legendre quadrature over sqrt(kinetic energy/kT), and bracket -50 <= eta <=3. Independent adaptive quadrature in the earlier H/He reference tests the moments, pressure and inversion. No relativistic expansion or Coulomb approximation is silently substituted.

Thermal U excludes nuclear/rest/binding energies. For gas, nonrelativistic scale invariance gives `U=3P/(2rho)`, `Gamma1=5/3`, `nabla_ad=2/5` at fixed *arbitrary* fully ionized composition, including finite electron degeneracy. This permits the existing mass-coordinate ledger and profile properties to use exact identities without storing a new composition-dependent temperature gradient. The local photon model uses `P_rad=aT^4/3`, `U_rad=3P_rad/rho`, `S_rad=4P_rad/(rho T)`, `c_v,rad=4aT^3/rho`. Pressure derivatives, energy and Helmholtz free energy are from the same gas moments. Ion translational entropy uses masses A*m_u and unit internal degeneracy; electron Helmholtz uses `n_e kT eta - P_e`. No ionization partition function or composition-dependent atomic energy is hidden in thermal U; the nuclear network's existing atomic-mass Q convention is not physically revalidated by this research model.

Strict local numerical domain 1 <= rho <=200 g/cm3, 5e6 <= T <=4e7 K, bounded eta, finite and positive stability quantities, classical ion fugacity <=.01; exact-basis `Abundances` required, bulk X/Y/Z type rejected. An out-of-bracket pressure, density or temperature is rejected. The density inversion solves a single monotonic eta equation for pressure at given T, including explicit photon choice in the local reference; roundoff at the exact density endpoints is allowed only to 2e-12 relative. In the evolved gas-only path, only the frozen bare rate graph (`screening="none"`, no Be7 replacement) is permitted. Degeneracy-corrected screening and electron captures require separate physical work. Existing v3/v4 checkpoint profile EOS field binds the opt-in mode and uniform spectator inventory; no new default or automatic switching.

Actual verified numerical results from 107 eta nodes (-50..3), 160 fixed-composition/rho/T/with-and-without-photon states (pure H, pure He, H/He, active CNO, and explicit Ne reservoir), and 18 composition exchanges between p and He4 at fixed rho/T and fixed Ne abundance:

| diagnostic | maximum error |
|---|---:|
| quadrature Fermi moment relative | 4.04e-14 |
| independent pressure / energy relative | 2.15e-14 / 2.15e-14 |
| pressure inversion / neutrality relative | 5.35e-14 / 3.64e-14 |
| chi_rho / chi_T absolute | 9.54e-10 / 1.72e-10 |
| Helmholtz pressure / entropy relative | 9.67e-11 / 3.27e-10 |
| Cv / scaled Maxwell identity | 9.73e-10 / 1.43e-9 |
| isentropic Gamma1 relative / entropy residual | 5.65e-10 / 1.11e-10 |
| composition F / P / U relative | 1.42e-11 / 8.92e-12 / 1.03e-11 |

Electron pressure vs classical limit reaches 1.27685 in the selected numerical grid; photon fraction up to .54534. The composition derivative uses `dF/dX_i=(kT/m_u A_i)[ln(n_i lambda_i^3)+Z_i eta]` at fixed rho/T and no rest/binding terms; the tests explicitly conserve baryonic mass under p↔He exchange. These checks validate numerical consistency, not the physical assumption of full ionization for all nuclei.

The optional physical-source diagnostic uses the exact author CMS19/CD21 archive independently pinned in [cms-eos-reference.md](cms-eos-reference.md), 27 exact pure H/He and Y=.275 hot nodes, T=10^6.75,10^7,10^7.55 K, rho=1,10,100 g/cm3. Photon contribution added separately to matter data. Largest absolute Fermi pressure differences vs source are 3.6696% H, 4.7764% He, 3.7513% Y=.275; max Gamma1 deviations .005445/.008872/.005088. At 5.623 MK, rho100, classical reference pressure differences are -4.1207% H, -.6505% He, -3.3214% Y=.275 whereas Fermi gives +3.6696%, +4.7764%, +3.7513%. Degeneracy alone does **not** guarantee better agreement (especially He); missing Coulomb and other source physics still matter. This is not a matched source model or a fit target.

## Actual coupled reduced track

Independent reference: adaptive phase-space quadrature inversions, dimensionless n=1.5 Lane-Emden shooting with DOP853, separately integrated Radau reaction network, independent volume energy quadratures and boundary P dV. The same expressly manufactured hot truncated fully convective sphere (central rho=100, T=15 MK, xi=1.5 boundary, opacity constant 1e4, active H/He/CNO and explicit fixed Ne20/Fe56 at .01 each) is used. These are not a real stellar mass/radius/photosphere or a guarantee of physical rates. The Fermi model at the same central rho/T yields pressure +1.68668% vs classical. Once **mass and boundary P,T are held fixed** at the Fermi model's configuration, its independent analytic shooting radius, central T and rho differ from ideal gas +.76594%/-.90577%/-2.99180% respectively. No mass mismatch is hidden in these latter comparisons.

Actual 2-shell, 2×1e12 s run with checkpoint restoration after first step, mass=4.85719781435e32 g, H .7→.699995533082; final R=1.17329270289e10 cm, T=15000024.5002 K, rho=100.000548723, mean emitted L=2.48432209859e33 erg/s. Against independently solved discrete reference:

- Initial R relative 4.56e-10, T 2.55e-10.
- Final R / T / rho relative 3.91e-10 /1.09e-9 /1.64e-9; maximum abundance absolute 1.05e-13.
- Integrated nuclear / neutrino / emitted relative 6.45e-9 /1.03e-8 /3.48e-8; last interval luminosity 3.46e-8; first-law residual max3.84e-8.

A separate longer run, 4 shells ×4×2.5e12 s (total1e13 s), with the same restart and oracle, gave final R/T/rho relative 2.02e-10/7.78e-10/1.17e-9, abundance absolute6.59e-13, cumulative nuclear/neutrino/emitted 6.69e-9/9.58e-9/8.71e-9 and first-law max8.97e-9. H .7→.699975525354, mean emitted L2.97736113561e33 erg/s. This is a longer independent matched numerical control, **not** a convergence pair because both spatial resolution and duration changed. Report SHA256 `395355a91dc4e7525dd79e67042ae56d1894eb9c71d25c265dcdc614f1ed5954`.

The local Fermi reference validates mathematical thermodynamics independently; the reduced coupled comparator checks the same deliberately selected discretization and physics, not MESA physical acceptance. Mass-shell and temporal resolution should be refined if this control becomes part of a physical run. All full M3 gates remain unchanged.

## Reproduction

Install the package independently then run the research scripts from the checkout:

```sh
python scripts/verify_hot_fermi_reference.py --output hot-fermi.json
python scripts/verify_hot_fermi_reference.py --cms-archive /path/DirEOS2021.tar.gz --output hot-fermi-cms.json
python scripts/verify_hot_fermi_track.py --shells 2 --steps 2 --dt 1e12 --output hot-fermi-track.json
python scripts/verify_hot_fermi_track.py --shells 4 --steps 4 --dt 2.5e12 --output hot-fermi-track-4x4.json
```

Generated reports are excluded from Git. The base numerical report SHA256 is `8b114095d482bb940e81b1bc55ecf0e5edae6b57687e049c45030ca2f4d85e77`, the optional CMS comparison report `9c16ff5918bb0367cb44c436d4a712888e0443a9c5d4171e10234bc593523eca`, and the 2x2 track report `3421032f223e804c8186c23e0c7f59113e7804c03c752eedbe0d321eab62af4e`. No new release is implied.
