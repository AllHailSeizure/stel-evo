# Reduced pressure-confined hot Coulomb pp-I evolution control

Research progress toward #14/#16/#17, extending the independently matched
hot Coulomb static sphere. This is not a full 20-reaction network, not a
main-sequence stellar model, and not a MESA track or an M3 acceptance
claim. No production routing, checkpoint format, rate bounds or default
physics is changed. All physical milestone gates remain open.

The manufactured sphere is Newtonian, spherically symmetric, fully ionized
H/He only, uniform composition and isentropic at each quasi-static state.
The boundary pressures and initial temperature are fixed from the exact
native author EOS at 60 g/cm3 along an isentrope through a 140 g/cm3,
15 MK center (initial X_H=.7). Baryonic mass is fixed by the native
96-node hydrostatic solution. Boundary pressure is fixed throughout;
boundary temperature adjusts to match energy. There is no surface
luminosity, radiation pressure, thermal neutrino loss, atmospheric
boundary, CNO, transport or mass loss. This pressure-confined vessel
has a nonzero surface pressure and does not represent a complete star.

The pure H/He composition enables an explicitly reduced pp-I closure:
intermediates are assumed instantaneously returned to net 4p->He4,
with two initiating pp/pep events per final He4. At each location
the frozen bare coefficients are evaluated in current T/rho; the
pp rate is 0.5*rho*X_H^2*c_pp, pep has additional rho*Ye with
Ye=(1+X_H)/2. Their mass averages determine the uniform dX_H/dt=-2
(rate_pp+rate_pep); X_He=1-X_H. This closure imposes instantaneous
mixing and does not independently model physical mixing or intermediary
equilibration. There is no positive density above 200 g/cm3 or
temperature outside 5–40 MK admitted by the existing bare network.
No plasma screening or revised weak source is used. The native path
independently evaluates the same frozen REACLIB coefficients with
scalar arithmetic; this is numerical source parity, not a second
nuclear rate evaluation.

## Energy gauge

The frozen neutral-atomic mass-excess convention gives gross energy
26.730968386 MeV per net He4, with separate frozen solar-profile neutrino
means for pp and pep (not locally evaluated neutrino spectra).
The two hot fully ionized EOSs return thermal/interaction internal
energy excluding rest and bound electronic energy; no additional
composition-dependent internal energy is inserted into nuclear Q.
Neither EOS switches to a different energy gauge across a step.
A fully ionized zero and neutral atomic Q nominally differ by the
net H/He atomic binding difference: four H ionization energies minus
the two He ionization energies, -24.61141614 eV per net pp-I conversion
([NIST H I](https://physics.nist.gov/cgi-bin/ASD/ie.pl?at_num_out=on&e_out=0&format=0&order=0&sp_name_out=on&spectra=H-Ar+I&units=1),
[NIST He I/II](https://physics.nist.gov/cgi-bin/ASD/ie.pl?at_num_out=on&biblio=on&e_out=0&format=0&ion_charge_out=on&shells_out=on&sp_name_out=on&spectra=He&submit=Retrieve+Data&unc_out=on&units=1)),
about 9.21e-7 of the frozen gross Q. The experiment reports this
difference without applying a correction, explicitly retaining the
existing ledger, not claiming exact fully ionized nuclear energy
normalization to that precision.

At fixed baryonic mass M and external pressure P_b the relevant
specific energy is E=(U+W+P_b V)/M. Each new state solves E_new-E_old
equal to time-integrated gross-minus-neutrino heat, using its new
explicit composition. Direct finite differences in X_H at fixed
T_b/P_b/M (steps 1e-4 and 5e-5) compare the composition derivative
of E independently in the two EOSs; its contribution is included
by solving with the new composition, not turned into a second heat
source. Separate Lagrangian quadrature on fixed mass fractions computes
the internal energy change and integral of trapezoidal pressure times
specific-volume change. It compares to integrated nuclear heat
independently and includes the external pressure work:
hydrostatic variation gives dW+P_b dV = integral(P dv dm).
Net gross Q and hydrogen consumption are independently reconciled.

## Independent numerical execution

Native source: exact caller-owned Potekhin–Chabrier author EOS
[eos26.f](https://www.ioffe.ru/astro/EIP/eos26.f), 96,932 bytes, SHA256
ff9d5c2b4368a39d203fe900124ddc5ba68361731cc8bac4f9c38dab4bd13bf1.
The existing compiler helper builds unmodified source in a temporary
isolated directory; no source is distributed, downloaded or made a
runtime dependency. The Linux research wrapper uses its native stream
interface and checks its density inversion versus the independent
original bracketed implementation at three states. Source electron
number density is corrected to the requested physical density, not
silently interpreting its input density as the exact returned value.

Candidate: the original local Coulomb Helmholtz implementation;
log-density-coordinate DOP853 shoot and direct energy root, explicit
midpoint time update. Native: author MELANGE9, enthalpy-coordinate
Radau shoot and separate energy root, implicit trapezoidal time update.
For each equilibrium, an independently integrated two-equation profile
provides mass-coordinate Gauss-Legendre quadrature for rate, energy
and pressure-work controls. Independent masses/radii are checked.
The two models each solve their own full energy equation and initial
composition derivative, while matching M/P_b/T_b and input H/He.
The source chemical fit and candidate EOS are not mathematically
identical; absolute and differential comparison errors are reported.

Run with the exact caller-owned author source on Linux, GNU Fortran
and a C compiler (or the explicit compiler paths and flags):

    python scripts/verify_hot_coulomb_ppi_track.py /path/to/eos26.f --output refined-track.json

The same full comparison can also run as separate processes, each with
--mode candidate or --mode native and its own output file. Combine only
complete identical-fixture reports:

    python scripts/verify_hot_coulomb_ppi_track.py --combine candidate-refined.json native-refined.json --output refined-track.json

Use --quick for the one-step 24-node/48-point debug experiment only;
it is not a refinement or acceptance report. Full research uses
2e12 s, 24/48 EOS isentrope nodes, 48/96 mass quadrature nodes,
2/4 time steps, both EOS/solver paths. Strict retained local physical
range, mass mismatch 1e-8, virial 1e-6, independent flux quadrature
1e-4, energy quadrature 1e-5, scalar first-law 1e-8, shell work ledger
5e-4, composition derivative step halving 1e-4, spatial/time comparison
1e-3 and cross-source final comparison 5e-3 are numerical research
controls only. These are not changes to the frozen scientific M3 gates.

## Actual full refinement results

Native source built locally with GNU Fortran and GCC Debian 14.2.0-19
using the existing exact source compiler helper. No external runtime
dependency is added. Fixed baryonic mass 6.1979008122178826e32 g,
boundary pressure 6.9957817910794424e16 dyn/cm2 and initial boundary
temperature 8.561472940542636 MK. All six independent runs completed;
all numerical research gates passed. The candidate full source and
separate installed-wheel report are byte-identical (SHA256
edad24f50d21f0670e2c4131a4bc0712a94d5dd397c2f86e95b718a7f0b4de51).
Native complete report SHA256
cc5144b15ffe1b03c1b957f4b454005a1b00da38e54c80ca86f76e1ff102dbb3.
Combined report, validated from candidate installed and native actual
source datasets, SHA256
312e2d650c05a364c9ad1b604c1045294dd4e643dde91f55fa90ce7719794434.

| 48-node, 4-step result | candidate | native source |
|---|---:|---:|
| H depletion | 2.89129582265e-6 | 2.89142994914e-6 |
| integrated heat (erg/g) | 1.8264873373e13 | 1.8265720580e13 |
| final density (g/cm3) | 138.55528988 | 138.55784788 |
| final central T (MK) | 15.01714047 | 15.01727124 |
| final radius (cm) | 1.1970031327e10 | 1.1969973253e10 |
| maximum shell first-law relative residual | 4.15e-7 | 4.16e-7 |
| absolute integrated scalar first-law relative residual | 1.85e-11 | 5.40e-11 |
| composition energy derivative (erg/g per X_H) | 2.95666814e15 | 2.95671234e15 |

In both models the composition derivative times actual X_H change
is about -0.0468% of integrated heat; it is not silently dropped or
double-counted. The largest cross-source fine error among heat,
neutrino energy, H depletion and final structural comparison fields
is 4.665e-5 relative. Largest candidate spatial / time changes are
1.431e-6 / 1.064e-6; native 1.082e-6 / 2.128e-6.
Across all recorded states, independent mass-coordinate rate
quadrature disagreement <=2.074e-5, energy quadrature <=3.514e-7,
hydrostatic virial residual <=2.187e-7, independent radius
residual <=2.191e-10. Density stays about 59.7–140.1 g/cm3
and temperature about 8.56–15.02 MK. The narrow calculation deliberately
does not enter the known >200 g/cm3 dense or low-temperature regions.
183 installed-package tests passed locally. These results establish
candidate numerical agreement with the independently executed source
EOS for a manufactured coupled reduced pp-I evolution only; they do
not validate physical weak rates, full network or convection, real
stellar boundary, opacity, observed stars or the frozen 1/3 Msun M3
acceptance tracks.
