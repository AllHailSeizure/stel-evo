# Coupled stellar structure reference model

M2 is a **fixed-composition, prescribed-heating hydrostatic model** at a
specified finite matching radius, not an evolutionary track or a solar fit.
The earlier Lane-Emden module remains independent. All quantities use cgs
(temperature K), Newtonian gravity and spherical symmetry.

## Equations and assumptions

In increasing radius r, with enclosed mass m, total gas pressure P, net
outgoing luminosity L, temperature T, density rho and prescribed deposited
heat per unit mass epsilon,

```text
dm/dr = 4 pi r^2 rho
dP/dr = -G m rho/r^2
dL/dr = 4 pi r^2 rho epsilon
dT/dr = (T/P) dP/dr min(nabla_rad, nabla_ad)
nabla_rad = 3 kappa P L/(16 pi a c G m T^4)
nabla_ad = 2/5
```

The EOS is fully ionized, nonrelativistic, nondegenerate, monatomic ideal gas;
P=rho k_B T/(mu m_u), specific translational energy is 3P/(2 rho),
mu^-1=2X+3Y/4+Z/2 (the metal contribution is an approximation). The
composition is homogeneous and fixed. There is **no** radiation pressure,
partial ionization, Coulomb correction, degeneracy, nuclear network, convective
mixing, neutrino cooling, gravitational energy term, or time evolution.
The only transported energy is prescribed nonnegative local deposition;
it may depend on radius, enclosed mass, density, temperature, pressure and
composition supplied to the callable.

Opacity is externally prescribed, positive and in cm²/g. Constant, fully
ionized Thomson electron scattering (sigma_T (1+X)/(2 m_u)), and a
reference-normalized power law are included. Neither a realistic opacity
table nor validity over arbitrary density/temperature is asserted.
Diffusion assumes the material is optically thick. Convection is the
homogeneous Schwarzschild criterion in the limit of perfect efficiency:
nabla=min(nabla_rad, 0.4), radiative fraction is nabla/nabla_rad for
nabla_rad>0 (1 by convention at zero luminosity); the residual flux is
assigned to convection. This is not mixing-length theory or a simulation
of convection velocities.

See the classical formulation in [On the General Equations of Stellar
Structure (1946)](https://adsabs.harvard.edu/pdf/1946MNRAS.106..228L);
the modern comparison framework is [Paxton et al. (2011), MESA](https://arxiv.org/abs/1009.1622).
Constants are explicitly defined in microphysics.py, with nominal cgs
Boltzmann, atomic mass, G, radiation and Thomson cross section values.

## Boundary, numerical coordinates and limitations

At r=0, m=L=0, and dP/dr=dT/dr=0. The code solves a four-variable
boundary-value problem (SciPy collocation) from a finite cutoff x0=r0/R
to x=1. It enforces the leading regular expansion at x0:
m~4 pi rho_c r³/3, L~epsilon_c m. It separately extrapolates P and T to
the true centre at second order. The regular-centre cutoff is a controlled
source of error independent of the collocation tolerance.

At specified outer radius R, prescribe P and T (a truncated reference
model), or prescribe P and inward Rosseland optical depth tau and match
to the Eddington grey relation

```text
L(R) = 4 pi R^2 sigma T_eff^4
T_match^4 = (3/4) T_eff^4 (tau+2/3).
```

This is the plane-parallel grey boundary convention [documented by MESA](https://docs.mesastar.org/en/stable/atm/t-tau.html).
At tau=10, T_match/T_eff=8^(1/4); equating the two temperatures would
overestimate flux by 8. At tau=2/3 they agree. The pressure is an input,
not a solved atmosphere pressure; the reference area is at the specified
matching radius. The returned matching state distinguishes T_match from
T_eff and contains mass, radius, gravity, pressure, luminosity, composition
and depth. The fixed-temperature boundary does not assert that its
temperature agrees with the emergent effective temperature.

The numerical variables are dimensionless x=r/R, q=m/(M0*x³),
h=L/(L0*x³), P/P0, T/T0, where M0=4 pi rho0 R³, L0=M0 epsilon0,
P0 is the EOS value at rho0,T0. Solving in log q, log(P/P0), log(T/T0)
maintains positive mass, pressure and temperature in the Newton iteration.
h may be signed in intermediate iterates, so a physical result must
have nonnegative luminosity. A successful solution must pass residual
criteria and output-domain checks; failures are explicit StructureError.
There is no clipping of opacity, density or temperatures. The result can
depend on the initial guess if multiple equilibria exist; solution
uniqueness, stability to perturbations and free stellar surface are not
claimed. Scales are normalizations/guesses, not a specified stellar mass
or central state. Users must choose a regime consistent with the EOS,
transport and hydrostatic assumptions. The solver does not enforce an
astrophysical EOS or opacity validity range for arbitrary custom laws.

## Installed package API

```python
import math
from stel_evo.microphysics import (
    Composition, IdealGas, PowerLawOpacity, ConstantHeating, G_CGS, A_RAD_CGS, C_CGS,
)
from stel_evo.structure import Scales, FixedTemperatureBoundary, solve_structure

# Construct a reproducible manufactured case (not a real star).
comp = Composition(0.70, 0.28, 0.02)
rho0, T0, epsilon0 = 1., 1e7, 1e4
P0 = IdealGas(comp).pressure(rho0, T0)
r0 = math.sqrt(6 * P0 / (4 * math.pi * G_CGS * rho0**2))
m0 = 4 * math.pi * rho0 * r0**3
kappa0 = 16 * math.pi * A_RAD_CGS * C_CGS * r0 * T0**4 / (3 * rho0 * m0 * epsilon0)
boundary = FixedTemperatureBoundary(math.sqrt(3)*r0, P0/8, T0/math.sqrt(2))
profile = solve_structure(
    boundary, Scales(rho0, T0, epsilon0), comp,
    PowerLawOpacity(kappa0, rho0, T0, 0., -2.), ConstantHeating(epsilon0),
)
print(profile.matching)
```

For the frozen examples and exact setup, use the installed package (do not
add src/ to PYTHONPATH):

```sh
python -m pip install -e ".[dev]"
python -m pytest
python scripts/verify_structure.py
```

## Frozen exact coupled solution and independent tests

For manufactured verification choose rho0,T0,epsilon0>0, P0 from EOS,
r0²=6 P0/(4 pi G rho0²), M0=4 pi rho0 r0³, L0=epsilon0 M0,
kappa0=16 pi a c r0 T0^4/(3 rho0 L0), and z=r/r0.
With opacity kappa/kappa0=(T/T0)^(-2) and uniform epsilon=epsilon0,
the normalized equations reduce to

```text
m'=z² rho; P'=-6 m rho/z²; L'=z² rho; T'=-kappa rho L/(z² T³)
rho=P/T; theta=(1+z²/3)^(-1/2)
(m,P,L,T)=(z³ theta³/3, theta^6, z³ theta³/3, theta)
```

The analytic profile has no finite zero-pressure surface. At z=sqrt(3)
prescribe the finite pressure and T, giving endpoint
(m,P,L,T)=(sqrt(3/8), 1/8, sqrt(3/8), 1/sqrt(2)); nabla_rad=1/6.
The independent RK4 implementation solves the four dimensionless equations
directly from exact z=.01 and deliberately does not share the production
center cutoff, boundary solver, opacity callable or EOS. A wrong constant
opacity is a negative control, not a change of acceptance threshold.
The numerical criteria in issues #8-12 were frozen before implementation.
An independent n=1.5 Lane-Emden RK4 gives the convective reference with
electron scattering and central radiative gradient 1; the reference
interpolates regular m/z³ to avoid relative interpolation errors at low
radius. A manufactured tau=10 grey boundary is constructed by selecting
epsilon0 for its required luminosity, explicitly not a realistic star.

Measured local Windows installed-package verification:

| Test | Fine measured error | Required |
| --- | ---: | ---: |
| Coupled n=5 P,T,m,L profile (m,L away from center z>=.02) | 1.52e-7 max relative | 1e-4 |
| Independent direct RK4 endpoint (512 steps) | 1.47e-8 max relative | 1e-6 |
| Mass/energy independent quadratures | 1.57e-8 max relative | 1e-4 |
| Hydrostatic/transport finite-difference residual away from center | 9.59e-7 max relative | 1e-3 |
| Efficient convection n=1.5 P,T,m,L | 1.54e-8 max relative | 1e-4 |
| Grey matching temperature/pressure/T_eff | 2.48e-9 max relative | 1e-4 |

The coarse n=5 error was 1.26e-4, finer cutoff at the same tolerance
1.86e-5, tighter tolerance 1.93e-6 and the final joint refinement 1.52e-7.
The independent wrong-opacity endpoint T error was 14.26%. These are
numerical verification results for the stated models, not physical
accuracy of a stellar structure or observational fit. Full JSON can be
regenerated by verify_structure.py; the script fails if a threshold is
not met.

A matched MESA case is not yet established: the public MESA test suite
normally uses realistic EOS/opacity, energy generation and surface
boundary inputs, so these results cannot be compared as if they were the
same model. Separate issue [#18](https://github.com/AllHailSeizure/stel-evo/issues/18)
tracks the required pinned, equivalent cross-code comparison.

