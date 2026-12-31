# Independently executed FreeEOS reference for M3

The local and shared-anchor OPAL studies are interpolation diagnostics,
not independent equations of state. This reference runs the original
[FreeEOS](https://freeeos.sourceforge.net/) Fortran library separately
from STEL-EVO. MESA 26.4.1 uses tables derived from FreeEOS 2.2.1
with the EOS1 option suite as one component of a larger EOS blend
([MESA EOS overview](https://docs.mesastar.org/en/26.4.1/eos/overview.html)).
FreeEOS 2.2.1 is independently executed here, **not** the actual MESA
blend, MESA table interpolation, or a matched stellar-evolution track.

## Source and build

[Official FreeEOS 2.2.1 archive](https://downloads.sourceforge.net/project/freeeos/freeeos/2.2.1%20Source/free_eos-2.2.1.tar.gz)
SHA-256 `a0c323a8a735c899db5e71f0286ce82ba262cc56382f5eb0dbe8432dc5b041e9`.
The author-published MD5 (`fb4dadc17c7ed04249bd1eca025af99b`) was also checked.
This is GPL software; no upstream code or linked binary is shipped,
and STEL-EVO has no runtime dependency on it. The small probe program
provides a separately executed command-line reference.

The unmodified archive was compiled locally using GNU Fortran 14.2.0
(Debian 14.2.0-19), `-O2 -std=legacy -fallow-argument-mismatch`
and system BLAS/LAPACK. The legacy flag allows compiler diagnostics
about the older upstream argument conventions; no algorithm fixes or
source edits were made. Compiler package SHA-256:
`520b3283edc193b75644d655654834662f56f9006a78751d91feb882b74ca684`.
Build and run the upstream standard test before executing the probe,
for example from an isolated directory on a Linux system with gfortran
and development BLAS/LAPACK libraries available:

```bash
tar -xzf free_eos-2.2.1.tar.gz
mkdir build
cd build
F="-O2 -std=legacy -fallow-argument-mismatch -I../free_eos-2.2.1/include"
gfortran $F -c ../free_eos-2.2.1/src/*.f
ar rcs libfree_eos.a *.o
gfortran $F ../free_eos-2.2.1/utils/free_eos_test_main.f \
    ../free_eos-2.2.1/utils/abund_process.f \
    ../free_eos-2.2.1/utils/abund_read.f libfree_eos.a -llapack -lblas -o free_eos_test
cp ../free_eos-2.2.1/utils/abund.dat .
./free_eos_test < ../free_eos-2.2.1/utils/free_eos_test.in > test.out
gfortran $F /path/to/stel-evo/scripts/freeeos_reference_probe.f90 \
    libfree_eos.a -llapack -lblas -o driver
```

The upstream test's reported three-component pressure, energy, entropy
and gamma groups agreed with the distributed standard output to
maximum relative 7.40e-15, 4.30e-14, 9.42e-15 and 2.60e-15 respectively.
Driver binary SHA-256 for this build:
`847f6a8d0f2247f10d3b21b8740380846dca4e6e145b44450331c25eff78eed3`.

## Explicit reference protocol

The driver invokes the public `free_eos` subroutine with
ifoption=3, ifion=-2 (all ionization stages), kif_in=2 (ln density and
ln temperature), and ifmodified=11 (EOS1 special gas-only option).
The standard ifmodified=1 includes radiation. The fixed X,Z composition
is the **same elemental mix** as the OPAL source: mass fractions X,
0.98−X, and .02 times the C,N,O,Ne metal shares, with the source OPAL
gmass atomic weights (H=1.0079, He=4.0026, etc.). It is not the default
FreeEOS solar mixture, the GS98 opacity mixture, or the evolving isotope
network. Zero other elemental abundances. Energy and entropy are per
mass, pressure and density results are natural logarithms, and energy
and entropy derivative columns are derivatives with respect to
ln density and ln T; hence Cv=energy(3)/T.

Fresh subprocess per reference state avoids warm-start coupling across
states. For each of the five X values, choose the closest actual source
density to each of seven frozen target densities 1e-8 through 100 g/cm³,
and nearest source temperature to ten target temperatures 5,000 K
through 40 MK (skip if farther than 0.05 dex or outside upper bound).
This yields 275 unique exact OPAL coordinate probes; it is a sparse
source comparison, not continuous-domain certification. Run gas-only
and gas+radiation independently at all states, compare analytic
thermodynamic identities, and evaluate gas-only central finite
differences at every fifth state in each slice (55 states × two step
sizes). Three further controls are the problematic states from the
shared-anchor spline study, not part of the source aggregate.

The software uses the FreeEOS input composition explicitly; its absolute
energy zero includes a hydrogen shift from monatomic to molecular ground
state (see `src/free_eos_detailed.f`). Alignment to nuclear Q-based
changing-isotope/gravitational energy bookkeeping is *not* established.
The radiation constant for the independent subtraction/addition control
uses FreeEOS's documented CODATA 2002 constants, not the STEL-EVO
modern constant, to verify internal conventions. Scale differences by
the total physical state to avoid tiny photon-term cancellation.

## Results

All 275 gas-only, all 275 radiation, all 110 finite-difference and
three separately selected controls plus molecular-switch refinement returned positive, finite stable
states; no reported convergence failures in this grid.

| Source comparison | All 275 p95 / max | Hot ≥2.5 MK (140) p95 / max | Cool <100 kK (80) p95 / max |
| --- | ---: | ---: | ---: |
| Pressure relative | .02177 / .2292 | .008847 / .02865 | .01954 / .03775 |
| Cv relative | .02833 / .1256 | .01781 / .06466 | .03525 / .1068 |
| Gamma1 absolute | .02031 / .2791 | .002341 / .01696 | .03255 / .05099 |
| adiabatic gradient absolute | .004996 / .02449 | .002711 / .006177 | .005967 / .02357 |

The analytic Maxwell identity residual is ≤7.55e-15, recomposed Gamma1
identity ≤1.77e-14, and entropy/Cv identity ≤1.15e-14. These are analytic
consistency checks, not independent derivatives. Relative density error
from the requested value is ≤2.05e-14.

Independent difference controls, scaled by total state, show maximum
pressure 6.20e-15, internal energy 4.57e-15, entropy 1.26e-15 and Cv
1.03e-7 discrepancy between EOS1 gas/radiation modes after adding the
analytic photon terms.

Finite differences remain a separate numerical check. At h=1e-4,
maximum Maxwell residual 4.11e-9, Cv relative 1.04e-4, entropy relative
8.47e-5; at h=1e-5, corresponding maxima 5.28e-10, 1.04e-3, 8.46e-4.
The poorer worst temperature derivatives at smaller h are concentrated at
X=.8, rho=.0099999998, T=1 MK. Upstream `free_eos.f` explicitly turns off
molecular hydrogen and molecular ions at ln(T)≥ln(1e6). A dedicated
refinement across this switch has central relative Cv discrepancies
1.06e-5, 1.0406e-4, .0010402, .010401, .10401, 1.04011 for h=1e-3
through 1e-8. Same-side first differences converge instead: using exact sampled physical-temperature intervals,
at h=1e-6 lower/upper errors are -1.99e-9/+3.30e-9 (roundoff
limits further refinement). A small jump is the likely
cause: the energy jump estimated by removing the local linear term
is approximately 4.55e6 erg/g (about 1.98e-8 of the local energy),
and pressure jump approximately 1.58e4 dyn/cm² (about 1.1e-8
of local pressure). The source switch is not an implementation error
in STEL-EVO, but would require handling before a continuously
differentiable evolving EOS can use the external reference. Do not
tune away this control.

The three formerly problematic cool-spline states all converge in the
direct solver. At X=0, rho=1.778279e-7, T=32,500 K, raw OPAL Cv
8.87715e7 vs directly evaluated FreeEOS 8.84275e7
(relative .3875% difference); the local shared-anchor candidate had
only 1.34255e6. The other two controls at 13,000 K differ by 4.311%
and 2.451%, respectively. Conversely, FreeEOS is not uniformly equal
to OPAL: largest sampled P difference 22.92% at X=.2,rho=1,T=100,000 K;
largest Cv difference 12.56% at X=0,rho=10,T=1 MK;
largest Gamma1 absolute difference .2791 at X=.8,rho=1,T=100,000 K.
These are physical model disagreements and/or numerical effects to
investigate; no fit or post-hoc tolerance changes were performed.

Reproduce with authenticated raw OPAL member, FreeEOS archive, and
separately compiled driver:

```bash
python scripts/verify_freeeos_reference.py /path/to/EOS5_data_02z \
    /path/to/free_eos-2.2.1.tar.gz /path/to/build/driver > freeeos-reference.json
```

Report SHA-256 for the run described here:
`f1dc828f4bb65b51f04b30c02064e196505fa7859ab24bcc9c2b254345247e9c`.
The raw OPAL member is the authenticated MESA 26.4.1 source
`3e4611f1482d97745ca19616c2be96bc940ab84e873fbb8eb96973e4e21c3eac`.

No production EOS route, composition-changing energy convention,
matched opacity, absolute real-star claim or M3 closure. M4 remains gated.
