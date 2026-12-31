# Primordial static structure: independent native EOS control

Research-only, fixed baryonic composition X=0.725, Y=0.275, Z=0.
This is neither a matched solar model nor stellar evolution. It does not
activate a production EOS, change any milestone acceptance threshold, or
advance M4.

## Failed fixed-mass experiment

The first experiment fixed a 4500 K finite pressure surface, and used
an actual FreeEOS isentrope as a numerical seed. At a surface density of
1e-7 g/cm3 this produced M=3.6686141209e33 g, R=9.5951727e10 cm and
required inappropriate high prescribed convective heating near the cool
boundary; one Newton trial crossed the actual OPAL/Ferguson domain.
Before any independent EOS comparison the boundary density was lowered
to 8e-8 g/cm3 to provide real table-domain margin. The resulting
seed M=3.874556521912064e33 g, Pb=23720.694582993085 dyn/cm2,
Tb=4500 K and prescribed epsilon=1 erg/(g s) were frozen. The
preflight source interpolation grid had 1378 accepted FreeEOS nodes
with 303 density-cap exclusions, spanning actual logR=-8..1; no
opacity extrapolation. Higher-heating continuation supplied warm
states down to epsilon=175 (log boundary residuals -1.31e-7 and
-9.38e-7), but epsilon=150 stalled at 0.0162443, 0.03620146.
These are not accepted solutions; the final shooting gate remains
2e-7. Direct epsilon=1 central-temperature/density trials admitted
one of eighteen trajectories at fixed Pb; the sole admissible trial
had log M/Mtarget=-0.53471 and log T/Tb=0.93221. Twenty-two
damped Newton iterations still had max residual 0.84116. This is a
negative result, not proof that an equilibrium cannot exist.

## Separate manufactured centre-to-finite-pressure IVP

Before making any cross-source comparison, freeze the one admitted
central state from that domain-only scan:

- Pc=3.5565361686099453e9 dyn/cm2, Tc=200000 K;
- Pb=23720.694582993085 dyn/cm2, uniform epsilon=1 erg/(g s);
- fixed primordial elemental counts, no changes in composition.

The total mass, radius, luminosity and outer temperature now follow
from the solution, rather than being fitted targets. Uniform
prescribed heating gives L=epsilon*m. The temperature gradient is
min(nabla_rad,nabla_ad), with
nabla_rad=3*kappa*P*epsilon/(16*pi*a*c*G*T^4). No photospheric
matching or thermal evolution is inferred. The independent FreeEOS
and NATA paths solve different coordinates (regularized sqrt log
pressure DOP853 and radius event Radau); native EOS state samples
are independently evaluated, and opacity uses two independent
parsers of the same actual Z=0 tables (this particular IVP remains above the
Ferguson/OPAL transition, so the OPAL table is active throughout). The two EOS are different
physical implementations, not expected to coincide exactly.

The candidate and reference central *pressure* and temperature are
matched, not their central densities. Source densities are explicitly
mapped from baryonic to upstream atomic masses and the source
specific energies are offset to the isolated neutral atomic zero
(FreeEOS dissociation wavenumber 36118.3 cm^-1 and NATA D0 4.478073
eV). See the existing FreeEOS and NATA source documentation.
Each source grid uses logT=4..5.4 and logR=-2.15..-0.45 from the
candidate-only domain preflight, and uses bilinear logP inversion
with no extrapolation or missing cells. Other thermodynamic quantities
are interpolated source outputs, not a free-energy reconstruction.

Compute mass, hydrostatic and finite-pressure scalar virial integral
checks; internal and gravitational energies, source interpolation
and integration refinements; direct withheld source states, same
fractional-mass profiles and convective flux/(rho*cs^3). Surface
flux relative to sigma*Tb^4 is a diagnostic, not a fitted atmosphere.
The script’s numerical cross-source and refinement tolerances are
research guards selected after the preflight, not frozen M3 acceptance
criteria; the IVP central and boundary data were frozen before any
independent native-source comparison.

## Reproduction

The original upstream FreeEOS 2.2.1 archive must match SHA256
a0c323a8a735c899db5e71f0286ce82ba262cc56382f5eb0dbe8432dc5b041e9.
Build the original FreeEOS reference driver independently as described
in [freeeos-reference.md](freeeos-reference.md) and use the caller-owned
NATA source checkout referenced by [dilute-molecular-reference.md](dilute-molecular-reference.md).
The script verifies the NATA original source hashes before rebuilding
the native probe. The actual Z=0 Ferguson/OPAL source files and
hashes are described by [primordial-multilayer-bridge.md](primordial-multilayer-bridge.md).
No external source arrays or executable are redistributed.

```sh
python scripts/verify_primordial_ivp.py FREEEOS_ARCHIVE FREEEOS_DRIVER \
    FERGUSON_ARCHIVE GN93hz NATA_SOURCE_DIR --output report.json
```

Use the same installed package on both source and standalone wheel
runs. Compiler path/flags may be passed using --compiler,
--compiler-arg and --cc. For research only: no MESA execution,
nonzero-metal mixtures, atmosphere solution, actual solar evolution,
or frozen M3 benchmark acceptance is claimed.

## Measured native-source result

Both independent scripts reached the same predeclared finite pressure.
The fine source grids are 61x61 FreeEOS (3,721 accepted nodes) and
81x81 native NATA (6,561 accepted nodes). With the independent final
integration tolerance 2e-9 and 4097 integral samples:

| Output | FreeEOS pressure-coordinate | Native NATA radius-coordinate |
| --- | ---: | ---: |
| Mass (g) | 2.269664103066295e33 | 2.2624871476919213e33 |
| Radius (cm) | 3.395446471602855e12 | 3.389598159827552e12 |
| Outer temperature (K) | 11542.28134 | 11547.70825 |
| Prescribed integrated L (erg/s) | 2.269664103066295e33 | 2.2624871476919213e33 |
| U (erg) | 8.001376937276976e46 | 7.957351460780678e46 |
| W (erg) | -9.924409985185812e46 | -9.877805702714217e46 |
| Max convective F/(rho cs^3) | 4.41265e-4 | 4.41532e-4 |

Cross-source relative differences: mass 0.31722%, radius 0.17254%,
boundary temperature 0.04700%, integrated internal energy 0.55327%,
and gravitational potential energy 0.47181%. At 101 fixed normalized
mass locations 0.001..0.999 maximum differences in radius, pressure
and temperature are 0.18759%, 0.11943%, 0.16904%. Worst source-grid
refinement over scalar outputs is 0.20726% (FreeEOS) and 0.11073%
(NATA). Tightening integration and quadrature gives maxima 1.144e-6
and 6.312e-7 respectively. Maximum fine mass/hydrostatic/virial
integral residual 1.219e-7 and boundary pressure residual 2.22e-16.
The 26 withheld direct-source comparisons have maximum pressure
error 9.522e-4/5.293e-4, energy 1.393e-3/7.928e-4, Gamma1
7.974e-4/4.134e-4 and adiabatic gradient 3.162e-3/1.656e-3
(FreeEOS/NATA). The all-convective classification is output of the
transport criterion, not forced by the evaluator; no radiative samples.
Surface flux is only 1.557e-5/1.554e-5 of sigma Tb^4, making the
finite boundary an explicitly pressure-confined research condition,
not an atmosphere or realistic star. Only the same numerical central
and outer pressure conditions are matched: there is no MESA track
comparison or evolutionary conclusion.

The independent FreeEOS archive was built with GNU Fortran 14.2.0;
the upstream standard test reported P/U/S/Gamma relative residuals
7.44e-15/4.29e-14/9.44e-15/2.55e-15; this build's driver SHA256
c4ab5fcb521a8806fa2bb3aeb12e4d1742de4da2c61e1883b25967038e1651b6.
Source invocation report SHA256
45cbae80c1ec3d8963e4863abb951fdeb97ead74cd425350ca3dcf2bbb8e1845.
