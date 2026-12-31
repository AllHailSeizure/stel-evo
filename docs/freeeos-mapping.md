# Frozen isotope-to-element FreeEOS mapping

This is a strict interoperability diagnostic for the exact externally
executed [FreeEOS 2.2.1 reference](freeeos-reference.md), not an
EOS path in STEL-EVO. The hydrogen network stores baryonic mass
fractions `X_i` and `Y_i=X_i/A_i`. FreeEOS expects a 20-element
molar abundance vector, with each component summed from the corresponding
individual isotope abundances normalized to atomic mass per gram
(the public `free_eos.f` interface). The units are not interchangeable.

For an isotope with AME2020 atomic mass excess MEx in MeV, take the
neutral atomic reference mass in atomic mass units

```
m_i = A_i + MEx_i / (m_u*c^2 in MeV)
C = sum_i Y_i * m_i
rho_atomic = C * rho_baryonic
eps[element] = sum_{i in element} Y_i / C
```

C is the neutral atomic reference mass ratio, not total relativistic
mass-energy density. Electron rest masses and neutral binding convention
are part of the supplied atomic masses; thermal/ionization contributions
to the physical mass-energy are not tracked by this mapping. It is
constant for a **frozen composition only**. FreeEOS and STEL-EVO use
slightly different constants (FreeEOS uses CODATA 2002); the product
of its Avogadro constant and STEL-EVO's atomic mass unit differs
from one by 1.22534e-7, which is not silently corrected.

Pressure in dyn/cm² and temperature are unchanged, and specific
energies, entropy and heat capacities scale to a baryonic reference
gram by C. A density derivative of a specific quantity scales by C²
at fixed composition. Consequently the normalized Maxwell identity is
unchanged: rho_b² * u_b,rho / P = rho_atomic² * u_atomic,rho / P.
Dimensionless derivatives at fixed mixture retain their definition.
No composition-changing energy correction or ground reference alignment
is implemented. In particular do not add a rest-mass-factor change to
nuclear Q energy, which already accounts for reaction mass defects.

## Exact interface limitation

FreeEOS supports H, He, C, N, O, Ne, Na, Mg, Al, Si, P, S, Cl, Ar,
Ca, Ti, Cr, Mn, Fe and Ni. The 16-isotope STEL-EVO graph also
contains **Li7, Be7, B8 and F17**, whose elemental charges are not in
this interface. The mapping rejects *any* positive mass fraction of
these species, even trace fractions. No arbitrary threshold, surrogate
element, dropping or renormalization. Conversely, Ne and additional
metals present in EOS or opacity source mixtures are not represented
in this isotope graph. Exact evolving EOS/opacity mixture matching
is still unresolved.

## Verified controls

Six offline tests cover exact isotope-to-element aggregation, electron
and total particle fractions, fixed-mixture chain rules, invalid states
and rejection of each missing species even at mass fraction 1e-15.

The external diagnostic calls the already authenticated compiled
FreeEOS 2.2.1 binary at 12 supported frozen states: four mixtures
(existing mixed/pp controls, a deuterium/He3/C13-bearing isotope
control and He-rich), each at baryonic density/temperature
(100,15 MK), (1,1 MK), (1e-6,100 kK). All converge. Across the frozen
states, C ranges 1.0006377973–1.0058195312, electron and total
particle-fraction residuals 1.11e-16 and 2.22e-16, and transformed
Maxwell residual max 1.25e-16. Deliberately passing the unconverted
baryonic density changes pressure by 0.06130–0.58474% compared to
the correctly mapped state. This is a numerical convention control,
not validation of the FreeEOS physical model or an evolving star.

The existing hydrogen graph is then actually integrated at fixed
rho_b=100 g/cm³, T=10, 15, 30 MK, duration 1e13 s, screening none,
with both the current mixed network test's initial composition
(p=.70, He4=.28, C12=.003, N14=.001, O16=.016) and pure-pp initial
(p=.70, He4=.30). These are manufactured fixed-condition controls,
not a realistic stellar model, validated weak rates, or a bound on
all possible omitted species.

| Starting mixture | T (MK) | Total omitted baryonic X after burn | Strict mapping |
| --- | ---: | ---: | --- |
| Mixed | 10 | 2.12885e-15 | rejected |
| Mixed | 15 | 8.85844e-12 | rejected |
| Mixed | 30 | 8.56044e-11 | rejected |
| Pure pp | 10 | 2.28090e-15 | rejected |
| Pure pp | 15 | 9.46400e-12 | rejected |
| Pure pp | 30 | 1.60809e-10 | rejected |

All six actual final states contain Li7, Be7 and B8; mixed controls
also contain F17. Be7 dominates the omitted mass in these specific
states. Small traces in these tests are not proof of a generally
valid omission, and no FreeEOS evaluation of the rejected states was
attempted. The atomic reference mass-factor loss multiplied by c²
matches the gross nuclear Q energy of the existing burn result to
maximum 3.50e-8 relative in these six states. This check includes
subtractive cancellation in the mass factors (C near unity); the
network uses the nuclear energy ledger rather than this difference.
Counting the rest-mass loss as an extra thermal energy would duplicate
the already accounted gross Q.

Reproduce with the same external archive and driver as the independent
reference audit:

```bash
python scripts/verify_freeeos_mapping.py /path/to/free_eos-2.2.1.tar.gz \
    /path/to/build/driver > mapping-audit.json
```

Report SHA-256:
`cea9b5ed7630318ba5039230be8970a7c933d62f25a699f24c1e5e029c929c51`.

No upstream binary/data distributed, no new production EOS model,
no arbitrary approximation for the missing elements, no M3 closure.
