# Explicit local LUNA mixed-source carbon-rate experiment

M3 research progress for #13/#14/#17, after the authenticated original
[LUNA source audit](luna-carbon-rate-reference.md). This is a narrow explicit
local rate source, not a production default, a full revised rate library,
physical weak-rate verification or new stellar evolution/checkpoint mode.
The frozen source graph, reaction stoichiometry/symmetry, AME2020 Q values,
reaction neutrino conventions and weak-rate density/electron powers are
unchanged. All M3 gates stay open.

## Exact caller-owned input and source constraints

Use the primary paper [Skowronski et al. 2023](https://arxiv.org/pdf/2308.16098v1)
PDF SHA256 `3d97c43496cf2ccb5ba9e4e81691b2e1570a91efa5676b8ca1a80df86a38eb26`
and #52's optional canonical export:

```sh
python scripts/verify_luna_carbon_rates.py 2308.16098v1.pdf --output source-report.json --export-table luna-carbon-table.json
```

The resulting caller-owned artifact, **2025 bytes**, SHA256
`f347faf824fa6c35c6433d480d11147b2c052d0f822295360cdb5e754fa0fc86`,
contains exact source numerical subset/metadata/units; never bundled or
fetched automatically. The new local `LunaCarbonRates` loader requires
that exact artifact length/hash, schema, source URL/PDF hash, temperature
unit K, rate unit cm³ s⁻¹ mol⁻¹, explicit ordered low/median/high columns,
exact 15 temperature nodes, positivity/monotonicity and ordered source
bands. No guessed data. Immutable tuple rate arrays and explicit band
selection per reaction. There is no default LUNA band and no inferred
cross-reaction covariance; opposite bands can be tested independently.
Interpolation from authenticated source exactly reproduces nodes and uses
validated Gamow-coordinate shape-preserving interpolation between them;
**7–40 MK only**, no extrapolation or fallback to REACLIB below 7 MK once
this source is selected. Other frozen rates remain available at their
existing unchanged domain when this source is not selected.

Example local usage:

```python
from stel_evo.hydrogen import Abundances, evaluate, burn
from stel_evo.luna_carbon_rates import LunaCarbonRates
source = LunaCarbonRates.from_file('luna-carbon-table.json', c12_band='median', c13_band='median')
composition = Abundances.from_mass_fractions({'p':.7,'he4':.28,'c12':.003,
                                             'c13':.002,'n14':.001,'o16':.014})
local = evaluate(100,15e6,composition,screening='none',luna_carbon=source)
step = burn(100,15e6,composition,1e11,screening='none',luna_carbon=source)
```

Only the two **bare** rates C12p and C13p are substituted; other 18 frozen
coefficients verified bit-for-bit unchanged at tested temperatures. All
reaction Q/neutrino/stoichiometric ledgers and density/identical-particle
powers retained; existing bare weak rate is not claimed physically improved.
To isolate the evaluated source comparison, explicitly require
`screening='none'` and no alternate Be7 capture table, rejecting any such
combination. This is deliberately not a production screening policy;
`weak_debye` and its strict exponent cap remain unchanged for the default
source. Both `ReactionState` and `BurnStep` include exact artifact hash and
chosen bands; local burn restart must explicitly supply same source object.
No new selection in `evolution.initialize` or checkpoint schema. No silent
change to the original default API call path or data.

## Actual independent mixed-source local integration

Reproduce independently from authenticated caller artifact:

```sh
python scripts/verify_luna_local_burn.py luna-carbon-table.json --output local-burn-report.json
```

Independent oracle expands frozen REACLIB terms in 50-digit Decimal,
computes source rate interpolation using explicit monotone cubic Hermite
slopes/basis (not scipy PCHIP object), applies each reaction's density,
weak-electron abundance, multiplicity and stoichiometry in explicit loops,
and derives reaction Q from AME2020 neutral atomic mass excess. Integrate
isotopes and gross/reaction-neutrino/PP/CNO energy directly in independent
Radau equations; candidate uses BDF and integrated reaction extents. Seven
actual constant-state synthetic mixture controls above: rho100 g/cm³,
T7/10.5/15/25/40 MK median/median; plus low/high and high/low at 15 MK;
duration 1e11 seconds (~3170 years), each with exact subsequent two half
step continuation. No source-dependent luminosity or stellar structure.
Maximum actual independent errors:

| check | max error |
|---|---:|
| all coefficients relative | 1.488e-14 |
| local reaction flux relative / RHS scaled | 1.459e-14 / 1.459e-14 |
| final abundance scaled | 2.343e-7 |
| integrated gross/nu/PP/CNO energy relative | 1.175e-9 |
| two half-step continuation final abundance scaled | 5.100e-8 |
| maximum baryon drift | 1.554e-15 |
| atomic mass-energy vs integrated Q ledger relative | 3.110e-8 |

Abundance scaling uses max(|oracle Y|,1e−16), local RHS scaling max(|rhs|,1e−25).
Controls compare source rate/flux/RHS at 1e−5, independent integration/energy/
continuation at 1e−4, existing baryon and mass-energy residual 1e−10/1e−5.
These are numerical local verification, not revised physical scientific
M3 gates. Actual 40MK, 1e13s long single local trial rejected by the original
and alternate branches under the unchanged stiff acceptance/retry rules;
not reported as a completed trajectory or silently relaxed.

Actual total and CNO heat differences against the frozen original network
for these same local initial states/time/conditions:

| T MK | source choices C12/C13 | total heat difference | CNO heat difference |
|---:|---|---:|---:|
| 7 | median/median | −.0007254% | −14.3817% |
| 10.5 | median/median | −.5872% | −13.4874% |
| 15 | median/median | −11.8792% | −13.2254% |
| 25 | median/median | −.45078% | −.45311% |
| 40 | median/median | −.25528% | −.25530% |
| 15 | low/high | −8.6828% | −9.6667% |
| 15 | high/low | −15.0777% | −16.7863% |

At 15MK median total integrated heat1.11178743586545e13 erg/g, at 40MK
1.56710876352691e18 erg/g; at hotter states the initial fast captures can
approach local CNO equilibrium, so a change in capture rates does not simply
multiply total CNO throughput by their instantaneous ratio. These are actual
constant-state transient differences, not measured stellar luminosity,
real evolutionary time, a guarantee of CNO equilibrium, T-dependent
uncertainty propagation, or physical weak/capture validation.

Actual local source report SHA256
`e92f0d938e1cb3040893f25037f1d3e1569783febf09d18194eeb92da2af453d`.
No generated source data committed. Further integrated evolution would need
explicit source selection in full configuration/checkpoint, complete rate
physics, weak rates/screening and energy conventions, realistic envelope
EOS/opacity and matched independent full-star MESA 1M and held-out3M.
This mixed-source local mode is not a substitute for those gates.
