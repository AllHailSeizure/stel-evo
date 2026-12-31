# Independently solved frozen hydrostatic heating nonlinear control

This is an independent numerical algorithm experiment following the failed
HYBR 16-step heating controls. Exact prior instrumented negative SHA256
`a549a031950ad401ea90b9a27a2318eb257454cf3c87c6df7a327e37de627d63`.
BE3×16 attempt8 HYBR status5 and EM3×16 attempt3 status5 had returned
scaled residuals 7.819e-11/9.789e-11, source-valid already cached states and
moderate approximate Jacobian conditions12.59/27.68. They remain rejected.
No recovery from these states or conditional fallback. All original criteria
preserved and results separately reported; numerical route selection explicit.

Freeze original seven cases, new independent `least_squares` trust-region
reflective (linear loss, unit x scaling). Same exact physical unknowns,
residual equations, independent starting guess, nonlinear target `xtol`
2e-9 and additional `ftol=gtol=2e-9`, formal success required. Numerical
central derivative uses fixed absolute 1e-5 displacement in scaled unknown
coordinates, the original HYBR nominal sqrt(eps) scale but independently
applied. Cap 1000 residual calls per nonlinear solve including all central
Jacobian evaluations; original hard 5000 native evaluations per trajectory
including static seed, diagnostics and endpoints. All original physical
source/domain and accepted-state pressure/energy/virial/rest/charge/species/
work checks, original time and spatial gates/denominators and all independent
quadratures unchanged. No acceptance based on residual alone. Original
HYBR default extracted into identical callable and byte-for-byte original
negative report reproduction required before any native trust comparison.

Additional method parity gate across exactly five originally individually
qualified trajectories: same-discretization endpoint comparisons ≤1e-7 on
all original change-specific and species/extent denominators. Always report
individual qualification, common completed parity, and separately actual
fine time and spatial gates. Even seven qualified individual cases cannot
claim full qualification if the time or space gate fails. In particular
original coarse BE/EM had concerning temporal derivative of heat/species;
no adjusting target or step count in response to actual outputs.

Offline checks: analytic nonlinear root matches independent HYBR within
1e-8, count all derivative evaluations and explicit budget rejection; full
synthetic ideal-gas hydrostatic coupled step BE and EM with unchanged energy,
pressure-work and exact gravity ledgers. Original tests plus new 13 pass.
Native execution after reviewed negative PR only.

## Actual independent result: overall FAIL; nonlinear localization resolved

Pre-native TRF script SHA256
`34e7b712c50dc7e8455988a670dc386755a3144f1ff1b082268488339fe7b464`;
protocol pre-result SHA256
`037582cf6f062078452aaeb4fc22fe4ea917740f25e826788a0357ad83db6fa4`.
The extracted HYBR default reproduced the prior negative byte-for-byte
`a549a031950ad401ea90b9a27a2318eb257454cf3c87c6df7a327e37de627d63`.
Original TRF source result SHA256
`a046eb33cc597d08937670d2f7dda3e92819b5af7988c346b8ca45e6fdfae283`.

| method | shells×steps | result | native calls | max nonlinear residual calls |
|---|---|---|---:|---:|
| BE |3×4|qualified individual|757|155|
| BE |3×8|qualified individual|1417|155|
| BE |3×16|qualified individual|2737|155|
| BE |6×8|qualified individual|2832|305|
| BE |12×8|rejected native cap after 7/8|5000|—|
| EM |3×8|qualified individual|1417|155|
| EM |3×16|qualified individual|2737|155|

Both previous status5 failures now independently complete with formal
optimizer success and all physical/ledger controls. BE3×16 mean warming
4114.80284 K, heat2.28876355e42 erg, global final first law3.925e-12;
EM3×16 4114.08441 K, heat2.28836364e42 erg, final first law3.419e-12.
Across completed cases max accepted per-cell energy1.182e-10, pressure
8.029e-15, virial3.792e-13, independent gravity work1.250e-12.
Four common qualified trajectories agree at same-discretization max1.328e-11,
but required five cannot pass because 12×8 reaches native budget during
step8. Its seven previously accepted steps independently validate, but no
final endpoint, no fallback, no extra native calls. Original HYBR 12×8
completed inside its cap; the new method's cost is a real limitation.

The actual three-shell time comparisons can now be made without a full
spatial pass. The strict 1e-4 target is not met:

| comparison | heat relative | largest species-change relative | largest extent relative |
|---|---:|---:|---:|
| BE 4→8 |3.480e-4|2.178e-3|7.504e-4|
| BE 8→16 |1.744e-4|1.091e-3|3.763e-4|
| EM 8→16 |1.287e-7|2.041e-3|3.097e-7|
| BE/EM 16 |1.747e-4|2.049e-3|3.772e-4|

BE fine species error is He3; EM fine species error is tiny *change* in
D (−3.780684679631618e-21 vs −3.788418342543436e-21 mol/g), with frozen
1e-30 denominator floor. Cross-method D change also fails. It is not
legitimate to discard these changes or report only total heat. BE time
trend improves, but numerical time accuracy remains unqualified.

To make the actual available comparisons explicit despite 12×8 failure,
a reporting-only helper appends `available_comparisons`,
`time_criteria_evaluated=true`, `space_criteria_evaluated=false` to the
authenticated source report, retaining every original field/gate/result.
No source native query or numerical method change in this observation.
Observed source SHA256
`6e1ac30ce716b15bb8fbcd9651cea97b4a617c25858b8adf6efc833002c46440`.
Subsequent installed run performs all seven actual controls with this
observation attached. Overall qualification false; do not keep refining
this manufactured sphere indefinitely or claim actual stellar accuracy.
