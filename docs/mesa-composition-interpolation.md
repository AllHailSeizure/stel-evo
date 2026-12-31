# Locate the numerical composition derivative discrepancy

Follow-up to [the source composition energy experiment](mesa-composition-energy.md).
This is research evidence for #14/#16/#17/#18, not an evolving EOS, a new
physical mixture or a claim of direct native/MESA equivalence. The original
0.1% same-numerical-convention table/direct derivative gate failed. Determine
whether this is the original MESA composition interpolation, sparse local
thermodynamic Q/T interpolation, or some other numerical artifact, without
changing any accept/reject boundary or choosing states by agreement.

## Frozen independent source experiment

Same archived MESA r24.08.1 183 source-admitted radiative core zones, original
FreeEOS2.2.1 author executable, numerical MESA mixture, external 31,800-node
source grid and source hashes. Select precisely the previous common158
largest-step admitted cells (zone-order SHA256
`3bfb978d549dd10e8601a13dd432b010e813ca363998aa346e32f2ea7f0be0bc`).
These are unmodified original profile density and temperature/composition;
no additional source data acquired or extrapolated. Use fixed symmetric
δX=2.5e−5, exact previous source support and held-out state selection.
Native author source archive, exact FreeEOS source files, MESA old/new
interpolation routines and source data pointers authenticated by the same
source verification functions. This is the numerical scaled-solar source
convention, **not** the exact isotope physical neutral energy comparison
from the previous experiment.

Four separate derivative routes on each state:

1. Existing sparse local Q/T spline plus independently implemented original
   X/Z weights and analytic energy derivative (previous experiment).
2. **Direct original native FreeEOS at all required exact source X/Z table
   composition nodes, at the requested actual ρ,T**. No local Q/T interpolation
   whatsoever in this route. Independently apply literal original MESA
   `Get1_eosdt_for_X` equal-spaced interior four-point polynomial, source
   derivatives and `Get1_eosdt_Results` linear Z interpolation. With
   b fractional location between second and third source nodes, weights are
   `−b(b−1)²/2`, `(2−b²(5−3b))/2`, `b(1+b(4−3b))/2`, `b²(b−1)/2`;
   differentiate analytically by X and multiply the interpolated E by dlnE/dX.
   Native node energies enter as ln(E), as in the original result interpolation.
   This is the source-defined numerical composition interpolation of exact
   native state values, **not** a rerun of the full native global MESA table.
3. Native at arbitrary target X and both exact Z bracket values, interpolate
   only lnE in Z; centered X finite differences (no X table interpolation).
4. Native at arbitrary target X and target Z; centered X finite differences
   (no numerical composition grid interpolation).

Denote derivatives D_local, D_poly, D_Zonly, D_native. The additive signed
error decomposition (all terms divided by |D_native|) is
`D_local−D_poly` (local thermodynamic Q/T approximation),
`D_poly−D_Zonly` (original X polynomial), `D_Zonly−D_native` (Z interpolation).
Their sum equals full D_local−D_native. Unchanged 0.1% total gate remains
false if exceeded; localization thresholds independently frozen: local
Q/T derivative parity ≤1e−5, analytic independent polynomial vs centered FD
≤1e−6, exact knot C1 residual ≤1e−12 and one-sided FD ≤1e−5.

Independent fixed knot controls at original zones764,673,582 (inner, middle,
outer), not chosen by source results: X=.5 and .6 and each ±1e−6, X=.7 and
left neighbor=.699999, strict rejection of right neighbor=.700001. All
admitted coordinates use exact original external source support. At interior
knots compare literal left and right source-cell derivatives at identical X
with both native source node windows; compare nearby derivatives and one-sided
FD without clamping any physical X or crossing the original upper X bound.
Predeclared nearby derivative difference gate ≤1e−4. Source polynomial only
allows mathematical endpoint roundoff in fractional cell coordinate.

## Actual result: X interpolation, not the sparse Q/T approximation

2,760 independently executed original native source states, thermodynamic
identity residual ≤4.774e−15. Complete per-zone errors are retained in
reproducible JSON, not just a single worst case. All new localization gates
pass. The original numerical-table vs native target-mixture tolerance remains
**failed**. Across common158 original states, differences divided by direct
native derivative:

| Component | Signed min..max | Maximum magnitude |
| --- | --- | ---: |
| Local Q/T interpolation vs exact-state native polynomial | −4.30034e−8..+9.22939e−9 | 4.301e−8 |
| Original X polynomial | −1.261780e−3..+2.536002e−3 | 2.536002e−3 |
| Z interpolation | −4.20959e−10..+1.68965e−7 | 1.690e−7 |
| Total local vs direct native | −1.261630e−3..+2.536166e−3 | **2.536166e−3** |

The independent exact-state native-node derivative and existing sparse Q/T
analytic derivative agree to ≤4.293e−8 relative to each other; corresponding
energy value agreement ≤2.472e−8. Original polynomial analytic vs centered
FD ≤7.416e−10. Additive discrepancy closure ≤2.169e−19. At actual worst
zone758 the total difference +0.253616556%; original X component +0.253600236%,
Z +0.000016385%, local Q/T −0.0000000646%. Almost the entire discrepancy is
therefore attributable to the **original numerical X interpolation**, not
the independently generated sparse Q/T grid. This is a measured property of
the source-defined approximation against direct target native source, not
proof of an error in the official global MESA data or arbitrary stellar
outputs. Faithfully reproducing that source interpolation is different from
meeting the stated direct native physical derivative tolerance.

Original knot continuity controls: exact interior left/right energy difference
0, derivative ≤2.096e−16 relative; one-sided FD ≤1.132e−7; nearby derivative
variation ≤2.057e−7; local vs native-node slopes near knots ≤4.812e−9. The
three X=.700001 source-bound negatives remain strict rejects. No derivative
discontinuity at the interior tested source knots is supported by this
experiment. The original 0.1% total tolerance was **not** relaxed or replaced
with the new localization parity tolerance.

## Reproduction and interpretation

Run `scripts/verify_mesa_composition_interpolation.py` with the same `--new`,
`--old`, `--profile`, `--driver`, `--grid`, `--author-archive`, `--author` and
`--report` exact external paths as the previous source study. Original source
and physical inputs remain external; no native author files or source data
redistributed. Native identity check and grid freshness controls remain
independent. No change to production code/default or current M3 acceptance.
Reproducing the source interpolation cannot substitute for the truly different
physical isotope composition energy reference, which differs from the
numerical approximation by >1.2% in the previous study. A separate bounded
explicit native EOS research path with exact atom/baryon/neutral gauge and
supported isotope evolution is more useful than claiming the source
interpolation alone settles real stellar physics. No full stellar envelope or
matched MESA tracks established.

Source and independently installed full reports are byte-identical,
SHA256 `5ed52cf3c64bf898bf33913bcb1ba5afae6169b7ef2e1f272f2d6539ced2d3d7`.
Full installed suite **235/235 passed**, including ten new offline literal
coefficient vs independent product-rule checks, arbitrary source-value knot
continuity, error decomposition and upper-bound rejection. Original
scientific 0.1% gate remains false.
