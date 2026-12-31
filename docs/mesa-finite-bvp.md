# Finite-volume core BVP: independent seed and archived-init sensitivity

Research-only follow-up to [the outward IVP negative](mesa-finite-core-negative.md),
not an evolved stellar track, complete EOS, or matched MESA executable run.
The independently archived r24.08.1 profile is the same exact frozen original
source and 183 radiative zones 582–764, with all source pins, numerical
composition, heat definition, EOS radiation convention and strict opacity
support unchanged. In particular neither local source interpolation nor this
BVP establishes the required r26.4.1 1M and held-out 3M evolutionary tracks.

## Different, explicit boundary problem

The outward initial-value problem failed because pressure/temperature errors
amplified strongly. The new, distinct fixed finite-volume boundary problem
supplies archived inner face radius 7.948641895041583e8 cm and luminosity
3.887297414233001e30 erg/s, and outer cell midpoint pressure
6.91389447449230e14 dyn/cm² and temperature 3.910986070805866e6 K. Inner face
mass is .0001251900020594578 M☉; outer midpoint mass .8976262496719599 M☉.
All 183 original shell masses, composition and heating are explicit inputs.
Original interior P,T,ρ,r,L,κ are not objective targets. Boundary P/T and
derived boundary density and opacity are excluded from independent interior
comparison. Original heat is prescribed, not calculated by a reaction network;
actual archived luminosity is only a comparison, not an optimization target.

The staggered discretization mirrors the verified old profile placement:

- r_face³ = r_inner³ + 3 dm_cell/(4πρ_cell) and
  r_mid³ = (r_face³ + r_inner³)/2; L_face = L_inner + ε_cell dm_cell.
- Between consecutive cell centers, evaluate hydrostatic pressure secant
  ΔP = −G m_face Δm/(4π r_face⁴), and ΔT/T_weighted =
  ∇rad ΔP_expected/P_weighted, where ∇rad =
  3 κ_weighted L_face P_weighted/(16π a c G m_face T_weighted⁴).
  Use original neighboring shell mass weights, with the outer shell mass
  weighting the inner cell; reject nonpositive or convective gradients.
- Evaluate EOS and opacity on every cell; pressure includes radiation. The
  source numerical table-builder mixture and conditional GS98 opacity/
  conductivity are still only a bounded approximation, not the true isotope
  mixture, complete stellar envelope, or confirmed original MESA inlist.
- Unknown logρ/logT are transformed to a bounded fraction within the intersection
  of original logρ, logQ and opacity logR intervals. The existing logT6.5..7.3,
  logρ−.25..2.3, logQ−1.25..−.18 and logR−2..−1.1 support is unchanged.
  A strict inward 1e−8 numerical margin prevents roundoff at support bounds;
  no extrapolation, missing-node fallback, state clipping or adjustment of
  physical boundary conditions is admitted.

Two mathematically equivalent boundary formulations are examined: include
log outer P/T residuals in the physical least-squares objective, then eliminate
those two unknowns/equations by exactly fixing the supplied outer temperature
and independently pressure-inverting the local source for outer density.
This eliminates boundary trading against interior residuals; it changes no
physical target or source. Both use normalized local hydrostatic and radiative
physical equations only, a fixed max40 evaluations, diff_step1e−5 and xtol/ftol/
gtol1e−9. A qualified solution requires solver success, max residual ≤1e−7,
source margin >1e−7, both outer relative residuals ≤1e−7 and separate public
source/face physics audit (public EOS, opacity, mass and heat parity ≤1e−8); a successful numerical termination alone is not
qualification.

## Frozen seeds and refinement protocol

First use independent n=3 hydrostatic polytrope, solve_bvp tolerance1e−5,
max1500 nodes, endpoint inner radius and outer pressure, K from source outer
ρ and fixed 8× outer density starting guess. Infer seed temperature through
ideal fully ionized μ for prescribed numerical composition. No archived
interior state enters this seed. A second, explicitly separate numerical
sensitivity initializes from the archived interior ρ,T. This is an
archive-informed initialization and cannot count as independent generation
of stellar structure, even if its converged discrete equations qualify.
No fit of unknown data or selection by archived agreement.

Tripled mass mesh: copy each parent composition and heat to equal mass thirds,
retain original middle center; truncate the final original cell after its
second third, keeping the same outer midpoint as the exact boundary. Retain
183 original midpoint and 182 complete original outer-face coordinates.
Only a qualified coarse solution supplies the fine seed by logρ/logT
interpolation, never the original archive interior. Use exact eliminated
outer boundary and the same convergence gates, not a tuned mesh or relaxed
source support. Results compare common original coordinates, not shifted
centers or unequal faces. This one mesh comparison cannot certify continuum
or stellar convergence.

## Reproduce

Run `scripts/verify_mesa_finite_bvp.py` using the already pinned external
sources and exact grid of [the prior IVP verifier](mesa-finite-core-negative.md).
Arguments are `--new`, `--old`, `--profile`, `--driver`, `--opal-driver`,
`--raw`, `--grid`, `--report`. The script independently authenticates both
source version trees, original profile and source data; independently checks
per-qualified-cell public EOS and opposite-axis opacity parity, local ratios,
outer boundary, shell mass and integrated prescribed heat. It emits a JSON
report for both boundary formulations, both initialization histories, and
fine mesh. Source data and compiled upstream wrappers remain external;
none are redistributed or coupled into production defaults.

## Actual results (exact frozen source)

The independent n=3 hydrostatic seed itself converged (363 nodes, max
collocation residual 9.946e−6), but both full radiative BVP attempts from that
seed failed the predeclared evaluation cap. The soft formulation could trade
boundary error against interior residuals; its outer P/T relative errors were
−10.3145%/+4.2380%. Exact elimination fixes those errors without making the
independent initialization converge. The two archived initialization controls
qualify, agreeing with each other in the physical solution; their distinction
from an independently initialized solution is essential.

| Frozen solve | Evaluations | Maximum residual | RMS | Qualified |
| --- | ---: | ---: | ---: | --- |
| Soft outer, independent n=3 | 40 | 1.08861e−1 | 7.14937e−3 | no |
| Exact outer, independent n=3 | 40 | 3.02288e−2 | 1.16874e−2 | no |
| Soft outer, archive numerical initialization | 11 | 3.78035e−10 | 4.24611e−11 | yes |
| Exact outer, archive numerical initialization | 11 | 9.56905e−12 | 1.33864e−12 | yes |
| Exact outer, 548 cells, interpolated qualified coarse seed | 11 | 1.11290e−9 | 1.18968e−10 | yes |

Independent source and physics audit (exact outer qualified solutions):

| Maximum relative discrepancy | Coarse | Triple mesh |
| --- | ---: | ---: |
| Public source EOS P | 3.553e−14 | 3.553e−14 |
| Public source EOS ∇ad | 8.792e−13 | 1.023e−12 |
| Independent opacity axis interpolation | 2.554e−15 | 3.331e−15 |
| Hydrostatic face ratio | 1.105e−11 | 1.107e−9 |
| Radiative temperature ratio | 5.032e−12 | 1.027e−9 |
| Shell mass | 3.487e−14 | 1.806e−13 |
| Cumulative prescribed heat | 1.222e−15 | 1.777e−15 |
| Outer source pressure | 1.410e−14 | 1.410e−14 |
| Outer temperature | 4.441e−16 | 4.441e−16 |

Minimum `∇ad−∇rad` is .046978 (coarse), .046475 (fine), strictly positive.
Fine actual logρ .12324..2.06844, logT6.59229..7.16724,
logR−1.65362..−1.35245 all remain strictly inside the original support.
Fresh original native source-grid evaluations agree up to 1.982e−16 scaled.

Compare only non-boundary quantities at original coordinates (maximum
relative difference, percentages):

| Field | Coarse vs archive | Fine vs archive | Fine vs coarse |
| --- | ---: | ---: | ---: |
| ρ | 0.44776 | 0.70666 | 0.26383 |
| T | 0.13770 | 0.23918 | 0.10296 |
| P | 0.58816 | 0.95030 | 0.36872 |
| κ | 0.13042 | 0.18137 | 0.09337 |
| Midpoint r | 0.14961 | 0.20570 | 0.05972 |
| Common outer face r | 0.14961 | 0.21428 | 0.07211 |
| Midpoint L | 0.063025 | 0.063025 | <1.12e−13 |
| Common outer face L | 0.063027 | 0.063027 | <1.12e−13 |

The fine mesh physical residual qualifies and actual source comparison is
sub-percent, but archive agreement **worsens** under refinement. It is not a
claim of continuum convergence: the archive is its own discrete structure,
heating/composition are frozen inputs, outer P/T are imposed, and independent
initialization remains unresolved. Neither the original IVP negative nor the
independent seed failure may be discarded. No complete star, self-consistent
nuclear heating, mixed EOS composition-energy derivative, stellar envelope,
main sequence, or MESA matched track is established. M3 gates remain open.

Source and independently installed runs produced byte-identical complete
JSON report SHA256
`a59ffb2dfe55fee576e0e5d0f4f25888acd67bfdada8beabeb341aca697ba2a4`.
The final explicit ≤1e−8 public source parity guard was additionally rerun
against all three saved qualified physical states, reproducing the identical
independent audit dictionaries. Installed suite: **219/219 passed** (including
five offline checks for strict transforms, exact outer elimination, matching
mesh coordinates, manufactured radiative face equations and source-parity
failure despite otherwise unchanged physical residuals).
