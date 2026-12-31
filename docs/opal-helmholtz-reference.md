# Local Helmholtz EOS diagnostics (M3 #16/#18)

This is a diagnostic increment, not a solver EOS or a claim of a realistic
stellar track. Both candidates use the authenticated OPAL EOS5 gas-only
reference described in [opal-eos-reference](opal-eos-reference.md). The
source has a fixed C/N/O/Ne metal ratio, not GS98 or a composition-changing
isotopic network. Each cell is explicitly bounded by four supplied nodes
with identical source composition; nothing is interpolated across X, Z or
mixture. Actual source nodes come from `OpalEosReference`; manufactured tests
construct analytic nodes directly. No modifications to the evolution solver.

Two local methods derive all thermal quantities from **one** scalar specific
Helmholtz free energy, `f=u-Ts`. With `x=ln(rho/rho0)` and `y=ln(T/T0)`,

- `P = rho f_x`, `s = -f_y/T`, `u = f-f_y`, `Cv=(f_y-f_yy)/T`;
- `chi_rho = 1+f_xx/f_x`, `chi_T = f_xy/f_x`,
  `rho^2 u_rho/P = 1-chi_T`, `Gamma1 = chi_rho + chi_T^2 P/(rho T Cv)`;
- `nabla_ad = chi_T P/(rho T Cv Gamma1)`.

The direct corner method uses a tensor cubic Hermite potential matching
`f`, `f_x`, `f_y`, and `f_xy` at each corner. A local gauge subtracts the
low-corner energy and entropy contributions to mitigate cancellation then
restores them analytically. This preserves exact thermodynamic identities
within a cell, but OPAL's rounded entropy values can substantially perturb
free-energy derivatives. In particular, interpolating `u-Ts` directly is
not an accurate enough EOS construction merely because Maxwell identities
are exact.

The pressure-integrated alternative constructs cubic Hermite `v=P/rho`
using `v`, `v_x=v(chi_rho-1)`, `v_y=v chi_T`, and a mixed slope from the mean
of the two face secants. First reconstruct the reference isochor at low
rho by taking Cv affine in y; integrate `du=Cv dT` and `ds=Cv dT/T` from
the low-T corner. Then recover the potential at other densities by
integrating `v` in `x`. This uses the pressure slopes and Cv rather than
independently rounded entropy differences. It has a separate local thermal
anchor for each cell, so adjacent-cell continuity is not implied. Source
energy zero is not changed across composition.

Optional LTE radiation adds the analytic photon potential
`-a T^4/(3 rho)` with its derivatives exactly once. An unstable gas result
cannot be rescued by adding photons. Reject nonfinite states, negative or
zero pressure/Cv, and nonpositive isothermal compressibility, rather than
clip them. The pressure inversion stays in the explicit cell: at fixed T,
`f_x+f_xx` is a polynomial in normalized density log-coordinate, and its
minimum is checked at the endpoints and real stationary points before
bracketing. This is binary64 polynomial root analysis, not certified interval
arithmetic. The existing gas+radiation inversion conditioning guard rejects
`(P-P_rad)/P < 1e-8`. No cell-wide stability guarantee is implied by a
pointwise check or an isotherm inversion.

## Verification and limitations

Offline controls reproduce an independent cubic Helmholtz polynomial,
an analytic pressure-integrated reference checked using SciPy quadrature,
ideal-gas refinement, and independent finite-difference Maxwell/first-law
identities. They test photon addition, exact inversion, invalid/cross-mixture
nodes, outside-cell queries, nonmonotone pressure, gas instability and
ill-conditioned radiation pressure. These are local numerical verifications.

The external audit `scripts/verify_opal_helmholtz.py` uses disjoint 3x3 source
node rectangles (three consecutive density blocks, three consecutive common
T nodes), all four corners in the same predeclared envelope 4,000–40,000,000 K
and 1e-10–200 g/cm³. Only the four outer corners construct the cell. The
omitted center is compared using the checked raw source data, not fitted.
Offset 0 is the original corner-method diagnostic; offset 1 provides
separate omitted center nodes for the comparison of the two methods.
These are source-node interpolation diagnostics, not independent MESA
physics data and not the held-out 3-solar-mass evolutionary case.

On the 7,180 original omitted nodes, direct corner interpolation had 5 unstable
results and worst source errors of 121% in Cv and 9.63 absolute in Gamma1.
The shifted comparison gives the following results (gas-only, stable centers):

| Quantity | Corner (7,068 stable) | Pressure-integrated (7,070 stable) |
| --- | ---: | ---: |
| Pressure fractional error, median / 95th / max | 0.003780 / 0.01733 / 0.3874 | 0.000006575 / 0.00008750 / 0.002995 |
| Cv fractional error, median / 95th / max | 0.01483 / 0.1064 / 3.548 | 0.001338 / 0.03247 / 0.3495 |
| Gamma1 absolute error, 95th / max | 0.5610 / 14.30 | 0.01180 / 0.1081 |
| adiabatic gradient absolute error, 95th / max | 0.07986 / 1.074 | 0.004969 / 0.05616 |
| Independent finite-difference Maxwell residual, max | 1.329e-9 | 1.330e-10 |
| Independent finite-difference Cv relative residual, max | 5.501e-8 | 9.651e-10 |

Pressure-integrated gas inversions accepted 7,070/7,070 sampled centers;
gas+radiation inversions accepted 6,990/7,070 (80 rejected by conditioning
guard). Maximum sampled round-trip relative density error was 1.482e-8.
The direct method accepted 7,067 gas and 6,987 gas+radiation inversions.

Pressure continuity at adjacent density-cell seams is excellent (max relative
jump 7.30e-16), but the integrated cells show an energy jump scaled by
max(abs(u_source),P_source/rho_source) of up to 0.007640, entropy jump 0.001381
scaled by max(abs(s_source),Cv_source), Cv relative jump up to 0.08234 and Gamma1
absolute jump 0.03162. The direct method has seam Gamma1 error up to
10.77 and 23 rejected comparisons. Thus neither is a valid global,
evolving EOS. Small thermodynamic identity residuals do not establish
source accuracy or a consistent shared thermodynamic potential.

Reproduction uses the MESA 26.4.1 OPAL member documented in
[the raw EOS audit](opal-eos-reference.md), with SHA-256
`3e4611f1482d97745ca19616c2be96bc940ab84e873fbb8eb96973e4e21c3eac`.
From an installed package:

```bash
python scripts/verify_opal_helmholtz.py /path/to/EOS5_data_02z --method corner --offset 0 > corner0.json
python scripts/verify_opal_helmholtz.py /path/to/EOS5_data_02z --method corner --offset 1 > corner1.json
python scripts/verify_opal_helmholtz.py /path/to/EOS5_data_02z --method pressure --offset 1 > pressure1.json
```

Report SHA-256 hashes from this run (binary64; platform-dependent last digits):

- corner0: `4ab29d9facc95cf9c7925622690fc49a92bb1497e3d3a930a3820d4bed511fbf`
- corner1: `22431ae8fb083d8e480e5ffcc21eeea9c608b166c669dceb6b221f730935fdda`
- pressure1: `d062a6c0a1f0f93b361545bf357b085ca9ec08f592641015ed501809ded23f42`

No source data distributed. A shared free-energy anchor, smooth and stable
cross-cell/composition interpolation, physically matched EOS/opacity mixture,
and paired evolving benchmarks remain open. No M3 gate is closed.
