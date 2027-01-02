# Manufactured interior endpoint for grey atmosphere coupling

Issue #104 supplies a deliberately limited fixed-radius interior producer for the STEL-ATM manufactured grey boundary test. It is not a solar model, MESA comparison, stellar evolution run, or a general atmosphere implementation.

The legacy ideal-gas constants and fixed-radius solver remain defaults. The explicit EOS identity `stel-grey-cgs-2022-v1` uses NIST 2022 atomic mass constant 1.66053906892e-24 g and is accepted only for a `GreyBoundary` with exact constant opacity and heating laws. No mass-coordinate/evolution path changes. A validated `StructureGuess` seeds collocation, not the returned solution.

The optional `center_departure_coordinates=True` uses q=m/(M0 x^3), h=L/(L0 x^3), u=q-rho/3, v=h-e rho/3, where rho is scaled gas density and e is scaled constant heating. This makes the near-center almost-constant mass/luminosity coordinates numerically resolvable without changing the differential equations or finite-cutoff center constraints. Both transformed and independently reconstructed original-coordinate normalized residuals must pass: 8- and 16-node Gauss-Legendre integration of the squared vector residual divided by each interval width, on every interval of the continuous spline. The native SciPy residual and both boundary residuals must also pass. The unsolved central cutoff is unchanged and separately refined.

The dual adaptation algorithm bisects the union of offending intervals, reuses the continuous spline as the seed, and limits each stage to eight collocation calls and its declared node ceiling. Failure to meet all gates rejects the stage. Original-coordinate residuals are not inferred from transformed convergence.

Run from an installed development package with an exact source revision:

```sh
python scripts/atm_producer_reference.py
python scripts/verify_atm_producer.py --producer-version <40-hex-revision> --output-dir <new-output-dir> --diagnostics-file <new-diagnostics-json>
```

The independent n=3 Lane-Emden reference uses DOP853 and Radau. The actual producer must meet the predefined base, fine, and perturbed-seed controls. The fine solver endpoint is used to construct the hash-bound atmosphere request only if all checks pass. Diagnostics include every evaluated per-interval component and vector residual for both coordinate systems and both quadrature orders. Generated request/report/diagnostic data belong outside Git, and the request must be independently validated by the consumer.

The original-coordinate fine solve previously failed the 10,000-node ceiling. A first transformed solver passed its own base metric but failed independent original-coordinate verification, so no request was produced. The subsequent dual-metric algorithm was declared in advance and did pass the frozen sequence at source revision f7fe7b28d0b148e9f97e41bdc28056fc3a88a658. Base/fine/perturbed final nodes were 641/6508/6508; independent original RMS maxima were 9.99131e-8/9.99972e-11/9.99993e-11, all within 1e-7/1e-10/1e-10. Fine profile and endpoint maximum relative errors were 1.872e-11 and 8.704e-14. Perturbed fine endpoint maximum relative difference was 1.111e-15. The manufactured endpoint satisfies the separate atmosphere matching constraints; consumer acceptance is separate and is not claimed here. Full numerical evidence and the prior rejected controls are recorded on issue #104.
