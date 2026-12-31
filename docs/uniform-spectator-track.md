# Independent reduced hot evolution reference with uniform spectators

This is an opt-in numerical control, not a physically calibrated main-sequence
star. The production default rejects explicit spectators. Setting
`research_uniform_spectators=True` at initialization admits one immutable
spatially uniform spectator inventory; every shell is validated on the full
baryonic mass basis. Only active species react. Conservative mixing/remapping
of active fractions mathematically leaves a uniform fixed spectator field
invariant. This experiment does not support nonuniform spectator profiles,
spectator reactions or diffusion. Rejection of unsupported thermodynamic
states is unchanged; no new EOS, opacity or weak-rate domain is implied.

Checkpoint schema 4 records the complete uniform spectator isotope metadata and
mass fractions plus a canonical SHA256 of the recorded inventory for corruption
detection (not a signed external source attestation). Active-only checkpoints remain schema 3. Malformed, missing
or unexpected legacy spectator metadata fail; actual restart is tested.
Neither MESA EOS/opacity nor a full realistic track is admitted.

The independent oracle (scripts/verify_uniform_spectator_track.py) solves
Lane–Emden n=1.5 using a DOP853 dimensionless IVP, scalar shooting to the same
baryonic total mass and matching surface gas P,T, and direct adaptive
quadrature of thermal and gravitational energy. The fixture has deliberately
large constant opacity (10⁴ cm²/g) to enforce the efficient convective limit,
central T=15 MK and rho=100 g/cm³ initially, finite boundary xi=1.5, and
mass 4.736850748466741e32 g (approximately 0.238 solar masses). It is truncated
inside the hot numerical domain, not a photosphere. The explicit mixture is
the manufactured local control from spectator-isotopes.md.

The oracle independently applies the same pinned reaction coefficients and
graph by loop evaluation, integrates each shell with Radau, averages all
active species by mass, and solves the new hydrostatic reference by
shooting while iterating the old/new midpoint thermodynamic state. The
boundary work P_b ΔV is included in the independent energy-derived surface
luminosity. No production BVP, BDF reaction solver, or global energy ledger is
called by the reference. Source rates are identical on both sides; this is
not an independent evaluated nuclear-physics comparison.

Reproduction from an independently installed wheel requires the repository
script tree:

```sh
python scripts/verify_uniform_spectator_track.py --shells 2 --steps 1 --duration 1e12
python scripts/verify_uniform_spectator_track.py --shells 2 4 --steps 2 4 --duration 1e14
```

Offline gate: first 2-shell, 10^12 s control matches independent radius,
temperature and density within 2e-6 relative; all active fractions within
1e-9 absolute; reaction Q and neutrinos within 2e-5 relative; luminosity
within 2e-4 relative; global first-law residual <1e-5. Restart retains
identical spectator, active and energy state.

Actual 2-shell, 10^12 s step: radius 3.91e-10, Tc 1.09e-9, rho_c 1.64e-9
relative to independent reference; max absolute active fraction difference
4.96e-14; nuclear Q 6.31e-9, neutrino 9.80e-9 and luminosity 3.44e-8
relative difference; first-law residual 1.19e-8; hydrogen fraction change
−2.2335e-6. This is a numerical matched same-physics test, not the required
MESA 1/3 solar-mass pair and not a core-depletion simulation.

## Preliminary mesh/time sensitivity (10^14 s)

The first independent grid produced the following four controls. The relative
BVP-vs-shooting error in final R, Tc and rho_c was <=1.62e-9; absolute active
fraction error <=5.34e-12; cumulative nuclear Q and neutrino discrepancies
<=9.70e-9, last-interval luminosity discrepancy <=1.06e-8, and maximum
per-step first-law residual <=2.26e-9. These tight errors are **same-grid
numerical parity**, not a continuum convergence demonstration.

| Shells | Steps | Final radius (cm) | XH change | Last-interval L (erg/s) |
| ---: | ---: | ---: | ---: | ---: |
|2|2|1.1634466945393051e10|−1.8981964954e-4|4.1405215453534075e33|
|2|4|1.163446848084429e10|−1.8869284040e-4|4.4133998325077296e33|
|4|2|1.1634346204595682e10|−2.1438351378e-4|4.778575172057347e33|
|4|4|1.1634346156587826e10|−2.1263605354e-4|5.0337085795384603e33|

The coarse mass quadrature has material sensitivity: two-to-four-shell
last-interval luminosity differs by 12–14% relative to the four-shell
result, despite endpoint radius differing by about 1e-5 relative. The same
two/four-shell cases differ by 5–6% when halving timestep. The last interval
is an average over different durations, not an instantaneous endpoint
measurement; cumulative emitted energy and endpoint composition/structure
must be examined separately. The script now reports mean luminosity over
the whole track as well. No refinement target or M3 acceptance gate is
claimed passed by these coarse cases. Further 4/8-shell, 4/8-step controls
are recorded on #16 as they complete.
