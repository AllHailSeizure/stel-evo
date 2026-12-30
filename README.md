# STEL-EVO

STEL-EVO is an independent one-dimensional stellar structure and evolution engine, planned as the first component of STEL Kit. Its purpose is to compute how the interior of a star changes as a consequence of physical processes, not to play back precomputed evolutionary tracks.

The initial scope is Newtonian, spherical, nonrotating single stars. The roadmap progresses from verified hydrostatic equilibrium through thermodynamic microphysics, nuclear reactions, hydrogen and helium burning, and eventually the advanced burning shells of massive stars. Stellar atmospheres, dynamical core collapse, instrumentation and rendering are separate engines or consumers.

**Status:** project bootstrap, no physical solver implemented yet. The first milestone is analytic and independent verification of static polytropic stellar models; this is not yet a prediction of real stars.

See the [project wiki](https://github.com/AllHailSeizure/stel-evo/wiki) and [milestones](https://github.com/AllHailSeizure/stel-evo/milestones) for the scientific roadmap, assumptions, and acceptance gates.

## Development

Python 3.11 or newer. From the repository root:

```sh
python -m pip install -e ".[dev]"
python -m pytest
python scripts/repo_hygiene.py
```

Distribution: `stel-evo` (planned PyPI release); import: `stel_evo`. No release or observational accuracy claim is made yet. Numerical results must be reproducible and tied to the exact source revision. Future stellar atmosphere coupling will use a documented boundary-state contract with explicit units and provenance; neither Simularity nor GRITE is a required dependency.

[Contributing](CONTRIBUTING.md) · [MIT license](LICENSE.md)

