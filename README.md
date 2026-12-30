# STEL-EVO

STEL-EVO is an independent one-dimensional stellar structure and evolution engine, planned as the first component of STEL Kit. Its purpose is to compute how the interior of a star changes as a consequence of physical processes, not to play back precomputed evolutionary tracks.

The initial scope is Newtonian, spherical, nonrotating single stars. The roadmap progresses from verified hydrostatic equilibrium through thermodynamic microphysics, nuclear reactions, hydrogen and helium burning, and eventually the advanced burning shells of massive stars. Stellar atmospheres, dynamical core collapse, instrumentation and rendering are separate engines or consumers.

**Status:** M1 verifies hydrostatic polytropes; M2 verifies four coupled stellar structure equations, ideal-gas EOS and radiative/efficient-convective transport with a simplified outer boundary. M3 now has an explicit 16-isotope hydrogen network, numerical stiff-integration and mixing controls, and experimental fixed-mass evolving hot-interior models. Full-star, weak-rate/domain and matched 1/3-solar-mass MESA validation remain open. No prediction of realistic stars or core hydrogen exhaustion is claimed. See [M1 model](docs/polytropes.md), [M2 structure](docs/stellar_structure.md), [hydrogen reference](docs/hydrogen-reference.md), and [fixed-mass evolution](docs/mass-evolution.md).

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


