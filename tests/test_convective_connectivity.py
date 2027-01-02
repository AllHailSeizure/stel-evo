"""Manufactured regression for the resolved radiative barrier (#100)."""
import math

import numpy as np
import pytest

from stel_evo.evolution import EvolutionState, _composition, advance
from stel_evo.hydrogen import Abundances, BurningError, SPECIES, evaluate, mix_shells
from stel_evo.mass_structure import solve_mass_structure
from verify_mass_evolution import fixture


@pytest.fixture(scope="module")
def barrier():
    _, boundary, scales, seed_opacity = fixture()
    mass = boundary.mass_g
    x = np.array([Abundances.from_mass_fractions(
        {"p": .7, "he4": .3-z, "o16": z}).X for z in (1e-4, 0.)])
    edges = np.array([0., mass/2, mass])
    composition = _composition(edges, x)

    def opacity(s):
        return 10.**(4. - 8.*math.exp(-((s.mass_g/mass-.5)/.09)**4))

    def heat(s):
        return evaluate(s.density_cgs, s.temperature_k, s.composition,
                        screening="none").heat_erg_g_s

    options = dict(tolerance=6e-5, points=201)
    seed = solve_mass_structure(boundary, scales, composition, seed_opacity,
                                lambda _: 10., **options)
    profile = solve_mass_structure(boundary, scales, composition, opacity, heat,
                                   initial=seed, **options)
    return EvolutionState(0., edges, x, profile, "none"), boundary, scales, opacity, options


def test_coarse_advance_rejects_resolved_barrier(barrier):
    state, boundary, scales, opacity, options = barrier
    p = state.profile
    stable = p.mass_g[~p.convective]/p.mass_total_g
    assert len(stable) >= 10
    assert np.all((stable > .25) & (stable < .75))
    with pytest.raises(BurningError, match="radiative barrier"):
        advance(state, boundary, scales, opacity, 1e12, screening="none", **options)
    assert state.age_s == 0.
    np.testing.assert_array_equal(state.shell_mass_fractions[:, SPECIES.index("o16")],
                                  [1e-4, 0.])

@pytest.mark.parametrize("shells", [8, 16])
def test_resolved_shells_keep_tracer_disconnected(barrier, shells):
    from stel_evo.evolution import _convective_shells
    state, *_ = barrier
    profile = state.profile
    edges = np.linspace(0., profile.mass_total_g, shells+1)
    centers = (edges[1:]+edges[:-1])/2
    x = np.repeat(state.shell_mass_fractions, shells//2, axis=0)
    conv = _convective_shells(profile, centers)
    assert conv[0] and conv[-1] and np.any(~conv)
    mixed = mix_shells(edges, x, conv)
    assert mixed[-1, SPECIES.index("o16")] == 0.
    np.testing.assert_allclose(np.diff(edges) @ mixed, np.diff(edges) @ x, rtol=1e-14)


def test_fully_convective_positive_mixing(barrier):
    from stel_evo.evolution import _convective_shells
    state, boundary, scales, _, options = barrier
    _, _, _, opacity = fixture()
    p = solve_mass_structure(boundary, scales, _composition(
        state.mass_edges_g, state.shell_mass_fractions), opacity, lambda _: 10., **options)
    assert np.all(p.convective)
    centers = (state.mass_edges_g[1:]+state.mass_edges_g[:-1])/2
    conv = _convective_shells(p, centers)
    mixed = mix_shells(state.mass_edges_g, state.shell_mass_fractions, conv)
    np.testing.assert_allclose(mixed[:, SPECIES.index("o16")], [5e-5, 5e-5], rtol=1e-14)


def test_interpolated_barrier_between_positive_knots():
    # Separate shape-preserving interpolants can have a negative difference
    # between knots even when each knot difference is positive.
    from types import SimpleNamespace
    from stel_evo.evolution import _convective_shells
    from scipy.interpolate import PchipInterpolator
    a = np.array([0., .35, .65, 1.])
    rad = np.array([.51, .51, 1.01, 1.01])
    ad = np.array([.1, .5, 1., 1.])
    x = np.linspace(.35, .65, 1001)
    d = PchipInterpolator(a, rad)(x)-PchipInterpolator(a, ad)(x)
    # Use this manufactured extremum only if its endpoints are strictly
    # unstable and its interior contains stable material.
    assert np.all(rad > ad)
    assert np.min(d) < 0
    p = SimpleNamespace(mass_g=a**3, mass_total_g=1., nabla_rad=rad, nabla_ad=ad)
    with pytest.raises(BurningError, match="radiative barrier"):
        _convective_shells(p, a[1:3]**3)

def test_refined_actual_evolution_preserves_outer_tracer(barrier):
    state, boundary, scales, opacity, options = barrier
    edges = np.linspace(0., boundary.mass_g, 9)
    x = np.repeat(state.shell_mass_fractions, 4, axis=0)

    def heat(s):
        return evaluate(s.density_cgs, s.temperature_k, s.composition,
                        screening="none").heat_erg_g_s

    p = solve_mass_structure(boundary, scales, _composition(edges, x), opacity, heat,
                             initial=state.profile, **options)
    refined = EvolutionState(0., edges, x, p, "none")
    result = advance(refined, boundary, scales, opacity, 1e12,
                     screening="none", **options)
    assert result.age_s == 1e12
    assert np.any(~result.profile.convective)
    assert result.shell_mass_fractions[-1, SPECIES.index("o16")] == 0.
    assert result.energy.relative_residual <= .01

def test_new_barrier_with_unchanged_center_flags_rejects(barrier, monkeypatch):
    # Isolate the updated-profile acceptance gate: the actual initial and
    # updated gradient arrays differ, but all center flags remain convective.
    from dataclasses import replace
    import stel_evo.evolution as evolution
    state, boundary, scales, opacity, options = barrier
    stable = state.profile
    unstable = replace(stable, nabla_rad=stable.nabla_ad+1.,
                       nabla=stable.nabla_ad, convective=np.ones_like(stable.convective))
    initial = replace(state, profile=unstable)
    monkeypatch.setattr(evolution, "solve_mass_structure", lambda *a, **k: stable)
    with pytest.raises(BurningError, match="radiative barrier"):
        advance(initial, boundary, scales, opacity, 1e12, screening="none", **options)
    assert initial.age_s == 0.
