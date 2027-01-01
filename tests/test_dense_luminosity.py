"""Output-grid-independent enclosed luminosity acceptance (#99)."""

import numpy as np
import pytest

from stel_evo.mass_structure import MassBoundary, solve_mass_structure
from stel_evo.microphysics import Composition, IdealGas, ConstantOpacity
from stel_evo.structure import Scales, StructureError


def manufactured(c, points):
    comp = Composition(.7, .3, 0)
    rho, temp, mass, eps = 10., 1e7, 1e28, 10.
    boundary = MassBoundary(mass, IdealGas(comp).pressure(rho, temp), temp)

    def heat(s):
        q = s.mass_g / mass
        return eps * ((q-.5)**2+c+2*q*(q-.5))

    profile = solve_mass_structure(boundary, Scales(rho, temp, eps), comp,
                                   ConstantOpacity(.1), heat, points=points,
                                   tolerance=1e-7)
    return profile, mass, eps


@pytest.mark.parametrize("points", [3, 5, 101])
def test_negative_enclosed_luminosity_rejected_independent_of_output_grid(points):
    with pytest.raises(StructureError, match="negative luminosity"):
        manufactured(-.01, points)


@pytest.mark.parametrize("points", [3, 5, 101])
def test_signed_local_heating_positive_enclosed_luminosity_accepted(points):
    profile, mass, eps = manufactured(.01, points)
    q = profile.mass_g/mass
    expected = q*((q-.5)**2+.01)
    np.testing.assert_allclose(profile.luminosity_erg_s/(mass*eps), expected,
                               rtol=3e-6, atol=2e-9)
    assert profile.surface_luminosity/(mass*eps) == pytest.approx(.26, rel=1e-7)
    # The source really is signed, even if a coarse output misses the dip.
    if points==101:
        assert np.any(profile.net_heating_erg_g_s<0)
    assert np.all(profile.luminosity_erg_s>=0)
    assert profile.max_rms_residual<=1e-7


@pytest.mark.parametrize("width", [1., 1e-4])
def test_stationary_point_between_positive_knots(width):
    from scipy.interpolate import PPoly
    from stel_evo.mass_structure import _require_nonnegative_luminosity
    # h = (u-1/2)^2 - 0.01, u = (x-left)/width.
    # Neither positive endpoint exposes the negative stationary value.
    knots = np.array([.3,.3+width])
    w = knots[1]-knots[0]
    h = PPoly(np.array([[0.], [1/w**2], [-1/w], [.24]]), knots)
    assert np.all(h(knots)>0.)
    assert h(knots[0]+w/2) == pytest.approx(-.01, abs=1e-12)
    with pytest.raises(StructureError, match="negative luminosity"):
        _require_nonnegative_luminosity(h)
    # A positive interior minimum must pass, as must an exactly zero
    # segment (the derivative reports an identically zero interval).
    positive = PPoly(np.array([[0.], [1/w**2], [-1/w], [.26]]), knots)
    _require_nonnegative_luminosity(positive)
    _require_nonnegative_luminosity(PPoly(np.zeros((4,1)),knots))


def test_negative_one_sided_endpoint_cannot_hide_at_knot():
    from scipy.interpolate import PPoly
    from stel_evo.mass_structure import _require_nonnegative_luminosity
    # Perturbed manufactured spline with a left-limit negative at x=.5.
    # Evaluating only public knots selects the positive right interval.
    h=PPoly(np.array([[0.,0.],[0.,0.],[-3.,0.],[1.,1.]]),[0.,.5,1.])
    assert np.all(h(h.x)>0.)
    with pytest.raises(StructureError, match="negative luminosity"):
        _require_nonnegative_luminosity(h)
