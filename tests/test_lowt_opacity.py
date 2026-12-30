import math

import numpy as np
import pytest

from stel_evo.microphysics import Composition
from stel_evo.lowt_opacity import BlendedGS98, FergusonGS98
from stel_evo.opal_opacity import GS98Composition, OpalGS98


def affine_table(offset):
    table = object.__new__(OpalGS98)
    axes = tuple(map(np.asarray, ([0, .5, .98], [3.7, 3.9, 4.2], [-8, -4, 1])))
    x, t, r = np.meshgrid(*axes, indexing="ij")
    table._axes = axes
    table._grid = offset+2*x-.4*t+.2*r
    return table


def model():
    blend = object.__new__(BlendedGS98)
    blend.low, blend.high = affine_table(1), affine_table(2)
    return blend


@pytest.mark.parametrize("t", [3.79, 3.8, 3.81, 3.84, 3.87, 3.88, 3.89])
def test_blend_derivatives(t):
    blend = model()
    c = GS98Composition(.35,.63,.02)
    rho, temp = 10**(-3.3+3*t-18), 10**t
    a = blend.evaluate(rho,temp,c)
    def f(r,t):
        return math.log(blend.evaluate(r,t,c).kappa_cgs)
    h = 1e-6
    dt = (f(rho,temp*math.exp(h))-f(rho,temp*math.exp(-h)))/(2*h)
    dr = (f(rho*math.exp(h),temp)-f(rho*math.exp(-h),temp))/(2*h)
    assert dt == pytest.approx(a.dlnkappa_dlnT, abs=1e-6)
    assert dr == pytest.approx(a.dlnkappa_dlnrho, abs=1e-6)
    assert a.dlnkappa_dlnrho == pytest.approx(.2)
    if t < 3.8:
        assert a == blend.low.evaluate(rho,temp,c)
    if t > 3.88:
        assert a == blend.high.evaluate(rho,temp,c)


def test_overlap_requires_both_sources():
    blend = model()
    c = GS98Composition(.35,.63,.02)
    blend.high._grid[0,0,1] = math.nan
    rho,t = 10**(-3.3+3*3.84-18), 10**3.84
    with pytest.raises(ValueError, match="unsupported"):
        blend.evaluate(rho,t,c)
    with pytest.raises(TypeError, match="GS98"):
        blend.evaluate(rho,t,Composition(.35,.63,.02))


def test_ferguson_rejects_bad_source(tmp_path):
    (tmp_path/"g98.0.02.tron").write_text("not the authentic table")
    with pytest.raises(ValueError, match="SHA256"):
        FergusonGS98(tmp_path)
