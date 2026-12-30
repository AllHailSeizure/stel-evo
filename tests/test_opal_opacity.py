import math

import numpy as np
import pytest

from stel_evo.microphysics import Composition
from stel_evo.opal_opacity import GS98Composition, OpalGS98


def affine_table():
    table = object.__new__(OpalGS98)
    axes = tuple(map(np.asarray, ([0, .5, .98], [4, 5, 6], [-8, -4, 0])))
    x, t, r = np.meshgrid(*axes, indexing="ij")
    table._axes = axes
    table._grid = 1 + 2*x - .4*t + .2*r
    return table


def test_affine_physical_derivatives():
    table = affine_table()
    rho, temperature = 10**(.7+3*5.4-18-4), 10**5.4
    result = table.evaluate(rho, temperature, GS98Composition(.35,.63,.02))
    assert result.kappa_cgs == pytest.approx(10**(1+2*.35-.4*5.4+.2*(-3.3)))
    assert result.dlnkappa_dlnrho == pytest.approx(.2)
    assert result.dlnkappa_dlnT == pytest.approx(-1)


def test_strict_source_and_composition(tmp_path):
    path = tmp_path / "fake"
    path.write_bytes(b"not authentic data")
    with pytest.raises(ValueError, match="SHA256"):
        OpalGS98(path)
    with pytest.raises(ValueError, match="Z=0.02"):
        GS98Composition(.7,.29,.01)
    with pytest.raises(TypeError, match="GS98"):
        affine_table().evaluate(1e-7,1e5,Composition(.7,.28,.02))


def test_missing_coordinates_fail_closed():
    table = affine_table()
    composition = GS98Composition(.35,.63,.02)
    with pytest.raises(ValueError, match="domain"):
        table.evaluate(1,1e3,composition)
    with pytest.raises(ValueError, match="positive"):
        table.evaluate(math.nan,1e5,composition)
    table._grid[0,1,1] = math.nan
    with pytest.raises(ValueError, match="unsupported"):
        table.evaluate(10**(-6+3*5.2-18),10**5.2,composition)
