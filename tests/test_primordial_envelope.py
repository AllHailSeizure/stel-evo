"""Offline source shape and manufactured grey transport numerical controls."""
import math
import numpy as np
import pytest

from stel_evo.microphysics import Composition
from stel_evo.primordial_opacity import parse_table,PrimordialFerguson
from verify_primordial_envelope_domain import model_s
from verify_primordial_grey_slab import candidate_run,native_run,compare,P0,G,TAU0,TAU1


def test_primordial_fixed_width_adjacent_negative_fields(tmp_path):
    header="Grevesse & Sauval 1998 with X= 0.700000 and Z= 0.000000"
    r=np.linspace(-8,1,19)
    lines=[header,"log R"," ","log T"+"".join(f"{v:7.3f}" for v in r)]
    t=np.linspace(4.5,2.7,85)
    for v in t:lines.append(f"{v:5.3f} "+"".join(f"{-10.123-i*.001:7.3f}" for i in range(19)))
    raw=("\n".join(lines)+"\n").encode()
    x,lt,lr,grid=parse_table(raw)
    assert x==.7 and grid.shape==(85,19) and grid[0,0]==-10.123 and grid[-1,-1]==-10.141
    assert lt[0]==2.7 and lt[-1]==4.5
    with pytest.raises(ValueError,match="not a Z=0"):
        parse_table(raw.replace(b"Z= 0.000000",b"Z= 0.020000"))
    with pytest.raises(ValueError,match="width"):
        parse_table(raw.replace(b"-10.123",b"-1.123"))
    p=tmp_path/"fake";p.write_bytes(raw)
    with pytest.raises(ValueError,match="SHA256"):PrimordialFerguson(p)
    with pytest.raises(ValueError,match="hash"):model_s(p)


def test_primordial_exact_interpolant_and_strict_composition():
    # Manufactured linear log-opacity surface, independent of author data.
    p=object.__new__(PrimordialFerguson)
    p.axes=(np.array([.5,.8]),np.array([3.5,4.]),np.array([-2.,0.]))
    xx,tt,rr=np.meshgrid(*p.axes,indexing="ij")
    p.grid=2*xx+3*tt-4*rr-8
    x,lt,lr=.7,3.7,-.8;rho=10**(lr+3*lt-18);t=10**lt
    result=p.evaluate(rho,t,Composition(x,1-x,0.))
    assert math.log10(result.kappa_cgs)==pytest.approx(2*x+3*lt-4*lr-8)
    assert result.dlnkappa_dlnrho==pytest.approx(-4)
    assert result.dlnkappa_dlnT==pytest.approx(15)
    with pytest.raises(ValueError,match="primordial"):p.evaluate(rho,t,Composition(.7,.28,.02))
    with pytest.raises(ValueError,match="outside"):p.evaluate(rho,10**4.1,Composition(.7,.3,0.))


def test_grey_slab_constant_opacity_coordinate_parity():
    # Analytic constant-opacity pressure and mass column, no author sources.
    k=.01
    eos=lambda r,t:r*1e12*(t/5000)
    op=lambda r,t:k
    a=candidate_run(eos,op,24,1e-10)
    b=native_run(eos,op,24,1e-10)
    expected=(TAU1-TAU0)/k
    assert a["column_mass"]==pytest.approx(expected,rel=1e-10)
    assert b["column_mass"]==pytest.approx(expected,rel=1e-9)
    assert a["pressure"][-1]==pytest.approx(P0+G*expected,rel=1e-10)
    assert max(abs(v) for v in compare(a,b).values())<1e-8
    for q in (a,b):
        assert abs(q["tau_integral_relative"])<1e-4
        assert abs(q["hydrostatic_integral_relative"])<1e-4
        assert q["max_interior_flux_relative"]<1e-3
