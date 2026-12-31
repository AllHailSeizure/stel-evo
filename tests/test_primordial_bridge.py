"""Offline manufactured bridge and hydrostatic coordinate controls."""
from hashlib import sha256
import math

import numpy as np
import pytest

import stel_evo.molecular_reference as mol
import stel_evo.primordial_bridge as bridge
from stel_evo.microphysics import Composition, M_U_CGS as MU
from stel_evo.opal_opacity import RadiativeOpacityPoint
from verify_primordial_bridge import thermo_derivative
from verify_primordial_multilayer import (
    SCALE,XN,YN,NATA_MOLECULAR_GAUGE_PER_BARYONIC_GRAM,
    solve_candidate,solve_native,compare,TAU0,TAU1,G,P0,
)


def synthetic_parts(tmp_path,monkeypatch):
    t=np.geomspace(1000,10000,42)
    tline="T [K] "+" ".join(map(str,t))
    def table(rows):
        return ("Partition functions Q\n2\n"+tline+"\n\n"+
            "\n".join(name+" "+" ".join(map(str,a)) for name,a in rows)+"\n").encode()
    o=np.ones_like(t)
    raw={"table1.dat":b"synthetic\nH2 H H . . . . . . 4.478007 0.000004\n",
            "table6.dat":table([("H2",t/130)]),
            "table8_vNov2022.dat":table([("H_I",2*o),("H_II",o),("H-",o),
                ("He_I",o),("He_II",2*o),("He_III",o)])}
    hashes={k:sha256(v).hexdigest() for k,v in raw.items()}
    monkeypatch.setattr(mol,"SOURCE_HASHES",hashes)
    monkeypatch.setattr(bridge,"SOURCE_HASHES",hashes)
    for k,v in raw.items():(tmp_path/k).write_bytes(v)
    return mol.load_partitions(tmp_path)


def test_quintic_opacity_weight_derivative():
    lo,hi=bridge.LOGT_LO,bridge.LOGT_HI
    assert bridge.weight(lo,lo,hi)==pytest.approx((0,0,0))
    assert bridge.weight(hi,lo,hi)==pytest.approx((1,0,0))
    assert bridge.weight((lo+hi)/2,lo,hi)[0]==pytest.approx(.5)
    class Fake:
        def __init__(self,scale):self.scale=scale
        def evaluate(self,r,t,c):return RadiativeOpacityPoint(self.scale*r**.5*t**2,.5,2.)
    p=object.__new__(bridge.PrimordialOpacityBridge)
    p.low=Fake(1.);p.high=Fake(.8)
    x=Composition(.725,.275,0.);r=1e-9;t=7000;h=1e-6
    a=p.evaluate(r,t,x)
    dr=(math.log(p.evaluate(r*math.exp(h),t,x).kappa_cgs)-math.log(p.evaluate(r*math.exp(-h),t,x).kappa_cgs))/(2*h)
    dt=(math.log(p.evaluate(r,t*math.exp(h),x).kappa_cgs)-math.log(p.evaluate(r,t*math.exp(-h),x).kappa_cgs))/(2*h)
    assert dr==pytest.approx(a.dlnkappa_dlnrho,abs=1e-8)
    assert dt==pytest.approx(a.dlnkappa_dlnT,abs=1e-8)


def test_helmholtz_bridge_strict_boundaries(tmp_path,monkeypatch):
    parts=synthetic_parts(tmp_path,monkeypatch)
    for t in (bridge.T_LO,7000,bridge.T_HI):
        err=thermo_derivative(1e-9,t,parts)
        assert max(err.values())<2e-5
    for r,t in ((1.1e-8,7000),(.9e-10,7000),(1e-9,4200),(1e-9,20600)):
        with pytest.raises(ValueError,match="box"):bridge.evaluate_bridge(r,t,parts,radiation=True)
    with pytest.raises(ValueError,match="weak guard"):bridge.evaluate_bridge(1e-8,12000,parts,radiation=True)
    with pytest.raises(ValueError,match="source"):bridge.evaluate_bridge(1e-9,10000,None,radiation=True)
    fake=tmp_path/"fake_opal";fake.write_bytes(b"fake")
    with pytest.raises(ValueError,match="SHA256"):bridge.PrimordialOPAL(fake)


def test_exact_baryonic_number_density_mapping_and_gray_control():
    x,y=bridge.X,bridge.Y
    assert SCALE*XN/mol.M_H_NEUTRAL==pytest.approx(x/MU,rel=1e-14)
    assert SCALE*YN/mol.M_HE_NEUTRAL==pytest.approx(y/(4*MU),rel=1e-14)
    assert NATA_MOLECULAR_GAUGE_PER_BARYONIC_GRAM==pytest.approx(x*4.478073*mol.EV/(2*MU))
    # Manufactured constant opacity; pressure is analytic and density
    # stays within the narrowed grid for this independent coordinate test.
    eos=lambda r,t:r*3e11*t/4300
    k=1.;op=lambda r,t:k
    a=solve_candidate(eos,op,32);b=solve_native(eos,op,32)
    col=(TAU1-TAU0)/k
    assert a["column_mass"]==pytest.approx(col,rel=1e-7)
    assert b["column_mass"]==pytest.approx(col,rel=1e-7)
    assert a["pressure"][-1]==pytest.approx(P0+G*col,rel=1e-7)
    assert max(abs(v) for v in compare(a,b).values())<1e-7
    assert min(a["layer_samples"].values())>1
