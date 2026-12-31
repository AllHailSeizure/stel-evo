from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
from types import SimpleNamespace
import math

import numpy as np
import pytest


spec=spec_from_file_location("freeeos_reference_audit",Path(__file__).resolve().parents[1]/"scripts"/"verify_freeeos_reference.py")
ref=module_from_spec(spec)
spec.loader.exec_module(ref)


def test_same_elemental_mixture_as_opal_reference():
    eps=ref.source_eps(.6)
    mass=eps[:6]*ref.MASSES
    assert np.sum(mass)==pytest.approx(1.)
    assert mass[:2]==pytest.approx([.6,.38])
    assert mass[2:]==pytest.approx(.02*np.array([.19065968,.05584902,.54297946,.21051184]))
    assert np.all(eps[6:]==0)


def test_driver_interface_cgs_and_strict_failure(monkeypatch):
    r,t=1.,1e6
    p=1e14
    cv=1.5e8
    gamma=5/3
    values=[1,8,math.log(p),1,1,math.log(r),1,0,1.5e14,0,cv*t,
            1e9,-p/(r*t),cv,gamma,gamma,gamma,0.4]
    output="RESULT "+" ".join(str(v) for v in values)
    monkeypatch.setattr(ref.subprocess,"run",lambda *a,**kw: SimpleNamespace(returncode=0,stdout=output,stderr=""))
    q=ref.evaluate("driver",r,t,ref.source_eps(.6))
    assert q["pressure"]==pytest.approx(p)
    assert q["cv"]==pytest.approx(cv)
    assert max(ref.identity(q,r,t).values())<1e-13
    values[1]=-1
    bad="RESULT "+" ".join(str(v) for v in values)
    monkeypatch.setattr(ref.subprocess,"run",lambda *a,**kw: SimpleNamespace(returncode=0,stdout=bad,stderr=""))
    with pytest.raises(ValueError,match="failed convergence"):
        ref.evaluate("driver",r,t,ref.source_eps(.6))
    monkeypatch.setattr(ref.subprocess,"run",lambda *a,**kw: SimpleNamespace(returncode=0,stdout="STOP failure",stderr=""))
    with pytest.raises(ValueError,match="exactly one"):
        ref.evaluate("driver",r,t,ref.source_eps(.6))


def test_photon_controls_use_state_scale():
    r,t=2.,1e7
    gas=dict(pressure=1e15,energy=2e14,cv=1.5e8,entropy=1e9)
    total=dict(pressure=gas["pressure"]+ref.A_RAD*t**4/3,
               energy=gas["energy"]+ref.A_RAD*t**4/r,
               cv=gas["cv"]+4*ref.A_RAD*t**3/r,
               entropy=gas["entropy"]+4*ref.A_RAD*t**3/(3*r))
    assert max(ref.radiation_control(gas,total,r,t).values())<1e-15


def test_same_side_cv_secant_uses_actual_temperature_intervals():
    t,cv,h=1e6,3e8,1e-4
    mm,m,p,pp=[dict(energy=cv*t*math.exp(d*h),cv=cv) for d in (-2,-1,1,2)]
    assert ref.same_side_cv_errors(t,h,mm,m,p,pp)==pytest.approx((0.,0.),abs=3e-12)
