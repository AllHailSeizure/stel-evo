"""Offline finite-core geometry, RK4, and fail-closed stop controls."""
from types import SimpleNamespace
import math
import numpy as np
import pytest
from verify_mesa_finite_core import CoreIVP, midpoint_radius, rk4


def test_volume_midpoint_and_rk4_refinement():
    a,b=2.,3.;r=midpoint_radius(a,b)
    assert r**3-a**3==pytest.approx(b**3-r**3)
    f=lambda m,y:y
    coarse=rk4(f,0.,1.,np.array([1.]),4)[0];fine=rk4(f,0.,1.,np.array([1.]),8)[0]
    assert abs(coarse-math.e)/abs(fine-math.e)>12


def test_core_ivp_stops_and_preserves_partial_midpoint():
    profile=SimpleNamespace(rows=[{"zone":9},{"zone":8}],inner=[.1,.2],mids=[.15,.25],faces=[.2,.3],rs=1.,ls=1.)
    ivp=CoreIVP(profile,None,None)
    def rhs(m,y,i):
        ivp.trial={"m":m,"zone":profile.rows[i]["zone"]}
        if i==1:raise ValueError("strict source support")
        return np.zeros_like(y)
    ivp.rhs=rhs
    y=np.array([1.,2.,3.,4.]);m,f,fail=ivp.integrate(1,y,1)
    assert np.array_equal(m,[y]) and np.array_equal(f,[y])
    assert fail=={"zone":8,"error":"strict source support","trial":{"m":.2,"zone":8}}
    assert ivp.physical(np.zeros((0,4))).shape==(0,4)
