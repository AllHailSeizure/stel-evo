"""Offline conditional moment and independent opacity arithmetic controls."""
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.interpolate import RegularGridInterpolator

from verify_mesa_builder_constraints import conditional_moments,physical_family,source_policy,opacity_slope_check


def make_moments():
    x=np.array([.7,.001,.279,.003,.009,.004,.002,.002])
    a=np.array([1,3,4,12,16,14,20,24]);z=np.array([1,2,2,6,8,7,10,12])
    ye=np.dot(x,z/a);abar=1/np.dot(x,1/a)
    return conditional_moments(*x[:1],x[2],x[3],x[4],ye,abar)


def test_conditional_moment_family_not_pressure_fitted():
    q=make_moments()
    assert q["xhe3"]==pytest.approx(.001,abs=1e-14)
    assert q["z"]==pytest.approx(.02,abs=1e-14)
    assert q["remaining"]==pytest.approx(.008)
    pts,n=physical_family(q)
    assert n>=2 and len(pts)>1
    for p in pts:
        assert min(p)>=0
        assert sum(p)==pytest.approx(q["remaining"])
        assert np.dot(p,[1/14,1/20,1/24])>=q["minimum_remaining_y"]-2e-12
    impossible=dict(q,minimum_remaining_y=.01)
    with pytest.raises(ValueError,match="no composition family"):physical_family(impossible)
    with pytest.raises(ValueError,match="inferred He3"):conditional_moments(.7,.28,.003,.009,.84,1.3)


def test_conservative_source_policy_and_type2_exclusions():
    q=make_moments()
    assert source_policy({"log_center_T":7.1,"log_center_Rho":2.0},q)[:2]==(True,True)
    assert source_policy({"log_center_T":7.1,"log_center_Rho":2.5},q)[:2]==(False,True)
    assert source_policy({"log_center_T":7.1,"log_center_Rho":2.0},dict(q,z=.019))[:2]==(True,False)
    assert source_policy({"log_center_T":7.1,"log_center_Rho":2.0},dict(q,xh=.00001,z=.03))[:2]==(True,False)


def test_independent_physical_opacity_slope_chain_rule():
    x,t,r=np.meshgrid([.6,.8],[6.,7.],[-2.,0.],indexing="ij")
    grid=2*x+3*t+4*r
    ref=RegularGridInterpolator(([.6,.8],[6.,7.],[-2.,0.]),grid)
    q=SimpleNamespace(dlnkappa_dlnrho=4.,dlnkappa_dlnT=3.-3.*4.)
    assert opacity_slope_check(ref,.7,6.4,-1.,q)<1e-8
