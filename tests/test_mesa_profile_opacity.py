"""Offline source format, local interpolation, conductivity arithmetic guards."""
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pytest
import verify_mesa_profile_opacity as mod


def test_native_source_path_and_rounding_guard(tmp_path,monkeypatch):
    driver=tmp_path/"opal";raw=tmp_path/"raw";driver.touch();raw.touch();monkeypatch.chdir(tmp_path)
    def fake(args,**kwargs):
        assert args==[str(driver.resolve()),str(raw.resolve())]
        return SimpleNamespace(returncode=0,stdout="RESULT 1 0.12449 0.12449 0.124\n")
    monkeypatch.setattr(mod.subprocess,"run",fake)
    assert np.array_equal(mod.native(Path("./opal"),Path("./raw"),.5,[(-1.5,7.)]),[[.12449,.124]])
    monkeypatch.setattr(mod.subprocess,"run",lambda *a,**k:SimpleNamespace(returncode=0,stdout="RESULT 1 0.12449 0.12449 0.125\n"))
    with pytest.raises(ValueError,match="rounding disagree"):mod.native(driver,raw,.5,[(-1.5,7.)])
    monkeypatch.setattr(mod.subprocess,"run",lambda *a,**k:SimpleNamespace(returncode=0,stdout="RESULT 1 0.12449 0.125 0.125\n"))
    with pytest.raises(ValueError,match="wrapper mismatch"):mod.native(driver,raw,.5,[(-1.5,7.)])


def test_local_opacity_tensor_and_source_bounds():
    rr=np.linspace(-3.,0.,12);tt=np.linspace(6.,7.5,12);x,y=np.meshgrid(rr,tt,indexing="ij")
    grid=np.stack((x*x+3*x*y+2*y**3,2*x+3*y),axis=-1);r,t=-1.4,6.8
    v,dr,dt,er,fd=mod.local(rr,tt,grid,r,t)
    assert np.allclose(v,[r*r+3*r*t+2*t**3,2*r+3*t],rtol=1e-13)
    assert np.allclose(dr,[2*r+3*t,2.],rtol=1e-12)
    assert np.allclose(dt,[3*r+6*t*t,3.],rtol=1e-12)
    assert er<1e-10 and fd<1e-7
    with pytest.raises(ValueError,match="crosses source boundary"):mod.indices(mod.RS,-7.99,8)
    with pytest.raises(ValueError,match="bad local grid"):mod.indices(mod.RS,-1.5,10)
    with pytest.raises(ValueError,match="outside local opacity"):mod.local(rr,tt,grid,-3.5,t)


def test_blouin_correction_and_harmonic_derivatives():
    r,t=1.5,7.1;args=(-.52,2.,10.,5.45,8.40,5.14,.45)
    c=mod.correction(r,t,*args);h=1e-5
    dr=(mod.correction(r+h,t,*args)[0]-mod.correction(r-h,t,*args)[0])/(2*h)
    dt=(mod.correction(r,t+h,*args)[0]-mod.correction(r,t-h,*args)[0])/(2*h)
    assert c[0]<0 and np.allclose(c[1:],[dr,dt],atol=1e-10,rtol=1e-6)
    k,d=mod.harmonic(2.,10.,[1.,2.],[-1.,3.])
    assert k==pytest.approx(5/3)
    f=lambda u:mod.harmonic(2*np.exp(u),10*np.exp(-u),[1.,2.],[-1.,3.])[0]
    assert d[0]==pytest.approx((np.log(f(h))-np.log(f(-h)))/(2*h),rel=1e-9)
