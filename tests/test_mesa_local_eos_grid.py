"""Offline exact composition interpolation and local-spline domain controls."""
import numpy as np
import pytest
from verify_mesa_local_eos_grid import (
    DQ,DT,NQ,NT,Q0,T0,composition_weights,grid_state,local_indices,
    local_spline,x_weights,
)


def test_source_composition_interpolation_reproduces_quadratic_and_linear():
    axes={z:np.r_[np.arange(10)/10,1-z] for z in (0.,.02,.04,.06)}
    for x in (.293,.5,.697,.7):
        for z in (.0199999,.02,.0204):
            weights=composition_weights(axes,x,z)
            assert sum(w*(2+3*xx+4*xx*xx+5*zz) for (zz,xx),w in weights)==pytest.approx(2+3*x+4*x*x+5*z,abs=2e-14)
    with pytest.raises(ValueError,match="interior X"):x_weights(axes[.02],.01)
    with pytest.raises(ValueError,match="Z source domain"):composition_weights(axes,.5,.05)
    with pytest.raises(ValueError,match="original Z"):composition_weights(axes,.5,float('nan'))


def test_local_tensor_spline_exact_cubic_and_chain_rule():
    q,t=-1.123,6.921
    qi=local_indices(q,Q0,DQ,NQ,4);ti=local_indices(t,T0,DT,NT,4)
    qs=Q0+np.array(qi)*DQ;ts=T0+np.array(ti)*DT
    x,y=np.meshgrid(qs,ts,indexing="ij")
    data=(2*x**3+3*x*y**2+4*y+5)[...,None]
    v,dq,dt,err,fd=local_spline(q,t,qi,ti,data)
    assert v[0]==pytest.approx(2*q**3+3*q*t*t+4*t+5,abs=2e-12)
    assert dq[0]==pytest.approx(6*q*q+3*t*t,abs=2e-11)
    assert dt[0]==pytest.approx(6*q*t+4,abs=2e-11)
    assert max(err)<1e-11
    assert fd<1e-7
    rho,temp=grid_state(qi[0],ti[0]);assert np.log10(rho)-2*np.log10(temp)+12==pytest.approx(qs[0],abs=1e-14)
    with pytest.raises(ValueError,match="boundary"):local_indices(Q0,Q0,DQ,NQ,4)
    with pytest.raises(ValueError,match="invalid local"):local_indices(q,Q0,DQ,NQ,3)
    with pytest.raises(ValueError,match="outside original"):grid_state(NQ,0)
    with pytest.raises(ValueError,match="out of local"):local_spline(qs[-1]+1,t,qi,ti,data)


def test_native_driver_resolved_when_path_is_bare(tmp_path,monkeypatch):
    from pathlib import Path
    from types import SimpleNamespace
    import math
    import verify_mesa_local_eos_grid as mod
    monkeypatch.chdir(tmp_path)
    driver=tmp_path/"freeeos_builder_driver"
    driver.touch()
    d=np.ones(22); d[0]=1;d[1]=1;d[2]=math.log(1e17);d[5]=math.log(100);d[8]=1e15;d[11]=1e9
    def fake_run(args,**kwargs):
        assert args==[str(driver.resolve())]
        return SimpleNamespace(returncode=0,stdout="RESULT "+" ".join(map(str,d))+"\n")
    monkeypatch.setattr(mod.subprocess,"run",fake_run)
    assert mod.source_batch(Path("./freeeos_builder_driver"),np.ones(20),[(100.,1e7)]).shape==(1,4)
