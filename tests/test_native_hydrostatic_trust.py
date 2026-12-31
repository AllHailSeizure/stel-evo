import sys
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from verify_native_hydrostatic_trust import trust_region,ROOT_CAP
from verify_native_hydrostatic_heating import solve_hybr


def test_independent_trust_root_matches_hybr_and_counts_calls():
    calls=[]
    def f(x):
        calls.append(x.copy());return np.array([np.exp(x[0])+x[1]-2.2,x[0]**2+2*x[1]-1.1])
    a=solve_hybr(f,np.array([.25,.5]));calls.clear();b=trust_region(f,np.array([.25,.5]));assert a.success and b.success
    assert np.max(abs(a.x-b.x))<1e-8
    assert b.nfev==len(calls) and b.nfev<=ROOT_CAP
    assert len(b.r)==3 and np.max(abs(b.fun))<1e-8


def test_cap_counts_jacobian_residuals(monkeypatch):
    import verify_native_hydrostatic_trust as m
    monkeypatch.setattr(m,'ROOT_CAP',3)
    with pytest.raises(ValueError,match='frozen nonlinear residual call cap'):
        trust_region(lambda x:x-1,np.zeros(3))

@pytest.mark.parametrize('method',['BE','EM'])
def test_trust_full_offline_coupled_step(monkeypatch,method):
    from functools import partial
    import verify_native_hydrostatic_heating as heat
    from runpy import run_path
    offline_step=run_path(str(Path(__file__).with_name("test_native_hydrostatic_heating.py")))["test_offline_full_coupled_thermal_gravity_step"]
    monkeypatch.setattr(heat,'HydroHeat',partial(heat.HydroHeat,nonlinear_solver=trust_region))
    offline_step(monkeypatch,method)


def test_partial_comparisons_never_compare_rejected_endpoint(monkeypatch):
    import verify_native_hydrostatic_trust as m
    monkeypatch.setattr(m,"compare",lambda a,b:{"proxy":a["i"]+b["i"]})
    r=[{"i":i,"qualified":i!=4} for i in range(7)]
    d=m.partial_comparisons(r)
    assert "space_fine" not in d and len(d)==5 and d["method_fine"]=={"proxy":8}
