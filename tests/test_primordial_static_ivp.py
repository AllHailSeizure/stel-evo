"""Offline arithmetic and fail-closed controls; not native-source evidence."""
import math

import numpy as np
import pytest

from verify_primordial_static_sphere import SourceGrid
from verify_primordial_ivp import PC,TC,PB,EPS,state


def analytic_grid():
    lt=np.linspace(4.,6.,5)
    lr=np.linspace(-2.,0.,5)
    q=np.empty((len(lt),len(lr),len(SourceGrid.names)))
    for i,t in enumerate(lt):
        for j,r in enumerate(lr):
            rho=10**(r+3*t-18);temp=10**t
            q[i,j]=(1e8*rho*temp,1.5e8*temp,2e8,5/3,.4)
    return lt,lr,q


def test_log_pressure_inversion_and_strict_source_boundaries():
    lt,lr,a=analytic_grid()
    grid=SourceGrid(lt,lr,a)
    t=10**4.35;rho=10**(-1.34+3*4.35-18)
    p=1e8*rho*t
    q=grid.local(p,t)
    assert q["rho"]==pytest.approx(rho,rel=1e-13)
    assert q["gamma1"]==pytest.approx(5/3)
    assert q["nabla_ad"]==pytest.approx(.4)
    with pytest.raises(ValueError):grid.local(p*1e3,t)
    with pytest.raises(ValueError):grid.local(p,t*1e3)
    a[0:2,1:3]=np.nan
    with pytest.raises(ValueError):SourceGrid(lt,lr,a).local(p,t)


def test_transport_rejects_invalid_opacity():
    lt,lr,a=analytic_grid()
    grid=SourceGrid(lt,lr,a)
    t=10**4.35;rho=10**(-1.34+3*4.35-18);p=1e8*rho*t
    with pytest.raises(ValueError,match="opacity"):state(grid,lambda r,t:math.nan,p,t)
    _,rad,gradient=state(grid,lambda r,t:1e8,p,t)
    assert rad>gradient==pytest.approx(.4)
    assert (PC,TC,PB,EPS)==(3.5565361686099453e9,200000.,23720.694582993085,1.)
