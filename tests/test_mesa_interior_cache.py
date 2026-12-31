import sys
from pathlib import Path
import numpy as np
import pytest
from scipy.interpolate import CubicSpline
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from verify_mesa_interior_cache import Tensor,ClampedTensor,valid_box,qp_to_R,qp_to_rho


def test_tensor_exact_polynomial_and_strict_support():
    x=np.linspace(-1,1,6);y=np.linspace(3,5,7);a=x[:,None];b=y[None,:];z=a*a*b+2*a*b*b+3
    f=Tensor(x,y,z);q=.234;t=4.08;v,dx,dy=f.eval(q,t)
    assert v[0]==pytest.approx(q*q*t+2*q*t*t+3,rel=1e-12)
    assert dx[0]==pytest.approx(2*q*t+2*t*t,rel=1e-12)
    assert dy[0]==pytest.approx(q*q+4*q*t,rel=1e-12)
    with pytest.raises(ValueError):f.eval(x[0],t)
    with pytest.raises(ValueError):f.eval(2.,t)


def test_clamped_tensor_matches_independent_axis_orders():
    x=np.linspace(-2,2,9);y=np.linspace(3,8,8);a=x[:,None];b=y[None,:];data=np.asarray([np.sin(a+b),np.cos(a*b),a*a+b*b]);s=ClampedTensor(x,y,data);q=.14;t=4.18
    v,dq,dt=s.eval(q,t);r=CubicSpline(x,data,axis=1,bc_type='clamped');tref=CubicSpline(y,r(q),axis=1,bc_type='clamped');qref=CubicSpline(y,r(q,1),axis=1,bc_type='clamped')
    assert np.allclose(v,tref(t),rtol=1e-12,atol=1e-12)
    assert np.allclose(dq,qref(t),rtol=1e-12,atol=1e-12)
    assert np.allclose(dt,tref(t,1),rtol=1e-12,atol=1e-12)
    with pytest.raises(ValueError):s.eval(x[-1]+1,t)


def test_frozen_box_high_boundary_and_coordinates():
    q=-2;t=3.881
    assert valid_box(q,t,q,t)
    assert not valid_box(q,t-.005,q,t)
    assert not valid_box(q+.04,t,q,t)
    assert qp_to_R(q,t)==pytest.approx(qp_to_rho(q,t)-3*t+18)
