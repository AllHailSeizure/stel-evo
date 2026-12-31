import math,sys
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pytest
from scipy.interpolate import CubicSpline,make_interp_spline
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from verify_mesa_outer_opacity import anchored_indices,steffen,low_independent_table,blend_weights,OuterConductivity,high_native,DIFF_TOL


def test_anchored_source_windows_do_not_extrapolate():
    a=np.arange(37,dtype=float)
    assert anchored_indices(a,.01,8)==tuple(range(18))
    assert anchored_indices(a,35.99,8)==tuple(range(19,37))
    with pytest.raises(ValueError):anchored_indices(a,0,8)
    with pytest.raises(ValueError):anchored_indices(a,36.1,8)


def test_steffen_bounded_and_exact_linear():
    x=np.array([1,2,4,5.],dtype=np.float32);p=steffen(x,2*x+1)
    assert np.max(abs(p(np.linspace(1,5,100))-(2*np.linspace(1,5,100)+1)))<1e-12
    y=np.array([0,5,-2,3.],dtype=np.float32);p=steffen(x,y)
    for i in range(3):
        z=p(np.linspace(x[i],x[i+1],100));assert np.min(z)>=min(y[i],y[i+1])-1e-10 and np.max(z)<=max(y[i],y[i+1])+1e-10
    rs=np.linspace(-8,1,19);ts=np.linspace(2.7,4.5,85);a=0.1*rs[None,:]+.2*ts[:,None];f=low_independent_table(a,rs,ts)
    assert f(-.2,3.8)==pytest.approx(.1*(-.2)+.2*3.8,abs=DIFF_TOL)


def test_original_blend_fraction_and_whole_derivative():
    for t in [3.8001,3.83,3.8799]:
        w,dw=blend_weights(t);h=1e-6;fd=(blend_weights(t+h)[0]-blend_weights(t-h)[0])/(2*h)
        assert 0<w<1 and abs(fd-dw)<DIFF_TOL
    assert blend_weights(3.7)==(0.,0.) and blend_weights(3.9)==(1.,0.)


def test_conditional_source_clip_retains_actual_density_and_explicit_flag():
    c=OuterConductivity.__new__(OuterConductivity);c.r=np.array([-6.,-5.,-4.,-3.]);c.t=np.array([3.,4.,5.,6.]);c.z=np.log10([1.,2.]);a=np.full((2,4,4),3.);c.spline=CubicSpline(c.r,a,axis=1,bc_type='clamped');c.independent=make_interp_spline(c.t,a,axis=2,bc_type='clamped')
    x=c.evaluate_outer(-6.5,3.8,1.1);y=c.evaluate_outer(-6.0,3.8,1.1)
    assert x['clipped'] and not y['clipped'] and x['table_logrho']==-6.
    assert x['pot']/y['pot']==pytest.approx(math.sqrt(10),rel=1e-12)
    h=1e-5;fd=(math.log10(c.evaluate_outer(-6.5+h,3.8,1.1)['cond'])-math.log10(c.evaluate_outer(-6.5-h,3.8,1.1)['cond']))/(2*h)
    assert abs(fd-x['dr'])<DIFF_TOL


def test_old_high_native_bad_source_cells_are_rejected(monkeypatch):
    monkeypatch.setattr('verify_mesa_outer_opacity.subprocess.run',lambda *a,**k:SimpleNamespace(returncode=0,stdout='RESULT 1 1.2345 1.2345 1.234\nRESULT 2 9.999 9.999 9.999\n'))
    r=high_native('fake','raw',.7,[(0.,4.),(1.,4.)]);assert 'value' in r[0] and 'rejection' in r[1]
