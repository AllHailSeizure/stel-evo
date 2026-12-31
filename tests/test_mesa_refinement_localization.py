import math,sys
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from verify_mesa_refinement_localization import monotonic_margins,local_caps,violations,MARGIN_FRACTION


def test_exact_signed_margin_localization_left_and_boundary():
    n=3;v=np.log([1.,2.,3.]);s={'P':np.array([10.,9.,8.]),'T':np.array([5.,4.9999999,4.9999998]),'cr':np.ones(n),'ct':np.ones(n)};b={'P':7.,'T':4.9999997};base=monotonic_margins(v,s,b)
    assert all(np.all(x>0) for x in base.values())
    h=np.full(3*n,1e-6);cap=local_caps(base,s,h,n);assert cap[n]==pytest.approx(MARGIN_FRACTION*base['temperature'][0]/math.log(10));assert np.all(cap[n:2*n]<h[n:2*n])
    trial=s|{'T':s['T']*np.array([1.,10**1e-6,1.])};m=monotonic_margins(v,trial,b);mesh=SimpleNamespace(N=n,parent=np.array([777,777,776]),m=np.array([1.,2.,3.]));y=np.r_[np.zeros(n),np.log10(s['T']),v];z=y.copy();z[n+1]+=1e-6
    out=violations(base,m,mesh,y,z,h,[n+1]);assert len(out)==1 and out[0]['field']=='temperature' and out[0]['inner_cell']==0 and out[0]['trial_log_margin']<0 and out[0]['perturbed_columns'][0]['field']=='t'
    bad=monotonic_margins(v,s,b|{'T':s['T'][-1]*1.001});out=violations(base,bad,mesh,y,y,h,[]);assert out[0]['outer_boundary']
