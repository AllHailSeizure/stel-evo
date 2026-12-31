import sys
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from verify_ferguson_outer_diagnostic import independent_coords,diagnostic_batch


def test_diagnostic_is_observational_and_rejects_invalid_interval(monkeypatch):
    rs=np.linspace(-8,1,19);ts=np.linspace(2.7,4.5,85);raw=.1*rs[None,:]+.2*ts[:,None];rf=rs.astype(np.float32);tf=ts.astype(np.float32);r=0.;t=3.8;lr,lt=independent_coords(r,t,rf,tf);ix=int(np.searchsorted(rf,lr,side='right'))-1;iy=int(np.searchsorted(tf,lt,side='right'))-1;lo=iy-1;rv=np.array(.2*tf[lo:lo+4],dtype=np.float32);vv=np.float32(rv[iy-lo]+np.float32(lt-tf[iy])*np.float32(.2));fmt=float(format(float(vv),'.3f'));coeff=[float(rv[iy-lo]),.2,0.,0.]
    def line(ix):return 'RESULT '+' '.join(str(float(k)) for k in (1,vv,fmt,lr,lt,ix+1,iy+1,lo+1,*rv,*coeff))
    monkeypatch.setattr('verify_ferguson_outer_diagnostic.subprocess.run',lambda *a,**k:SimpleNamespace(returncode=0,stdout=line(ix)))
    q=diagnostic_batch('fake',raw,rs,ts,[(r,t)])[0]
    assert q['original']['value']==fmt and q['coordinate_delta']==[0.,0.]
    assert q['same_coordinates_error']<1e-6 and q['native_polynomial_float64_error']<1e-6
    monkeypatch.setattr('verify_ferguson_outer_diagnostic.subprocess.run',lambda *a,**k:SimpleNamespace(returncode=0,stdout=line(ix-1)))
    with pytest.raises(ValueError,match='interval indices differ'):diagnostic_batch('fake',raw,rs,ts,[(r,t)])
