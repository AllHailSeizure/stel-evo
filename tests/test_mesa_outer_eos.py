import math,sys
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from verify_mesa_outer_eos import numerical_point,physical_fd,raw_source_batch,CRAD,CGAS,FD_H,Q0,DQ,NQ,T0,DT,NT,local_indices,LAYER_COUNT,NODE_COUNT

K=1.25e8

def ideal(rho,t):
    pg=rho*K*t;pr=CRAD*t**4/3;p=pg+pr;eg=1.5*K*t;er=3*pr/rho;e=eg+er;sg=1e9+K*(1.5*math.log(t/1e6)-math.log(rho));sr=4*pr/(rho*t);s=sg+sr;cv=(eg+4*er)/t;cr=pg/p;ct=(pg+4*pr)/p;cp=cv+p*ct*ct/(rho*t*cr);gamma=cr+ct*ct*p/(rho*t*cv);ad=p*ct/(rho*t*cr*cp)
    return dict(pressure=p,pgas=pg,energy=e,entropy=s,chi_rho=cr,chi_t=ct,rho=rho,rho_dlogrho=1.,rho_dlogt=0.,cv=cv,cp=cp,energy_dlogrho=-er,entropy_dlogrho=-K-sr,entropy_dlogt=cv,gamma1=gamma,nabla_ad=ad,mu=CGAS/K)


def test_ideal_gas_radiation_local_derivatives():
    rho=.01;t=2e6;a=ideal(rho,t);v=np.array([math.log(a['pgas']),math.log(a['energy']),math.log(a['entropy']),a['mu']]);dr=np.array([1.,a['energy_dlogrho']/a['energy'],a['entropy_dlogrho']/a['entropy'],0.]);dt=np.array([1.,a['cv']*t/a['energy'],a['entropy_dlogt']/a['entropy'],0.]);calc,ident=numerical_point(v,dr*math.log(10),(2*dr+dt)*math.log(10),rho,t)
    assert max(ident.values())<1e-12
    assert calc['pressure']==pytest.approx(a['pressure'],rel=1e-13)
    assert calc['cv']==pytest.approx(a['cv'],rel=1e-13)
    assert calc['grada']==pytest.approx(a['nabla_ad'],rel=1e-13)
    assert calc['entropy']==pytest.approx(a['entropy']/CGAS,rel=1e-13)


def test_independent_physical_fd_and_axis_rejection():
    r=.01;t=2e6;q={k:ideal(r*math.exp(a*FD_H),t*math.exp(b*FD_H)) for k,a,b in [('center',0,0),('rp',1,0),('rm',-1,0),('tp',0,1),('tm',0,-1)]}
    assert max(physical_fd(q,r,t).values())<1e-8
    assert LAYER_COUNT==560 and NODE_COUNT==27284
    with pytest.raises(ValueError):local_indices(Q0,Q0,DQ,NQ,6)
    with pytest.raises(ValueError):local_indices(T0+DT*(NT-1),T0,DT,NT,6)


def row(i,r,t,invalid=False):
    p=ideal(r,t);a=np.zeros(22);a[0]=i;a[1]=-1 if invalid else 1;a[2]=math.log(p['pressure']);a[3]=p['chi_rho'];a[4]=p['chi_t'];a[5]=math.log(r);a[6]=1;a[8]=p['energy'];a[9]=p['energy_dlogrho'];a[10]=p['cv']*t;a[11]=p['entropy'];a[12]=p['entropy_dlogrho'];a[13]=p['entropy_dlogt'];a[14]=p['gamma1'];a[17]=p['nabla_ad'];a[18]=1/p['mu'];a[19]=1;a[21]=p['cp']
    return 'RESULT '+' '.join(f'{v:.17g}' for v in a)


def test_native_batch_does_not_hide_rejected_or_missing_cells(monkeypatch):
    r=.01;t=2e6;eps=np.ones(20);request={i:(r,t,eps) for i in range(3)}
    monkeypatch.setattr('verify_mesa_outer_eos.subprocess.run',lambda *a,**k:SimpleNamespace(returncode=0,stdout=row(1,r,t)+'\n'+row(2,r,t,True)+'\n'))
    out=raw_source_batch('fake',request)
    assert 'table' in out[0] and 'rejection' in out[1] and 'missing' in out[2]['rejection']
    monkeypatch.setattr('verify_mesa_outer_eos.subprocess.run',lambda *a,**k:SimpleNamespace(returncode=0,stdout='RESULT 1\n'))
    assert all('rejection' in q for q in raw_source_batch('fake',request).values())
