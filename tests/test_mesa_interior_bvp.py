import sys,math
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from verify_mesa_interior_bvp import colored_jacobian,masks,volume_difference,cumsum_exact,regular_lane_emden,independent_polytrope,gradients,G


def test_sparse_colored_jacobian_matches_uncolored_local_manufactured():
    n=5;z=np.linspace(.1,1.3,3*n);h=np.full(3*n,1e-6)
    def f(x):
        r=np.zeros(3*n)
        for i in range(3*n):
            for j in masks(n,i):r[j]+=math.sin(x[i]*(1+j*.01))+.5*x[i]**2
        return r
    a=colored_jacobian(f,z,h,n).toarray();b=[]
    for i in range(3*n):
        v=z.copy();w=z.copy();v[i]+=h[i];w[i]-=h[i];b.append((f(v)-f(w))/(2*h[i]))
    assert np.max(abs(a-np.array(b).T))<1e-9


def test_regular_center_outer_mass_and_flux_integrals():
    dm=np.array([1.,2.,3.,.5]);rho=np.array([2.,2.,1.,.5]);V=cumsum_exact(dm/rho)
    assert np.allclose(volume_difference(np.log(V)),dm/rho,rtol=1e-14)
    heat=np.array([1.,2.,3.,4.]);L=cumsum_exact(dm*heat);assert L[-1]==math.fsum(dm*heat)
    # Fixed manufactured regular positive face states. Radiative stability,
    # no singular center sampled; independent flux expression parity.
    m=cumsum_exact(dm)*1e30;r=(3*V*1e30/(4*math.pi))**(1/3)
    f={k:np.full(4,v) for k,v in {'P':1e15,'T':2e6,'rho':1.,'cp':2e8,'ct':1.,'cr':1.,'ad':.4,'k':.3}.items()}
    a=gradients(f,m,r,L*1e28);b=gradients(f,m,r,L*1e28,independent=True)
    assert np.allclose(a['grad'],b['grad'],rtol=1e-12) and np.all(a['flux_rad']+a['flux_conv']==1)


def test_independent_polytrope_boundary_no_archive_seed():
    end,mu,_,_=regular_lane_emden();assert 3.65<end<3.66 and 2.71<mu<2.72
    M=1e30;rho,P,meta=independent_polytrope(1e12,.1,M,np.array([.1*M,.5*M,.9*M]))
    assert np.all(np.diff(rho)<0) and np.all(np.diff(P)<0) and abs(meta['boundary_mass_relative'])<1e-8


def test_manufactured_interior_one_sided_boundary_residual_independent():
    from types import SimpleNamespace
    from verify_mesa_interior_bvp import physical_residual,C,CRAD
    dm=np.array([1e27,2e27,1e27]);rho=np.full(3,1e3);V=cumsum_exact(dm/rho);r=(3*V/(4*math.pi))**(1/3);m=cumsum_exact(dm);L=cumsum_exact(dm*10.);w=dm[1:]/(dm[:-1]+dm[1:]);dmm=np.r_[.5*(dm[:-1]+dm[1:]),.5*dm[-1]]
    mesh=SimpleNamespace(dm=dm,m=m,L=L,w=w,dmm=dmm)
    hydro=-G*m*dmm/(4*math.pi*r**4);P=np.empty(3);T=np.empty(3);Pb=1e16;Tb=2e6;P[-1]=Pb-hydro[-1];grad=.2
    for i in (1,0):P[i]=P[i+1]-hydro[i]
    Pf=np.r_[w*P[:-1]+(1-w)*P[1:],Pb];x=grad*hydro/Pf;T[-1]=Tb*(1-x[-1])
    for i in (1,0):T[i]=T[i+1]*(1-x[i]*(1-w[i]))/(1+x[i]*w[i])
    Tf=np.r_[w*T[:-1]+(1-w)*T[1:],Tb];kf=grad*16*math.pi*CRAD*C*G*m*Tf**4/(3*L*Pf);k=np.empty(3);k[-1]=kf[-1]
    for i in (1,0):k[i]=(kf[i]-(1-w[i])*k[i+1])/w[i]
    assert min(k)>0
    state={'P':P,'T':T,'rho':rho,'k':k,'cp':np.full(3,2e8),'ct':np.ones(3),'cr':np.ones(3),'ad':np.full(3,.4)}
    b={'P':Pb,'T':Tb,'rho':1e3,'k':kf[-1],'cp':2e8,'ct':1.,'cr':1.,'ad':.4}
    a,g=physical_residual(mesh,state,b,np.log(V));z,_=physical_residual(mesh,state,b,np.log(V),independent=True)
    assert np.max(abs(a))<1e-10 and np.max(abs(z))<1e-10 and np.allclose(g['grad'],grad,rtol=1e-12)
    bad=b|{'T':Tb*.9999};e,_=physical_residual(mesh,state,bad,np.log(V));assert abs(e[-1])>1e-3


def test_small_manufactured_sparse_newton_converges_from_perturbed_state():
    from types import SimpleNamespace
    from verify_mesa_interior_bvp import Solver,C,CRAD,RESID
    n=3;dm=np.array([1e27,2e27,1e27]);rho=np.full(n,1e3);V=cumsum_exact(dm/rho);r=(3*V/(4*math.pi))**(1/3);m=cumsum_exact(dm);L=cumsum_exact(dm*10.);w=dm[1:]/(dm[:-1]+dm[1:]);dmm=np.r_[.5*(dm[:-1]+dm[1:]),.5*dm[-1]]
    mesh=SimpleNamespace(dm=dm,m=m,L=L,w=w,dmm=dmm,N=n,parent=np.arange(n));hyd=-G*m*dmm/(4*math.pi*r**4);P=np.empty(n);T=np.empty(n);Pb=1e16;Tb=2e6;P[-1]=Pb-hyd[-1];grad=.2
    for i in (1,0):P[i]=P[i+1]-hyd[i]
    Pf=np.r_[w*P[:-1]+(1-w)*P[1:],Pb];x=grad*hyd/Pf;T[-1]=Tb*(1-x[-1])
    for i in (1,0):T[i]=T[i+1]*(1-x[i]*(1-w[i]))/(1+x[i]*w[i])
    Tf=np.r_[w*T[:-1]+(1-w)*T[1:],Tb];kf=grad*16*math.pi*CRAD*C*G*m*Tf**4/(3*L*Pf);k=np.empty(3);k[-1]=kf[-1]
    for i in (1,0):k[i]=(kf[i]-(1-w[i])*k[i+1])/w[i]
    class SyntheticCell:
        def __init__(self,p,t,den,kap):
            self.K=p/(den*t);self.k=kap;self.case={'q0':math.log10(den)-2*math.log10(t)+12,'t0':math.log10(t)}
        def eval(self,q,t):
            from verify_mesa_interior_cache import valid_box
            if not valid_box(q,t,self.case['q0'],self.case['t0']):raise ValueError('synthetic strict domain')
            e={'pressure':self.K*10**(q+2*t-12)*10**t,'cv':1.5*self.K,'cp':2.5*self.K,'grada':.4,'chi_rho':1.,'chi_t':1.}
            return e,{'identity':0.},{'effective':self.k},None,None
    cells={i:SyntheticCell(P[i],T[i],rho[i],k[i]) for i in range(n)};bc={'P':Pb,'T':Tb,'rho':1e3,'k':kf[-1],'cp':2.5*Pb/(1e3*Tb),'ct':1.,'cr':1.,'ad':.4}
    q=np.array([cells[i].case['q0'] for i in range(n)]);t=np.log10(T);y=np.r_[q,t,np.log(V)]
    perturb=np.array([1e-5,-2e-5,1e-5,2e-5,-1e-5,1e-5,1e-5,-2e-5,1e-5]);s=Solver(mesh,cells,bc);r,out=s.solve(y+perturb)
    assert r['qualified'] and r['history'][-1]['max_residual']<=RESID
    assert np.max(abs(out-y))<1e-5
