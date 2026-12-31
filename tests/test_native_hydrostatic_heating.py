import sys,math
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from verify_native_hydrostatic_heating import exact_d_update,work,composition,CASES,scaled_error
from verify_native_hydrostatic_shells import gravity
from stel_evo.hydrogen import Abundances,A,Z,SPECIES
from verify_native_mixed_pp import P,D,H3,H4,S

@pytest.mark.parametrize('method',['BE','EM'])
def test_positive_stiff_d_update(method):
    old=1e-18;prod=1e-16;lam=37.;dt=1e11
    y=exact_d_update(old,prod,lam,dt,method)
    assert y>0 and abs(y/(prod/lam)-1)<1e-10
    assert exact_d_update(old,prod,lam,1e-15,method)==pytest.approx(old,rel=1e-10)
    with pytest.raises(ValueError):exact_d_update(-old,prod,lam,dt,method)

@pytest.mark.parametrize('n',[3,6,12])
def test_nonlinear_exact_shell_path_gravity_work(n):
    a=np.exp(np.linspace(.01,-.01,n))/n;b=a*np.exp(np.linspace(-.001,.002,n));P=3;V=5;E=7
    w=work(a,b,P,V,E,8);wi=work(a,b,P,V,E,16,True)
    expected=P*V*sum(b-a)+E*(gravity(b)[0]-gravity(a)[0])
    assert max(abs(w-wi))<1e-12
    assert abs(sum(w)-expected)<1e-12
    assert np.max(abs(work(b,a,P,V,E,8)+w))<1e-12


def test_exact_pp_i_extent_baryon_charge_and_d_ledger():
    x=np.zeros(len(A));x[[P,D,H3,H4]]=[.5-2e-18,2e-18,1e-4,.4999];a=Abundances(tuple(x));b,e=composition(a,1e-7,2e-8,2e-18)
    assert abs(A@b.Y-1)<1e-15
    assert abs(Z@(b.Y-a.Y)+e[0])<1e-15
    assert abs(b.Y[D]-2e-18)<1e-32
    assert np.max(abs((b.Y-a.Y)-S@e))<1e-15


def test_frozen_cases_and_absolute_change_floors():
    assert CASES==(('BE',3,4),('BE',3,8),('BE',3,16),('BE',6,8),('BE',12,8),('EM',3,8),('EM',3,16))
    assert scaled_error(0.,1e-16,1e-12)==1e-4

@pytest.mark.parametrize('method',['BE','EM'])
def test_offline_full_coupled_thermal_gravity_step(monkeypatch,method):
    import verify_native_hydrostatic_heating as heat
    import verify_native_hydrostatic_shells as shells
    from verify_native_mixed_pp import equilibrium_seed
    k=1.125e8;rho=117.8;temp=14.726e6
    x=np.zeros(len(A));x[[P,H3,H4]]=[.4768,1.83e-5,1-.4768-1.83e-5];ab=equilibrium_seed(Abundances(tuple(x)),temp)
    class Eos:
        calls=0
        cap=5000
        def point(self,r,t,a):return dict(pressure=r*k*t,energy=1.5*k*t,cv=1.5*k)
    class Analytic:
        def __init__(self,driver,rho,temp,ab):
            self.eos=Eos();self.rho=rho;self.temp=temp;self.pext=rho*k*temp;self.e0=1.5*k*temp;self.v0=shells.TOTAL_MASS/rho;self.r0=(3*self.v0/(4*math.pi))**(1/3);self.egrav=shells.G*shells.TOTAL_MASS**2/self.r0;self.beta=self.egrav/(self.v0*self.pext);self.p0={'native':{'gamma1':5/3}};self.max_entropy_error=0.
        def isentrope(self,z,independent=False):return dict(z=z,t=2*z/3,p=np.exp(5*z/3),e=np.exp(2*z/3),gamma=5/3,entropy_error=0.)
    monkeypatch.setattr(shells,'FixedEntropy',Analytic);monkeypatch.setattr(heat,'FixedEntropy',Analytic)
    seed=shells.shell_control(None,rho,temp,ab,3);assert seed['qualified'],seed
    s=heat.HydroHeat(None,rho,temp,ab,3,method,8,seed);s.step()
    assert len(s.path)==1
    assert s.maxima['energy']<=heat.ENERGY_TOL
    assert s.maxima['gravity_work']<=heat.WORK_TOL
    assert np.sum(np.exp(-s.z)/s.n)>sum(s.v0)
