"""Offline fake EOS / analytic equal-mass mixing controls only."""
import math
import numpy as np
import pytest
from scipy.integrate import solve_ivp
from stel_evo.hydrogen import Abundances,A,Z,SPECIES
from verify_native_mixed_pp import P,D,H3,H4,bare_rates,fluxes
from verify_native_mixed_two_cell import TwoCell,analytic_exchange,mixed_initial,independent_cell_ledgers,global_error_metrics,RTOL,ATOL,QUAD_COUNTS

R=1e8
CV=1.5*R
CP=CV+R

class FakeEOS:
    def point(self,rho,temp,ab):
        return dict(energy=CV*temp+1e13*ab.Y[P],cv=CV,pressure=R*rho*temp,atomic_factor=1.,atomic_density=rho,native=dict(chi_rho=1.,chi_t=1.,cp=CP,energy_dlogrho=0.))


def base():return Abundances.from_mass_fractions({'p':.7,'he3':.00001,'he4':.27999,'c12':.02})


def test_analytic_equal_mass_exchange_conserves_every_species_and_enthalpy():
    y=np.array([[.2,.8],[.4,.6]]);out=analytic_exchange(y,1.)
    np.testing.assert_allclose(out.sum(axis=0),y.sum(axis=0),rtol=0,atol=1e-16)
    np.testing.assert_allclose(out[0]-out[1],(y[0]-y[1])*math.exp(-2.),rtol=1e-14)
    h=np.array([3e15,4e15]);h1=analytic_exchange(h,1.)
    assert h1.sum()==pytest.approx(h.sum(),rel=1e-15)
    assert h1[0]-h1[1]==pytest.approx((h[0]-h[1])*math.exp(-2),rel=1e-14)


def test_symmetric_initial_species_and_separate_bare_D_seed():
    a,b=[mixed_initial(base(),1.5e7,s) for s in (1,-1)]
    np.testing.assert_allclose(np.asarray(a.X)+np.asarray(b.X),2*np.asarray(base().X),rtol=0,atol=1e-15)
    for sign,c in zip((1,-1),(a,b)):
        t=1.5e7*math.exp(sign*.001);f=fluxes(100.,bare_rates(t),c.Y)
        assert c.Y[D]>0 and f[0]==pytest.approx(f[1],rel=1e-14)
        assert c.X[SPECIES.index('c12')]==base().X[SPECIES.index('c12')]


def test_fake_pure_exchange_ODE_matches_exact_and_independent_ledgers():
    zone=TwoCell(100.,1.5e7,base(),FakeEOS());zero=np.zeros(14)
    q0=zone.thermal(zero,False)
    np.testing.assert_array_equal(q0['mix'][0],-q0['mix'][1]);assert q0['mix_h'][0]==-q0['mix_h'][1]
    sol=solve_ivp(lambda t,s:zone.rhs(t,s,False),(0.,1.),zero,method='BDF',rtol=RTOL,atol=ATOL,max_step=.125,dense_output=True)
    assert sol.success
    accepted=[zone.ledger(s,False) for s in sol.y.T];end=accepted[-1];y=analytic_exchange(zone.y0,1.);h=analytic_exchange(zone.h0,1.)
    np.testing.assert_allclose(end['y'],y,rtol=1e-7,atol=1e-12)
    np.testing.assert_allclose(end['h'],h,rtol=1e-9)
    assert max(global_error_metrics(accepted)[k] for k in ('baryon','charge','species'))<=1e-12
    ext=zone.quadrature(sol,QUAD_COUNTS[1],False);ledger=independent_cell_ledgers(zone,end,ext)
    assert max(ledger['species_abs'],ledger['charge_abs'])<1e-12
    assert max(ledger['energy_relative'],ledger['enthalpy_relative'])<1e-6
    assert ledger['mix_species_antisym_abs']==0. and ledger['mix_enthalpy_antisym_abs']==0.
    assert np.all(end['ext']==0.)


def test_two_cell_RHS_nuclear_plus_mixing_global_charge_identity():
    zone=TwoCell(100.,1.5e7,base(),FakeEOS());q=zone.thermal(np.zeros(14),True)
    r=zone.rhs(0.,np.zeros(14),True).reshape(2,7)
    # Recover instantaneous full active molar derivative independently from
    # the scaled log D, He3, He4 and baryon conservation coordinates.
    dy=[]
    from verify_native_mixed_two_cell import Y_SCALE,DURATION
    for i in range(2):
        d=np.zeros_like(zone.y0[i]);d[D]=r[i,0]*q['y'][i,D];d[H3]=r[i,1]*Y_SCALE;d[H4]=r[i,2]*Y_SCALE;d[P]=-2*d[D]-3*d[H3]-4*d[H4];dy.append(d)
    assert abs(float(Z@np.sum(dy,axis=0))+DURATION*sum(q['flux'][:,0]))<1e-12
    assert max(abs(A@d) for d in dy)<1e-12


def test_observational_native_counters_preserve_exact_underlying_cache(monkeypatch):
    from verify_native_mixed_pp import NativeEOS
    from verify_native_mixed_two_cell import MeasuredNativeEOS
    def init(self,driver):self.calls=0;self.cache={}
    def point(self,rho,temp,ab):
        key=(rho,temp)
        if key not in self.cache:self.calls+=1;self.cache[key]={'energy':rho+temp}
        return self.cache[key]
    monkeypatch.setattr(NativeEOS,'__init__',init);monkeypatch.setattr(NativeEOS,'point',point)
    eos=MeasuredNativeEOS('fake');a=eos.point(1.,2.,None);b=eos.point(1.,2.,None);c=eos.point(2.,2.,None)
    assert a is b and c=={'energy':4.}
    assert (eos.calls,eos.point_requests,eos.exact_cache_hits)==(2,3,1)
