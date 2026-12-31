"""Independent quadrature and fixed-composition Helmholtz identities."""
import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import expit

from stel_evo.hydrogen import Abundances,SpectatorIsotope,evaluate
from stel_evo.coulomb_reference import (_electron_integrals,_ideal_components,_excess,
    _excess_derivatives,evaluate_hot_coulomb,excess_free_energy,invert_hot_coulomb_pressure,
    positive_pair_chemical_screen)
from stel_evo.microphysics import K_B_CGS,C_CGS,M_U_CGS
from stel_evo.ionization_reference import M_E_CGS


def comp(x=.5):
    return Abundances.from_mass_fractions({'p':x,'he4':.98-x,'c12':.006,'n14':.004,'o16':.006},
      spectators=(SpectatorIsotope('ne20',20,10,-7.04,.003,'technical control'),
                  SpectatorIsotope('fe56',56,26,-60.6,.001,'technical control')))


def independent_momentum(eta,t):
    tau=K_B_CGS*t/(M_E_CGS*C_CGS*C_CGS)
    def energy(q):return 2*q*q/(math.sqrt(1+2*tau*q*q)+1)
    def occ(q):return math.exp(-min(eta,0.))*expit(eta-energy(q))
    def deriv(q):return occ(q)*expit(energy(q)-eta)
    normalize=4/math.sqrt(math.pi)*math.exp(min(eta,0.))
    integrands=(lambda q:q*q*occ(q),lambda q:2/3*q**4*occ(q)/math.sqrt(1+2*tau*q*q),
                lambda q:q*q*energy(q)*occ(q),lambda q:q*q*deriv(q),lambda q:q*q*energy(q)*deriv(q))
    return np.array([normalize*quad(fun,0,18,epsabs=1e-13,epsrel=2e-13)[0] for fun in integrands])


def test_relativistic_ideal_momentum_quadrature():
    for eta in (-45,-20,-5,0,3,6,12):
        for t in (5e6,15e6,40e6):
            q=np.array(_electron_integrals(eta,t)[:5]);ref=independent_momentum(eta,t)
            assert np.max(np.abs(q/ref-1))<3e-12


def test_helium_coulomb_algebra_and_source_like_hot_states():
    for x in (.7,.5,.2,.05):
        a=comp(x)
        for r,t in ((1,40e6),(50,8e6),(114.186,14.6307e6),(564.157,18.8223e6),(1000,20e6)):
            q=evaluate_hot_coulomb(r,t,a,radiation=False)
            assert q.excess_free_energy_per_baryon<0 and q.excess_pressure_per_baryon<0
            assert q.excess_energy_per_baryon<0 and q.cv_erg_g_k>0 and q.gamma1>0
            assert q.helmholtz_erg_g==pytest.approx(q.internal_energy_erg_g-t*q.entropy_erg_g_k,rel=2e-12)
    a=comp()
    with pytest.raises(ValueError,match="coupling/quantum"):
        evaluate_hot_coulomb(1000,5e6,a,radiation=False)
    low=evaluate_hot_coulomb(50,5e6,a,radiation=False)
    assert invert_hot_coulomb_pressure(low.pressure_cgs,5e6,a,radiation=False)==pytest.approx(50.,rel=2e-10)
    q=evaluate_hot_coulomb(564.157,18.8223e6,a,radiation=False)
    assert invert_hot_coulomb_pressure(q.pressure_cgs,18.8223e6,a,radiation=False)==pytest.approx(564.157,rel=2e-10)
    for r in (1.,1000.):
        q=evaluate_hot_coulomb(r,15e6,a,radiation=True)
        assert invert_hot_coulomb_pressure(q.pressure_cgs,15e6,a,radiation=True)==pytest.approx(r,rel=2e-12)


def test_total_thermodynamic_identities_against_independent_finite_steps():
    a=comp();eps=1e-4
    for r,t in ((20.,10e6),(114.186,14.6307e6),(564.157,18.8223e6)):
        for rad in (False,True):
            ev=lambda rr,tt:evaluate_hot_coulomb(rr,tt,a,radiation=rad)
            q=ev(r,t)
            x=ev(r*math.exp(eps),t);y=ev(r*math.exp(-eps),t)
            u=ev(r,t*math.exp(eps));v=ev(r,t*math.exp(-eps))
            pfd=r*(x.helmholtz_erg_g-y.helmholtz_erg_g)/(2*eps)
            sfd=-(u.helmholtz_erg_g-v.helmholtz_erg_g)/(2*eps*t)
            cvfd=(u.internal_energy_erg_g-v.internal_energy_erg_g)/(2*eps*t)
            u_rho=(x.internal_energy_erg_g-y.internal_energy_erg_g)/(2*eps)
            assert pfd==pytest.approx(q.pressure_cgs,rel=2e-7)
            assert sfd==pytest.approx(q.entropy_erg_g_k,rel=2e-7)
            assert cvfd==pytest.approx(q.cv_erg_g_k,rel=2e-6)
            assert u_rho*r/q.pressure_cgs==pytest.approx(1-q.chi_t,abs=2e-7)
            assert math.log(x.pressure_cgs/y.pressure_cgs)/(2*eps)==pytest.approx(q.chi_rho,rel=2e-6)
            assert math.log(u.pressure_cgs/v.pressure_cgs)/(2*eps)==pytest.approx(q.chi_t,rel=2e-6)


def test_strict_domain_and_trace_and_positive_pairs():
    a=comp()
    for r,t in ((0.99,1e7),(1001,1e7),(100,4.99e6),(100,4.01e7)):
        with pytest.raises(ValueError):evaluate_hot_coulomb(r,t,a,radiation=False)
    with pytest.raises(ValueError):evaluate_hot_coulomb(100,1e7,a,radiation=None)
    with pytest.raises(ValueError):excess_free_energy(100,1e7,Abundances.from_mass_fractions({'p':.9},spectators=(SpectatorIsotope('ni58',58,28,-60,.1,'x'),)))
    pure=Abundances.from_mass_fractions({'p':1.})
    trace=Abundances.from_mass_fractions({'p':1.-1e-12,'he4':1e-12})
    assert excess_free_energy(100,15e6,pure)==pytest.approx(excess_free_energy(100,15e6,trace),rel=1e-11)
    h=positive_pair_chemical_screen(114.186,14.6307e6,a,pair1=(1,1),pair2=(6,12))
    assert h==pytest.approx(.2147521817464036,abs=5e-5)
    assert positive_pair_chemical_screen(114.186,14.6307e6,a,pair1=(6,12),pair2=(1,1),step=1e-6)==pytest.approx(h,abs=1e-7)
    with pytest.raises(ValueError):positive_pair_chemical_screen(114.186,14.6307e6,a,pair1=(-1,1),pair2=(1,1))
    with pytest.raises(ValueError):evaluate(100,15e6,a,screening='research_coulomb')
