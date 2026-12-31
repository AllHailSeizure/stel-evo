"""Independent local thermodynamic identities for the nonproduction EOS."""
import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import expit

from stel_evo.microphysics import M_U_CGS,K_B_CGS,A_RAD_CGS
from stel_evo.ionization_reference import (
    H_CGS,M_E_CGS,EV_ERG,H_ION_EV,HE1_ION_EV,HE2_ION_EV,
    _fermi_integrals,evaluate_ideal_hhe,
)
from verify_ideal_hhe_reference import compare_mesa_eos,parse_mesa_eos


def model(r,t,x,mode="equilibrium",rad=True):
    return evaluate_ideal_hhe(r,t,x,1-x,radiation=rad,ionization_mode=mode)


@pytest.mark.parametrize("eta",[-25.,-5.,0.,3.,10.])
def test_fermi_integral_normalization_and_derivative(eta):
    actual=_fermi_integrals(eta)
    direct=[quad(lambda z:z**j*expit(eta-z),0,np.inf,
                 epsabs=0,epsrel=3e-11,limit=300)[0]/math.gamma(j+1)
            for j in (-.5,.5,1.5)]
    np.testing.assert_allclose(actual,direct,rtol=2e-10,atol=0)
    plus=_fermi_integrals(eta+1e-5)
    minus=_fermi_integrals(eta-1e-5)
    assert (plus[1]-minus[1])/2e-5==pytest.approx(actual[0],rel=2e-9)
    assert (plus[2]-minus[2])/2e-5==pytest.approx(actual[1],rel=2e-9)


def test_dilute_classical_saha_independent_charge_equation():
    rho,t=1e-9,1e4
    lam=H_CGS/math.sqrt(2*math.pi*M_E_CGS*K_B_CGS*t)
    k_h=math.exp(-H_ION_EV*EV_ERG/(K_B_CGS*t))/lam**3
    nh=rho/M_U_CGS
    expected=2/(1+math.sqrt(1+4*nh/k_h))
    h=model(rho,t,1.)
    assert h.electron_fraction==pytest.approx(expected,rel=2e-8)
    # Mixed H/He, electron number density direct root from classical Saha
    # ratios instead of the production chemical-potential/Fermi root.
    rho,t,x=1e-8,3e4,.7
    nb=rho/M_U_CGS
    lam=H_CGS/math.sqrt(2*math.pi*M_E_CGS*K_B_CGS*t)
    k_h=math.exp(-H_ION_EV*EV_ERG/(K_B_CGS*t))/lam**3
    k_1=4*math.exp(-HE1_ION_EV*EV_ERG/(K_B_CGS*t))/lam**3
    k_2=math.exp(-HE2_ION_EV*EV_ERG/(K_B_CGS*t))/lam**3
    def neutrality(ye):
        ne=nb*ye
        h_plus=k_h/(ne+k_h)
        ii=k_1/ne
        iii=ii*k_2/ne
        he_charge=(ii+2*iii)/(1+ii+iii)
        return ye-(x*h_plus+(1-x)/4*he_charge)
    direct=brentq(neutrality,1e-10,1.)
    actual=model(rho,t,x)
    assert actual.electron_fraction==pytest.approx(direct,rel=1e-8)


@pytest.mark.parametrize("rho,temp,x,mode",[
    (.01,1e6,1.,"equilibrium"),
    (.1,1e4,0.,"equilibrium"),
    (.1,1e5,.3,"equilibrium"),
    (100.,15e6,.7,"equilibrium"),
    (199.,5e6,.7,"fully_ionized"),
    (1.,1e5,.7,"fully_ionized"),
])
def test_independent_thermodynamic_derivatives_and_potential(rho,temp,x,mode):
    s=model(rho,temp,x,mode)
    h=2e-5
    states=[model(rho*math.exp(h),temp,x,mode),model(rho*math.exp(-h),temp,x,mode),
            model(rho,temp*math.exp(h),x,mode),model(rho,temp*math.exp(-h),x,mode)]
    a,b,c,d=states
    assert s.charge_neutrality_relative_residual<1e-10
    assert math.fsum(s.h_fractions)==pytest.approx(1,abs=1e-13)
    assert math.fsum(s.he_fractions)==pytest.approx(1,abs=1e-13)
    assert math.log(a.pressure_cgs/b.pressure_cgs)/(2*h)==pytest.approx(s.chi_rho,rel=3e-8)
    assert math.log(c.pressure_cgs/d.pressure_cgs)/(2*h)==pytest.approx(s.chi_t,rel=3e-8)
    assert (c.internal_energy_erg_g-d.internal_energy_erg_g)/(2*h*temp)==pytest.approx(s.cv_erg_g_k,rel=3e-8)
    # Helmholtz derivative identities independent of analytic pressure/Cv.
    assert rho*(a.helmholtz_erg_g-b.helmholtz_erg_g)/(2*h)==pytest.approx(s.pressure_cgs,rel=3e-8)
    assert -(c.helmholtz_erg_g-d.helmholtz_erg_g)/(2*h*temp)==pytest.approx(s.entropy_erg_g_k,rel=3e-8)
    # First-law density derivative, scaled by nonzero P/rho (not near-zero
    # ideal-gas residual). This includes thermal ionization sensitivity.
    du=(a.internal_energy_erg_g-b.internal_energy_erg_g)/(2*h)
    expected=s.pressure_cgs*(1-s.chi_t)/rho
    assert abs(du-expected)/(s.pressure_cgs/rho)<3e-8
    # Independently solve a neighboring constant-entropy state and measure
    # the adiabatic derivatives from the actual change, not Gamma algebra.
    def at_density(factor):
        r=rho*math.exp(factor*h)
        logt=brentq(lambda logfactor:(model(r,temp*math.exp(logfactor),x,mode).entropy_erg_g_k/
                                     s.entropy_erg_g_k-1),-.001,.001,xtol=1e-13)
        return model(r,temp*math.exp(logt),x,mode)
    up,down=at_density(1),at_density(-1)
    dlnp=math.log(up.pressure_cgs/down.pressure_cgs)
    dlnt=math.log(up.temperature_k/down.temperature_k)
    assert dlnp/(2*h)==pytest.approx(s.gamma1,rel=3e-8)
    assert dlnt/dlnp==pytest.approx(s.nabla_ad,rel=3e-8)


def test_fermi_phase_space_pressure_and_radiation_energy_zero():
    rho,t,x=200.,5e6,.7
    s=model(rho,t,x,"fully_ionized")
    gas=model(rho,t,x,"fully_ionized",False)
    assert s.electron_fraction==pytest.approx(x+(1-x)/2,rel=1e-14)
    pscale=math.sqrt(2*M_E_CGS*K_B_CGS*t)
    ne=8*math.pi/H_CGS**3*pscale**3*quad(
        lambda q:q*q*expit(s.electron_eta-q*q),0,20,epsabs=0,epsrel=1e-11)[0]
    p=8*math.pi/(3*M_E_CGS*H_CGS**3)*pscale**5*quad(
        lambda q:q**4*expit(s.electron_eta-q*q),0,20,epsabs=0,epsrel=1e-11)[0]
    assert ne==pytest.approx(rho*s.electron_fraction/M_U_CGS,rel=2e-11)
    assert p==pytest.approx(s.electron_pressure_cgs,rel=2e-11)
    assert p>ne*K_B_CGS*t
    pr=A_RAD_CGS*t**4/3
    assert s.pressure_cgs-gas.pressure_cgs==pytest.approx(pr,rel=1e-10)
    assert s.internal_energy_erg_g-gas.internal_energy_erg_g==pytest.approx(3*pr/rho,rel=2e-10)
    assert s.helmholtz_erg_g-gas.helmholtz_erg_g==pytest.approx(-pr/rho,rel=2e-10)
    assert s.entropy_erg_g_k-gas.entropy_erg_g_k==pytest.approx(4*pr/(rho*t),rel=2e-10)
    expected=(x*H_ION_EV+(1-x)/4*(HE1_ION_EV+HE2_ION_EV))*EV_ERG/M_U_CGS
    assert s.ionization_energy_erg_g==pytest.approx(expected,rel=1e-15)
    assert s.h_fractions==(0.,1.) and s.he_fractions==(0.,0.,1.)


def test_research_domain_and_mesa_hash_fault(tmp_path):
    for rho,t,x,y,rad,mode in ((.1,2e8,1.,0.,True,"equilibrium"),
        (.1,1e5,.7,.28,True,"equilibrium"),(.1,1e5,.7,.3,1,"equilibrium"),
        (.1,1e5,.7,.3,True,"auto"),(200.,5e3,1.,0.,True,"equilibrium")):
        with pytest.raises(ValueError):
            evaluate_ideal_hhe(rho,t,x,y,radiation=rad,ionization_mode=mode)
    with pytest.raises(ValueError):
        parse_mesa_eos("X 1\n")
    p=tmp_path/"not-mesa"
    p.write_text("X 1")
    with pytest.raises(ValueError,match="checksum"):
        compare_mesa_eos(p)
