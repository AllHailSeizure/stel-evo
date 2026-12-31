"""Independent numerical controls; no full-star or production claim."""
import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import expit

from stel_evo.hydrogen import Abundances, SpectatorIsotope, evaluate, BurningError
from stel_evo.screening_reference import (mesa_2007_factor, mixed_pair_reference,
                                           ocp_free_energy)


def composition(h=.5):
    # Exact manufactured mixture, never presented as the published MESA state.
    return Abundances.from_mass_fractions({'p':h,'he4':.98-h,'c12':.006,'n14':.004,'o16':.006},
                spectators=(SpectatorIsotope('ne20',20,10,-7.04,.003,'manufactured control'),
                            SpectatorIsotope('fe56',56,26,-60.6,.001,'manufactured control')))


def quadrature_f0(g):
    # Independent free-energy derivative integrated over normalized coupling;
    # tests the closed antiderivatives and small-argument cancellation.
    a1,a2=-.907,.62954; a3=-math.sqrt(3)/2-a1/math.sqrt(a2)
    b1,b2,b3,b4=.00456,211.6,-.0001,.00462
    def df(x):
        return a1*math.sqrt(x/(a2+x))+a3*math.sqrt(x)/(1+x)+b1*x/(b2+x)+b3*x/(b4+x*x)
    return g*quad(lambda y:df(g*y),0,1,epsabs=1e-13,epsrel=2e-12)[0]


def test_ocp_free_energy_independent_derivative_quadrature():
    for g in np.geomspace(1e-11,1800,81):
        assert ocp_free_energy(g)==pytest.approx(quadrature_f0(g),rel=2e-10,abs=1e-22)
    assert ocp_free_energy(0)==0
    assert ocp_free_energy(1e-10)==pytest.approx(-1e-15/math.sqrt(3),rel=1e-5)
    with pytest.raises(ValueError):ocp_free_energy(-1)


def test_pinned_mesa_native_golden_and_derivative():
    rho,t=10**4.5306372623742392,10**7.7110722845770692
    def value(rr,tt):return mesa_2007_factor(rr,tt,4.031240682628721,2.0156203413143605,2,6)
    assert value(rho,t)==pytest.approx(2.3827727933330571,rel=2e-13)
    dt=t*1e-5;dr=rho*1e-5
    assert (value(rho,t+dt)-value(rho,t-dt))/(2*dt)==pytest.approx(-4.6135154522099626e-8,rel=1e-9)
    assert (value(rho+dr,t)-value(rho-dr,t))/(2*dr)==pytest.approx(2.3297997100016832e-5,rel=1e-9)
    assert mesa_2007_factor(100,15e6,1,1,1,1)==1
    with pytest.raises(ValueError):mesa_2007_factor(1e10,1e3,4,2,2,2)


def test_pair_electron_response_and_limit():
    a=composition()
    # Independent susceptibility integrals with unnormalized Boltzmann tail
    # removed analytically via the ratio; compare Fermi response at states.
    for rho,t in ((1,4e7),(20,1e7),(114.186,14.6307e6),(200,5e6)):
        r=mixed_pair_reference(rho,t,a,z1=1,a1=1,z2=6,a2=12)
        eta=r.electron_eta
        n=quad(lambda x: x*x*expit(eta-x*x),0,12,epsabs=1e-16)[0]
        dn=quad(lambda x:x*x*expit(eta-x*x)*expit(x*x-eta),0,12,epsabs=1e-16)[0]
        assert r.response_ratio==pytest.approx(dn/n,rel=2e-10)
        assert 0<r.response_ratio<1 and r.weak_fermi_h<r.weak_classical_h
        assert r.electron_response_h>r.rigid_ion_h>0
        q=mixed_pair_reference(rho,t,a,z1=6,a1=12,z2=1,a2=1)
        assert q.electron_response_h==pytest.approx(r.electron_response_h,rel=1e-14)
    r=mixed_pair_reference(1,4e7,a,z1=1,a1=1,z2=1,a2=1)
    assert r.electron_response_h/r.weak_fermi_h==pytest.approx(1,rel=.01)
    assert not r.strong_fit_domain
    with pytest.raises(ValueError):mixed_pair_reference(100,15e6,a,z1=-1,a1=1,z2=1,a2=1)
    with pytest.raises(ValueError):mixed_pair_reference(201,15e6,a,z1=1,a1=1,z2=1,a2=1)
    with pytest.raises(ValueError):evaluate(100,15e6,a,screening='CD09')
    with pytest.raises(BurningError,match='exceeds 0.2'):
        evaluate(114.186,14.6307e6,a,screening='weak_debye')
