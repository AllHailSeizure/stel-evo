"""Independent quadrature, pure limits, and physical composition controls."""
import math

import pytest
from scipy.integrate import quad
from scipy.special import zeta

from stel_evo.hydrogen import Abundances
from stel_evo.mass_structure import MassState
from stel_evo.microphysics import SIGMA_T_CGS, M_U_CGS, K_B_CGS
from stel_evo.opacity import combined_rosseland, FullyIonizedFreeFreeRosseland


def reference(s,f):
    def integrand(x):
        e=math.exp(-x)
        a=-math.expm1(-x)
        return x**4*e/(a*a*(s+f*a/x**3))
    denom=quad(integrand,0,100,epsabs=1e-13,epsrel=3e-12,limit=250)[0]
    return (4*math.pi**4/15)/denom


@pytest.mark.parametrize("ratio",[1e-7,1e-5,1e-3,.01,.1,1,10,100,1e4,1e7])
def test_combined_mean_against_independent_adaptive_quad(ratio):
    actual=combined_rosseland(1,ratio)
    assert actual==pytest.approx(reference(1,ratio),rel=2e-6)
    # Each interaction must be combined at a common frequency; a sum of
    # separately evaluated harmonic means is not the correct calculation.
    fmean=combined_rosseland(0,ratio)
    if ratio==10:
        assert abs(actual/(1+fmean)-1)>.005


def test_pure_limits_and_scales():
    assert combined_rosseland(.31,0)==.31
    # Integral weight/( (1-e^-x)/x^3) = 7!/2*(zeta(6)+zeta(7)),
    # from the convergent expansion e^-x/(1-e^-x)^3.
    k=(4*math.pi**4/15)/(math.factorial(7)*(zeta(6)+zeta(7))/2)
    assert combined_rosseland(0,1)==pytest.approx(k,rel=2e-12)
    for factor in (1e-100,1e100):
        assert combined_rosseland(2*factor,3*factor)/factor==pytest.approx(combined_rosseland(2,3),rel=2e-12)
    with pytest.raises(ValueError):
        combined_rosseland(0,0)
    with pytest.raises(ValueError):
        combined_rosseland(-1,1)


def test_isotope_charge_moment_and_units():
    rho,t=100.,1.5e7
    mix=Abundances.from_mass_fractions({"p":.70,"he4":.28,"c12":.003,"n14":.001,"o16":.016})
    state=MassState(0.,0.,rho*K_B_CGS*t/(mix.mu*M_U_CGS),t,rho,mix)
    model=FullyIonizedFreeFreeRosseland(1.)
    # Separate direct number densities from known mass fractions.
    isotopes=[(.70,1,1),(.28,4,2),(.003,12,6),(.001,14,7),(.016,16,8)]
    ne=sum(rho*X/(A*M_U_CGS)*Zi for X,A,Zi in isotopes)
    ion2=sum(rho*X/(A*M_U_CGS)*Zi**2 for X,A,Zi in isotopes)
    scatter=SIGMA_T_CGS*ne/rho
    ff=3.7e8*ne*ion2/(rho*t**.5)*(6.62607015e-27/(K_B_CGS*t))**3
    assert model(state)==pytest.approx(reference(scatter,ff),rel=2e-6)
    assert model(state)>scatter
    with pytest.raises(ValueError):
        FullyIonizedFreeFreeRosseland(0)
    with pytest.raises(ValueError):
        model(MassState(1.,0.,state.pressure_cgs,1e5,rho,mix))


@pytest.mark.parametrize("neon_fraction",[.02,1.])
def test_spectator_squared_ion_charge_in_free_free(neon_fraction):
    from stel_evo.hydrogen import SpectatorIsotope
    ne=SpectatorIsotope("ne20",20,10,-7.041931310,neon_fraction,
                        "MESA 26.4.1 isotope table")
    mix=Abundances.from_mass_fractions({"p":1-neon_fraction},spectators=(ne,))
    rho,t=100.,1.5e7
    # Independent actual particle number densities, including spectator
    # charge squared. Pure spectator plasma must still absorb free-free.
    ye=1-neon_fraction+10*neon_fraction/20
    ion2=1-neon_fraction+100*neon_fraction/20
    ne_density=rho*ye/M_U_CGS
    ion2_density=rho*ion2/M_U_CGS
    scatter=SIGMA_T_CGS*ne_density/rho
    ff=3.7e8*ne_density*ion2_density/(rho*t**.5)*(6.62607015e-27/(K_B_CGS*t))**3
    p=rho*K_B_CGS*t/(mix.mu*M_U_CGS)
    model=FullyIonizedFreeFreeRosseland(1.)
    actual=model(MassState(0.,0.,p,t,rho,mix))
    assert actual==pytest.approx(reference(scatter,ff),rel=2e-6)
    assert actual>scatter
