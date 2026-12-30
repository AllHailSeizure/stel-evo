"""Independent analytic thermodynamic and Eddington standard model controls."""
from dataclasses import replace
import math
import json

import numpy as np
import pytest
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from stel_evo.evolution import initialize, advance, make_checkpoint, restore_checkpoint
from stel_evo.mass_structure import MassBoundary, solve_mass_structure
from stel_evo.microphysics import (A_RAD_CGS, G_CGS, K_B_CGS, C_CGS, M_U_CGS,
                                   Composition, ConstantOpacity)
from stel_evo.stellar_eos import (gas_radiation_density, adiabatic_gradient,
                                  specific_internal_energy)
from stel_evo.structure import Scales
from verify_mass_evolution import fixture


@pytest.mark.parametrize("beta",[.999,.8,.5,.1,.01])
def test_gas_radiation_entropy_and_pressure_inversion(beta):
    comp=Composition(.70,.28,.02)
    R=K_B_CGS/(M_U_CGS*comp.mu)
    t=2e7
    p_r=A_RAD_CGS*t**4/3
    p=p_r/(1-beta)
    rho=beta*p/(R*t)
    assert gas_radiation_density(p,t,comp,"gas_radiation")==pytest.approx(rho,rel=2e-13)
    u_ref=1.5*R*t+A_RAD_CGS*t**4/rho
    assert specific_internal_energy(p,t,rho,"gas_radiation")==pytest.approx(u_ref,rel=2e-13)
    # Solve a separate fixed-entropy system, using ideal monatomic gas entropy
    # plus thermal radiation entropy. No use of the production adiabatic formula.
    def entropy(logrho,logt):
        return R*(1.5*logt-logrho)+4*A_RAD_CGS/3*math.exp(3*logt-logrho)
    s0=entropy(math.log(rho),math.log(t))
    def pressure_on_adiabat(logrho):
        log_t=brentq(lambda u:entropy(logrho,u)-s0,math.log(t)-.01,math.log(t)+.01,xtol=5e-15)
        logp=math.log(R*math.exp(logrho+log_t)+A_RAD_CGS*math.exp(4*log_t)/3)
        return log_t,logp
    dx=1e-4
    tm,pm=pressure_on_adiabat(math.log(rho)-dx)
    tp,pp=pressure_on_adiabat(math.log(rho)+dx)
    ref=(tp-tm)/(pp-pm)
    assert adiabatic_gradient(p,t,"gas_radiation")==pytest.approx(ref,rel=1e-7)
    assert .25<ref<.4
    # Deliberately retaining the gas-only gradient would fail this test.
    if beta<=.5:
        assert abs(ref-.4)>.08


def test_invalid_eos_states():
    comp=Composition(.7,.28,.02)
    p_r=A_RAD_CGS*1e28/3
    for p in [p_r,p_r*.9,p_r*(1+1e-10),float("nan"),0.]:
        with pytest.raises(ValueError):
            gas_radiation_density(p,1e7,comp,"gas_radiation")
    with pytest.raises(ValueError):
        adiabatic_gradient(1e15,1e7,"unknown")
    with pytest.raises(ValueError):
        specific_internal_energy(1e15,1e7,-1.,"ideal_gas")
    assert adiabatic_gradient(1e15,1e7,"ideal_gas")==.4


def eddington_reference():
    """Independent n=3 Lane-Emden ODE; constant beta, kappa, L/m.

    Freeze beta=.8, xi_surface=2 and rho_c=10, kappa=.34. This is an
    intentionally truncated, prescribed-heating reference, not a real star.
    """
    comp=Composition(.70,.28,.02)
    beta,rho0,xi_s,kap=.8,10.,2.,.34
    R=K_B_CGS/(M_U_CGS*comp.mu)
    K=(3*(1-beta)*R**4/(A_RAD_CGS*beta**4))**(1/3)
    P0=K*rho0**(4/3)
    T0=beta*P0/(R*rho0)
    alpha=math.sqrt(K*rho0**(-2/3)/(math.pi*G_CGS))
    x0=1e-5
    ref=solve_ivp(lambda xi,y:(y[1],-2*y[1]/xi-y[0]**3),
                  (x0,xi_s),[1-x0**2/6,-x0/3],
                  rtol=2e-12,atol=1e-14,method="DOP853",dense_output=True)
    assert ref.success
    theta,dtheta=ref.y[:,-1]
    M=-4*math.pi*rho0*alpha**3*xi_s**2*dtheta
    eps=4*math.pi*C_CGS*G_CGS*(1-beta)/kap
    return comp,MassBoundary(M,P0*theta**4,T0*theta),Scales(rho0,T0,eps),ConstantOpacity(kap),alpha,ref,beta,eps


@pytest.mark.parametrize("center_fraction",[1e-3,3e-4])
def test_eddington_coupled_mass_structure(center_fraction):
    comp,boundary,scales,opacity,alpha,ref,beta,eps=eddington_reference()
    p=solve_mass_structure(boundary,scales,comp,opacity,lambda _:eps,
                           eos="gas_radiation",center_fraction=center_fraction,
                           tolerance=1e-8,points=401)
    assert p.eos=="gas_radiation"
    assert p.radius_surface_cm==pytest.approx(2*alpha,rel=1e-6)
    xi=p.radius_cm[1:]/alpha
    theta=ref.sol(xi)[0]
    np.testing.assert_allclose(p.density_cgs[1:],scales.density_cgs*theta**3,rtol=1e-6)
    np.testing.assert_allclose(p.temperature_k[1:],scales.temperature_k*theta,rtol=1e-6)
    np.testing.assert_allclose(p.luminosity_erg_s[1:],p.mass_g[1:]*eps,rtol=1e-7)
    np.testing.assert_allclose(p.nabla_rad,.25,rtol=1e-6)
    np.testing.assert_allclose((p.pressure_cgs-A_RAD_CGS*p.temperature_k**4/3)/p.pressure_cgs,
                               beta,rtol=1e-6)
    assert not np.any(p.convective)
    assert np.all((p.nabla_ad>.25)&(p.nabla_ad<.4))
    with pytest.raises(ValueError):
        replace(p,eos="unknown")


def test_radiation_in_first_law_and_checkpoint():
    mix,boundary,scales,opacity=fixture()
    initial=solve_mass_structure(boundary,scales,mix,opacity,lambda _:10.,
                                 eos="gas_radiation",tolerance=1e-5,points=401)
    state=initialize(boundary,scales,mix,opacity,shells=4,screening="none",
                     initial_profile=initial,tolerance=1e-5,points=401,eos="gas_radiation")
    chk=make_checkpoint(state,"rad-hot-control-v1")
    data=json.loads(chk)
    assert data["schema"]==2
    del data["state"]["profile"]["eos"]
    with pytest.raises(ValueError,match="EOS absent"):
        restore_checkpoint(json.dumps(data),"rad-hot-control-v1")
    state=restore_checkpoint(chk,"rad-hot-control-v1")
    assert state.profile.eos=="gas_radiation"
    assert np.all(state.profile.nabla_ad<.4)
    dt=1e12
    new=advance(state,boundary,scales,opacity,dt,screening="none",
                tolerance=1e-5,points=401)
    assert new.profile.eos=="gas_radiation"
    assert new.energy.relative_residual<1e-5
    assert new.central_hydrogen<state.central_hydrogen
    # Independently quadrature the gas and photon parts of u using the two
    # physical radial solutions, not the production EOS energy routine.
    from scipy.integrate import simpson
    from scipy.interpolate import PchipInterpolator
    x=np.linspace(0,1,2001)
    M=boundary.mass_g
    def independent_u(p):
        x0=(p.mass_g/M)**(1/3)
        P,T,rho=[PchipInterpolator(x0,getattr(p,n))(x) for n in
                 ("pressure_cgs","temperature_k","density_cgs")]
        return 1.5*P/rho+A_RAD_CGS*T**4/(2*rho)
    du=simpson((independent_u(new.profile)-independent_u(state.profile))*3*M*x*x,x=x)
    assert new.energy.thermal_change_erg==pytest.approx(du,rel=1e-6)
    assert restore_checkpoint(make_checkpoint(new,"rad-hot-control-v1"),"rad-hot-control-v1").profile.eos=="gas_radiation"
