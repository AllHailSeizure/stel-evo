"""Offline verification of microphysics and coupled hydrostatic structure."""
import math

import numpy as np
import pytest

from stel_evo.microphysics import (
    Composition, IdealGas, ConstantOpacity, ElectronScattering,
    PowerLawOpacity, ConstantHeating, LocalState,
    G_CGS, K_B_CGS, M_U_CGS,
)
from stel_evo.transport import (
    radiative_temperature_derivative, radiative_gradient, efficient_transport,
)
from stel_evo.structure import (
    FixedTemperatureBoundary, GreyBoundary, Scales, StructureError,
    grey_temperature, solve_structure,
)
from verify_structure import (manufactured_setup, manufactured_profile,
                              independent_endpoint, convective_profile, grey_profile,
                              conservation)


@pytest.mark.parametrize("comp,mu", [(Composition(1,0,0),.5),
                                     (Composition(0,1,0),4/3),
                                     (Composition(.7,.28,.02),1/1.62)])
def test_ideal_gas_analytic_limits(comp,mu):
    eos=IdealGas(comp)
    assert comp.mu==pytest.approx(mu,rel=1e-12)
    for rho in (1e-7,1.,1e3):
        for t in (1e5,1e7,1e8):
            p=rho*1.380649e-16*t/(mu*1.66053906660e-24)
            assert eos.pressure(rho,t)==pytest.approx(p,rel=1e-12)
            assert eos.density(p,t)==pytest.approx(rho,rel=1e-12)
            assert eos.internal_energy(t)==pytest.approx(1.5*p/rho,rel=1e-12)
    assert eos.gamma==pytest.approx(5/3)
    assert eos.nabla_ad==pytest.approx(.4)


@pytest.mark.parametrize("composition",[(.7,.3,.01),(-.1,1.1,0),(math.nan,0,1)])
def test_invalid_composition(composition):
    with pytest.raises(ValueError):
        Composition(*composition)


@pytest.mark.parametrize("bad",[0,-1,math.nan,math.inf])
def test_invalid_microphysics(bad):
    eos=IdealGas(Composition(1,0,0))
    with pytest.raises(ValueError):
        eos.pressure(bad,1e6)
    with pytest.raises(ValueError):
        eos.density(1e8,bad)
    with pytest.raises(ValueError):
        ConstantOpacity(bad)
    with pytest.raises(ValueError):
        radiative_gradient(1e16,1e7,1,bad)


def test_opacity_and_diffusion():
    comp=Composition(.7,.28,.02)
    state=LocalState(1e10,1e32,1e15,2e7,4.,comp)
    assert ConstantOpacity(.3)(state)==.3
    assert ElectronScattering()(state)==pytest.approx(
        6.6524587321e-25/1.66053906660e-24*.85,rel=1e-12)
    assert PowerLawOpacity(.2,2.,1e7,1.,-3.5)(state)==pytest.approx(.4*2**(-3.5))
    dP=-G_CGS*state.mass_g*state.density_cgs/state.radius_cm**2
    lum=5e33
    dT=radiative_temperature_derivative(state.radius_cm,state.density_cgs,
                                         state.temperature_k,lum,.3)
    # Independent expression using F_rad=-(16 sigma T^3 / (3 kappa rho)) dT/dr.
    expected=-3*.3*state.density_cgs*lum/(64*math.pi*5.670374419e-5*
                                         state.radius_cm**2*state.temperature_k**3)
    assert dT==pytest.approx(expected,rel=1e-12)
    nabla=radiative_gradient(state.pressure_cgs,state.temperature_k,lum/state.mass_g,.3)
    assert dT==pytest.approx(nabla*state.temperature_k/state.pressure_cgs*dP,rel=1e-12)
    # At center L/m=epsilon; no radius=0 singular division in this API.
    assert radiative_gradient(1e15,1e7,3.,.3)>0


@pytest.mark.parametrize("rad,convective,fraction", [(0.,False,1.),(.1,False,1.),
                                                    (.4,False,1.),(.8,True,.5)])
def test_transport_partition(rad,convective,fraction):
    t=efficient_transport(rad,.4)
    assert t.convective is convective
    assert t.nabla==min(rad,.4)
    assert t.radiative_fraction==fraction
    assert t.radiative_fraction+t.convective_fraction==pytest.approx(1,rel=1e-12)
    with pytest.raises(ValueError):
        efficient_transport(-1,.4)


def test_grey_temperature_known_answer():
    teff=5000.
    assert grey_temperature(teff,2/3)==pytest.approx(teff,rel=1e-12)
    match=grey_temperature(teff,10)
    assert match/teff==pytest.approx(8**.25,rel=1e-12)
    assert (match/teff)**4==pytest.approx(8,rel=1e-12)
    with pytest.raises(ValueError):
        grey_temperature(teff,-1)


def test_manufactured_structure_independent_and_conservation():
    p,errors=manufactured_profile(points=1001)
    assert max(errors.values())<=1e-4
    assert p.radius_cm[0]==p.mass_g[0]==p.luminosity_erg_s[0]==0
    assert np.all(p.mass_g[1:]>0)
    assert not np.any(p.convective)
    assert p.matching.temperature_k==pytest.approx(p.temperature_k[-1])
    c=conservation(p)
    assert max(c["mass_integral"],c["energy_integral"])<=1e-4
    assert max(c["hydrostatic"],c["transport"])<=1e-3
    exact=np.array([math.sqrt(3/8),.125,math.sqrt(3/8),1/math.sqrt(2)])
    coarse=np.max(abs(independent_endpoint(64)/exact-1))
    fine=np.max(abs(independent_endpoint(512)/exact-1))
    assert fine<coarse and fine<=1e-6
    assert abs(independent_endpoint(512,True)[3]/exact[3]-1)>.05


def test_convective_structure_independent():
    p,errors=convective_profile()
    assert max(errors.values())<=1e-4
    assert np.all(p.convective)
    assert np.all(p.nabla==.4)
    assert np.all((p.radiative_fraction>0)&(p.radiative_fraction<1))
    c=conservation(p)
    assert max(c["mass_integral"],c["energy_integral"])<=1e-4
    assert max(c["hydrostatic"],c["transport"])<=1e-3


def test_grey_structure_matches_luminosity_and_temperature():
    p,errors=grey_profile()
    assert max(errors.values())<=1e-4
    assert p.matching.tau==10
    assert p.matching.temperature_k==pytest.approx(
        grey_temperature(p.matching.effective_temperature_k,10),rel=1e-7)


def test_invalid_solver_input_and_unconverged_problem():
    comp,boundary,scales,opacity,heating,*_=manufactured_setup()
    with pytest.raises(ValueError):
        FixedTemperatureBoundary(-1,1,1)
    with pytest.raises(ValueError):
        Scales(1,1,0)
    with pytest.raises(ValueError):
        solve_structure(boundary,scales,comp,opacity,heating,center_fraction=0)
    with pytest.raises(StructureError):
        solve_structure(boundary,scales,comp,opacity,heating,
                        mesh_points=8,max_nodes=8,tolerance=1e-9)
