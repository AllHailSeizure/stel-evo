"""Bounded fixed-mass stellar-structure and hot truncated evolution controls."""
import math
import json
import numpy as np
import pytest

from stel_evo.evolution import (initialize, advance, make_checkpoint, restore_checkpoint, evolve)
from stel_evo.hydrogen import Abundances, BurningError
from stel_evo.mass_structure import MassBoundary, solve_mass_structure
from stel_evo.microphysics import K_B_CGS,M_U_CGS,G_CGS,ConstantOpacity
from stel_evo.structure import Scales
from verify_structure import manufactured_setup, independent_convective


def test_exact_fixed_mass_from_independent_n5():
    comp,bound,scales,opacity,heating,r0,m0,P0,T0,L0,_=manufactured_setup()
    M=m0*math.sqrt(3/8)
    p=solve_mass_structure(MassBoundary(M,bound.pressure_cgs,bound.temperature_k),
                           scales,comp,opacity,heating)
    x=p.radius_cm/r0
    theta=(1+x*x/3)**-.5
    expected=m0*x**3*theta**3/3
    assert p.mass_total_g==M
    assert p.radius_surface_cm==pytest.approx(bound.radius_cm,rel=1e-6)
    np.testing.assert_allclose(p.pressure_cgs,P0*theta**6,rtol=1e-5)
    np.testing.assert_allclose(p.temperature_k,T0*theta,rtol=1e-5)
    np.testing.assert_allclose(p.mass_g[1:],expected[1:],rtol=1e-5)
    np.testing.assert_allclose(p.luminosity_erg_s[1:],L0*expected[1:]/m0,rtol=1e-5)
    assert p.max_rms_residual<=1e-7
    assert not np.any(p.convective)


def hot_configuration():
    # Artificial, fully convective truncated gas model; independent Lane-Emden
    # n=1.5 sets a finite match in the supported numerical temperature box.
    mix=Abundances.from_mass_fractions({"p":.7,"he4":.28,"c12":.003,"n14":.001,"o16":.016})
    rho0,T0=100.,15e6
    P0=K_B_CGS*T0*rho0/(M_U_CGS*mix.mu)
    r0=math.sqrt(2.5*P0/(4*math.pi*G_CGS*rho0**2))
    m0=4*math.pi*rho0*r0**3
    _,profile=independent_convective()
    theta=profile[-1,1]
    M=m0*profile[-1,0]
    boundary=MassBoundary(M,P0*theta**2.5,T0*theta)
    scales=Scales(rho0,T0,10.)
    opacity=ConstantOpacity(1e4)  # manufactured, not an astrophysical opacity
    return mix,boundary,scales,opacity,r0


def test_evolving_hot_model_and_checkpoint():
    mix,boundary,scales,opacity,r0=hot_configuration()
    initial=solve_mass_structure(boundary,scales,mix,opacity,lambda _:10.,
                                 tolerance=1e-5,points=201)
    assert initial.radius_surface_cm==pytest.approx(1.5*r0,rel=1e-6)
    assert np.all(initial.convective)
    state=initialize(boundary,scales,mix,opacity,shells=2,screening="none",
                     initial_profile=initial,tolerance=1e-5,points=201)
    data=make_checkpoint(state,"hot-control-v1")
    restored=restore_checkpoint(data,"hot-control-v1")
    legacy=json.loads(data)
    legacy["schema"]=1
    del legacy["state"]["be7_capture_sha256"]
    del legacy["state"]["profile"]["eos"]
    old=restore_checkpoint(json.dumps(legacy),"hot-control-v1")
    assert old.profile.eos=="ideal_gas"
    np.testing.assert_array_equal(restored.profile.temperature_k,state.profile.temperature_k)
    np.testing.assert_array_equal(restored.shell_mass_fractions,state.shell_mass_fractions)
    with pytest.raises(ValueError):
        restore_checkpoint(data,"other-configuration")
    step=advance(restored,boundary,scales,opacity,1e12,screening="none",
                 tolerance=1e-5,points=201)
    assert step.age_s==1e12
    assert step.central_hydrogen<.7
    assert step.profile.radius_surface_cm!=state.profile.radius_surface_cm
    assert step.energy.relative_residual<=1e-5  # smooth manufactured profile control
    assert step.energy.nuclear_erg>step.energy.neutrino_erg>0
    assert step.profile.mass_total_g==state.profile.mass_total_g
    assert step.profile.max_rms_residual<=1e-5
    assert state.age_s==0 and state.central_hydrogen==.7
    assert not state.shell_mass_fractions.flags.writeable
    assert not restored.profile.mass_g.flags.writeable
    resumed=restore_checkpoint(make_checkpoint(step,"hot-control-v1"),"hot-control-v1")
    assert resumed.energy==step.energy
    np.testing.assert_array_equal(resumed.shell_pp_heat_erg_g_s,step.shell_pp_heat_erg_g_s)
    with pytest.raises(BurningError):
        advance(state,boundary,scales,opacity,1.,screening="none")
    track=evolve(state,boundary,scales,opacity,duration_s=1.,initial_step_s=1.,
                 min_step_s=1.,max_steps=1,screening="none")
    assert track.status=="rejected"
    assert len(track.states)==1 and track.states[0].age_s==0
