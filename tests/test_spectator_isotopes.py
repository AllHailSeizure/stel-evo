"""Independent reduced-mixture controls; not a stellar validity claim."""
from dataclasses import replace
from importlib.resources import files
import json
import math

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from stel_evo.evolution import initialize
from stel_evo.freeeos_mapping import FrozenFreeEosMixture, unsupported_inventory
from stel_evo.hydrogen import (A,Z,SPECIES,REACTIONS,MASS_EXCESS,Abundances,
                               SpectatorIsotope,coefficients,evaluate,burn)
from stel_evo.mass_structure import MassState,isotope_electron_scattering
from stel_evo.microphysics import C_CGS,K_B_CGS,M_U_CGS,SIGMA_T_CGS
from stel_evo.stellar_eos import gas_radiation_density
from stel_evo.hydrogen import E_ESU

# Exact source data, not a calibrated GS98 mixture:
# MESA 26.4.1, commit c8c202662922a22b3efefa824473ad615c623afd,
# chem/data/isotopes.data sha256
# ad316d1c59e8921ccea58e9c504ebe633436de046270b87ef4008bd8d758ae83.
SOURCE = "MESA 26.4.1 chem/data/isotopes.data"
NE = SpectatorIsotope("ne20",20,10,-7.041931310,.01,SOURCE)
FE = SpectatorIsotope("fe56",56,26,-60.605352000,.01,SOURCE)
K = SpectatorIsotope("k39",39,19,-33.807011000,.01,SOURCE)
ACTIVE = {"p":.7,"he4":.27,"c12":.003,"n14":.001,"o16":.006}
MIX = Abundances.from_mass_fractions(ACTIVE,spectators=(NE,FE))
NETWORK=json.loads(files("stel_evo").joinpath("hydrogen_rates.json").read_text())


def test_explicit_inventory_electron_and_particle_moments():
    y=[(1,.7),(2,.27/4),(6,.003/12),(7,.001/14),(8,.006/16),
       (10,.01/20),(26,.01/56)]
    ye=sum(q*v for q,v in y)
    particles=sum((q+1)*v for q,v in y)
    debye=sum((q+q*q)*v for q,v in y[-2:])
    assert MIX.spectator_baryon_fraction==.02
    assert MIX.electron_fraction==pytest.approx(ye,rel=1e-15)
    assert MIX.mu==pytest.approx(1/particles,rel=1e-15)
    assert MIX.spectator_debye_moment==pytest.approx(debye,rel=1e-15)
    rho,t=10.,3e7
    p=rho*K_B_CGS*t/M_U_CGS*particles
    assert gas_radiation_density(p,t,MIX,"ideal_gas")==pytest.approx(rho)
    assert isotope_electron_scattering(MassState(0,0,p,t,rho,MIX))==pytest.approx(SIGMA_T_CGS/M_U_CGS*ye)


def test_spectator_and_active_reservoirs_strict():
    for change in ({"name":"h1","A":1,"Z":1},{"name":"fe56"},{"A":21},
                   {"Z":11},{"X":-1},{"X":float("nan")},{"provenance":""},
                   {"mass_excess_mev":float("inf")},{"A":True}):
        with pytest.raises(ValueError):
            replace(NE,**change)
    with pytest.raises(ValueError):
        Abundances(MIX.X,(NE,NE))
    with pytest.raises(ValueError):
        Abundances(MIX.X)
    with pytest.raises(ValueError):
        Abundances.from_mass_fractions({**ACTIVE,"ne20":.02})
    with pytest.raises(ValueError,match="spectator evolution"):
        initialize(None,None,MIX,None,screening="none")


def _independent_rhs(y,rho,t,screened):
    # Independent expansion of all graph rates, with complete charge moments.
    pairs=list(zip(Z,y))+[(10,.01/20),(26,.01/56)]
    ye=sum(q*v for q,v in pairs)
    debye=sum((q+q*q)*v for q,v in pairs)
    h=E_ESU**2/(K_B_CGS*t)*math.sqrt(4*math.pi*E_ESU**2*rho*debye/(M_U_CGS*K_B_CGS*t))
    f=[]; rhs=np.zeros(len(A))
    for rate,row in zip(coefficients(t),NETWORK["reactions"]):
        reactants=row["reactants"]
        ids=[SPECIES.index(n) for n in reactants]
        v=rate*rho**(len(ids)-1)
        charges=[Z[i] for i in ids]
        if row["weak"]=="capture":
            v*=rho*ye; charges.append(-1)
        for i in ids:
            v*=y[i]
        for i in set(ids):
            v/=math.factorial(ids.count(i))
        if screened and row["id"]!="be7ec":
            v*=math.exp(h*sum(q*r for j,q in enumerate(charges) for r in charges[j+1:]))
        f.append(v)
        for i in ids:
            rhs[i]-=v
        for n in row["products"]:
            rhs[SPECIES.index(n)]+=v
    return np.asarray(f),rhs


@pytest.mark.parametrize("screening",["none","weak_debye"])
def test_local_full_mixture_rates_and_integrated_burn(screening):
    rho,t,dt=10.,3e7,1e13
    # Seed Be7 for nonzero electron-capture and add the same amount to
    # the active He4 subtraction; spectators stay fixed.
    a=Abundances.from_mass_fractions({**ACTIVE,"he4":.27-1e-6,"be7":1e-6},
                                     spectators=(NE,FE))
    expected,rhs=_independent_rhs(a.Y,rho,t,screening!="none")
    state=evaluate(rho,t,a,screening=screening)
    np.testing.assert_allclose(state.flux,expected,rtol=2e-14,atol=1e-40)
    np.testing.assert_allclose(state.dydt,rhs,rtol=2e-14,atol=1e-40)
    assert "fixed spectator reservoir" in state.provenance
    oracle=solve_ivp(lambda _,y:_independent_rhs(y,rho,t,screening!="none")[1],
                     (0,dt),a.Y,method="Radau",rtol=2e-10,atol=1e-25)
    assert oracle.success
    b=burn(rho,t,a,dt,screening=screening,rtol=1e-9,atol=1e-24)
    assert b.abundances.spectators==a.spectators
    np.testing.assert_allclose(b.abundances.Y,oracle.y[:,-1],rtol=2e-6,atol=1e-15)
    assert math.fsum((*b.abundances.X,NE.X,FE.X))==pytest.approx(1,abs=1e-12)
    assert b.max_baryon_drift<1e-12
    release=float(MASS_EXCESS@(a.Y-b.abundances.Y))*1.602176634e-6*6.02214076e23
    assert b.gross_erg_g==pytest.approx(release,rel=1e-5)


def test_frozen_freeeos_explicit_supported_and_missing_spectators():
    mixture=FrozenFreeEosMixture(MIX)
    amu=M_U_CGS*C_CGS**2/1.602176634e-6
    correction=1+sum(x*m/(a*amu) for x,m,a in zip(MIX.X,MASS_EXCESS,A))
    correction+=.01*NE.mass_excess_mev/(20*amu)+.01*FE.mass_excess_mev/(56*amu)
    assert mixture.atomic_mass_factor==pytest.approx(correction,rel=1e-15)
    assert mixture.eps[5]==pytest.approx(.01/20/correction)
    assert mixture.eps[18]==pytest.approx(.01/56/correction)
    missing=Abundances(MIX.X,(NE,K))
    assert unsupported_inventory(missing)=={"k39":.01}
    with pytest.raises(ValueError,match="k39"):
        FrozenFreeEosMixture(missing)
