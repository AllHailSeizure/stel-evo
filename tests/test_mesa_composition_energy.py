"""Offline independent derivative/gauge controls for the source study."""
import math
import numpy as np
import pytest
from stel_evo.mesa_core_reference import MesaCoreComposition,CONVENTION,_composition_weights
from verify_mesa_composition_energy import (source_derivative_weights,source_chain_derivative,offset_physical,offset_numerical,H2_GAUGE_PER_MOL,DX_MASS_FACTOR,nuclear_ledger)


@pytest.mark.parametrize('X',[.35,.4,.40001,.699])
def test_blended_quadratic_composition_derivative(X):
    comp=MesaCoreComposition(X,.0203,CONVENTION);weights=_composition_weights(comp)
    d=source_derivative_weights(X,weights)
    # Exact for all quadratics in X; independent Z-linear dependence.
    f=lambda z,x: 2+3*x+4*x*x+z/50*2*x
    want=3+8*X+comp.Z*2
    got=math.fsum(v*f(z,x/10) for v,(z,x,w) in zip(d,weights))
    assert got==pytest.approx(want,rel=1e-14,abs=1e-14)
    assert abs(math.fsum(d))<1e-12
    with pytest.raises(ValueError,match='weight parity'):
        source_derivative_weights(X,tuple((z,x,w+.001 if i==0 else w) for i,(z,x,w) in enumerate(weights)))


def test_atomic_density_mass_factor_chain_rule():
    X=.6;C=1.005;rho=3.;a=2.;b=4.
    E=lambda dx: (C+DX_MASS_FACTOR*dx)*(a+b*(X+dx))*((C+DX_MASS_FACTOR*dx)*rho)**2
    e=(a+b*X)*(C*rho)**2;de_x=b*(C*rho)**2
    numerical=(E(1e-5)-E(-1e-5))/(2e-5)
    assert source_chain_derivative(C,e,2*e,de_x)==pytest.approx(numerical,rel=1e-10)


def test_molecular_gauge_not_a_nuclear_rest_mass_or_neutrino_term():
    assert 2e12<H2_GAUGE_PER_MOL<2.3e12
    assert offset_physical(.6)-offset_physical(.5)==pytest.approx(.1*H2_GAUGE_PER_MOL)
    assert offset_numerical(.6,1.007825)==pytest.approx(offset_physical(.6)/1.007825)
    q=nuclear_ledger()
    assert q['gross_neutral_mass_per_consumed_X']>6e18
    assert q['relative_chain']<1e-14
    assert q['relative_mass_factor']<1e-8
    assert 0<q['candidate_ppI_neutrino_per_consumed_X']<q['gross_neutral_mass_per_consumed_X']
