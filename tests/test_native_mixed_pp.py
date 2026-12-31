"""Offline manufactured controls; no native source or stellar model required."""
import numpy as np
import pytest
from stel_evo.hydrogen import Abundances,SPECIES,A,Z,coefficients
from verify_native_mixed_pp import (P,D,H3,H4,RR,S,Q,NU,ReducedZone,NativeEOS,bare_rates,fluxes,equilibrium_seed,neutral_h2_offset,hot_domain,H2_GAUGE_PER_MOL)


def test_reduced_bare_rate_selection_and_exact_seed_balance():
    ab=Abundances.from_mass_fractions({'p':.7,'he3':.001,'he4':.279,'c12':.02})
    t=1.5e7;rates=bare_rates(t);np.testing.assert_allclose(rates,coefficients(t)[list(RR)],rtol=1e-13)
    seed=equilibrium_seed(ab,t);y=seed.Y
    assert y[D]>0
    assert y[P]+2*y[D]==pytest.approx(.7,abs=1e-15)
    assert seed.X[SPECIES.index('c12')]==ab.X[SPECIES.index('c12')]
    assert seed.X[H3]==ab.X[H3] and seed.X[H4]==ab.X[H4]
    f=fluxes(100.,rates,y);assert f[0]==pytest.approx(f[1],rel=1e-14)
    np.testing.assert_array_equal(A@S,[0.,0.,0.]);np.testing.assert_array_equal(Z@S,[-1.,0.,0.])


def test_molecular_gauge_counts_H_nuclei_not_baryonic_H_mass():
    ab=Abundances.from_mass_fractions({'p':.6,'d':.02,'he4':.38})
    assert neutral_h2_offset(ab)==pytest.approx(.61*H2_GAUGE_PER_MOL)
    assert neutral_h2_offset(ab)!=pytest.approx(.62*H2_GAUGE_PER_MOL)


def test_strict_native_domain_and_unsupported_element():
    hot_domain(100.,1.5e7)
    with pytest.raises(ValueError,match='outside original'):hot_domain(100.,1e6)
    with pytest.raises(ValueError,match='outside original'):hot_domain(1e4,1.5e7)
    bad=Abundances.from_mass_fractions({'p':.7,'he4':.29,'li7':.01})
    native=NativeEOS.__new__(NativeEOS)
    with pytest.raises(ValueError,match='lacks network elements'):native.point(100.,1.5e7,bad)


def test_reduced_exact_extent_balance_and_manufactured_energy_inversion():
    # Independent analytic fake EOS with explicit composition dependence.
    # This tests numerical constraints, not any real plasma or native data.
    class Fake:
        def point(self,rho,temp,ab):
            return dict(energy=1e8*temp+1e13*ab.Y[P],cv=1e8,pressure=1e15,atomic_factor=1.,atomic_density=rho)
    initial=equilibrium_seed(Abundances.from_mass_fractions({'p':.7,'he3':.00001,'he4':.27999,'c12':.02}),1.5e7)
    zone=ReducedZone(100.,1.5e7,initial,Fake());state=np.array([0.,.03,.01]);ab,ext=zone.composition(state)
    np.testing.assert_allclose(ab.Y-initial.Y,S@ext,rtol=0,atol=1e-16)
    assert ext[0]==pytest.approx(ext[1],rel=1e-14)
    assert ab.X[SPECIES.index('c12')]==initial.X[SPECIES.index('c12')]
    ab,ext,temp,point,gross,nu,heat=zone.thermal(state)
    expected=(zone.e0+float(ext@(Q-NU))-1e13*ab.Y[P])/1e8
    assert temp==pytest.approx(expected,rel=1e-13)
    assert gross==pytest.approx(float(ext@Q)) and nu==pytest.approx(float(ext@NU))
    ledger=zone.ledger(state);assert max(ledger['baryon'],ledger['charge'],ledger['stoich'])<1e-12
    assert zone.rhs(0.,np.zeros(3))[0]==pytest.approx(0.,abs=1e-9)
    with pytest.raises(ValueError,match='accepted reduced state'):zone.ledger(np.array([0.,-.01,0.]))
