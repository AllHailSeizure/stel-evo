"""Offline research controls, no external author source in CI."""
import numpy as np
import pytest
from stel_evo.hydrogen import Abundances, REACTIONS, evaluate, MEV_PER_MOL
from verify_hot_coulomb_ppi_track import (
    bounds, composition, rate_pair, net_q, nuclear_rates, IONIZATION_OFFSET_EV,
    Factory, candidate, step,
)


def test_reduced_ppi_mass_action_ledger_and_strict_domain():
    for rho,t,x in ((60.,8.6e6,.7),(140.,15e6,.69),(200.,40e6,.72)):
        native=rate_pair(rho,t,x,"native")
        cand=rate_pair(rho,t,x,"candidate")
        actual=evaluate(rho,t,Abundances.from_mass_fractions({"p":x,"he4":1-x}),screening="none")
        assert native==pytest.approx(cand,rel=2e-13)
        assert cand==pytest.approx(actual.flux[[REACTIONS.index("pp"),REACTIONS.index("pep")]],rel=2e-13)
        assert net_q("native")==pytest.approx(net_q("candidate"),rel=1e-13)
        rate=nuclear_rates(native,"native")
        assert rate[0]==pytest.approx(-2*sum(native))
        assert rate[1]==pytest.approx(-rate[0]*net_q("native")*MEV_PER_MOL/2)
        assert rate[3]==pytest.approx(rate[1]-rate[2],rel=1e-13)
        assert rate[3]>0
    assert IONIZATION_OFFSET_EV==pytest.approx(-24.611416140392,abs=1e-9)
    for rho,t in ((0.99,10e6),(200.01,10e6),(100,4.99e6),(100,40.01e6)):
        with pytest.raises(ValueError):bounds(rho,t)
        with pytest.raises(ValueError):rate_pair(rho,t,.7,"candidate")
    for x in (.64,.76,float("nan")):
        with pytest.raises(ValueError):composition(x)


def test_bounded_candidate_direct_step_pressure_work_first_law():
    f=Factory(candidate,"candidate",6.9957817910794424e16,6.1979008122178826e32,24,48)
    initial=f.model(.7,8561472.940542636)
    final,ledger=step(f,initial,1e11)
    assert final.x<initial.x
    assert final.tb>initial.tb
    assert final.scalar["central_density"]<initial.scalar["central_density"]
    assert final.scalar["mass"]==pytest.approx(f.target,rel=1e-8)
    assert abs(final.scalar["virial_residual"])<1e-6
    assert abs(ledger["scalar_ledger_relative"])<1e-8
    assert abs(ledger["shell_ledger_relative"])<5e-4
    assert ledger["gross"]-ledger["neutrino"]==pytest.approx(ledger["heat"],rel=1e-12)
    assert final.x-initial.x==pytest.approx(-2*ledger["gross"]/(net_q("candidate")*MEV_PER_MOL),abs=2e-15)
    assert np.all(final.profiles[:,0]>1)
    assert np.all(final.profiles[:,0]<200)
    assert np.all(final.profiles[:,1]>5e6)


def test_split_report_rejects_wrong_fixture_or_incomplete_configuration():
    from verify_hot_coulomb_ppi_track import combine_reports, SOURCE_SHA256
    a={"source_sha256":SOURCE_SHA256,"mass":1.,"rows":[],"comparisons":{}}
    b={**a,"mass":2.}
    with pytest.raises(ValueError,match="fixture"):
        combine_reports(a,b)
    with pytest.raises(ValueError,match="incomplete"):
        combine_reports(a,a)
