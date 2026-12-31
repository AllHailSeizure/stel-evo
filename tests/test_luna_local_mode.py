"""Fixture tests do not contain author numerical tables; actual source audited separately."""
from dataclasses import FrozenInstanceError
import hashlib
import inspect
import json

import numpy as np
import pytest

import stel_evo.luna_carbon_rates as luna
from stel_evo.hydrogen import Abundances,REACTIONS,coefficients,evaluate,burn
from stel_evo.evolution import initialize


def fixture(monkeypatch,*,unit='cm^3 s^-1 mol^-1'):
    rates=coefficients(15e6)
    a=[];b=[]
    for t in luna._NODES:
        rr=coefficients(t);i=REACTIONS.index('c12p');j=REACTIONS.index('c13p')
        a.append((t,.60*rr[i],.70*rr[i],.80*rr[i]));b.append((t,.80*rr[j],.85*rr[j],.90*rr[j]))
    payload=dict(schema_version=1,source_url=luna.SOURCE_URL,source_sha256=luna.SOURCE_SHA256,
                 temperature_unit='K',rate_unit=unit,columns=['temperature_k','low','median','high'],
                 tables={'c12p':a,'c13p':b})
    raw=(json.dumps(payload,sort_keys=True,separators=(',',':'))+'\n').encode('ascii')
    # A manufactured fixture; substitute only the expected artifact digest to
    # exercise acceptance logic without redistributing any source table.
    monkeypatch.setattr(luna,'TABLE_SHA256',hashlib.sha256(raw).hexdigest())
    monkeypatch.setattr(luna,'TABLE_BYTES',len(raw))
    return raw


def test_explicit_authenticated_source_and_independent_band_selection(monkeypatch,tmp_path):
    raw=fixture(monkeypatch)
    p=tmp_path/'table.json';p.write_bytes(raw)
    m=luna.LunaCarbonRates.from_file(p,c12_band='low',c13_band='high')
    base=coefficients(15e6);q=coefficients(15e6,luna_carbon=m)
    i,j=REACTIONS.index('c12p'),REACTIONS.index('c13p')
    keep=[k for k in range(len(q)) if k not in (i,j)]
    assert np.array_equal(base[keep],q[keep]);assert q[i]==pytest.approx(.6*base[i]);assert q[j]==pytest.approx(.9*base[j])
    assert np.array_equal(base,coefficients(15e6,luna_carbon=None))
    assert m.bands==('low','high')
    with pytest.raises(FrozenInstanceError):m.c12_band='median'
    with pytest.raises(ValueError,match='7..40'):coefficients(6.99e6,luna_carbon=m)
    with pytest.raises(ValueError,match='exact SHA256'):luna.LunaCarbonRates(raw[:-1],c12_band='median',c13_band='median')
    with pytest.raises(ValueError,match='band'):luna.LunaCarbonRates(raw,c12_band='automatic',c13_band='median')
    with pytest.raises(TypeError):coefficients(15e6,luna_carbon='LUNA')


def test_reject_wrong_source_units_even_with_expected_fixture_digest(monkeypatch):
    raw=fixture(monkeypatch,unit='cm^-3 s^-1 mol^-1')
    with pytest.raises(ValueError,match='units'):luna.LunaCarbonRates(raw,c12_band='median',c13_band='median')


def test_bare_local_source_preserves_weak_conventions_and_energy(monkeypatch):
    raw=fixture(monkeypatch);m=luna.LunaCarbonRates(raw,c12_band='median',c13_band='median')
    a=Abundances.from_mass_fractions({'p':.7,'he4':.28,'c12':.003,'c13':.002,'n14':.001,'o16':.014})
    old=evaluate(100,15e6,a,screening='none');new=evaluate(100,15e6,a,screening='none',luna_carbon=m)
    changed=(REACTIONS.index('c12p'),REACTIONS.index('c13p'))
    assert np.array_equal(old.flux[[i for i in range(len(REACTIONS)) if i not in changed]],new.flux[[i for i in range(len(REACTIONS)) if i not in changed]])
    assert new.luna_carbon_sha256==m.sha256 and new.luna_carbon_bands==m.bands
    assert 'other rates/weak convention frozen' in new.provenance
    q=burn(100,15e6,a,1e11,screening='none',luna_carbon=m)
    assert q.max_baryon_drift<1e-10 and q.energy_residual<1e-5
    assert q.heat_erg_g==pytest.approx(q.gross_erg_g-q.reaction_neutrino_erg_g,rel=1e-15)
    assert q.luna_carbon_sha256==m.sha256 and q.luna_carbon_bands==m.bands
    with pytest.raises(ValueError,match='screening'):
        evaluate(100,15e6,a,screening='weak_debye',luna_carbon=m)
    with pytest.raises(ValueError,match='screening'):
        burn(100,15e6,a,1e11,screening='weak_debye',luna_carbon=m)
    # No new source argument accepted by coupled evolution/checkpoint path.
    assert 'luna_carbon' not in inspect.signature(initialize).parameters
