import json
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from decimal import Decimal
import numpy as np
import pytest
from verify_mesa_hot_core_burning import PARENTS
from verify_mesa_hot_transient import composition,Reference,scalar

def test_only_oxygen_isotope_replacement_and_explicit_traces():
    parent=dict.fromkeys(PARENTS,.125)
    for o17 in (0.,1e-4,1e-3):
        x=composition(parent,o17)
        assert x['o16']+x['o17']==pytest.approx(parent['o16'])
        assert x['ne20']==parent['ne20']
        assert x['d']==0
        assert sum(x.values())==pytest.approx(1)
    with pytest.raises(ValueError):composition(parent,.005)
    assert json.loads(json.dumps({'bool':np.bool_(True),'int':np.int64(1)},default=scalar))=={'bool':True,'int':1}

def test_independent_extent_weak_charge_rest_energy_audit():
    # Exact binary fractions for toy p+p -> d weak reaction, no actual archive.
    nuclides={'p':(1,1),'d':(2,1),'ne20':(20,10),'mg24':(24,12)}
    initial={'p':.75,'d':0.,'ne20':.125,'mg24':.125}
    masses={(1,1):Decimal(7),(2,1):Decimal(13),(20,10):Decimal(0),(24,12):Decimal(0)}
    rows=[dict(id='pp',reactants=['p','p'],products=['d'],group='pp',weak='beta_plus',neutrino_mev=.25)]
    ref=Reference(rows,nuclides,masses,{'pp':1.},1,1e7,'bare',None,initial)
    ext=np.array([.125]);end=np.array([.5,.125])
    report=ref.audit(end,ext)
    assert report['qualified']
    assert report['energy'][2]==pytest.approx(.75*report['energy'][0])
    assert not ref.audit(end,np.array([.25]))['qualified']

def test_loss_time_coefficient_not_equilibrium_abundance():
    from verify_mesa_hot_core_burning import TRACE
    from verify_mesa_hot_transient import destruction_coefficients
    y={'p':.5,**dict.fromkeys(TRACE,0.)}
    rows=[dict(id=s,reactants=[s,'p'],products=['he4']) for s in TRACE]
    l=dict.fromkeys(TRACE,2.)
    assert destruction_coefficients(y,l,rows)==dict.fromkeys(TRACE,1.)

def test_manufactured_full_graph_initial_rate_and_report():
    from importlib.resources import files
    from verify_mesa_hot_core_burning import rates_decimal
    data=json.loads(files('stel_evo').joinpath('hydrogen_rates.json').read_text())
    n={a['name']:(a['A'],a['Z']) for a in data['isotopes']};n.update(ne20=(20,10),mg24=(24,12))
    m={(a['A'],a['Z']):Decimal(str(a['atomic_mass_excess_mev'])) for a in data['isotopes']}
    m[(20,10)]=m[(24,12)]=Decimal(0)
    parent=dict(p=.7,he3=1e-6,he4=.279999,c12=.005,n14=.003,o16=.01,ne20=.001,mg24=.001)
    coeff={r['id']:[(c['label'],tuple(Decimal(str(v)) for v in c['a'])) for c in r['sets']] for r in data['reactions']}
    rates=rates_decimal(coeff,15e6)
    x=composition(parent,.001)
    ref=Reference(data['reactions'],n,m,rates,100.,15e6,'bare',None,x)
    report=ref.local(x)
    assert report['qualified']
    assert json.loads(json.dumps(report,default=scalar,allow_nan=False))['qualified']

def test_independent_signed_sum_preserves_cancellation_residue():
    from localize_mesa_hot_transient import signed_sum
    # Exact sum of binary64 constituents rather than a cancellation-prone
    # accumulation: this diagnostic does not alter any RHS gate.
    assert signed_sum([1e20,1.,-1e20])==1.
    assert signed_sum([1e-30,-1e-30,1e-100])==1e-100
