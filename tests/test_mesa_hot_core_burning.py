import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from verify_mesa_hot_core_burning import TRACE,PARENTS,allocate,explicit_balance,linear_balance,relative
import pytest

def test_trace_mass_allocation_preserves_explicit_spectators_and_baryons():
    n={s:(1,1) for s in (*TRACE,*PARENTS)}
    parent=dict.fromkeys(PARENTS,.125);trace=dict.fromkeys(TRACE,1e-5)
    for mode in ("proportional","proton_only"):
        x=allocate(parent,trace,mode,n)
        assert sum(x.values())==pytest.approx(1)
        assert x['ne20']==pytest.approx(.125 if mode=='proton_only' else .125*(1-1e-4))
    with pytest.raises(ValueError,match='trace mass'):
        allocate(parent,dict.fromkeys(TRACE,.1),mode,n)

def test_affine_trace_matrix_independent_chain():
    # A synthetic linear A -> d -> B, with all other traces destroyed
    # and entirely specified artificial rates; no physical data.
    rows=[dict(id='make',reactants=['p'],products=['d']),dict(id='destroy',reactants=['d'],products=['he3'])]
    l={'make':2.,'destroy':4.}; y={'p':.5,'he3':.1,**dict.fromkeys(TRACE,0.)}
    for s in TRACE[1:]:
        rows.append(dict(id='sink_'+s,reactants=[s],products=['he4']));l['sink_'+s]=2.
    v=linear_balance(y,l,rows)
    assert v['d']==pytest.approx(.25)
    assert all(v[s]==0 for s in TRACE[1:])
    assert relative(0,0,1e-40)==0

def test_evaluated_synthetic_report_serializes_numpy_gates():
    # Use a manufactured H/He reservoir with zero CNO parent fractions,
    # not actual archived data, to exercise the evaluated branch.
    from decimal import Decimal
    from importlib.resources import files
    import json
    from verify_mesa_hot_core_burning import one_state,rates_decimal,scalar
    data=json.loads(files('stel_evo').joinpath('hydrogen_rates.json').read_text())
    n={a['name']:(a['A'],a['Z']) for a in data['isotopes']}
    n.update(ne20=(20,10),mg24=(24,12))
    m={(a['A'],a['Z']):Decimal(str(a['atomic_mass_excess_mev'])) for a in data['isotopes']}
    m[(20,10)]=m[(24,12)]=Decimal(0)
    parent=dict.fromkeys(PARENTS,0.);parent.update(p=.7,he4=.28,ne20=.01,mg24=.01)
    coeff={r['id']:[(s['label'],tuple(Decimal(str(v)) for v in s['a'])) for s in r['sets']] for r in data['reactions']}
    rates=rates_decimal(coeff,15e6)
    out=one_state(parent,100.,15e6,1e17,data['reactions'],n,m,rates,'bare','proportional',None,None)
    assert 'gates' in out
    assert json.loads(json.dumps(out,default=scalar,allow_nan=False))['gates']==out['gates']
