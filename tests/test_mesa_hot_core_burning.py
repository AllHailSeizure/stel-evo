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
