from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
import pytest
from verify_mesa_actual_pair_screening import fixed_steps,PAIRS
from verify_pc_eos_reference import react

def test_frozen_stencil_respects_reactant_multiplicity_and_charge():
    y={(1,1):.8,(6,12):.2/12}
    steps=fixed_steps(y,(1,1),(1,1))
    for h in steps:
        for k in range(5):
            q=react(y,(1,1),(1,1),k*h)
            assert min(q.values())>=0
            assert sum(a*v for (z,a),v in q.items())==pytest.approx(1)
    with pytest.raises(ValueError,match='absent'):
        fixed_steps(y,(2,3),(2,3))
    with pytest.raises(ValueError,match='minimum'):
        fixed_steps({(1,1):.9,(2,3):1e-10},(2,3),(2,3))

def test_no_unobserved_trace_or_full_weak_reactions_in_pair_matrix():
    assert len(PAIRS)==6
    assert {s for _,a,b in PAIRS for s in (a,b)}=={'p','he3','he4','c12','n14','o16'}
    assert PAIRS[0][0]=='pp_entrance'
