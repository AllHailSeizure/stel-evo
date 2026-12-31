"""Independent wrapper controls without fetching or bundling author source."""
import numpy as np
import pytest

import verify_pc_eos_reference as audit


def test_source_authentication_and_strict_trace_cutoff(tmp_path):
    f=tmp_path/'eos26.f';f.write_text('wrong source')
    with pytest.raises(ValueError,match='exact bytes'):audit.authenticate(f)
    # Rejected before launching any executable: positive trace is not silently dropped.
    y={(1,1):1.-4e-9,(2,4):1e-9}
    with pytest.raises(ValueError,match='cutoff'):
        audit.execute(tmp_path/'not-a-binary',100,1e7,y,total=True)
    with pytest.raises(ValueError,match='outside'):
        audit.execute(tmp_path/'not-a-binary',100,1e3,y,total=True)


def test_pair_perturbation_preserves_baryons_and_charge():
    _,y=audit.composition(.5);old_ni,old_ye=audit.inventory(y)
    for p1,p2 in (((1,1),(1,1)),((1,1),(6,12)),((2,4),(2,4))):
        d=1e-5;q=audit.react(y,p1,p2,d);ni,ye=audit.inventory(q)
        assert ni==pytest.approx(old_ni-d,abs=1e-14)
        assert ye==pytest.approx(old_ye,abs=1e-14)
        out=tuple(z+w for z,w in zip(p1,p2));assert q[out]==pytest.approx(y.get(out,0)+d)
    with pytest.raises(ValueError):audit.react(y,(1,1),(6,12),.1)
    with pytest.raises(ValueError):audit.react(y,(1,1),(2,3),1e-5)
    with pytest.raises(ValueError):audit.inventory({(1,1):.5})


def test_forward_chemical_potential_derivative_independent_polynomial(monkeypatch):
    _,y=audit.composition(.5)
    def excess(exe,r,t,q):
        d=q.get((7,13),0.)
        # Known derivative at zero product, fixed arbitrary terms through quartic.
        return np.array([.07-.25*d+3*d*d+5*d**3-11*d**4])
    monkeypatch.setattr(audit,'excess_state',excess)
    for step in (1e-4,1e-5,1e-6):
        assert audit.pair_h(None,100,1e7,y,(1,1),(6,12),step)==pytest.approx(.25,abs=2e-10)
