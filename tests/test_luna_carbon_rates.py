"""No third-party data bundled; independently manufactured numerical controls."""
import numpy as np
import pytest

from verify_luna_carbon_rates import EvaluatedCarbonTable,authenticate,parse_supplement


def test_authentication_and_missing_header(tmp_path):
    p=tmp_path/'fake.pdf';p.write_bytes(b'%PDF invalid')
    with pytest.raises(ValueError,match='pinned exact'):authenticate(p)
    with pytest.raises(ValueError,match='heading'):parse_supplement('wrong file')


def test_exact_gamow_shape_and_no_extrapolation():
    t=np.linspace(7e6,40e6,15)
    def exact(t):
        t9=t/1e9
        median=1e8*t9**(-2/3)*np.exp(-15*t9**(-1/3))
        return np.array([.95*median,median,1.06*median])
    rows=np.column_stack((t,np.array([exact(v) for v in t])))
    table=EvaluatedCarbonTable(rows[::2])
    for v in t:
        assert np.max(np.abs(table(v)/exact(v)-1))<1e-12
    with pytest.raises(ValueError,match='no extrapolation'):table(6.99e6)
    with pytest.raises(ValueError,match='no extrapolation'):table(40.01e6)
    with pytest.raises(ValueError,match='source rate table'):
        EvaluatedCarbonTable(rows[:,[0,2,1,3]])
    with pytest.raises(ValueError,match='source rate table'):
        EvaluatedCarbonTable(rows[::-1])
