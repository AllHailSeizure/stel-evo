"""Independent offline controls for literal source composition polynomial."""
import math
from types import SimpleNamespace
import numpy as np
import pytest
from stel_evo.mesa_core_reference import MesaCoreComposition,CONVENTION,_composition_weights
from verify_mesa_composition_energy import source_derivative_weights
from verify_mesa_composition_interpolation import original_x_polynomial,z_nodes,calculate_polynomial,decomposition,confirm_support


@pytest.mark.parametrize('x',[.4768,.5,.500001,.599999,.6,.699999,.7])
def test_original_closed_coefficients_against_independent_product_rule(x):
    c=MesaCoreComposition(x,.0203,CONVENTION);weights=_composition_weights(c);d=source_derivative_weights(x,weights)
    ids,values,derivatives=original_x_polynomial(x)
    zweight=sum(w for z,n,w in weights[:4])
    np.testing.assert_array_equal(ids,[n for z,n,w in weights[:4]])
    np.testing.assert_allclose(values,[w/zweight for z,n,w in weights[:4]],rtol=1e-12,atol=1e-14)
    np.testing.assert_allclose(derivatives,d[:4]/zweight,rtol=1e-12,atol=1e-13)


@pytest.mark.parametrize('x',[.5,.6])
def test_exact_interior_knot_C1_for_arbitrary_native_log_values(x):
    # Non-polynomial node values test the actual combined interpolation;
    # these are manufactured scalar log-E data, not an EOS benchmark.
    j=int(np.searchsorted(np.arange(10)/10,x,side='left'))
    states={(1,i/10,z):{'energy':math.exp(24+math.sin(i*1.4)+z*i)} for i in range(10) for z in (.02,.04)}
    a,d=calculate_polynomial(states,1,x,.0203,j);b,e=calculate_polynomial(states,1,x,.0203,j+1)
    assert a==pytest.approx(b,rel=1e-14)
    assert d==pytest.approx(e,rel=1e-13)


def test_decomposition_preserves_original_total_and_strict_upper_bound():
    r=decomposition(101.,100.1,99.9,100.)
    assert r['total']==pytest.approx(.01)
    assert r['closure']<1e-14
    assert sum(w for z,w in z_nodes(.0203))==pytest.approx(1.)
    with pytest.raises(ValueError,match='outside bounded mixed core'):confirm_support(SimpleNamespace(),10.,1e7,.700001,.02)
