from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from localize_mesa_pair_components import derivative,candidate_components
from stel_evo import coulomb_reference as c
import math
import pytest

def test_component_linear_derivative_preserves_sign():
    h=1e-5
    assert derivative([1+2*j*h for j in range(5)],h)==pytest.approx(-2,abs=1e-9)

def test_candidate_component_assembly_manufactured():
    y={(1,1):.7,(2,4):.3/4}
    v,*_=candidate_components(100.,15e6,y)
    assert math.fsum(v)==pytest.approx(c._excess(100.,15e6,y),abs=1e-12)
