import sys
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from verify_mesa_outer_opacity_coordinates import coordinate_calculator
from verify_mesa_outer_opacity import low_independent_table


def test_libm_coordinates_are_exactly_float32_and_source_boundary_aware():
    try:coords=coordinate_calculator()
    except ValueError:pytest.skip('external GNU/Linux libm research route unavailable')
    r=np.linspace(-8,1,19);t=np.linspace(2.7,4.5,85);a,b=coords(.3,3.82,r,t)
    # Exact synthetic current native diagnostic coordinates, not actual
    # archived source-state outputs.
    assert a==float(np.float32(a)) and b==float(np.float32(b))
    assert abs(a-.3)<1e-6 and abs(b-3.82)<1e-6
    a,b=coords(1.,4.5,r,t);assert a<1 and b<4.5
    f=low_independent_table(.1*r[None,:]+.2*t[:,None],r,t,coords);assert abs(f(.3,3.82)-(.1*.3+.2*3.82))<1e-6
