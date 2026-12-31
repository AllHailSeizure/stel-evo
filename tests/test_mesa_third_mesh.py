import sys,math
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from verify_mesa_third_mesh import split_three,SELECTED9
from verify_mesa_interior_bvp import cumsum_exact


def test_equal_mass_third_preserves_all_original_common_boundaries():
    widths=np.array([1.,2.,.75,3.5]);heat=np.array([1.,4.,2.,.01]);p=np.array([777,777,776,24]);m=cumsum_exact(widths);mid=m-.5*widths;L=cumsum_exact(widths*heat)
    dm,h,z,m9,mid9,L9=split_three(widths,heat,p)
    assert np.array_equal(z,np.repeat(p,3)) and np.array_equal(h,np.repeat(heat,3))
    assert np.allclose(m9[2::3],m,rtol=1e-15) and np.allclose(mid9[1::3],mid,rtol=1e-15)
    assert np.allclose(L9[2::3],L,rtol=1e-15) and math.fsum(dm)==pytest.approx(math.fsum(widths))


def test_selected_third_columns_preserve_preceding_physical_locations_and_colors():
    from verify_mesa_refinement_retry import SELECTED
    assert SELECTED9==tuple((f,3*i+(2 if f==2 else 1)) for f,i in SELECTED)
    assert {(f,i%2) for f,i in SELECTED9}=={(f,p) for f in range(3) for p in range(2)}
