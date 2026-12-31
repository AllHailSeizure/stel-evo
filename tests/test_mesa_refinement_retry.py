import math,sys
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from verify_mesa_refinement_retry import audited_jacobian,JAC_GATE
from verify_mesa_interior_bvp import masks,MIN_STEP


def test_audited_sparse_colored_uncolored_and_halfstep_parity():
    n=4;z=np.linspace(.1,1.3,3*n);h=np.full(3*n,1e-6);calls=[]
    def f(x):
        calls.append(x.copy());r=np.zeros(3*n)
        for i in range(3*n):
            for j in masks(n,i):r[j]+=math.sin(x[i]*(1+j*.01))+.5*x[i]**2
        return r
    J,a=audited_jacobian(f,z,h,n,((0,0),(0,1),(1,0),(1,1),(2,0),(2,1)))
    assert len(calls)==36 and len(a)==6 and all(q['qualified'] for q in a)
    assert max(max(q['colored_uncolored'],q['uncolored_half'],q['colored_half']) for q in a)<1e-8
    bad=h.copy();bad[0]=1.5*MIN_STEP
    with pytest.raises(ValueError,match='below frozen'):audited_jacobian(f,z,bad,n,((0,0),))


def test_audit_propagates_physical_derivative_rejection():
    n=3;y=np.zeros(3*n);h=np.full(3*n,1e-6)
    def f(x):
        if x[0]>0:raise ValueError('synthetic invalid physical perturbation')
        return x
    with pytest.raises(ValueError,match='invalid physical'):audited_jacobian(f,y,h,n,((0,0),))
