import sys
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from verify_native_hydrostatic_shells import gravity, independent_gravity,COUNTS

@pytest.mark.parametrize('n',COUNTS)
def test_uniform_gravity_and_virial(n):
    v=np.full(n,1/n);e,g=gravity(v)
    assert abs(e+.6)<1e-12
    assert abs(3*v@g+e)<1e-12
    ei,gi=independent_gravity(v)
    assert abs(e-ei)<1e-12
    assert np.max(abs(g-gi))<1e-12

@pytest.mark.parametrize('n',COUNTS)
def test_nonuniform_gravity_gradient(n):
    v=np.exp(np.linspace(-.035,.01,n))/n;e,g=gravity(v)
    ei,gi=independent_gravity(v)
    assert abs(e-ei)<1e-12
    assert np.max(abs(g-gi))<1e-11
    assert abs(3*v@g+e)<1e-12
    for j in range(n):
        h=1e-5*v[j];a=v.copy();b=v.copy();a[j]+=h;b[j]-=h
        fd=(gravity(a)[0]-gravity(b)[0])/(2*h)
        assert abs(fd/g[j]-1)<1e-7

def test_invalid_volumes():
    for v in ([],[0.],[-1.],[float('nan')],[[1.]]):
        with pytest.raises(ValueError):gravity(v)


def test_full_offline_shell_and_continuum_paths(monkeypatch):
    import verify_native_hydrostatic_shells as m
    # Analytic normalized fixed-entropy ideal polytrope P=rho**(5/3),
    # u=P/(rho*(gamma-1)); no native EOS or actual archived inputs here.
    class Eos:
        calls=0
    class Analytic:
        def __init__(self,driver,rho,temp,ab):
            self.eos=Eos();self.rho=rho;self.temp=temp;self.pext=1.;self.e0=1.5/rho;self.beta=.05;self.p0={'native':{'gamma1':5/3}};self.max_entropy_error=0.
        def isentrope(self,z,independent=False):
            assert m.RHO_BOUNDS[0]<=z<=m.RHO_BOUNDS[1]
            return dict(z=z,t=(2/3)*z,p=np.exp((5/3)*z),e=np.exp((2/3)*z),gamma=5/3,entropy_error=0.)
    monkeypatch.setattr(m,'FixedEntropy',Analytic)
    s=[m.shell_control(None,1.,1.,None,n) for n in m.COUNTS]
    c=[m.continuous_control(None,1.,1.,None,n) for n in m.ISENTROPE_COUNTS]
    assert all(x['qualified'] for x in s+c), (s,c)
    d=[m.compare_shells(a,c[-1]) for a in s]
    assert all(d[2][k]<d[1][k]<d[0][k] for k in ('radius','omega','pressure'))
    assert d[-1]['pressure']<m.FINE_PROFILE_TOL
    import json
    json.dumps(dict(shells=s,continuous=c,comparison=d),allow_nan=False)
