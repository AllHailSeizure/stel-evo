import math,sys
from pathlib import Path
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from verify_mesa_steady_cox import cubic,cardano,cox,A0


@pytest.mark.parametrize('delta',[1e-120,1e-20,1e-5,1.,1e10,1e80,1e250])
def test_normalized_cubic_independent_cardano(delta):
    x,r=cubic(delta);y=cardano(delta)
    assert r<=1e-12 and x==pytest.approx(y,rel=1e-10,abs=0.)
    assert (x/delta)*(1+x*(1+A0*x))==pytest.approx(1.,rel=1e-12)


def test_stable_and_thick_unstable_and_rejected_source():
    s=cox(1e15,2e6,.1,.3,1e4,1e8,.2,.4)
    assert s['conv_vel']==s['D']==s['lum_conv_fraction']==0 and s['gradT']==.2
    u=cox(1e15,2e6,.1,.3,1e4,1e8,.5,.4,2e8,1.,1.)
    assert u['internal_qualified'] and .4<u['gradT']<.5 and u['D']==pytest.approx(u['conv_vel']*1e8/3)
    assert u['lum_conv_fraction']+u['lum_rad_fraction']==pytest.approx(1.,abs=1e-10)
    with pytest.raises(ValueError,match='optically thick'):cox(1e15,2e6,.1,.3,1e4,1.,.5,.4,2e8,1.,1.)
    with pytest.raises(ValueError,match='lacks admitted'):cox(1e15,2e6,.1,.3,1e4,1e8,.5,.4)
