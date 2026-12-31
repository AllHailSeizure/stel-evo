import sys
from pathlib import Path
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from verify_mesa_steady_cox import cubic,A0
from verify_mesa_cox_localization import high_precision


def test_high_efficiency_subtraction_and_root_amplification_are_separate():
    delta=1e50;gamma,_=cubic(delta);r=1e10;a=.4;c1=gamma/delta;c2=c1*gamma;zeta=A0*c2*gamma;grad=a+(r-a)*(c1+c2)
    q=high_precision(delta,gamma,r,a,zeta,grad)
    assert q['mathematical_qualified'] and q['decomposition_closure']<=1e-12
    assert q['original_explicit_relative']>1e-10
    # The reference remains correct, but a deliberately wrong rounded-root
    # input is identified in the decomposition rather than tuned away.
    wrong=gamma*(1+1e-7);c1=wrong/delta;c2=c1*wrong;zeta2=A0*c2*wrong;grad2=a+(r-a)*(c1+c2)
    w=high_precision(delta,wrong,r,a,zeta2,grad2)
    assert abs(w['rounded_root_scaled_residual'])>1e-8 and abs(w['rounded_root_amplification'])>1.
    assert not w['mathematical_qualified'] or abs(w['rounded_root_signed_relative'])>1e-8


def test_raw_and_effective_velocity_distinct_archive_fields():
    import math
    from verify_mesa_cox_localization import velocity_observation,G,ALPHA
    P=1e12;g=1e3;rho=.1;H=min(P/(g*rho),math.sqrt(P/G)/rho);lam=ALPHA*H
    rawD=1e10;effD=2e10;rawv=3*rawD/lam;effv=3*effD/lam
    q=velocity_observation({'g':g,'rho':rho,'model':{'conv_vel':rawv}},{'raw_archive':{'pressure_face':P}},{'conv_vel':effv,'mlt_mixing_length':lam,'log_mlt_D_mix':math.log10(rawD),'log_D_mix':math.log10(effD),'log_D_conv':math.log10(effD)})
    assert q['original_model_vs_logged_relative']==pytest.approx(-.5)
    assert q['conditional_effective_qualified'] and q['conditional_effective_vs_logged_relative']==pytest.approx(0.,abs=1e-12)
    assert q['model_raw_velocity_over_correlated_raw_archive']==pytest.approx(0.,abs=1e-12)
