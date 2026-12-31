"""Source reader and thermodynamic algebra controls without external data."""
import io
import math

import numpy as np
import pytest

from verify_cms_eos_reference import (A_RAD,check_mesa_builder_sources,exact_row,load_archive,mixing_control,
                                     parse_grid,pure_at_tp,state_from_row)


def ideal_row(T,rho,R=8e7,S=3e8):
    P=rho*R*T
    U=1.5*R*T
    # S units source MJ/kg/K; logarithmic dS at constant P and T.
    return np.array([math.log10(T),math.log10(P/1e10),math.log10(rho),
                     math.log10(U/1e10),math.log10(S/1e10),-1.,1.,2.5*R/S,-R/S,.4])


def test_matter_and_radiation_algebra_against_ideal_gas():
    T,rho,R=1e6,.01,8e7
    q=ideal_row(T,rho,R)
    s=state_from_row(q,radiation=False)
    assert s['pressure_cgs']==pytest.approx(rho*R*T,rel=1e-14)
    assert s['cv_erg_g_k']==pytest.approx(1.5*R,rel=1e-14)
    assert s['candidate_mesa_preprocess_matter_cv']==pytest.approx(1.5*R,rel=1e-14)
    assert s['gamma1']==pytest.approx(5/3,rel=1e-14)
    assert s['nabla_ad']==pytest.approx(.4,rel=1e-14)
    s=state_from_row(q,radiation=True)
    pr=A_RAD*T**4/3
    pg=rho*R*T
    cv=1.5*R+4*A_RAD*T**3/rho
    beta=pg/(pg+pr)
    g3=(pg+4*pr)/(rho*T*cv)
    assert s['pressure_cgs']==pytest.approx(pg+pr,rel=1e-14)
    assert s['energy_erg_g']==pytest.approx(1.5*R*T+3*pr/rho,rel=1e-14)
    assert s['entropy_erg_g_k']==pytest.approx(3e8+4*pr/(rho*T),rel=1e-14)
    assert s['gamma1']==pytest.approx(beta+(4-3*beta)*g3,rel=1e-14)
    q[6]=-1
    with pytest.raises(ValueError,match='unstable'):
        state_from_row(q,radiation=False)
    q=ideal_row(T,rho);q[8]=-100.
    with pytest.raises(ValueError,match='nonpositive'):
        state_from_row(q,radiation=False)


def test_strict_source_grid_reader_order_and_checksum(tmp_path):
    a=np.array([ideal_row(10**lt,10**lr) for lt in np.linspace(2,8,121)
                for lr in (-1.,-.95,-.9)])
    def b(x):
        stream=io.BytesIO(); np.savetxt(stream,x);return stream.getvalue()
    grid=parse_grid(b(a),2,-1,-.9)
    assert exact_row(grid,5,-.95)==pytest.approx(ideal_row(1e5,10**-.95))
    with pytest.raises(ValueError,match='not an exact'):
        exact_row(grid,5.025,-.95)
    a[[0,1]]=a[[1,0]]
    with pytest.raises(ValueError,match='axis/order'):
        parse_grid(b(a),2,-1,-.9)
    a[0,1]=np.nan
    with pytest.raises(ValueError,match='nonfinite'):
        parse_grid(b(a),2,-1,-.9)
    path=tmp_path/'not-authentic.tar.gz';path.write_bytes(b'not authentic')
    with pytest.raises(ValueError,match='checksum'):
        load_archive(path)
    (tmp_path/"TABLE_H_Trho_v1").write_bytes(b"bad table")
    with pytest.raises(ValueError,match="CMS input mismatch"):
        check_mesa_builder_sources(path,tmp_path)


def test_additive_volume_and_energy_at_same_pressure_temperature():
    T=1e5;R=1e8
    # Synthetic independent pure ideal rows with same P,T and different R.
    p_axis=np.array([1.,1.05,1.1]);t_axis=np.array([5.])
    def table(r):
        return t_axis,p_axis,np.array([[ideal_row(T,10**p*1e10/(r*T),r) for p in p_axis]])
    H,He=table(R),table(R/4)
    r=.725*R+.275*R/4
    rho=10**1.05*1e10/(r*T)
    mixed=(t_axis,np.array([math.log10(rho)]),np.array([[ideal_row(T,rho,r)]]))
    control=mixing_control(dict(Y275=mixed,Htp=H,Hetp=He),5,math.log10(rho))
    assert control['volume_law_density_over_interacting_minus_one']==pytest.approx(0,abs=2e-14)
    assert control['volume_law_energy_over_interacting_minus_one']==pytest.approx(0,abs=2e-14)
    with pytest.raises(ValueError,match='unsupported'):
        pure_at_tp(H,5,1.11)
