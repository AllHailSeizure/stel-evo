import math,sys
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from verify_mesa_full_faces import face_formula,face_residual,cell_geometry_and_energy,G,C,CRAD


def test_exact_synthetic_face_hydrostatic_radiative_and_gradient_split():
    m=1e33;r=4e10;dm_o=2e30;dm_i=1e30;dm=.5*(dm_o+dm_i);P=1e16;T=2e6;k=.5;ad=.4;L=3e33;a=dm_o/(dm_o+dm_i);dp=-G*m*dm/(4*math.pi*r**4);po=P+a*dp;pi=P-(1-a)*dp;pr=CRAD*T**4/3;gradr=P*k*L/(16*math.pi*C*G*m*pr);grad=.5*gradr;dT=grad*dp*T/P;to=T+a*dT;ti=T-(1-a)*dT
    q=face_formula(po,pi,to,ti,k,k,ad,ad,dm_o,dm_i,m,r,L)
    assert q['alpha_inner']==a and abs(q['hydrostatic_relative'])<1e-12
    assert q['grad_temperature']==pytest.approx(grad,rel=1e-10)
    assert q['grad_rad_face']==pytest.approx(gradr,rel=1e-12)
    assert q['lum_rad']==pytest.approx(.5*L,rel=1e-10)
    assert q['lum_rad_direct_diffusion']==pytest.approx(.5*L,rel=1e-10)
    row=dict(lum_erg_s=L,lum_rad=.5,lum_conv=.5,gradr=gradr,gradr_sub_grada=gradr-ad,gradT=grad)
    assert face_residual(q,row,L)['maximum_absolute']<1e-10
    with pytest.raises(ValueError):face_formula(pi,po,to,ti,k,k,ad,ad,dm_o,dm_i,m,r,L)


def test_cell_luminosity_cancellation_not_hidden_by_display_floor():
    dtype=[(k,'f8') for k in ('zone','mass_grams','radius_cm','lum_erg_s','logdq','mmid','logRho','eps_nuc','eps_grav','non_nuc_neu')];x=np.zeros(2,dtype=dtype);x['zone']=[1,2];x['mass_grams']=[2.,1.];x['radius_cm']=[2.,1.];x['lum_erg_s']=[1.,1.];x['logdq']=math.log10(.5);x['mmid']=[1.5,.5];x['logRho']=np.log10([1/(4*math.pi/3*7),1/(4*math.pi/3)]);x['eps_nuc']=[1e-14,1.];h=dict(msun='1',rsun='1',lsun='1',star_mass='2')
    dm,c,meta=cell_geometry_and_energy(x,h)
    assert meta['cell_geometry_qualified_count']==2
    assert not c[0]['local_energy_qualified'] and c[0]['energy_relative_unfloored']==-1.
    assert c[0]['energy_relative_display_floor']==pytest.approx(-.01,rel=1e-12)
    assert meta['global_energy_qualified']
