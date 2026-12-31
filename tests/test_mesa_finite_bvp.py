"""Offline controls for the frozen radiative finite-volume experiment."""
from types import SimpleNamespace
import math
import numpy as np
import pytest
from verify_mesa_finite_bvp import BVP, Mesh, q_bounds, encode, decode, split_three, G, C, CRAD


def test_exact_source_parameter_transform_and_rejections():
    t=np.array([6.6,6.9,7.1]);lo,hi=q_bounds(t)
    rho=(lo+hi)/2+2*t-12
    f,tt=encode(rho,t)
    np.testing.assert_allclose(f,.5,rtol=0,atol=3e-15)
    lr,lt=decode(f,tt)
    np.testing.assert_allclose(lr,rho,rtol=0,atol=1e-15)
    np.testing.assert_array_equal(lt,t)
    with pytest.raises(ValueError):encode(np.array([-2.]),np.array([6.6]))
    with pytest.raises(ValueError):decode(np.array([.5]),np.array([7.4]))
    with pytest.raises(ValueError):decode(np.array([-1e-4]),np.array([6.8]))


def test_refinement_preserves_exact_original_boundary_and_positions():
    a=np.array([.1,.3,.6]);b=np.array([.3,.6,.9]);m=(a+b)/2
    inner,faces,mids,parents,centers,complete=split_three(a,b,m)
    assert len(inner)==8
    np.testing.assert_array_equal(inner[1:],faces[:-1])
    np.testing.assert_array_equal(mids[centers],m)
    np.testing.assert_array_equal(faces[complete],b[:-1])
    np.testing.assert_array_equal(parents,[0,0,0,1,1,1,2,2])
    assert faces[-1]==pytest.approx(.8)


def test_elimination_fixes_source_outer_state_and_retains_inner_values():
    mesh=SimpleNamespace(rows=[{},{}],Pout=10.,Tout=10**6.9,comp=[None,None])
    eos=SimpleNamespace(invert=lambda p,t,c:(0.,0.,10**.8,0.))
    b=BVP(mesh,eos,None,True)
    rho=np.array([.8,.9]);temp=np.array([6.9,6.9]);y=b.pack(rho,temp)
    assert y.shape==(2,)
    r,t=b.unpack(y)
    np.testing.assert_allclose(r,[.8,.8]);np.testing.assert_allclose(t,temp)


def test_manufactured_face_equations_and_radiative_guard():
    mesh=Mesh.__new__(Mesh)
    mesh.w=np.array([.5]);mesh.faces=np.array([.2,.3]);mesh.mass=1e28
    mesh.dmm=np.array([1e27]);mesh.Lface=np.array([1e28,2e28]);mesh.rows=[{'zone':2},{'zone':1}]
    rf=np.array([1e9,1.2e9]); P0=1e15
    hydro=-G*.2*mesh.mass*mesh.dmm[0]/(4*math.pi*rf[0]**4)
    P=np.array([P0,P0+hydro]);T=np.array([5e6,5e6-10]);Tf=np.mean(T);Pf=np.mean(P)
    desired=(T[1]-T[0])/Tf*Pf/hydro
    k=desired*16*math.pi*CRAD*C*G*.2*mesh.mass*Tf**4/(3*mesh.Lface[0]*Pf)
    assert 0<desired<1
    ad=np.array([desired*2,desired*2]);K=np.array([k,k]);mesh.Pout=P[-1];mesh.Tout=T[-1]
    assert np.max(np.abs(mesh.residual(P,T,K,ad,rf,False)))<1e-9
    with pytest.raises(ValueError,match='radiative'):mesh.residual(P,T,K,ad/4,rf,True)


def test_independent_source_parity_is_a_qualification_gate():
    from verify_mesa_finite_bvp import independent_audit
    mesh=Mesh.__new__(Mesh)
    mesh.w=np.array([.5]);mesh.faces=np.array([.2,.3]);mesh.mass=1e28
    mesh.dm=np.array([1e27,1e27]);mesh.dmm=np.array([1e27]);mesh.r0=1e9;mesh.L0=0.
    mesh.heat=np.array([10.,10.]);mesh.Lface=np.cumsum(mesh.dm*mesh.heat)
    mesh.rows=[{'zone':2,'zbar':1.},{'zone':1,'zbar':1.}]
    mesh.comp=[SimpleNamespace(X=.7),SimpleNamespace(X=.6)]
    rho=np.array([1.,1.]);ri,rf,rm=mesh.geometry(rho)
    hydro=-G*.2*mesh.mass*mesh.dmm[0]/(4*math.pi*rf[0]**4)
    P=np.array([1e15,1e15+hydro]);T=np.array([5e6,5e6-10]);Tf=np.mean(T);Pf=np.mean(P)
    grad=(T[1]-T[0])/Tf*Pf/hydro
    K=np.full(2,grad*16*math.pi*CRAD*C*G*.2*mesh.mass*Tf**4/(3*mesh.Lface[0]*Pf))
    ad=np.full(2,2*grad);mesh.Pout=P[-1];mesh.Tout=T[-1]
    state=(rho,T,P,ad,K,ri,rf,rm)
    op=SimpleNamespace(independent=lambda *a:float(K[0]))
    def reference(density,temp,composition):
        i=0 if composition.X==.7 else 1
        return SimpleNamespace(pressure_cgs=P[i],nabla_ad=ad[i])
    ref=SimpleNamespace(evaluate=reference)
    assert independent_audit(mesh,ref,op,state)['public_eos_nabla_relative']==0.
    # Changing only ∇ad preserves hydro/radiative residuals and positivity,
    # but is independently disproved by source parity.
    bad=SimpleNamespace(evaluate=lambda d,t,c:SimpleNamespace(pressure_cgs=reference(d,t,c).pressure_cgs,nabla_ad=reference(d,t,c).nabla_ad*1.0001))
    with pytest.raises(ValueError,match='independent finite-volume'):independent_audit(mesh,bad,op,state)
