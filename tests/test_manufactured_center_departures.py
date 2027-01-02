"""Offline independent controls for manufactured center-departure coordinates."""
from decimal import Decimal, localcontext
import math

import numpy as np
import pytest

from stel_evo.structure import (
    _center_departures, _original_coordinates, _original_interval_rms,
    solve_structure, StructureGuess, GreyBoundary, Scales,
    GREY_CGS_2022_CONSTANTS_ID,
)
from stel_evo.microphysics import Composition, ConstantHeating, ConstantOpacity


def test_transform_and_chain_rule_independent_analytic():
    x = np.geomspace(1e-4, 1, 64)
    e = 1.7
    # Analytic original-coordinate functions and derivatives, independently
    # differentiated physical q,h,P,T rather than transformed RHS.
    q, h = .34 - .12*x*x, .57 - .13*x*x
    lp, lt = -.8*x*x, -.2*x*x
    rho = np.exp(-.6*x*x)
    original = np.array([np.log(q), h, lp, lt])
    transformed = np.array([q-rho/3, h-e*rho/3, lp, lt])
    np.testing.assert_allclose(_center_departures(original,e), transformed,
                               atol=2e-16,rtol=2e-14)
    d_original = np.array([-.24*x/q, -.26*x, -1.6*x, -.4*x])
    drho = -1.2*x*rho
    d_transformed = np.array([-.24*x-drho/3, -.26*x-e*drho/3, -1.6*x, -.4*x])
    values, derivatives = _original_coordinates(transformed,e,d_transformed)
    np.testing.assert_allclose(values,original,atol=2e-15,rtol=2e-14)
    np.testing.assert_allclose(derivatives,d_original,atol=2e-15,rtol=2e-14)


def test_independent_quadrature_detects_incorrect_center_derivative():
    e = 1.7
    nodes = np.array([.0001,.00012,.01,.5,1.0])
    def spline(x, order=0):
        q,h = .34-.12*x*x,.57-.13*x*x
        rho=np.exp(-.6*x*x)
        if order==0:
            return np.array([q-rho/3,h-e*rho/3,-.8*x*x,-.2*x*x])
        drho=-1.2*x*rho
        return np.array([-.24*x-drho/3,-.26*x-e*drho/3,-1.6*x,-.4*x])
    def rhs(x,y):
        return np.array([-.24*x/(.34-.12*x*x),-.26*x,-1.6*x,-.4*x])
    def wrong(x,order=0):
        out=spline(x,order)
        if order==1:
            out[0,x<nodes[1]]+=1e-7
        return out
    for order in (8,16):
        assert _original_interval_rms(spline,nodes,rhs,e,order)<1e-13
        assert _original_interval_rms(wrong,nodes,rhs,e,order)>1e-8


def test_center_interpolation_cancellation_control():
    with localcontext() as ctx:
        ctx.prec=60
        a,b=map(Decimal,("0.00010852616733141947","0.00010853988245513243"))
        w=b-a
        for offset,coef in (((Decimal(1)/3).ln(),-Decimal(".3")*Decimal("6.8")**2),
                            (Decimal(1)/3,-Decimal(".1")*Decimal("6.8")**2)):
            exact=coef*(a+b)
            anchored=(float(offset+coef*b*b)-float(offset+coef*a*a))/float(w)
            shifted=(float(coef*b*b)-float(coef*a*a))/float(w)
            assert abs(Decimal(anchored)-exact)>Decimal("1e-10")
            assert abs(Decimal(shifted)-exact)<Decimal("1e-13")


def test_departure_opt_in_explicit_and_legacy_unchanged():
    args=(GreyBoundary(1e10,1e7,10),Scales(100,2e7,1),
          Composition(.7,.28,.02),ConstantOpacity(.01),ConstantHeating(1))
    with pytest.raises(ValueError,match="opt-in manufactured EOS"):
        solve_structure(*args,center_departure_coordinates=True)
    with pytest.raises(ValueError,match="manufactured grey constant"):
        solve_structure(*args[:-1],lambda s:1,
          eos_constants_id=GREY_CGS_2022_CONSTANTS_ID,center_departure_coordinates=True)
    with pytest.raises(TypeError,match="must be a bool"):
        solve_structure(*args,center_departure_coordinates=1)


def test_initial_guess_contract():
    r=np.array([0.,1.,2.])
    g=StructureGuess(r,[0.,1.,8.],[3.,2.,1.],[4.,3.,2.],[0.,2.,3.])
    r[1]=1.5
    assert g.radius_cm[1]==1.
    assert not g.radius_cm.flags.writeable
    with pytest.raises(ValueError,match="regular positive"):
        StructureGuess([0.,1.,2.],[0.,1.,1.],[3.,2.,1.],[4.,3.,2.],[0.,2.,3.])
def test_dual_mesh_marks_union_and_bisects_deterministically():
    from stel_evo.structure import _dual_mesh, StructureError
    n=np.array([.001,.01,.1,1.])
    # first interval fails only original, last only transformed; middle passes.
    metrics=[np.array([2.,.4,.2]),np.array([.2,.4,2.])]
    expected=np.array([.001,.0055,.01,.1,.55,1.])
    np.testing.assert_allclose(_dual_mesh(n,metrics,1.,6),expected)
    with pytest.raises(StructureError,match="exceeds"):
        _dual_mesh(n,metrics,1.,5)
    with pytest.raises(StructureError,match="no marked"):
        _dual_mesh(n,[np.zeros(3)],1.,6)
    lo=1.
    hi=np.nextafter(lo,2.)
    with pytest.raises(StructureError,match="cannot advance"):
        _dual_mesh(np.array([lo,hi]),[np.array([2.])],1.,3)


def test_dual_metric_algorithm_reuses_spline_and_vector_norm(monkeypatch):
    from types import SimpleNamespace
    import stel_evo.structure as st
    initial=np.array([.001,.01,.1,1.])
    seed=np.zeros((4,4))
    calls=[]
    def fake_solve(fun,bc,mesh,y,**kw):
        calls.append((mesh.copy(),y.copy(),kw))
        return SimpleNamespace(x=mesh,rms_residuals=np.zeros(len(mesh)-1),
                status=0,success=True,message="test",niter=1,
                y=np.ones((4,len(mesh))),sol=lambda x,order=0: np.full((4,len(x)),.25))
    def fake_components(sol,nodes,fun,order,*,e):
        out=np.zeros((len(nodes)-1,4))
        if len(calls)==1:
            # each coordinate individually below tolerance, but vector fails;
            # failures in two different systems/intervals.
            out[0 if e is not None else -1,:2]=.8
        return out
    monkeypatch.setattr(st,"solve_bvp",fake_solve)
    monkeypatch.setattr(st,"_interval_components",fake_components)
    f=lambda x,y:y
    bc=lambda a,b:np.zeros(4)
    result,raw,bcr,history=st._dual_metric_collocation(f,bc,f,bc,initial,seed,1.,1.,6)
    assert len(calls)==2 and len(history)==2
    np.testing.assert_allclose(calls[1][0], [.001,.0055,.01,.1,.55,1.])
    np.testing.assert_allclose(calls[1][1],.25)
    assert calls[0][2]==calls[1][2]=={"tol":1.,"max_nodes":6,"bc_tol":1.}
    assert history[0]["original_8"]["maximum"]>1
    assert history[0]["transformed_16"]["maximum"]>1
    assert raw==(0.,0.) and bcr==0.


@pytest.mark.parametrize("mode",["solver","nan","cap","budget"])
def test_dual_metric_failure_closed(monkeypatch,mode):
    from types import SimpleNamespace
    import stel_evo.structure as st
    n=np.array([.001,.01,.1,1.])
    calls=[]
    def fake_solve(fun,bc,mesh,y,**kw):
        calls.append(len(mesh))
        return SimpleNamespace(x=mesh,rms_residuals=np.zeros(len(mesh)-1),
                status=1 if mode=="solver" else 0,success=mode!="solver",
                message="test",niter=1,y=np.ones((4,len(mesh))),
                sol=lambda x,order=0: np.full((4,len(x)),.25))
    def components(sol,nodes,fun,order,*,e):
        if mode=="nan":
            raise st.StructureError("nonfinite independent residual")
        arr=np.zeros((len(nodes)-1,4));arr[0,0]=2.
        return arr
    monkeypatch.setattr(st,"solve_bvp",fake_solve)
    monkeypatch.setattr(st,"_interval_components",components)
    f=lambda x,y:y
    bc=lambda a,b:np.zeros(4)
    with pytest.raises(st.StructureError) as exc:
        st._dual_metric_collocation(f,bc,f,bc,n,np.zeros((4,4)),1.,1.,4 if mode=="cap" else 100)
    expected={"solver":"transformed BVP failed","nan":"nonfinite","cap":"exceeds maximum","budget":"budget exhausted"}
    assert expected[mode] in str(exc.value)
    assert len(exc.value.diagnostics)==(8 if mode=="budget" else 1)
    assert len(calls)==(8 if mode=="budget" else 1)
