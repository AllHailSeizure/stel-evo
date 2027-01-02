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
