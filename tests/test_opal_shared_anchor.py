from dataclasses import replace
import itertools
import math

import numpy as np
import pytest
from scipy.integrate import quad

from stel_evo.microphysics import A_RAD_CGS
from stel_evo.opal_eos_reference import OpalEosComposition, OpalEosNode
from stel_evo.opal_shared_anchor import OpalSharedAnchorPatch

R,T0,D0=1e8,1e6,2.
COMP=OpalEosComposition(.6,.02,2.,1.,-25.)
U0,S0=2e13,1e9


def oracle(r,t):
    x,y=math.log(r/D0),math.log(t/T0)
    def q(x,y):return R*(2.+.2*x+.1*x*x+.05*x**3+.1*y+.03*y*y+.01*y**3+.04*x*y*y)
    def qy(x,y):return R*(.1+.06*y+.03*y*y+.08*x*y)
    def qyy(x,y):return R*(.06+.06*y+.08*x)
    def qx(x,y):return R*(.2+.2*x+.15*x*x+.04*y*y)
    def c(T):return R*(3.+.1*math.log(T/T0)+.02*math.log(T/T0)**2)
    u=U0+quad(c,T0,t)[0]-t*quad(lambda X:qy(X,y),0,x)[0]
    s=S0+quad(lambda T:c(T)/T,T0,t)[0]-quad(lambda X:q(X,y)+qy(X,y),0,x)[0]
    cv=c(t)-quad(lambda X:qy(X,y)+qyy(X,y),0,x)[0]
    chir=1+qx(x,y)/q(x,y)
    chit=1+qy(x,y)/q(x,y)
    gam=chir+chit**2*q(x,y)/cv
    return dict(pressure_cgs=r*t*q(x,y),energy_erg_g=u,entropy_erg_g_k=s,
                cv_erg_g_k=cv,free_energy_erg_g=u-t*s,denergy_drho=-t*qy(x,y)/r,
                chi_rho=chir,chi_t=chit,gamma1=gam,nabla_ad=chit*q(x,y)/(gam*cv))


def node(r,t):
    q=oracle(r,t)
    return OpalEosNode(COMP,r,t,1.,1e20,q["pressure_cgs"],q["energy_erg_g"],
                       q["entropy_erg_g_k"],q["denergy_drho"],q["cv_erg_g_k"],
                       q["chi_rho"],q["chi_t"],q["gamma1"],1/q["nabla_ad"])


def grid():
    return [node(D0*math.exp(x),T0*math.exp(y))
            for x,y in itertools.product([0.,.1,.25,.4,.5],[0.,.15,.3,.45,.6])]


def test_whole_rectangular_potential_preserves_independent_oracle():
    p=OpalSharedAnchorPatch(grid()[::-1])
    for x,y in itertools.product([0.,.05,.1,.2,.25,.44,.5],[0.,.08,.15,.23,.3,.45,.6]):
        r,t=D0*math.exp(x),T0*math.exp(y)
        point=p.evaluate(r,t)
        for k,v in oracle(r,t).items():
            assert getattr(point,k)==pytest.approx(v,rel=2e-11,abs=1e-11),k


def test_identity_on_internal_seams_and_photon_addition():
    p=OpalSharedAnchorPatch(grid())
    # Evaluate independent finite differences that cross internal knot seams.
    for x,y in itertools.product([.1,.25,.4],[.15,.3,.45]):
        r,t=D0*math.exp(x),T0*math.exp(y); h=1e-5
        for rad in (False,True):
            ev=lambda r,t:p.evaluate(r,t,include_radiation=rad)
            q=ev(r,t);rp,rm=ev(r*math.exp(h),t),ev(r*math.exp(-h),t)
            tp,tm=ev(r,t*math.exp(h)),ev(r,t*math.exp(-h))
            assert (rp.energy_erg_g-rm.energy_erg_g)/(2*h)*r==pytest.approx(q.pressure_cgs*(1-q.chi_t),rel=1e-8)
            assert (tp.energy_erg_g-tm.energy_erg_g)/(2*h*t)==pytest.approx(q.cv_erg_g_k,rel=1e-8)
            assert (tp.entropy_erg_g_k-tm.entropy_erg_g_k)/(2*h)==pytest.approx(q.cv_erg_g_k,rel=1e-8)
        gas,all_=p.evaluate(r,t),p.evaluate(r,t,include_radiation=True)
        assert all_.energy_erg_g-gas.energy_erg_g==pytest.approx(A_RAD_CGS*t**4/r,rel=1e-8)
        assert all_.pressure_cgs-gas.pressure_cgs==pytest.approx(A_RAD_CGS*t**4/3,rel=1e-8)


def test_incomplete_mixture_and_unstable_patch_rejected():
    ns=grid()
    with pytest.raises(ValueError,match="complete rectangular"):
        OpalSharedAnchorPatch(ns[:-1])
    with pytest.raises(ValueError,match="identical source"):
        OpalSharedAnchorPatch([*ns[:-1],replace(ns[-1],composition=replace(COMP,x=.4))])
    p=OpalSharedAnchorPatch(ns)
    with pytest.raises(ValueError,match="outside"):
        p.evaluate(D0*.99,T0)
    # Anchor and all pressure nodes remain positive; constructed q has
    # excessive negative density slope. No radiation rescue.
    bad=OpalSharedAnchorPatch([replace(n,pressure_cgs=n.pressure_cgs*(n.density_cgs/D0)**-4) for n in ns])
    for rad in (False,True):
        with pytest.raises(ValueError,match="unstable"):
            bad.evaluate(D0*math.exp(.2),T0*math.exp(.2),include_radiation=rad)
