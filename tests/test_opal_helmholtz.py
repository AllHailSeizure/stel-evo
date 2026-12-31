import itertools
import math
from dataclasses import replace

import numpy as np
import pytest

from stel_evo.microphysics import A_RAD_CGS
from stel_evo.opal_eos_reference import OpalEosComposition, OpalEosNode
from stel_evo.opal_helmholtz import OpalHelmholtzCell

COMP = OpalEosComposition(.6,.02,2.,1.,-25.)
R0,T0 = 2.,1e6
S0,U0 = 1e9,2e13
SCALE=1e14
# Independent polynomial including every mixed degree relevant to a bicubic.
TERMS={(1,0):2.,(2,0):.2,(0,2):-2.,(3,0):.1,(0,3):-.1,
       (1,1):.4,(2,1):.05,(1,2):.08,(3,3):.02}


def polynomial(rho,t,dx=0,dy=0):
    x,y=np.log(rho/R0),np.log(t/T0)
    return SCALE*sum(c*math.prod(range(i-dx+1,i+1))*math.prod(range(j-dy+1,j+1))
                     *x**(i-dx)*y**(j-dy)
                     for (i,j),c in TERMS.items() if i>=dx and j>=dy)


def expected(r,t):
    f,fx,fy=polynomial(r,t),polynomial(r,t,1),polynomial(r,t,0,1)
    fxx,fxy,fyy=polynomial(r,t,2),polynomial(r,t,1,1),polynomial(r,t,0,2)
    p=r*fx
    cv=(fy-fyy)/t
    chi_r=(fx+fxx)/fx;chi_t=fxy/fx
    gamma=chi_r+chi_t**2*p/(r*t*cv)
    return dict(pressure_cgs=p,energy_erg_g=U0+f-fy,entropy_erg_g_k=S0-fy/t,
                free_energy_erg_g=U0-t*S0+f,cv_erg_g_k=cv,denergy_drho=(fx-fxy)/r,
                chi_rho=chi_r,chi_t=chi_t,gamma1=gamma,nabla_ad=chi_t*p/(r*t*cv*gamma))


def node(r,t):
    a=expected(r,t)
    return OpalEosNode(COMP,r,t,1.,1e20,a['pressure_cgs'],a['energy_erg_g'],
                       a['entropy_erg_g_k'],a['denergy_drho'],a['cv_erg_g_k'],
                       a['chi_rho'],a['chi_t'],a['gamma1'],1/a['nabla_ad'])


def corners():
    return [node(r,t) for r,t in itertools.product((R0,R0*math.exp(.2)),(T0,T0*math.exp(.15)))]


def test_bicubic_reproduces_independent_polynomial_and_inverse():
    cell=OpalHelmholtzCell(corners()[::-1])
    for x,y in itertools.product((0.,.07,.1,.2),(0.,.03,.12,.15)):
        r,t=R0*math.exp(x),T0*math.exp(y)
        point=cell.evaluate(r,t)
        for k,v in expected(r,t).items():
            assert getattr(point,k)==pytest.approx(v,rel=3e-11,abs=1e-12),k
        assert cell.invert_pressure(point.pressure_cgs,t).density_cgs==pytest.approx(r,rel=2e-13)


def test_thermodynamic_identities_and_finite_differences():
    cell=OpalHelmholtzCell(corners());r,t=R0*math.exp(.1),T0*math.exp(.075)
    for radiation in (False,True):
        def ev(r,t):return cell.evaluate(r,t,include_radiation=radiation)
        q=ev(r,t);h=1e-5
        rp,rm=ev(r*math.exp(h),t),ev(r*math.exp(-h),t)
        tp,tm=ev(r,t*math.exp(h)),ev(r,t*math.exp(-h))
        assert (rp.energy_erg_g-rm.energy_erg_g)/(2*h)*r==pytest.approx(q.pressure_cgs*(1-q.chi_t),rel=1e-8)
        assert (tp.energy_erg_g-tm.energy_erg_g)/(2*h*t)==pytest.approx(q.cv_erg_g_k,rel=1e-8)
        assert (tp.entropy_erg_g_k-tm.entropy_erg_g_k)/(2*h)==pytest.approx(q.cv_erg_g_k,rel=1e-8)
        assert (rp.entropy_erg_g_k-rm.entropy_erg_g_k)/(2*h)==pytest.approx(-q.pressure_cgs*q.chi_t/(r*t),rel=1e-8)
        assert math.log(rp.pressure_cgs/rm.pressure_cgs)/(2*h)==pytest.approx(q.chi_rho,rel=1e-8)
        assert math.log(tp.pressure_cgs/tm.pressure_cgs)/(2*h)==pytest.approx(q.chi_t,rel=1e-8)
        assert cell.invert_pressure(q.pressure_cgs,t,include_radiation=radiation).density_cgs==pytest.approx(r,rel=1e-12)
    gas,tot=cell.evaluate(r,t),cell.evaluate(r,t,include_radiation=True)
    assert tot.pressure_cgs-gas.pressure_cgs==pytest.approx(A_RAD_CGS*t**4/3,rel=1e-8)
    assert tot.energy_erg_g-gas.energy_erg_g==pytest.approx(A_RAD_CGS*t**4/r,rel=1e-8)
    assert tot.entropy_erg_g_k-gas.entropy_erg_g_k==pytest.approx(4*A_RAD_CGS*t**3/(3*r),rel=1e-8)
    assert tot.cv_erg_g_k-gas.cv_erg_g_k==pytest.approx(4*A_RAD_CGS*t**3/r,rel=1e-8)


def test_reject_mixture_missing_domain_and_nonmonotone_isotherm():
    nodes=corners()
    with pytest.raises(ValueError,match='four distinct'):
        OpalHelmholtzCell([nodes[0]]*4)
    with pytest.raises(ValueError,match='identical source composition'):
        OpalHelmholtzCell([*nodes[:-1],replace(nodes[-1],composition=replace(COMP,x=.4))])
    cell=OpalHelmholtzCell(nodes)
    with pytest.raises(ValueError,match='outside exact'):
        cell.evaluate(R0*.999,T0)
    with pytest.raises(ValueError,match='outside cell bracket'):
        cell.invert_pressure(1.,T0)
    # Positive pressure at endpoints alone does not rule out an interior
    # turnover; change energy offsets while retaining positive node P.
    bad=OpalHelmholtzCell([replace(n,energy_erg_g=n.energy_erg_g+1e15)
                         if n.density_cgs>R0 else n for n in nodes])
    with pytest.raises(ValueError,match='not strictly increasing'):
        bad.invert_pressure(5e14,T0)


def test_integrated_pressure_matches_analytic_reference_and_thermal_anchor():
    from scipy.integrate import quad
    from stel_evo.opal_helmholtz import OpalPressureIntegratedCell
    # v=P/rho has constant mixed derivative; the two independent cross
    # secants are then exact. Independently integrate the analytic anchor
    # Cv(T) and pressure in ln(rho) with SciPy quadrature.
    def oracle(r,t):
        x,y=math.log(r/R0),math.log(t/T0)
        def v(x,y):return SCALE*(2+.4*x+.2*x*x+.1*x**3+.3*y+.1*y*y+.08*y**3+.25*x*y)
        def vy(x,y):return SCALE*(.3+.2*y+.24*y*y+.25*x)
        def vyy(x,y):return SCALE*(.2+.48*y)
        def vx(x,y):return SCALE*(.4+.4*x+.3*x*x+.25*y)
        def cv(T):return 4e8+1e8*math.log(T/T0)
        u_iso=U0+quad(cv,T0,t)[0];s_iso=S0+quad(lambda T:cv(T)/T,T0,t)[0]
        u=u_iso+quad(lambda X:v(X,y)-vy(X,y),0,x)[0]
        s=s_iso-quad(lambda X:vy(X,y)/t,0,x)[0]
        c=cv(t)+quad(lambda X:(vy(X,y)-vyy(X,y))/t,0,x)[0]
        chir=1+vx(x,y)/v(x,y);chit=vy(x,y)/v(x,y)
        gamma=chir+chit**2*v(x,y)/(t*c)
        return dict(pressure_cgs=r*v(x,y),energy_erg_g=u,entropy_erg_g_k=s,
                    cv_erg_g_k=c,chi_rho=chir,chi_t=chit,gamma1=gamma,
                    nabla_ad=chit*v(x,y)/(gamma*t*c),denergy_drho=(v(x,y)-vy(x,y))/r)
    def item(r,t):
        p=oracle(r,t)
        return OpalEosNode(COMP,r,t,1.,1e20,p['pressure_cgs'],p['energy_erg_g'],
                            p['entropy_erg_g_k'],p['denergy_drho'],p['cv_erg_g_k'],
                            p['chi_rho'],p['chi_t'],p['gamma1'],1/p['nabla_ad'])
    cell=OpalPressureIntegratedCell([item(r,t) for r,t in itertools.product(
        (R0,R0*math.exp(.2)),(T0,T0*math.exp(.15)))])
    for x,y in itertools.product((0.,.06,.12,.2),(0.,.03,.12,.15)):
        r,t=R0*math.exp(x),T0*math.exp(y)
        point=cell.evaluate(r,t)
        for k,v in oracle(r,t).items():
            assert getattr(point,k)==pytest.approx(v,rel=2e-12),k
        assert cell.invert_pressure(point.pressure_cgs,t).density_cgs==pytest.approx(r,rel=1e-12)


def test_realistic_nonlinear_ideal_gas_reference_converges():
    from stel_evo.opal_helmholtz import OpalPressureIntegratedCell
    gas_constant=1e8
    def item(r,t):
        return OpalEosNode(COMP,r,t,1.,1e20,r*gas_constant*t,1.5*gas_constant*t,
            S0+gas_constant*(1.5*math.log(t/T0)-math.log(r/R0)),0.,1.5*gas_constant,
            1.,1.,5./3,2.5)
    for cls in (OpalHelmholtzCell,OpalPressureIntegratedCell):
        errors=[]
        for step in (.2,.1,.05):
            cell=cls([item(r,t) for r,t in itertools.product((R0,R0*math.exp(step)),(T0,T0*math.exp(step)))])
            r,t=R0*math.exp(.37*step),T0*math.exp(.61*step)
            p=cell.evaluate(r,t)
            assert p.gamma1>0 and p.cv_erg_g_k>0
            assert cell.invert_pressure(p.pressure_cgs,t).density_cgs==pytest.approx(r,rel=1e-12)
            errors.append(max(abs(p.gamma1/(5/3)-1),abs(p.cv_erg_g_k/(1.5*gas_constant)-1),abs(p.pressure_cgs/(gas_constant*r*t)-1)))
        assert errors[-1]<errors[-2]<errors[0]
        assert errors[-1]<1e-3


def test_radiation_cannot_rescue_unstable_gas_or_illconditioned_inverse():
    from stel_evo.opal_helmholtz import OpalPressureIntegratedCell
    def unstable(r,t):
        # Analytic gas f=v ln(rho)+C*T ln(T) has negative Cv.
        C=1e8;v=1e12
        return OpalEosNode(COMP,r,t,1.,1e20,r*v,-C*t,-C*(math.log(t)+1),0.,-C,1.,0.,1.,1.)
    cell=OpalHelmholtzCell([unstable(r,t) for r,t in itertools.product((1e-8,2e-8),(1e7,1.1e7))])
    for rad in (False,True):
        with pytest.raises(ValueError,match='gas Helmholtz'):
            cell.evaluate(1.5e-8,1.05e7,include_radiation=rad)
    def gas(r,t):
        R=1e8
        return OpalEosNode(COMP,r,t,1.,1e20,r*R*t,1.5*R*t,
                           R*(1.5*math.log(t)-math.log(r)),0.,1.5*R,1.,1.,5./3,2.5)
    cell=OpalPressureIntegratedCell([gas(r,t) for r,t in itertools.product((1e-12,2e-12),(1e7,1.1e7))])
    # choose still more radiation-dominated than the regular manufactured EOS.
    q=cell.evaluate(1.5e-12,1.05e7,include_radiation=True)
    with pytest.raises(ValueError,match='radiation pressure leaves unresolved'):
        cell.invert_pressure(q.pressure_cgs,1.05e7,include_radiation=True)
