"""Independent ideal-gas analytic pressure/enthalpy controls, no native execution."""
import math
import numpy as np
import pytest
from stel_evo.hydrogen import Abundances
from verify_native_mixed_pp import equilibrium_seed,P,Q,NU
from verify_native_mixed_pp_isobaric import PressureEnthalpy,IsobaricZone,pressure_enthalpy_jacobian,enthalpy

R=1e8
CV=1.5*R
CP=CV+R


class FakeEOS:
    def point(self,rho,temp,ab):
        # Exact analytic state with a composition-dependent energy reference.
        return dict(energy=CV*temp+1e13*ab.Y[P],cv=CV,pressure=R*rho*temp,atomic_factor=1.,atomic_density=rho,
                    native=dict(chi_rho=1.,chi_t=1.,cp=CP,energy_dlogrho=0.))


def initial():return equilibrium_seed(Abundances.from_mass_fractions({'p':.7,'he3':.00001,'he4':.27999,'c12':.02}),1.5e7)


def test_analytic_constant_pressure_enthalpy_and_independent_nested_inversion():
    initial_ab=initial();eos=FakeEOS();rho0=100.;t0=1.5e7;inv=PressureEnthalpy(eos,rho0,t0,initial_ab)
    new=Abundances.from_mass_fractions({'p':.69999,'he3':.00001,'he4':.28,'c12':.02})
    target=inv.h0+1e12;rho,t,p,n,error=inv.solve(new,target)
    expected_t=(target-1e13*new.Y[P])/CP;expected_rho=inv.p_ext/(R*expected_t)
    assert t==pytest.approx(expected_t,rel=1e-13)
    assert rho==pytest.approx(expected_rho,rel=1e-13)
    assert p['pressure']==pytest.approx(inv.p_ext,rel=1e-13)
    assert enthalpy(p,inv.p_ext,rho)==pytest.approx(target,rel=1e-13)
    a,b,_=inv.independent_endpoint(new,target)
    assert a==pytest.approx(rho,rel=1e-13) and b==pytest.approx(t,rel=1e-13)
    assert n<=12 and error<=1e-13


def test_native_pressure_enthalpy_jacobian_independent_finite_difference():
    ab=initial();inv=PressureEnthalpy(FakeEOS(),100.,1.5e7,ab);r,J,rho,temp,p=inv.state(inv.logs,ab,inv.h0);h=1e-5
    numeric=[]
    for i in range(2):
        d=np.zeros(2);d[i]=h
        numeric.append((inv.state(inv.logs+d,ab,inv.h0)[0]-inv.state(inv.logs-d,ab,inv.h0)[0])/(2*h))
    np.testing.assert_allclose(J,np.array(numeric).T,rtol=1e-9,atol=1e-10)
    np.testing.assert_array_equal(J,pressure_enthalpy_jacobian(p,rho,temp,inv.p_ext,inv.h0))


def test_strict_inversion_bounds_no_outside_solution():
    ab=initial();inv=PressureEnthalpy(FakeEOS(),100.,1.5e7,ab)
    with pytest.raises(ValueError,match='fixed isobaric'):inv.support(inv.logs+np.array([.02001,0.]),ab)
    with pytest.raises(ValueError,match='line search|iteration cap'):inv.solve(ab,inv.h0*2.)
    with pytest.raises(ValueError,match='independent enthalpy inversion'):inv.independent_endpoint(ab,inv.h0*2.)


def test_manufactured_reduced_pressure_work_ledger():
    zone=IsobaricZone(100.,1.5e7,initial(),FakeEOS());s=np.array([0.,.03,.01]);ab,ext,rho,temp,p,gross,nu,heat=zone.thermal(s)
    ledger=zone.ledger(s)
    assert rho<zone.rho and temp>zone.temp0 and ledger['work']>0
    assert ledger['work']==pytest.approx(zone.p_ext*(1/rho-1/zone.rho))
    assert ledger['deltae']+ledger['work']==pytest.approx(float(ext@(Q-NU)),rel=1e-7)
    assert ledger['deltah']==pytest.approx(heat,rel=1e-7)
    assert max(ledger['baryon'],ledger['charge'],ledger['stoich'])<1e-12
