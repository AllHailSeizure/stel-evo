"""Independent ideal-polytrope hydrostatic control for both research solvers."""
import math

import pytest
from scipy.integrate import solve_ivp

from stel_evo.microphysics import G_CGS
from verify_hot_coulomb_sphere import Table,solve_native,solve_candidate,match


def analytic_eos(rho,t):
    k=1e14;pressure=k*rho**(5/3)
    return dict(pressure=pressure,energy=1.5*pressure/rho,entropy=t/rho**(2/3),gamma1=5/3)


def test_two_independent_shooters_against_truncated_lane_emden():
    rb,tb,rc=100.,1e7,400.;n=1.5;k=1e14
    table=Table(analytic_eos,rb,tb,64,rho_max=700.)
    # Separate Lane-Emden equations/theta cutoff, not either reduced solver.
    theta_b=(rb/rc)**(1/n)
    x0=1e-5
    def rhs(x,v):return [-v[1]/x**2,x*x*max(0,v[0])**n]
    def event(x,v):return v[0]-theta_b
    event.terminal=True;event.direction=-1
    ref=solve_ivp(rhs,(x0,10),(1-x0*x0/6,x0**3/3),events=event,rtol=1e-11,atol=1e-13,method='RK45',max_step=.02)
    assert ref.success and len(ref.t_events[0])==1
    a=math.sqrt((n+1)*k*rc**(1/n-1)/(4*math.pi*G_CGS))
    radius=a*ref.t_events[0][0];mass=4*math.pi*a**3*rc*ref.y_events[0][0][1]
    for solver in (solve_candidate,solve_native):
        q=solver(table,rc)
        assert q['radius']==pytest.approx(radius,rel=1e-6)
        assert q['mass']==pytest.approx(mass,rel=1e-6)
        assert abs(q['virial_residual'])<1e-6
        assert match(table,solver,mass)['central_density']==pytest.approx(rc,rel=2e-6)
        with pytest.raises(ValueError):solver(table,800.)


def test_table_rejects_nonmonotone_pressure():
    def invalid(rho,t):return dict(analytic_eos(rho,t),pressure=1/rho)
    with pytest.raises(ValueError,match='nonmonotone'):
        Table(invalid,100.,1e7,16,rho_max=500.)
