"""Offline controls for deterministic numerical seed, not an EOS approximation."""
import numpy as np
import pytest
from stel_evo.hydrogen import Abundances
from verify_native_mixed_two_cell import TwoCell,analytic_exchange
from verify_native_two_cell_jacobian import coordinates_from,build_jacobian,whole_rhs_fd,matrix_errors,COMP_STEPS,WHOLE_STEPS,JAC_TOL
from verify_native_two_cell_predictor import FixedAnchorSeed,PredictorJacobian,root_parity,rhs_parity,ROOT_PARITY_TOL,NONSTIFF_RHS_TOL,LOGD_EFFECTIVE_TOL

R=1e8;CV=1.5*R;CP=CV+R

class FakeEOS:
    def __init__(self):self.calls=0
    def point(self,rho,temp,ab):
        self.calls+=1
        return dict(energy=CV*temp+1e13*ab.Y[0],cv=CV,pressure=R*rho*temp,atomic_factor=1.,atomic_density=rho,native=dict(chi_rho=1.,chi_t=1.,cp=CP,energy_dlogrho=0.))


def zone():return TwoCell(100.,1.5e7,Abundances.from_mass_fractions({'p':.7,'he3':.00001,'he4':.27999,'c12':.02}),FakeEOS())

def midpoint(z):return coordinates_from(z,analytic_exchange(z.y0,.5),analytic_exchange(z.h0,.5),np.zeros((2,3)))


def test_deterministic_fixed_anchor_seed_and_exact_native_root_constraint():
    z=zone();seed=FixedAnchorSeed(z);s=midpoint(z);q=z.thermal(s,True)
    for i,a in enumerate(q['ab']):
        g1=seed(i,s.reshape(2,7)[i]);g2=seed(i,s.reshape(2,7)[i]);np.testing.assert_array_equal(g1,g2)
        np.testing.assert_array_equal(seed(i,np.zeros(7)),np.log([z.r0[i],z.t0[i]]))
        fixed=z.inv.solve(a,q['h'][i]);pred=z.inv.solve(a,q['h'][i],initial_logs=g1);ind=z.inv.independent_endpoint(a,q['h'][i])
        assert root_parity(fixed,pred,ind)<ROOT_PARITY_TOL
        assert pred[4]<=1e-13


def test_invalid_numerical_seed_does_not_change_physical_bounds():
    z=zone();s=midpoint(z);q=z.thermal(s,True)
    with pytest.raises(ValueError,match='fixed isobaric'):z.inv.solve(q['ab'][0],q['h'][0],initial_logs=z.inv.logs+np.array([.02001,0.]))
    with pytest.raises(ValueError,match='seed shape'):z.inv.solve(q['ab'][0],q['h'][0],initial_logs=np.zeros(3))


def test_fixed_start_vs_predictor_RHS_and_independent_Jacobian():
    z=zone();s=midpoint(z);f=z.rhs(0.,s,True);callback=PredictorJacobian(z,True);p=z.rhs(0.,s,True);J=callback(0.,s)
    r=rhs_parity(f,p,J)
    assert r['nonstiff_relative']<NONSTIFF_RHS_TOL and r['logD_effective_coordinate_error']<LOGD_EFFECTIVE_TOL
    fd=whole_rhs_fd(z,s,True,WHOLE_STEPS[1]);err=matrix_errors(J,fd)
    assert max(err[k] for k in ('row_scaled','nonstiff_column_scaled','logD_row_scaled'))<JAC_TOL
    assert callback.diagnostics()['fixed_anchor_seed']['initialization_native_calls']>0


def test_default_pressure_start_still_exact_original_seed():
    z=zone();s=midpoint(z);q=z.thermal(s,True)
    for i,a in enumerate(q['ab']):
        a1=z.inv.solve(a,q['h'][i]);a2=z.inv.solve(a,q['h'][i],initial_logs=z.inv.logs)
        assert a1==a2
