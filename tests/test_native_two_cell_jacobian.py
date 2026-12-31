"""Offline analytic/fake-EOS validation of the semianalytic callback."""
import numpy as np
import pytest
from stel_evo.hydrogen import Abundances,A
from verify_native_mixed_two_cell import TwoCell,analytic_exchange
from verify_native_two_cell_jacobian import (rate_slopes,independent_rate_fd,molar_coordinate_jacobian,build_jacobian,whole_rhs_fd,matrix_errors,coordinates_from,compare_native_partials,SuppliedJacobian,COMP_STEPS,WHOLE_STEPS,JAC_TOL,CROSS_D_TOL,RATE_DLOG_TOL,EXTENT_COLS)

R=1e8;CV=1.5*R;CP=CV+R

class FakeEOS:
    def __init__(self):self.calls=0
    def point(self,rho,temp,ab):
        self.calls+=1
        return dict(energy=CV*temp+1e13*ab.Y[0],cv=CV,pressure=R*rho*temp,atomic_factor=1.,atomic_density=rho,
                    native=dict(chi_rho=1.,chi_t=1.,cp=CP,energy_dlogrho=0.))


def zone():return TwoCell(100.,1.5e7,Abundances.from_mass_fractions({'p':.7,'he3':.00001,'he4':.27999,'c12':.02}),FakeEOS())


@pytest.mark.parametrize('t',[1.2e7,1.5e7,2e7])
def test_scalar_analytic_rate_slopes(t):
    a=rate_slopes(t);b=independent_rate_fd(t)
    assert np.max(abs(a-b)/abs(a))<RATE_DLOG_TOL


def test_exact_molar_coordinate_baryon_constraint():
    z=zone();d=molar_coordinate_jacobian(z.y0[0]);np.testing.assert_allclose(A@d,np.zeros(4),rtol=0,atol=1e-18)


@pytest.mark.parametrize('burn,midpoint',[(False,True),(True,False),(True,True)])
def test_semianalytic_all_RHS_blocks_against_independent_fake_EOS_FD(burn,midpoint):
    z=zone();s=coordinates_from(z,analytic_exchange(z.y0,.5),analytic_exchange(z.h0,.5),np.zeros((2,3))) if midpoint else np.zeros(14)
    coarse,cp=build_jacobian(z,s,burn,COMP_STEPS[0]);fine,fp=build_jacobian(z,s,burn,COMP_STEPS[1]);fd=whole_rhs_fd(z,s,burn,WHOLE_STEPS[1]);err=matrix_errors(fine,fd)
    assert max(err[k] for k in ('row_scaled','nonstiff_column_scaled','logD_row_scaled'))<JAC_TOL
    assert err['cross_logD_exchange']<CROSS_D_TOL and err['extent_columns_exact']
    assert not np.any(fine[:,EXTENT_COLS]);assert compare_native_partials(cp,fp)<1e-3


def test_supplied_callback_counts_and_independent_math():
    z=zone();callback=SuppliedJacobian(z,True);j=callback(0.,np.zeros(14));d=callback.diagnostics()
    assert j.shape==(14,14) and d['calls']==1 and d['new_native_calls']>0
