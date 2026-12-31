import math,sys
from pathlib import Path
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from verify_mesa_energy_observability import mass_pair,source_component_sums


def test_source_mass_rounding_nearly_equal_and_genuine_wrong_zone():
    ms=1.988e33;stm=.999;xm=ms*stm;q0=.999999999999;dq0=4e-13;dq1=6e-13;q1=q0-dq0
    m0=q0*xm;m1=q1*xm;mid0=xm*(q0-dq0/2)/ms;mid1=xm*(q1-dq1/2)/ms
    r=mass_pair(q0,q1,math.log10(dq0),math.log10(dq1),m0,m1,mid0,mid1,stm,ms)
    assert r['face_rounding_consistent'] and r['midpoint_rounding_consistent']
    assert abs(r['actual_face_difference']/(dq0*xm)-1)>1e-6
    broken=mass_pair(q0,q1-1e-10,math.log10(dq0),math.log10(dq1),m0,m1,mid0,mid1,stm,ms)
    assert not broken['face_rounding_consistent'] and not broken['midpoint_rounding_consistent']
    broken=mass_pair(q0,q1,math.log10(dq0),math.log10(dq1),m0,m1*1.0000001,mid0,mid1,stm,ms)
    assert not broken['face_rounding_consistent'] and broken['midpoint_rounding_consistent']


def test_observed_component_sums_preserve_signed_cancellation():
    r=source_component_sums({'observed':[1e20,1.,-1e20,-.25]})['observed']
    assert r['net']['fsum']==.75
    assert r['positive']['fsum']==1e20 and r['negative']['fsum']==-1e20
    assert all(v['qualified'] for v in r.values())
