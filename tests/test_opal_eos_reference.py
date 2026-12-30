import math

import pytest

from stel_evo.opal_eos_reference import (
    OPAL_R, OpalEosComposition, OpalEosNode, OpalEosReference, metal_mass_shares,
)


def test_author_units_and_ideal_identity():
    comp = OpalEosComposition(.6,.02,2.,1.,-25.)
    rho, t6 = 4., 10.
    ideal_r = OPAL_R*comp.moles/comp.ion_mass
    fields = [t6,.5,22,ideal_r/1e6,1.5*ideal_r/1e6,100.,0.,1.5,1.,1.,5./3,2.5]
    n = OpalEosNode.from_raw(comp,rho,fields)
    assert n.temperature_k==1e7
    assert n.pressure_cgs==pytest.approx(rho*ideal_r*n.temperature_k)
    assert n.energy_erg_g==pytest.approx(1.5*ideal_r*n.temperature_k)
    assert n.cv_erg_g_k==pytest.approx(1.5*ideal_r)
    assert n.entropy_erg_g_k==1e8
    assert n.electron_density_cgs==1e22
    assert n.gamma1_identity==pytest.approx(5./3)
    assert n.nabla_ad==pytest.approx(.4)
    assert n.maxwell_residual==0
    assert n.composition.ground_field==-25


def test_nonzero_density_derivative_units():
    comp = OpalEosComposition(.6,.02,2.,1.,-25.)
    n=OpalEosNode.from_raw(comp,4.,[10.,.5,22,2.,3.,1.,.2,1.5,1.,.6,1.2,3.])
    assert n.denergy_drho==2e11
    assert n.maxwell_residual==pytest.approx(16*2e11/(2*4*10*1e12)-.4)


def test_source_mixture_is_not_generic_metallicity():
    a=metal_mass_shares()
    assert list(a)==["C","N","O","Ne"]
    assert math.isclose(sum(a.values()),1)
    assert a["Ne"]==pytest.approx(.21051184,abs=1e-8)


def test_external_source_digest(tmp_path):
    p=tmp_path/"bad"
    p.write_bytes(b"not authentic EOS table")
    with pytest.raises(ValueError,match="SHA256"):
        OpalEosReference(p)
