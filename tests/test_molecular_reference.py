"""Manufactured partition fixtures only; author data never copied into CI."""
from hashlib import sha256
import math

import numpy as np
import pytest

import stel_evo.molecular_reference as mol
from verify_molecular_reference import derivative_check


def fixture(tmp_path,monkeypatch):
    # Synthetic power-law rotational partition gives exact analytic derivatives.
    t=np.geomspace(1000,10000,42)
    tline="T [K] "+" ".join(map(str,t))
    def table(rows):
        return ("Partition functions Q\n2\n"+tline+"\n\n"+
            "\n".join(name+" "+" ".join(map(str,a)) for name,a in rows)+"\n").encode()
    ones=np.ones_like(t)
    raw={"table1.dat":b"synthetic fixture\nH2 H H . . . . . . 4.478007 0.000004\n",
         "table6.dat":table([("H2",t/130)]),
         "table8_vNov2022.dat":table([("H_I",2*ones),("H_II",ones),("H-",ones),
              ("He_I",ones),("He_II",2*ones),("He_III",ones)])}
    monkeypatch.setattr(mol,"SOURCE_HASHES",{k:sha256(v).hexdigest() for k,v in raw.items()})
    for k,v in raw.items():(tmp_path/k).write_bytes(v)
    return mol.load_partitions(tmp_path)


def test_partition_checksum_and_source_shape(tmp_path,monkeypatch):
    p=fixture(tmp_path,monkeypatch)
    assert p.curves[1](math.log(4000),1)==pytest.approx(1.,abs=1e-12)
    assert p.curves[1](math.log(4000),2)==pytest.approx(0.,abs=1e-11)
    (tmp_path/"table6.dat").write_bytes(b"tampered")
    with pytest.raises(ValueError,match="SHA256"):mol.load_partitions(tmp_path)


def test_equilibrium_thermodynamic_controls(tmp_path,monkeypatch):
    p=fixture(tmp_path,monkeypatch)
    for rho,t in ((2e-10,2500),(2e-8,3000),(5e-7,3600),(1e-8,6500)):
        errors=derivative_check(rho,t,.725,.275,p)
        assert max(errors.values())<2e-5
    def q(t,rho=1e-7,**override):
        opts=dict(radiation=True,mass_convention="baryonic",energy_zero="neutral_atoms")
        opts.update(override)
        return mol.evaluate_molecular_hhe(rho,t,.7,.3,p,**opts)
    cold=q(2200);hot=q(6000)
    assert cold.h2_nuclear_fraction>.9 and hot.h2_nuclear_fraction<.001
    assert cold.internal_energy_erg_g<0 # isolated neutral atomic zero
    m=q(2200,energy_zero="neutral_molecules")
    assert m.internal_energy_erg_g-cold.internal_energy_erg_g==pytest.approx(m.molecular_zero_offset_erg_g)
    assert m.cv_erg_g_k==cold.cv_erg_g_k and m.gamma1==cold.gamma1
    no_rad=q(6000,radiation=False)
    assert hot.pressure_cgs-no_rad.pressure_cgs==pytest.approx(mol.A_RAD_CGS*6000**4/3,rel=1e-9)
    assert np.all(np.asarray(cold.species_number_cm3)>0)


def test_strict_model_domain_and_conventions(tmp_path,monkeypatch):
    p=fixture(tmp_path,monkeypatch)
    opts=dict(radiation=True,mass_convention="neutral_atomic_reference",energy_zero="neutral_molecules")
    for rho,t,x,y in [(1e-11,4000,.7,.3),(1e-6,8001,.7,.3),(1e-6,1999,.7,.3),
                      (1e-7,4000,.7,.2),(1e-7,4000,1.,0.),(float("nan"),4000,.7,.3)]:
        with pytest.raises(ValueError):mol.evaluate_molecular_hhe(rho,t,x,y,p,**opts)
    for k,v in (("radiation",1),("mass_convention","auto"),("energy_zero","auto")):
        with pytest.raises(ValueError):mol.evaluate_molecular_hhe(1e-8,4000,.7,.3,p,**(opts|{k:v}))
    with pytest.raises(ValueError,match="guard"):
        mol.evaluate_molecular_hhe(1e-6,8000,.725,.275,p,**opts)
    with pytest.raises(ValueError,match="source"):
        mol.evaluate_molecular_hhe(1e-8,4000,.7,.3,None,**opts)
