"""Offline manufactured checks for strict sparse core EOS research reference."""
from hashlib import sha256
import json
import math
import numpy as np
import pytest
from stel_evo.mesa_core_reference import (
    CGAS,CONVENTION,CRAD,DQ,DT,METADATA,Q0,T0,MesaCoreComposition,MesaCoreReference,
    required_stencil,
)


def fixture_data(rho=50.,T=1e7):
    comp=MesaCoreComposition(.55,.0203,CONVENTION)
    _,_,qi,ti,weights=required_stencil(rho,T,comp)
    R=CGAS/.6; nodes=[]
    for z,x,_ in weights:
        for i in qi:
            for j in ti:
                t=10**(T0+j*DT);d=10**(Q0+i*DQ+2*(T0+j*DT)-12)
                e=1.5*R*t+CRAD*t**4/d
                s=R*(50+1.5*math.log(t)-math.log(d))+4*CRAD*t**3/(3*d)
                nodes.append(([z,x,i,j],[math.log(R*d*t),math.log(e),math.log(s),.6]))
    return comp,{"metadata":{**METADATA,"driver_sha256":"a"*64},"nodes":nodes}


def write_data(tmp_path,data):
    p=tmp_path/"sparse.json";p.write_text(json.dumps(data,allow_nan=False));return p,sha256(p.read_bytes()).hexdigest()


def test_explicit_sparse_core_source_route_manufactured_ideal_radiation(tmp_path):
    comp,data=fixture_data(); p,digest=write_data(tmp_path,data); ref=MesaCoreReference(p,digest)
    rho,T=50.,1e7; R=CGAS/.6; point=ref.evaluate(rho,T,comp)
    assert point.pressure_cgs==pytest.approx(rho*R*T+CRAD*T**4/3,rel=1e-10)
    assert point.energy_cgs==pytest.approx(1.5*R*T+CRAD*T**4/rho,rel=2e-8)
    assert point.cv_cgs==pytest.approx(1.5*R+4*CRAD*T**3/rho,rel=1e-6)
    assert point.mu==pytest.approx(.6,rel=1e-13)
    assert max(point.maxwell_energy,point.maxwell_entropy,point.entropy_cv_relative)<1e-6
    assert ref.node_count==len(data["nodes"])
    with pytest.raises(ValueError,match="outside bounded"):ref.evaluate(rho,1e6,comp)
    with pytest.raises(TypeError,match="MesaCoreComposition"):ref.evaluate(rho,T,{"X":.55,"Z":.02})
    with pytest.raises(ValueError,match="convention"):MesaCoreComposition(.55,.02,"some-isotope-mixture")


def test_source_grid_hash_schema_and_missing_stencil(tmp_path):
    comp,data=fixture_data();p,digest=write_data(tmp_path,data)
    with pytest.raises(ValueError,match="SHA256 mismatch"):MesaCoreReference(p,"0"*64)
    duplicate={**data,"nodes":[*data["nodes"],data["nodes"][0]]};p,d=write_data(tmp_path,duplicate)
    with pytest.raises(ValueError,match="duplicate source grid"):MesaCoreReference(p,d)
    missing={**data,"nodes":data["nodes"][1:]};p,d=write_data(tmp_path,missing)
    with pytest.raises(ValueError,match="required original source node missing"):MesaCoreReference(p,d).evaluate(50.,1e7,comp)
    invalid={**data,"metadata":{**data["metadata"],"convention":"fake"}};p,d=write_data(tmp_path,invalid)
    with pytest.raises(ValueError,match="source metadata mismatch"):MesaCoreReference(p,d)
    with pytest.raises(ValueError,match="outside bounded mixed"):MesaCoreComposition(.8,.02,CONVENTION)


def test_profile_h1_name_and_spectators_retained():
    from verify_mesa_core_profile import physical_abundance
    from stel_evo.hydrogen import SPECIES
    row=dict(h1=.55,he3=.001,he4=.429,c12=.002,n14=.003,o16=.009,ne20=.002,mg24=.004)
    ab=physical_abundance(row,{(20,10):-7.,(24,12):-13.})
    assert ab.X[SPECIES.index("p")]==.55
    assert [(a.name,a.X) for a in ab.spectators]==[("ne20",.002),("mg24",.004)]
    assert sum(ab.X)+sum(a.X for a in ab.spectators)==pytest.approx(1.)
