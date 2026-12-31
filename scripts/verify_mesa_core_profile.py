"""Actual held-out older MESA profile, strict sparse original-source research EOS."""
import argparse
from collections import defaultdict
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import numpy as np
from stel_evo.mesa_core_reference import (
    CGAS, CONVENTION, METADATA, MesaCoreComposition, MesaCoreReference,
    required_stencil,
)
from stel_evo.hydrogen import Abundances, SpectatorIsotope
from stel_evo.freeeos_mapping import FrozenFreeEosMixture
from verify_mesa_builder_constraints import (
    ARCHIVE_SHA256, MASS_SHA, SOURCES, authenticate, builder_mix, evaluate,
)
from verify_mesa_local_eos_grid import GRID_SOURCES, source_batch, grid_state

PROFILE_SHA="1a04ac50da99d9d6727ba75638a3433296dd2d841907cb4d32feecfeb7d6d52b"
PROBE_SHA="8ede463d03e13af51b4e956672fb25af4e402fbe6a9227ee2611c8edd5eaf183"
ZONES_SHA="8e28cfafc654e8cd19461925ca488a65871a71f89fed8148cedf256a608d50f1"
OLD_COMMIT="5c166bf174b477823a2ca0031c4f57210c8e67a8"
OLD_SOURCES={
    "eos/eosFreeEOS_builder/rn_all":"7bef16d8894d076e6e0d909886d8d42562b4c829e25ccc1e81fb062f876c3fae",
    "eos/eosFreeEOS_builder/inlist_solar":"d41cb4848c32bbb50feae430bb29ae1fb54d2e86c862ea39923e2707ebc67dc7",
    "eos/eosFreeEOS_builder/mass_frac_solar.txt":"bd62922804e073a2a410480994b8a28e85b0bc53e469729d6ed5136ea9da10a6",
    "eos/eosFreeEOS_builder/src/free_eos_table.f90":"d9aeb0f8d26966725f7aaaaa863b62bb6ec3476b1470d33da53ef25b45bdc64a",
    "eos/private/eosdt_eval.f90":"0189eecad19dd961858253b791073b59eb4d7fd2e1c43236f842bc99abfaf4c2",
    "eos/private/eosdt_support.f90":"9c7d9e8385f77041719ddb1d32c4775b51dc342bae2dabb2577da61f183c35ce",
    "eos/private/eosdt_load_tables.f90":"4748de23ef95634611233c931af390bb605c609d3e63d5ecb05e40b029ced62a",
    "eos/defaults/eos.defaults":"b1974d782a9d8bb927507697f7de38910cda3e4fbe20778ef7fb244e52d1ce48",
    "const/public/const_def.f90":"eda24bfc71a677b4bd62e34359b7991bb2b5831cb9e364252e7b2225cdeb4d84",
    "eos/eosFreeEOS_data.tar.xz":"8d8a0a78692805ab6b31c968119ce9c2f9deaee71d874671e7be15a70f2d1501",
    "kap/preprocessor/kap_input_data.tar.xz":"045d0e00bae83e57a01856c5acd6380bc2570f9ba97c2a5b9d994b9c986c8235",
    "kap/defaults/kap.defaults":"adeb82cbe6dbe8ab4fe51c27bd4c3d945ff645ecca0257a84201fdcf9c65b38e",
    "kap/private/kap_eval.f90":"4de47bf94cc142e5396aa1d4fdd8f1c6e81fdb3ea11ac130925d5bc1044284ab",
    "star/private/profile_getval.f90":"2f5a5d3a843d278494676d1115c112f36d64b5aa32d1e2ddbcea7d5493c3cf7f",
    "star/private/micro.f90":"61da222d203eb632be49ce4e0fa860abf30e6c2246f5582d2a19190518cfeec1",
    "star/private/report.f90":"8eb50019a4e20df73ce262c9ac62a2db4ff1d490d9d4ad98123edbf9eb1c5f4b",
}
ROUTINES={
    "eos/private/eosdt_eval.f90":("Get1_eosdt_Results","Get1_eosdt_for_X","Get1_eosdt_XTable_Results"),
    "eos/private/eosdt_support.f90":("Do_EoS_Interpolations",),
    "eos/private/eosdt_load_tables.f90":("Make_XEoS_Interpolation_Data",),
    "eos/eosFreeEOS_builder/src/free_eos_table.f90":("free_eos_eval",),
}
ISOTOPES=("h1","he3","he4","c12","n14","o16","ne20","mg24")
A=np.array([1,3,4,12,14,16,20,24]); Z=np.array([1,2,2,6,7,8,10,12])


def normalized_routine(path,name):
    # Narrow static source text normalization, not a compiler equivalence proof.
    text=path.read_text()
    match=re.search(r"\bsubroutine\s+"+name+r"\b.*?end\s*subroutine\s+"+name+r"\b",text,re.I|re.S)
    if not match:raise ValueError("missing source routine "+name)
    return re.sub(r"\s+","",re.sub(r"!.*","",match[0])).lower()


def verify_versions(new,old):
    for path,d in OLD_SOURCES.items():authenticate(old/path,d)
    for path in ROUTINES:
        authenticate(new/path,(SOURCES|GRID_SOURCES)[path])
    for path in ("eos/eosFreeEOS_builder/inlist_solar","eos/eosFreeEOS_builder/mass_frac_solar.txt","eos/eosFreeEOS_data.tar.xz","kap/preprocessor/kap_input_data.tar.xz"):
        if (new/path).read_bytes()!=(old/path).read_bytes():raise ValueError("version source/data pointer mismatch")
    authenticate(new/"eos/eosFreeEOS_builder/rn_all",GRID_SOURCES["eos/eosFreeEOS_builder/rn_all"])
    if (new/"eos/eosFreeEOS_builder/rn_all").read_text().splitlines()[1:]!=(old/"eos/eosFreeEOS_builder/rn_all").read_text().splitlines()[1:]:raise ValueError("composition grid mismatch")
    for path,names in ROUTINES.items():
        for name in names:
            a=normalized_routine(old/path,name);b=normalized_routine(new/path,name)
            if name=="free_eos_eval":a=a.replace("implicitnone","",1)
            if a!=b:raise ValueError("relevant numerical source routines differ: "+name)


def frozen_profile(profile):
    p=authenticate(profile,PROFILE_SHA);lines=p.read_text().splitlines()
    header=dict(zip(lines[1].split(),lines[2].split()))
    if header.get("version_number")!='"r24.08.1"' or header.get("num_zones")!="777":raise ValueError("wrong profile metadata")
    x=np.genfromtxt(p,names=True,skip_header=5)
    if len(x)!=777 or not np.array_equal(x["zone"],np.arange(1,778)):raise ValueError("profile zone identity mismatch")
    t=x["logT"];r=x["logRho"];q=r-2*t+12;z=x["z_mass_fraction_metals"];h=x["x_mass_fraction_H"]
    # Same conservative source policy as previously selected, plus actual
    # logged pure component fractions. Frozen before inspecting candidate values.
    ok=(t>=6.5)&(t<=7.3)&(r>=-18)&(r<=2.3)&(q>=-9.9)&(q<=5.5)&(z>=.02-2e-12)&((h>=.001)|(z-.02<=.001))
    ok&=(x["eos_frac_FreeEOS"]==1)&(x["kap_frac_highT"]==1)&(x["kap_frac_Type2"]==0)&(x["kap_frac_Compton"]==0)&(x["kap_frac_op_mono"]==0)
    zones=x["zone"][ok].astype(int)
    if not np.array_equal(zones,np.arange(561,778)) or sha256(",".join(map(str,zones)).encode()).hexdigest()!=ZONES_SHA:
        raise ValueError("predeclared independent layer selection changed")
    return header,x[ok]


def composition(row):
    fractions=np.asarray([row[n] for n in ISOTOPES]);y=fractions/A
    if not np.isfinite(fractions).all() or min(fractions)<0 or abs(sum(fractions)-1)>2e-12:raise ValueError("invalid full profile isotope composition")
    x=float(row["x_mass_fraction_H"]);z=float(row["z_mass_fraction_metals"])
    if max(abs(x-fractions[0]),abs(z-sum(fractions[3:])),abs(float(row["y_mass_fraction_He"])-sum(fractions[1:3])))>2e-12:raise ValueError("profile isotope total mismatch")
    moments=(abs(float(row["zbar"])-np.dot(y,Z)/sum(y)),abs(float(row["abar"])-1/sum(y)),abs(float(row["ye"])-np.dot(y,Z)))
    if max(moments)>2e-12:raise ValueError("profile isotope moments mismatch")
    return MesaCoreComposition(x,z,CONVENTION),moments


def physical_abundance(row,mass_table):
    """Exact names and frozen isotope counts, with explicit inert spectators."""
    return Abundances.from_mass_fractions({("p" if n=="h1" else n):float(row[n]) for n in ISOTOPES[:6]},spectators=(
         SpectatorIsotope("ne20",20,10,mass_table[20,10],float(row["ne20"]),"AME2020"),
         SpectatorIsotope("mg24",24,12,mass_table[24,12],float(row["mg24"]),"AME2020")))


def build_grid(new,driver,rows,output):
    """Use only thermodynamic/chemical input coordinates, not observed target columns."""
    driver=authenticate(driver,PROBE_SHA).resolve(strict=True)
    f,w=builder_mix(new);req=defaultdict(set)
    for row in rows:
        comp,_=composition(row);rho=10**float(row["logRho"]);t=10**float(row["logT"])
        _,_,qi,ti,weights=required_stencil(rho,t,comp)
        for z,x,_ in weights:req[(z,x)].update((i,j) for i in qi for j in ti)
    out=[]
    for (zi,xi),nodes in sorted(req.items()):
        z=zi/50;x=xi/10;eps=np.r_[x,1-x-z,z*f]/w;ns=sorted(nodes)
        values=source_batch(driver,eps,[grid_state(i,j) for i,j in ns])
        out.extend(([zi,xi,i,j],v.tolist()) for (i,j),v in zip(ns,values))
    result={"metadata":{**METADATA,"driver_sha256":PROBE_SHA},"nodes":out}
    output.write_text(json.dumps(result,separators=(",",":"),allow_nan=False)+"\n")
    return sha256(output.read_bytes()).hexdigest()


def verify(new,old,profile,archive,driver,grid,report,mass):
    verify_versions(new,old);authenticate(archive,ARCHIVE_SHA256)
    driver=authenticate(driver,PROBE_SHA).resolve(strict=True)
    mass_table={tuple(map(int,l.split()[:2])):float(l.split()[2]) for l in authenticate(mass,MASS_SHA).read_text().splitlines()[5:]}
    header,rows=frozen_profile(profile);digest=build_grid(new,driver,rows,grid);ref=MesaCoreReference(grid,digest)
    outcomes=[]
    for row in rows:
        comp,m=composition(row);rho=10**float(row["logRho"]);T=10**float(row["logT"])
        p=ref.evaluate(rho,T,comp)
        # Profile 'total_energy' is a different mechanical quantity, so
        # never compare it with EOS internal energy.
        observed={k:float(row[k]) for k in ("pressure","pgas","entropy","mu","cv","grada")}
        values=dict(pressure=p.pressure_cgs,pgas=p.gas_pressure_cgs,entropy=p.entropy_cgs/CGAS,mu=p.mu,cv=p.cv_cgs,grada=p.nabla_ad)
        # Separately evaluate the actual eight-isotope mixture with exact
        # frozen atomic-number mapping. No pressure fitting or hidden trace.
        ab=physical_abundance(row,mass_table)
        mix=FrozenFreeEosMixture(ab)
        physical=evaluate(driver,mix.density_to_atomic_reference(rho),T,mix.eps)
        physical_values=dict(pressure=physical["pressure"],entropy=mix.specific_to_baryonic(physical["entropy"])/CGAS,mu=physical["mu"]/mix.atomic_mass_factor)
        out=dict(physical_frozen_source=physical_values,physical_relative={k:physical_values[k]/observed[k]-1 for k in physical_values},
                 zone=int(row["zone"]),mass=float(row["mass"]),rho=rho,T=T,X=comp.X,Z=comp.Z,observed=observed,prediction=values,
                 relative={k:values[k]/observed[k]-1 for k in observed},isotope_moment_max=max(m),
                 thermodynamic_residuals=dict(maxwell_energy=p.maxwell_energy,entropy_cv_relative=p.entropy_cv_relative,maxwell_entropy=p.maxwell_entropy))
        outcomes.append(out)
    result=dict(scope="older held-out full profile, same source-table identity, sparse local research route; not matched M3 evolution",
                profile_sha256=PROFILE_SHA,old_source_commit=OLD_COMMIT,source_hashes=OLD_SOURCES,zone_ids_sha256=ZONES_SHA,metadata=header,
                source_grid_sha256=digest,source_nodes=ref.node_count,ame2020_sha256=MASS_SHA,rows=outcomes)
    report.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+"\n")


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    for p in ("new","old","profile","archive","driver","grid","report","mass"):a.add_argument("--"+p,type=Path,required=True)
    args=a.parse_args();verify(**vars(args))
