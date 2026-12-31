"""Conditional archived MESA core constraints and exact table-builder inputs.

Independent direct original FreeEOS, explicitly not the MESA table
interpolator/blend or a recovered full stellar state. Same recorded
central averages, MESA's separate EOS/Type1 source approximation.
"""
import argparse
from decimal import Decimal
from hashlib import sha256
import itertools
import json
import math
from pathlib import Path
import re
import subprocess

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from stel_evo.hydrogen import Abundances,SpectatorIsotope
from stel_evo.freeeos_mapping import FrozenFreeEosMixture
from stel_evo.opal_opacity import OpalGS98,GS98Composition,SOURCE_SHA256
from verify_freeeos_reference import ARCHIVE_SHA256,identity

MESA_COMMIT="c8c202662922a22b3efefa824473ad615c623afd"
SOURCES={
    "eos/eosFreeEOS_builder/mass_frac_solar.txt":"bd62922804e073a2a410480994b8a28e85b0bc53e469729d6ed5136ea9da10a6",
    "eos/eosFreeEOS_builder/inlist_solar":"d41cb4848c32bbb50feae430bb29ae1fb54d2e86c862ea39923e2707ebc67dc7",
    "eos/eosFreeEOS_builder/src/free_eos_table.f90":"d2e3243befa696ddc41a3c108cf850bc93ce0c64d498ac3846618746644c0137",
    "eos/defaults/eos.defaults":"75deb1183aada4e06694d9a37eb03df716b1d8605c360f1b4a7cee0fc3105d66",
    "eos/private/skye.f90":"8c559eecb5c13d748d91a77bf4750d01ba7041a9de65f4571b8cd348c64ecd3f",
    "eos/private/eosdt_eval.f90":"0546ff85d37753dc221f6c5abe825793cd592cfff41189c580456df2600f7ede",
    "star/defaults/controls.defaults":"4f78755140a6156b71c787a63f45cafbe6f3bb50daf5959c70704a8e4fedc4a5",
    "star/defaults/star_job.defaults":"c6945d0c0e2304da01faf89de7f0b68864c1982f754964516dbba6e6ebb1f8ef",
    "data/net_data/nets/basic.net":"387dae6730a0499d086cdb5ea77ca2b472d0aaaff10a4d9e63eb9587a5da395d",
    "star/job/run_star_support.f90":"f3c68364e228b6241dda500711694b3430b48346d1dc337d8f75e7e3d3465ce2",
    "star/private/star_utils.f90":"66d1c0f237d3e885d44cd820b994058e699677f21e9205fbcde639b905db8d12",
    "star/private/report.f90":"9a49293bcf589937f71f1f3fa53ad15562f460667eb8415fe3bd630f0c98d642",
    "chem/public/chem_lib.f90":"da9d393862a70ea7b15a292c73fad1f7cd8a2cd374d3dcbfcef7ec4433bced44",
    "star/private/micro.f90":"5a75a4c4540996446a4f7d1f99a173f72864a175f5b61f6ecfb6a332b591c40d",
    "kap/defaults/kap.defaults":"8016d1d245e7c68857da152815679a312c1c7364979ca021d9ef12fd68a4935a",
    "kap/private/kap_eval.f90":"c7ddba42f54f7b6fa32969b1e7b802fd76d013ec920613bc52bdcbddf9340d93",
    "const/public/const_def.f90":"a709c4c5f757a0dc4cdc5451929ee566efc39d4b30be2f7d09c321e13cba827d",
}
ARCHIVED={
    "inlists/inlist_start":"1781c0e03b7bd27189d6537bcdfb9ac6ce3b15796df243b52e193a5c5745e0b5",
    "inlists/inlist_start_header":"fe0011f138d8ae9523fe9fc4ae57f5cb56bc410f9aae6e8adddf5c5711c0ff93",
    "inlists/inlist_to_end_core_h_burn":"24ddbeb4e6c14ea9ff1be36d2385de7c0f5c417ee17bd5679370608e44437668",
    "inlists/inlist_to_end_core_h_burn_header":"48c6b3b763ede0c3d8f7ff6b4c6db397265ebb7e474742eb329ed5a9f99299b2",
    "LOGS_to_end_core_h_burn/history.data":"7dcd6b5138515506ef55055eef0e13511ed0a8de33539efd27db20ebd871df1c",
}
MASS_SHA="2f202b6407b9c47bcf390445c663d783280fb4636d44891ad8f902fe91f68959"
ELEMENTS=("C","N","O","Ne","Na","Mg","Al","Si","P","S","Cl","Ar","Ca","Ti","Cr","Mn","Fe","Ni")
CGAS=1.380649e-16*6.02214076e23 # exact MESA const source
TOL=2e-12
ZBASE=.02


def authenticate(path,digest):
    p=Path(path)
    if sha256(p.read_bytes()).hexdigest()!=digest:raise ValueError("wrong source SHA256: "+str(p))
    return p


def verify_sources(mesa,archive):
    for n,h in SOURCES.items():authenticate(mesa/n,h)
    for n,h in ARCHIVED.items():authenticate(archive/n,h)


def builder_mix(mesa):
    a=(mesa/"eos/eosFreeEOS_builder/mass_frac_solar.txt").read_text().splitlines()[1:]
    rows=[line.split() for line in a]
    if tuple(r[0] for r in rows)!=ELEMENTS:raise ValueError("wrong builder elemental order")
    fractions=np.asarray([float(r[1]) for r in rows])
    if np.any(fractions<=0) or abs(sum(fractions)-1)>1e-12:raise ValueError("invalid source mass fractions")
    source=(mesa/"eos/eosFreeEOS_builder/src/free_eos_table.f90").read_text()
    weights=re.search(r"atom_wgt\s*=\s*\[(.*?)\]",source,re.S)
    if not weights:raise ValueError("missing builder atomic weights")
    masses=np.asarray([float(v) for v in re.findall(r"([\d.]+)_dp",weights[1])])
    if len(masses)!=20 or np.any(masses<=0):raise ValueError("wrong builder weight list")
    return fractions,masses


def conditional_moments(xh,xhe4,xc,xo,ye,abar):
    """Moment identity conditional on original MESA basic.net.

    Both Ye and abundance history columns use same linear inner
    mass averaging. Abar itself is nonlinear; use Jensen inequality,
    not an unjustified equality to 1/average Abar.
    """
    if not all(math.isfinite(v) for v in (xh,xhe4,xc,xo,ye,abar)) or min(xh,xhe4,xc,xo)<0 or abar<=0:
        raise ValueError("invalid archived moments")
    x3=6*(ye-.5-.5*xh)
    if not 0<=x3<=1:raise ValueError("invalid inferred He3 under basic.net")
    z=1-xh-xhe4-x3
    known={"p":xh,"he3":x3,"he4":xhe4,"c12":xc,"o16":xo}
    rem=z-xc-xo
    if z<0 or rem<0:raise ValueError("negative residual metal fraction")
    known_y=sum(x/a for x,a in zip(known.values(),(1,3,4,12,16)))
    # Linear average of 1/Abar is >= 1/average(Abar).
    minimum_remaining_y=1/abar-known_y
    return dict(xh=xh,xhe3=x3,xhe4=xhe4,z=z,known=known,remaining=rem,
                minimum_remaining_y=minimum_remaining_y)


def physical_family(q):
    """Vertices of simplex intersected by the Jensen inequality.

    Not a unique reconstruction or fitted pressure. Sample vertices,
    their pair midpoints and centroid; the EOS range is sampled only.
    """
    rem=q["remaining"];w=np.asarray([1/14,1/20,1/24]);target=q["minimum_remaining_y"]
    vertices=[]
    for i in range(3):
        v=np.eye(3)[i]*rem
        if v@w>=target-TOL:vertices.append(v)
    for i,j in itertools.combinations(range(3),2):
        x=(target-rem*w[j])/(w[i]-w[j])
        if 0<=x<=rem:
            v=np.zeros(3);v[i]=x;v[j]=rem-x
            if v@w>=target-TOL:vertices.append(v)
    if not vertices:raise ValueError("no composition family satisfies archived moment inequality")
    points=vertices+[(a+b)/2 for a,b in itertools.combinations(vertices,2)]+[np.mean(vertices,axis=0)]
    out=[]
    for v in points:
        if not any(np.max(abs(v-p))<1e-13 for p in out):out.append(v)
    return out,len(vertices)


def evaluate(driver,rho,t,eps):
    inp=f"1 1 {rho:.17g} {t:.17g} "+" ".join(f"{e:.17g}" for e in eps)+"\n"
    proc=subprocess.run([str(driver)],input=inp,text=True,capture_output=True,timeout=10)
    rows=[l for l in proc.stdout.splitlines() if l.startswith("RESULT ")]
    if proc.returncode or len(rows)!=1:raise ValueError("source FreeEOS probe failed")
    d=np.asarray([float(v) for v in rows[0].split()[1:]])
    if d.shape!=(22,) or not np.isfinite(d).all() or d[0]!=1 or d[1]<0:raise ValueError("invalid source EOS output")
    q=dict(pressure=math.exp(d[2]),chi_rho=d[3],chi_t=d[4],rho=math.exp(d[5]),rho_dlogrho=d[6],
           rho_dlogt=d[7],energy=d[8],energy_dlogrho=d[9],cv=d[10]/t,entropy=d[11],
           entropy_dlogrho=d[12],entropy_dlogt=d[13],gamma1=d[14],nabla_ad=d[17],
           mu=1/d[18],eta=d[20],cp=d[21])
    if min(q["pressure"],q["rho"],q["cv"],q["cp"],q["entropy"],q["mu"])<=0:
        raise ValueError("nonphysical source EOS outputs")
    err=identity(q,rho,t)
    if max(err.values())>1e-3:raise ValueError("source EOS consistency failed")
    q["identity"]=err
    return q


def source_policy(row,q):
    t=float(row["log_center_T"]);r=float(row["log_center_Rho"]);z=q["z"]
    logQ=r-2*t+12
    # Conservative sufficient condition outside Skye polygon by 0.1 dex:
    # left lower corner >= (2.4,7.4), other EOS components disabled by
    # default archived &eos; exact blend fractions not observed.
    eos_safe=6.5<=t<=7.3 and -18.0<=r<=2.3 and -9.9<=logQ<=5.5
    # Type2 zero if either X>=.001 or dZ<=.001; Type1 source uses min(Z,Zbase).
    type2_off=q["xh"]>=.001 or z-ZBASE<=.001
    opacity_safe=type2_off and z>=ZBASE-TOL
    return eos_safe,opacity_safe,logQ


def independent_opacity(path):
    raw=authenticate(path,SOURCE_SHA256).read_text(encoding="ascii")
    lines=raw.splitlines();xs=[];tables=[];t=r=None
    for i,line in enumerate(lines):
        if not line.startswith("TABLE #"):continue
        xx,yy,zz,dc,do=map(float,re.findall(r"(?:X|Y|Z|dX1|dX2)=([\d.]+)",line))
        if zz!=ZBASE:continue
        if dc or do or abs(xx+yy+zz-1)>TOL:raise ValueError("non-Type1 source")
        rr=np.fromstring(lines[i+4][4:],sep=" ");q=[]
        for l in lines[i+6:i+76]:
            values=[float(v) for v in re.findall(r"[-+]?\d+\.\d+",l)]
            if not values or len(values)>20:raise ValueError("invalid source opacity row")
            values.extend([math.nan]*(20-len(values)));q.append(values)
        q=np.asarray(q);tt=q[:,0]
        if t is not None and (not np.array_equal(t,tt) or not np.array_equal(r,rr)):raise ValueError("source axes differ")
        t,r=tt,rr;xs.append(xx);tables.append(np.where(q[:,1:]==9.999,np.nan,q[:,1:]))
    return RegularGridInterpolator((xs,t,r),np.asarray(tables),bounds_error=True)


def finite_source_check(driver,rho,t,eps,q):
    h=2e-5
    rp,rm=(evaluate(driver,rho*math.exp(k*h),t,eps) for k in (1,-1))
    tp,tm=(evaluate(driver,rho,t*math.exp(k*h),eps) for k in (1,-1))
    cr=math.log(rp["pressure"]/rm["pressure"])/(2*h)
    ct=math.log(tp["pressure"]/tm["pressure"])/(2*h)
    cv=(tp["energy"]-tm["energy"])/(2*h*t)
    m=rho*(rp["energy"]-rm["energy"])/(2*h)/q["pressure"]
    err=dict(chi_rho=abs(cr-q["chi_rho"]),chi_t=abs(ct-q["chi_t"]),
             cv_relative=abs(cv/q["cv"]-1),maxwell=abs(m-(1-ct)))
    if max(err.values())>1e-4:raise ValueError("unresolved source finite-difference derivative")
    return err


def opacity_slope_check(reference,x,t,r,point):
    # Strict same interpolation cell: physical density and T perturbations.
    dt=min(abs(t-reference.grid[1]));dr=min(abs(r-reference.grid[2]))
    h=min(1e-6,dt/4,dr/12)
    if h<1e-9:return None
    def value(tt,rr):return float(reference([x,tt,rr])[0])
    d=(value(t,r+h)-value(t,r-h))/(2*h)
    th=(value(t+h,r-3*h)-value(t-h,r+3*h))/(2*h)
    out=max(abs(d-point.dlnkappa_dlnrho),abs(th-point.dlnkappa_dlnT))
    if out>1e-5:raise ValueError("opacity independent physical slope mismatch")
    return out


def verify(mesa,archived,archive,driver,opacity,mass):
    verify_sources(mesa,archived);authenticate(archive,ARCHIVE_SHA256)
    fractions,weights=builder_mix(mesa)
    masses={tuple(map(int,l.split()[:2])):float(l.split()[2]) for l in authenticate(mass,MASS_SHA).read_text().splitlines()[5:]}
    original=OpalGS98(opacity);reference=independent_opacity(opacity)
    if not np.array_equal(original._grid,reference.values,equal_nan=True):raise ValueError("opacity source parsers differ")
    data=np.genfromtxt(archived/"LOGS_to_end_core_h_burn/history.data",names=True,skip_header=5)
    if len(data)!=31:raise ValueError("wrong archive row count")
    rows=[]
    for i,row in enumerate(data):
        q=conditional_moments(*(float(row[k]) for k in ("center_h1","center_he4","center_c12","center_o16","center_ye","center_abar")))
        eok,ook,lq=source_policy(row,q)
        rho=10**float(row["log_center_Rho"]);t=10**float(row["log_center_T"])
        actual=dict(pressure=10**float(row["log_center_P"]),entropy=float(row["center_entropy"]),
                    mu=float(row["center_mu"]),ye=float(row["center_ye"]),abar=float(row["center_abar"]))
        result=dict(row=i,age=float(row["star_age"]),rho=rho,t=t,logQ=lq,xh=q["xh"],xhe3=q["xhe3"],xhe4=q["xhe4"],z=q["z"],actual=actual,
                    source_freeeos_safe=eok,source_type1_z02_safe=ook,
                    unlisted_remaining_metal=q["remaining"],jensen_minimum_y=q["minimum_remaining_y"])
        if not (eok and ook):
            result["excluded"]=[reason for flag,reason in ((eok,"outside conservative FreeEOS region; possible Skye or other blend"),(ook,"outside fixed Z=.02 Type1 source policy")) if not flag]
            rows.append(result);continue
        # Exact numerical recipe in the archived MESA FreeEOS builder,
        # not the physical isotope-number-density map.
        frac=np.r_[q["xh"],1-q["xh"]-q["z"],q["z"]*fractions]
        approx=evaluate(driver,rho,t,frac/weights)
        result["builder"]=dict(pressure=approx["pressure"],entropy=approx["entropy"]/CGAS,mu=approx["mu"],
                               gamma1=approx["gamma1"],nabla_ad=approx["nabla_ad"])
        result["builder_relative"]={k:result["builder"][k]/actual[k]-1 for k in ("pressure","entropy","mu")}
        result["builder_native_identity"]=approx["identity"]
        result["builder_finite_difference"]=finite_source_check(driver,rho,t,frac/weights,approx)
        family,nv=physical_family(q);vals=[]
        for v in family:
            N,Ne,Mg=map(float,v)
            # Fixed exact supported isotope inventory. No trace hidden,
            # spectators explicitly recorded with published atomic excess.
            a=Abundances.from_mass_fractions(dict(q["known"],n14=N),spectators=(
                SpectatorIsotope("ne20",20,10,masses[20,10],Ne,"AME2020"),
                SpectatorIsotope("mg24",24,12,masses[24,12],Mg,"AME2020")))
            mix=FrozenFreeEosMixture(a);ra=mix.density_to_atomic_reference(rho)
            p=evaluate(driver,ra,t,mix.eps)
            vals.append(dict(X_n14=N,X_ne20=Ne,X_mg24=Mg,
                             pressure=p["pressure"],entropy=mix.specific_to_baryonic(p["entropy"])/CGAS,
                             mu=p["mu"]/mix.atomic_mass_factor,gamma1=p["gamma1"],nabla_ad=p["nabla_ad"],
                             ion_abundance=math.fsum(a.Y)+math.fsum(s.Y for s in a.spectators),native_identity=p["identity"]))
        result["family_vertices"]=nv;result["family_samples"]=vals
        result["family_sample_range_relative"]={k:[min(v[k]/actual[k]-1 for v in vals),max(v[k]/actual[k]-1 for v in vals)] for k in ("pressure","entropy","mu")}
        x=q["xh"];c=GS98Composition(x,.98-x,.02)
        op=original.evaluate(rho,t,c);logr=math.log10(rho)-3*math.log10(t)+18
        other=10**float(reference([x,math.log10(t),logr])[0])
        if not math.isfinite(other) or abs(op.kappa_cgs/other-1)>1e-12:raise ValueError("source opacity interpolation differs")
        result["type1_opacity"]=dict(kappa=op.kappa_cgs,source_relative=op.kappa_cgs/other-1,
                                    slope_rho=op.dlnkappa_dlnrho,slope_T=op.dlnkappa_dlnT,
                                    source_slope_error=opacity_slope_check(reference,x,math.log10(t),logr,op))
        rows.append(result)
    if sum("builder" in a for a in rows)!=23:raise ValueError("predeclared conservative region changed")
    return dict(scope="conditional archived basic.net central averages; exact source-builder approximation, not MESA execution or matching true elemental opacity",
                mesa_commit=MESA_COMMIT,source_hashes=SOURCES,archive_hashes=ARCHIVED,source_opacity_sha256=SOURCE_SHA256,
                freeeos_source_sha256=ARCHIVE_SHA256,driver_sha256=sha256(driver.read_bytes()).hexdigest(),rows=rows)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("mesa","archived","freeeos_archive","driver","opacity","masses"):p.add_argument(k,type=Path)
    p.add_argument("--output",type=Path,required=True);a=p.parse_args()
    r=verify(a.mesa,a.archived,a.freeeos_archive,a.driver.resolve(),a.opacity,a.masses)
    with a.output.open("w",encoding="utf-8",newline="\n") as f:
        json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write("\n")
