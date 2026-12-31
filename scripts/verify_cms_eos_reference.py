"""Research-only exact-node CMS19/CD21 EOS audit (no production interpolation).

External author archive required; no raw tables are redistributed. This script
compares committed MESA test states, never an executable MESA run.
"""
import argparse
import hashlib
import io
import json
import math
from pathlib import Path
import tarfile

import numpy as np

from verify_ideal_hhe_reference import parse_mesa_eos, MESA_EOS_TEST_SHA256, MESA_COMMIT

ARCHIVE_SHA256="45f316790ce20d5d1ce0abee4db308521b5bfdc5526d0997141a2784834feeff"
ARCHIVE_BYTES=16367726
# Pure H/He source axes differ from the interacting mixture density grid.
MEMBERS={
    "H":("TABLE_H_Trho_v1","0fc0b10bb7db6067728f1d7f6ca3dea04f35f8041a346d743e6425e23c8dbd58",2,-8,6),
    "He":("TABLE_HE_Trho_v1","a17ad2dd208dcf4699b7d4428252d4df5d68258869382034776ec8be29348d35",2,-8,6),
    "Y275":("TABLEEOS_2021_Trho_Y0275_v1","b9ffd42d50c83cd691f3152fd21009b366af7044221cd291d87e5e5a48cc8299",2,-6,6),
    "Htp":("TABLE_H_TP_v1","0215333ff5d727e9059dc474ef2b615e3dee62af5a16a2dab037ee181a2ff892",1,-9,13),
    "Hetp":("TABLE_HE_TP_v1","fae4720798f6189f5d10020a996c264b72d72406be40b15175a0b9799efc932b",1,-9,13),
}
README_SHA256="06cf2b11ad41d98002de460054b9ec9a45b17868f67551c5fd9869bfa9832cda"
EFFECTIVE_H_ARCHIVE_SHA256="c2c73813ec0dfdb82967e6e87aebfdcb84ca1f806d8957e427a91b47c7609cb4"
EFFECTIVE_H_MESA_SHA256="615613dbb37b3467844c5078c5ac79bbff9e3bdda908ee75922622b731b5d8c2"
A_RAD=7.5657e-15  # erg cm^-3 K^-4


def parse_grid(raw,axis_column,lo,hi):
    """Verify exact rectangular source ordering and finite raw values."""
    a=np.loadtxt(io.BytesIO(raw))
    t=np.linspace(2,8,121)
    z=np.linspace(lo,hi,round((hi-lo)/.05)+1)
    if a.shape!=(len(t)*len(z),10) or not np.isfinite(a).all():
        raise ValueError("invalid source dimensions or nonfinite EOS value")
    a=a.reshape(len(t),len(z),10)
    if not (np.allclose(a[:,:,0],t[:,None],rtol=0,atol=1e-8) and
            np.allclose(a[:,:,axis_column],z[None,:],rtol=0,atol=1e-8)):
        raise ValueError("source axis/order mismatch")
    return t,z,a


def load_archive(path):
    raw=Path(path).read_bytes()
    if len(raw)!=ARCHIVE_BYTES or hashlib.sha256(raw).hexdigest()!=ARCHIVE_SHA256:
        raise ValueError("pinned EOS archive checksum mismatch")
    data={}
    with tarfile.open(fileobj=io.BytesIO(raw),mode="r:gz") as tf:
        readme=tf.extractfile("DirEOS2021/README").read()
        if hashlib.sha256(readme).hexdigest()!=README_SHA256:
            raise ValueError("pinned EOS source README mismatch")
        for key,(name,digest,axis,lo,hi) in MEMBERS.items():
            b=tf.extractfile("DirEOS2021/"+name).read()
            if hashlib.sha256(b).hexdigest()!=digest:
                raise ValueError(f"pinned EOS member checksum mismatch: {name}")
            data[key]=parse_grid(b,axis,lo,hi)
    return data


def check_mesa_builder_sources(archive,mesa_dir):
    """Verify ordinary committed MESA builder input against author bytes.

    The effective-H file is examined only for provenance, never used as pure H.
    """
    root=Path(mesa_dir)
    verified={}
    for name,digest,*_ in MEMBERS.values():
        b=(root/name).read_bytes()
        if hashlib.sha256(b).hexdigest()!=digest:
            raise ValueError(f"pinned MESA CMS input mismatch: {name}")
        verified[name]=digest
    name="TABLE_H_TP_effective"
    raw=(root/name).read_bytes()
    if hashlib.sha256(raw).hexdigest()!=EFFECTIVE_H_MESA_SHA256:
        raise ValueError("pinned MESA effective-H source mismatch")
    with tarfile.open(archive,mode="r:gz") as tf:
        author=tf.extractfile("DirEOS2021/"+name).read()
    if hashlib.sha256(author).hexdigest()!=EFFECTIVE_H_ARCHIVE_SHA256:
        raise ValueError("pinned author effective-H source mismatch")
    aa=np.loadtxt(io.BytesIO(author)); am=np.loadtxt(io.BytesIO(raw))
    if aa.shape!=(53361,10) or not np.array_equal(aa,am):
        raise ValueError("effective-H numerical source mismatch")
    return dict(byte_identical_members=verified,effective_H_author_sha256=EFFECTIVE_H_ARCHIVE_SHA256,
                effective_H_mesa_sha256=EFFECTIVE_H_MESA_SHA256,effective_H_numeric_shape=list(aa.shape),
                effective_H_numeric_identical=True,effective_H_used_as_pure=False)


def exact_row(grid,lt,lz):
    t,z,a=grid
    i=np.flatnonzero(np.isclose(t,lt,rtol=0,atol=1e-9))
    j=np.flatnonzero(np.isclose(z,lz,rtol=0,atol=1e-9))
    if len(i)!=1 or len(j)!=1:
        raise ValueError("state not an exact source node")
    return a[i[0],j[0]]


def state_from_row(q,*,radiation):
    """Convert tabulated matter derivatives at fixed P/T; explicit radiation.

    This is differential algebra on independently tabulated columns, not a
    thermodynamically consistent interpolation or physical-domain validator.
    """
    lt,lp,lr,lu,ls,A,B,C,D,grad=q
    T,rho=10**lt,10**lr
    P,U,S=10**lp*1e10,10**lu*1e10,10**ls*1e10
    if not (B>0 and C>0 and 0<grad<1):
        raise ValueError("unstable source derivative or invalid gradient")
    cr,ct=1/B,-A/B
    cv=S*(C+D*ct)
    if cv<=0:
        raise ValueError("nonpositive source heat capacity")
    pr=A_RAD*T**4/3 if radiation else 0.
    cvtotal=cv+(4*A_RAD*T**3/rho if radiation else 0.)
    total=P+pr
    xr=P/total*cr
    xt=(P*ct+4*pr)/total
    g3=total*xt/(rho*T*cvtotal)
    g1=xr+xt*g3
    if not (g1>0 and g3>0):
        raise ValueError("nonpositive source adiabatic derivative")
    return dict(pressure_matter_cgs=P,pressure_cgs=total,
                energy_matter_erg_g=U,energy_erg_g=U+3*pr/rho,
                entropy_matter_erg_g_k=S,entropy_erg_g_k=S+4*pr/(rho*T),
                matter_cv_erg_g_k=cv,cv_erg_g_k=cvtotal,
                matter_chi_rho=cr,matter_chi_t=ct,chi_rho=xr,chi_t=xt,
                gamma1=g1,gamma3=g3+1,nabla_ad=g3/g1,
                source_nabla_ad=float(grad),source_entropy_gradient_error=abs(grad+D/C),
                candidate_mesa_preprocess_matter_cv=S*C-P*ct*ct/(rho*T*cr))


def grid_audit(grid):
    """Unfitted 0.05-dex centered source checks; not a domain certificate."""
    t,r,a=grid
    errs=[]
    rejected=0
    for i in np.flatnonzero((t>=4-1e-9)&(t<=7+1e-9)):
        for j in np.flatnonzero((r>=-5-1e-9)&(r<=1+1e-9)):
            q=a[i,j]
            try:
                s=state_from_row(q,radiation=False)
            except ValueError:
                rejected+=1
                continue
            rho=10**q[2]
            P=s["pressure_cgs"]
            dt=t[i+1]-t[i-1];dr=r[j+1]-r[j-1]
            pT=(a[i+1,j,1]-a[i-1,j,1])/dt
            pR=(a[i,j+1,1]-a[i,j-1,1])/dr
            cvFD=(10**a[i+1,j,3]-10**a[i-1,j,3])*1e10/(10**t[i+1]-10**t[i-1])
            cvEntropy=(10**a[i+1,j,4]-10**a[i-1,j,4])*1e10/(dt*math.log(10))
            er=(10**a[i,j+1,3]-10**a[i,j-1,3])*1e10/(dr*math.log(10))
            errs.append(dict(logT=float(q[0]),logrho=float(q[2]),
                chi_rho_absolute=abs(pR-s["chi_rho"]),chi_t_absolute=abs(pT-s["chi_t"]),
                cv_energy_relative=abs(cvFD/s["cv_erg_g_k"]-1),
                cv_entropy_relative=abs(cvEntropy/s["cv_erg_g_k"]-1),
                maxwell_scaled=abs(er-P/rho*(1-s["chi_t"]))/(P/rho),
                source_entropy_gradient_error=s["source_entropy_gradient_error"],
                preprocess_cv_relative=abs(s["candidate_mesa_preprocess_matter_cv"]/s["cv_erg_g_k"]-1)))
    stats={}
    for key in tuple(errs[0])[2:]:
        values=np.array([x[key] for x in errs]); hi=errs[int(values.argmax())]
        stats[key]=dict(median=float(np.median(values)),p95=float(np.quantile(values,.95)),
                        maximum=float(values.max()),max_logT=hi["logT"],max_logrho=hi["logrho"])
    return dict(accepted=len(errs),rejected=rejected,stats=stats)


def pure_at_tp(grid,lt,lp):
    t,p,a=grid
    idx=np.flatnonzero(np.isclose(t,lt,rtol=0,atol=1e-9))
    if len(idx)!=1 or not p[0]<=lp<=p[-1]:
        raise ValueError("unsupported pure-gas isotherm or pressure")
    q=a[idx[0]]
    j=int(np.searchsorted(p,lp,side="left"))
    if j==len(p):
        raise ValueError("unsupported pressure")
    # Check actual bracketing source derivatives; log interpolation is only a
    # cross-table density/energy diagnostic, never a production EOS.
    for row in (q[max(j-1,0)],q[j]):
        state_from_row(row,radiation=False)
    return tuple(10**np.interp(lp,p,q[:,c]) for c in (2,3))


def mixing_control(grids,lt,lr):
    q=exact_row(grids["Y275"],lt,lr)
    state_from_row(q,radiation=False)
    rh,uh=pure_at_tp(grids["Htp"],lt,q[1])
    rhe,uhe=pure_at_tp(grids["Hetp"],lt,q[1])
    r=1/(.725/rh+.275/rhe)
    u=.725*uh+.275*uhe
    return dict(logT=lt,logrho=lr,source_logP_GPa=float(q[1]),
                volume_law_density_over_interacting_minus_one=r/(10**lr)-1,
                volume_law_energy_over_interacting_minus_one=u/(10**q[3])-1)


def make_report(archive,mesa,mesa_cms_source_dir=None):
    grids=load_archive(archive)
    raw=Path(mesa).read_bytes()
    if hashlib.sha256(raw).hexdigest()!=MESA_EOS_TEST_SHA256:
        raise ValueError("pinned MESA EOS test checksum mismatch")
    states=[]
    for q in parse_mesa_eos(raw.decode("ascii")):
        row=dict(mesa_committed=q)
        if q["Z"]!=0 or q["X"] not in (0,1):
            row.update(status="rejected: unsupported metal or non-pure composition")
        else:
            k="H" if q["X"]==1 else "He"
            try:
                node=exact_row(grids[k],q["logT"],q["logRho"])
            except ValueError:
                row.update(status="rejected: outside exact source grid")
            else:
                s=state_from_row(node,radiation=True)
                row.update(status="diagnostic: source physics not matched",source=k,source_raw=node.tolist(),model=s,
                           pressure_relative=s["pressure_cgs"]/q["P"]-1,
                           gamma1_absolute=s["gamma1"]-q["gamma1"],
                           nabla_ad_absolute=s["nabla_ad"]-q["grad_ad"])
        states.append(row)
    deltas=[]
    for k in ("H","He"):
        lo,hi=[next(r for r in states if r.get("source")==k and r["mesa_committed"]["logT"]==t) for t in (4.,5.)]
        de=hi["model"]["energy_erg_g"]-lo["model"]["energy_erg_g"]
        dm=hi["mesa_committed"]["E"]-lo["mesa_committed"]["E"]
        deltas.append(dict(source=k,delta_source_erg_g=de,delta_mesa_erg_g=dm,relative=de/dm-1))
    return dict(scope="research-only, exact pure nodes and fixed-Y volume-law audit; no production coupling",
                archive_sha256=ARCHIVE_SHA256,mesa_builder_source_comparison=(None if mesa_cms_source_dir is None else
                    check_mesa_builder_sources(archive,mesa_cms_source_dir)),source_member_sha256={v[0]:v[1] for v in MEMBERS.values()},
                source_readme_sha256=README_SHA256,mesa_commit=MESA_COMMIT,
                mesa_test_sha256=MESA_EOS_TEST_SHA256,mesa_executable_run_here=False,
                energy_zero_matched=False,source_radiation_added_separately=True,
                pure_mesa_controls=states,fixed_density_energy_differences=deltas,
                grid_audits={k:grid_audit(grids[k]) for k in ("H","He","Y275")},
                fixed_y275_volume_law_controls=[mixing_control(grids,t,r) for t,r in ((4,-1),(5,-1),(6,-2),(6,0),(7,1))])


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("archive",type=Path)
    ap.add_argument("mesa_test_output",type=Path)
    ap.add_argument("--output",type=Path,required=True)
    ap.add_argument("--mesa-cms-source-dir",type=Path)
    args=ap.parse_args()
    report=make_report(args.archive,args.mesa_test_output,args.mesa_cms_source_dir)
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8")
