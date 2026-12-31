"""Read exact Model S and actual author primordial opacity, no matched-star claim."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import tarfile

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from stel_evo.microphysics import Composition
from stel_evo.primordial_opacity import PrimordialFerguson, TABLE_HASHES, ARCHIVE_SHA256
from stel_evo.lowt_opacity import FERGUSON_SHA256
from stel_evo.molecular_reference import load_partitions,evaluate_molecular_hhe
from stel_evo.ionization_reference import evaluate_ideal_hhe


MODEL_S_SHA="7882c788a9263f97fff3fc652a1024c2ed50c3a38c389feece82622cfd021570"
X_AXIS=np.array([0.,.1,.2,.35,.5,.7,.8,.9,.95,1.])


def model_s(path):
    raw=Path(path).read_bytes()
    if sha256(raw).hexdigest()!=MODEL_S_SHA:raise ValueError("Model S source hash mismatch")
    lines=raw.decode("ascii").splitlines()
    n,ng,nv,version=map(int,lines[4].split())
    if (n,ng,nv,version)!=(2482,15,25,210):raise ValueError("FGONG source format mismatch")
    vals=np.asarray([float(line[k:k+16]) for line in lines[5:] for k in range(0,len(line),16)
                     if line[k:k+16].strip()])
    if len(vals)!=ng+n*nv or not np.isfinite(vals).all():raise ValueError("FGONG record shape")
    glob=vals[:ng];rows=vals[ng:].reshape(n,nv)[::-1]
    if np.any(np.diff(rows[:,0])<=0) or np.any(rows[:,2]<=0) or np.any(rows[:,4]<=0):
        raise ValueError("FGONG source radius or state invalid")
    return glob,rows


def opacity_reference(archive,metallicity):
    """Independent regex reader plus SciPy interpolation, exact same source.

    Only Z=0 (explicit primordial) or Z=.02 (source contrast, not Model S).
    """
    names=TABLE_HASHES if metallicity==0 else FERGUSON_SHA256 if metallicity==.02 else None
    if names is None:raise ValueError("unsupported opacity reference Z")
    x=[];gr=[];t=r=None
    with tarfile.open(archive,"r:gz") as f:
        for name,digest in names.items():
            raw=f.extractfile(name).read()
            if sha256(raw).hexdigest()!=digest:raise ValueError("independent source table hash")
            lines=raw.decode("ascii").splitlines()
            xi,zi=map(float,re.findall(r"(?:X|Z)=\s*([\d.]+)",lines[0]))
            if zi!=metallicity:raise ValueError("wrong elemental mixture")
            ri=np.asarray([float(v) for v in lines[3].split()[2:]])
            vals=np.array([[float(v) for v in re.findall(r"[-+]?\d+\.\d{3}",line)]
                           for line in lines[4:] if line.strip()])[::-1]
            if vals.shape!=(85,20):raise ValueError("independent original source shape")
            ti=vals[:,0]
            if t is not None and (not np.array_equal(t,ti) or not np.array_equal(r,ri)):raise ValueError("source axes")
            x.append(xi);t,r=ti,ri;gr.append(vals[:,1:])
    return RegularGridInterpolator((x,t,r),np.asarray(gr),bounds_error=True)


def opacity_checks(candidate,reference):
    errors=[];derivatives=[]
    for x in candidate.axes[0]:
        for lt in candidate.axes[1]:
            for lr in candidate.axes[2]:
                r=10**(lr+3*lt-18);t=10**lt
                result=candidate.evaluate(r,t,Composition(x,1-x,0.))
                errors.append(abs(math.log10(result.kappa_cgs)-float(reference([x,lt,lr])[0])))
    rng=np.random.default_rng(3961);h=1e-5
    for _ in range(300):
        # Mid-cell interior, away from derivative discontinuities.
        a,b,c=[int(rng.integers(0,len(v)-1)) for v in candidate.axes]
        x,lt,lr=[float((v[i]+v[i+1])/2) for v,i in zip(candidate.axes,(a,b,c))]
        r,t=10**(lr+3*lt-18),10**lt
        result=candidate.evaluate(r,t,Composition(x,1-x,0.))
        dr=(float(reference([x,lt,lr+h])[0])-float(reference([x,lt,lr-h])[0]))/(2*h)
        dt=(float(reference([x,lt+h,lr-3*h])[0])-float(reference([x,lt-h,lr+3*h])[0]))/(2*h)
        derivatives.append(max(abs(dr-result.dlnkappa_dlnrho),abs(dt-result.dlnkappa_dlnT)))
    if max(errors)>1e-10 or max(derivatives)>1e-6:raise ValueError("opacity source numerical check failed")
    return dict(exact_nodes=len(errors),max_log10_node_error=max(errors),
                derivative_probes=len(derivatives),max_slope_error=max(derivatives))


def inventory(glob,rows,parts,opacity,metal_opacity):
    radius=rows[:,0]/glob[1];mass=np.exp(rows[:,1]);T=rows[:,2];rho=rows[:,4];X=rows[:,5];Z=rows[:,16]
    Y=1-X-Z
    if np.any(Y<0) or np.any(Z<=0):raise ValueError("invalid Model S composition inventory")
    mol=(rho>=1e-10)&(rho<=1e-6)&(T>=2000)&(T<=8000)
    saha=(rho>=1e-10)&(rho<=200)&(T>=5000)&(T<=4e7)
    hot=(rho>=1)&(rho<=1000)&(T>=5e6)&(T<=4e7)
    boxes={}
    for mode,mask in (("molecular_only",mol&~saha),("molecular_saha_overlap",mol&saha),
                      ("saha_only",saha&~mol&~hot),("saha_hot_overlap",saha&hot),
                      ("outside_all_numeric_boxes",~(mol|saha|hot))):
        idx=np.flatnonzero(mask)
        boxes[mode]=dict(count=len(idx))
        if len(idx):
            boxes[mode].update({k:[float(min(v[idx])),float(max(v[idx]))] for k,v in
                    (("r_over_R",radius),("m_over_M",mass),("T",T),("rho",rho),("X",X),("Z",Z))})
    # Actual source table omits other isotopes/metals; residual is not an
    # inferred physical mixture. This is missing composition information.
    metal_residual=Z-rows[:,21:25].sum(axis=1)
    # H/He-only projection retains primordial ratio, explicitly strips all
    # actual metals. Never feed it to physical mixed-composition validation.
    ratio=X/(1-Z)
    molecular_rows=[];overlap_rows=[];rejected=[]
    for i in np.flatnonzero(mol):
        r,t,x=float(rho[i]),float(T[i]),float(ratio[i]);y=1-x
        try:
            a=evaluate_molecular_hhe(r,t,x,y,parts,radiation=True,energy_zero="neutral_atoms",mass_convention="baryonic")
            k0=opacity.evaluate(r,t,Composition(x,y,0.)).kappa_cgs
        except ValueError as exc:
            rejected.append(dict(index=int(i),reason=str(exc)));continue
        # Z=.02 source contrast retains projected X, not exact solar mixture;
        # compare only inside the compatible X domain.
        logt=math.log10(t);logr=math.log10(r)-3*logt+18
        k2=10**float(metal_opacity([x,logt,logr])[0])
        out=dict(index=int(i),rho=r,t=t,x_projected=x,
            pressure_relative_to_unmatched_model=float(a.pressure_cgs/rows[i,3]-1),
            gamma1_relative_to_unmatched_model=float(a.gamma1/rows[i,9]-1),
            nabla_ad_relative_to_unmatched_model=float(a.nabla_ad/rows[i,10]-1),
            h2=a.h2_nuclear_fraction,electron_fraction=a.free_electron_per_baryon,kappa_primordial=k0,
            kappa_Z02=k2,kappa_model=float(rows[i,7]),z02_over_primordial=k2/k0,
            primordial_over_model=float(k0/rows[i,7]),source_r_over_R=float(radius[i]))
        molecular_rows.append(out)
        if saha[i]:
            b=evaluate_ideal_hhe(r,t,x,y,radiation=True,ionization_mode="equilibrium")
            scale=max(abs(a.helmholtz_erg_g),abs(b.helmholtz_erg_g))
            overlap_rows.append(dict(index=int(i),rho=r,t=t,x=x,h2=a.h2_nuclear_fraction,
                F_relative_to_scale=(a.helmholtz_erg_g-b.helmholtz_erg_g)/scale,
                U_difference_over_kT_per_baryon=(a.internal_energy_erg_g-b.internal_energy_erg_g)/(1.380649e-16*t/1.66053906660e-24),
                pressure_relative=a.pressure_cgs/b.pressure_cgs-1,
                cv_relative=a.cv_erg_g_k/b.cv_erg_g_k-1,gamma1_relative=a.gamma1/b.gamma1-1,
                entropy_relative=a.entropy_erg_g_k/b.entropy_erg_g_k-1,
                electron_ratio=a.free_electron_per_baryon/b.electron_fraction))
    # Independent projected-only sparse middle envelope comparison, not
    # numerical certification of pressure ionization or nonideal physics.
    indices=np.flatnonzero(saha&~mol&~hot)
    sample=indices[np.linspace(0,len(indices)-1,80,dtype=int)]
    middle=[]
    for i in sample:
        r,t,x=float(rho[i]),float(T[i]),float(ratio[i])
        a=evaluate_ideal_hhe(r,t,x,1-x,radiation=True,ionization_mode="equilibrium")
        middle.append(dict(index=int(i),rho=r,t=t,r_over_R=float(radius[i]),
            pressure_relative=float(a.pressure_cgs/rows[i,3]-1),
            gamma1_relative=float(a.gamma1/rows[i,9]-1),nabla_ad_relative=float(a.nabla_ad/rows[i,10]-1),
            electron_eta=a.electron_eta, X_projected=x))
    return dict(model_points=len(rows),model_Z=[float(Z.min()),float(Z.max())],
        missing_metal_mass_fraction=[float(metal_residual.min()),float(metal_residual.max())],
        genuinely_matched_primordial_points=0,boxes=boxes,molecular_rows=molecular_rows,
        overlap_rows=overlap_rows,projection_rejected=rejected,saha_middle_projected=middle,
        surface_source_mu_e_inverse=float(rows[-1,13]))


def execute(model_path,archive,partition_directory):
    glob,rows=model_s(model_path)
    p=PrimordialFerguson(archive);f=opacity_reference(archive,0.);z=opacity_reference(archive,.02)
    parts=load_partitions(partition_directory)
    return dict(scope="Model S domain inventory, explicit unmatched H/He projection and primordial opacity numerical checks",
                model_sha256=MODEL_S_SHA,opacity_archive_sha256=ARCHIVE_SHA256,
                partition_source_sha256=dict(parts.source_sha256),opacity=opacity_checks(p,f),
                inventory=inventory(glob,rows,parts,p,z))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("model",type=Path);p.add_argument("archive",type=Path);p.add_argument("partitions",type=Path)
    p.add_argument("--output",required=True,type=Path);a=p.parse_args()
    a.output.write_text(json.dumps(execute(a.model,a.archive,a.partitions),indent=2,allow_nan=False)+"\n")
