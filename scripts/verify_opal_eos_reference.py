"""Audit the external OPAL reference without pretending it is a solver EOS."""
import argparse
import json
from pathlib import Path

import numpy as np

from stel_evo.opal_eos_reference import OpalEosReference, SOURCE_SHA256, metal_mass_shares


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("source")
    args=parser.parse_args()
    ref=OpalEosReference(args.source)

    # Independent parse of the exact author fixed-width records. Do not use
    # the production split parser or its conversion function for comparison.
    lines=Path(args.source).read_text(encoding="ascii").splitlines()
    widths=(11,1,6,11,13,13,11,11,10,10,10,10,10)
    off=np.concatenate(([0],np.cumsum(widths)))
    raw=[]
    for i,l in enumerate(lines):
        if "density(g/cc)=" in l:
            n=int(l[5:10])
            rho=float(l.split("density(g/cc)=")[1].split()[0])
            rows=[]
            for row in lines[i+3:i+3+n]:
                v=[float(row[a:b]) for j,(a,b) in enumerate(zip(off[:-1],off[1:])) if j!=1]
                rows.append(v)
            raw.append((rho,np.asarray(rows)))

    labels=("maxwell","gamma1","nabla_ad","cv_fd","chiT_fd","entropy_fd")
    vals={k:[] for k in labels}
    worst={k:(-1,None) for k in labels}
    count=0
    max_p=max_e=max_cv=max_other=0.
    partial=None
    for group,(rho,a) in zip(ref.blocks(),raw,strict=True):
        comp=group[0].composition
        count+=len(group)
        T=np.array([n.temperature_k for n in group])
        P=np.array([n.pressure_cgs for n in group])
        e=np.array([n.energy_erg_g for n in group])
        cv=np.array([n.cv_erg_g_k for n in group])
        assert len(group)==len(a) and all(n.density_cgs==rho for n in group)
        expected_p=(a[:,3]*rho)*(a[:,0]*1e12)
        expected_e=a[:,4]*(a[:,0]*1e12)
        expected_cv=a[:,7]*(83.14510*comp.moles/comp.ion_mass)*1e6
        max_p=max(max_p,float(np.max(abs(P/expected_p-1))))
        max_e=max(max_e,float(np.max(abs(e/expected_e-1))))
        max_cv=max(max_cv,float(np.max(abs(cv/expected_cv-1))))
        other = np.array([[n.mean_molecular_weight, n.electron_density_cgs,
                           n.entropy_erg_g_k, n.denergy_drho, n.chi_rho,
                           n.chi_t, n.gamma1, n.gamma2_over_gamma2_minus1]
                          for n in group])
        expected_other = a[:,[1,2,5,6,8,9,10,11]].copy()
        expected_other[:,1]=10**expected_other[:,1]
        expected_other[:,2]*=1e6
        expected_other[:,3]*=1e12
        max_other=max(max_other,float(np.max(abs(other-expected_other)/np.maximum(abs(expected_other),1.))))
        if not np.array_equal(T,a[:,0]*1e6):
            raise AssertionError("exact node temperature mismatch")
        gamma=np.array([n.gamma1 for n in group])
        gcalc=np.array([n.gamma1_identity for n in group])
        ad=np.array([n.nabla_ad for n in group])
        chi_r=np.array([n.chi_rho for n in group])
        chi_t=np.array([n.chi_t for n in group])
        s=np.array([n.entropy_erg_g_k for n in group])
        values=(
            abs(np.array([n.maxwell_residual for n in group])),
            abs(gcalc-gamma),
            abs((gcalc-chi_r)/(gcalc*chi_t)-ad),
            abs(np.gradient(e,T,edge_order=2)/cv-1),
            abs(np.gradient(np.log(P),np.log(T),edge_order=2)-chi_t),
            abs(T*np.gradient(s,T,edge_order=2)/cv-1),
        )
        # Fixed thermodynamic envelope prior to examination: excludes only
        # T boundary rows for the finite difference. These are diagnostics,
        # not an imposed acceptance threshold for the author data.
        valid=(T>=4000)&(T<=40e6)&(rho>=1e-10)&(rho<=200)
        valid[0]=valid[-1]=False
        for label,v in zip(labels,values):
            vals[label].extend(v[valid])
            if np.any(valid):
                i=int(np.argmax(np.where(valid,v,-1.)))
                if v[i]>worst[label][0]:
                    worst[label]=(float(v[i]),[comp.x,rho,float(T[i])])
        if comp.x==.6 and abs(rho-1.3335213e-7)<1e-16:
            n=next(n for n in group if n.temperature_k==7500.)
            full_ne=rho*6.0221367e23*(comp.moles-1)/comp.ion_mass
            partial={"x":comp.x,"rho":rho,"temperature":7500.,
                     "electron_fraction_of_full_ionization":n.electron_density_cgs/full_ne,
                     "gamma1":n.gamma1,"nabla_ad":n.nabla_ad}
    if count!=117440 or max(max_p,max_e,max_cv,max_other)>1e-12 or partial is None:
        raise AssertionError("source parsing/conversion control failed")
    print(json.dumps({"source_sha256":SOURCE_SHA256,"nodes":count,
        "source_metal_mass_shares":metal_mass_shares(),
        "pressure_relative_conversion_error":max_p,"energy_relative_conversion_error":max_e,
        "cv_relative_conversion_error":max_cv,"other_scaled_conversion_error":max_other,
        "quantiles_levels":[.5,.95,.99,1.],
        "solar_envelope_node_count":len(vals["maxwell"]),
        "diagnostics":{k:{"quantiles":np.quantile(v,[.5,.95,.99,1.]).tolist(),
                          "worst_x_rho_t":worst[k][1]} for k,v in vals.items()},
        "partial_ionization_example":partial,
        "validated_evolving_eos":False},indent=2))


if __name__=="__main__":
    main()

