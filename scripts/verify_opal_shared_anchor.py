"""Audit two fixed complete source rectangles per OPAL composition.

Hold out all odd/odd nodes; use only even/even nodes to construct the
patch. This is a source interpolation check, not the MESA track benchmark.
"""
import argparse
from collections import defaultdict
import json

import numpy as np

from stel_evo.opal_eos_reference import OpalEosReference,SOURCE_SHA256
from stel_evo.opal_shared_anchor import OpalSharedAnchorPatch


def quantiles(rows):
    return {k:np.quantile([r[k] for r in rows],[.5,.95,.99,1.]).tolist()
            for k in rows[0]} if rows else {}


def audit(path):
    by_x=defaultdict(list)
    for block in OpalEosReference(path).blocks():
        if 1e-10<=block[0].density_cgs<=200:
            by_x[block[0].composition.x].append({n.temperature_k:n for n in block})
    report={}
    for label,nr in (("hot_complete",99),("cool_low_density",50)):
        totals=defaultdict(int)
        all_errors=[]
        by_composition={}
        for x,blocks in by_x.items():
            bs=blocks[:nr]
            temps=sorted(t for t in set.intersection(*(set(b) for b in bs))
                         if 4e3<=t<=4e7)
            assert len(bs)==nr
            patch=OpalSharedAnchorPatch([b[t] for b in bs[::2] for t in temps[::2]])
            errs=[]
            rejected=[]
            for i in range(1,len(bs)-1,2):
                for j in range(1,len(temps)-1,2):
                    n=bs[i][temps[j]]
                    if (n.density_cgs>patch.density_bounds[1] or
                            n.temperature_k>patch.temperature_bounds[1]):
                        continue
                    try:
                        p=patch.evaluate(n.density_cgs,n.temperature_k)
                    except ValueError:
                        rejected.append([n.density_cgs,n.temperature_k]);continue
                    errs.append(dict(
                        P_rel=abs(p.pressure_cgs/n.pressure_cgs-1),
                        Cv_rel=abs(p.cv_erg_g_k/n.cv_erg_g_k-1),
                        Gamma1_abs=abs(p.gamma1-n.gamma1),
                        nabla_ad_abs=abs(p.nabla_ad-n.nabla_ad),
                        u_scaled=abs(p.energy_erg_g-n.energy_erg_g)/max(abs(n.energy_erg_g),n.pressure_cgs/n.density_cgs),
                        s_scaled=abs(p.entropy_erg_g_k-n.entropy_erg_g_k)/max(abs(n.entropy_erg_g_k),n.cv_erg_g_k),
                    ))
            totals["accepted"]+=len(errs);totals["rejected"]+=len(rejected)
            all_errors.extend(errs)
            # Cross interior spline knots with an independent central
            # difference in both directions at fixed composition.
            seam_fd=[]
            seam_rejected=0
            seam_worst=None
            h=1e-5
            for b in bs[2:-2:8]:
                for t in temps[2:-2:8]:
                    r=b[t].density_cgs
                    if not (patch.density_bounds[0]<r<patch.density_bounds[1]
                            and patch.temperature_bounds[0]<t<patch.temperature_bounds[1]):
                        continue
                    try:
                        q=patch.evaluate(r,t)
                        rp,rm=[patch.evaluate(r*np.exp(d*h),t) for d in (1,-1)]
                        tp,tm=[patch.evaluate(r,t*np.exp(d*h)) for d in (1,-1)]
                    except ValueError:
                        seam_rejected+=1
                        continue
                    seam_fd.append(dict(
                        Maxwell_abs=abs((rp.energy_erg_g-rm.energy_erg_g)/(2*h)*r/q.pressure_cgs-(1-q.chi_t)),
                        Cv_rel=abs((tp.energy_erg_g-tm.energy_erg_g)/(2*h*t*q.cv_erg_g_k)-1),
                        entropy_rel=abs((tp.entropy_erg_g_k-tm.entropy_erg_g_k)/(2*h*q.cv_erg_g_k)-1),
                    ))
                    if seam_worst is None or seam_fd[-1]["Cv_rel"]>seam_worst[0]:
                        seam_worst=(seam_fd[-1]["Cv_rel"],r,t,q.cv_erg_g_k,b[t].cv_erg_g_k)
            refinement=[]
            if seam_worst is not None:
                _,r,t,cv,_=seam_worst
                for step in (1e-4,1e-5,1e-6,1e-7,1e-8):
                    try:
                        tp,tm=[patch.evaluate(r,t*np.exp(d*step)) for d in (1,-1)]
                        error=abs((tp.energy_erg_g-tm.energy_erg_g)/(2*step*t*cv)-1)
                    except ValueError:
                        error=None
                    refinement.append([step,error])
            by_composition[str(x)]=dict(accepted=len(errs),rejected=rejected,
                                        density_bounds=patch.density_bounds,
                                        temperature_bounds=patch.temperature_bounds,
                                        errors=quantiles(errs),seam_fd=quantiles(seam_fd),
                                        seam_accepted=len(seam_fd),seam_rejected=seam_rejected,
                                        seam_worst_cv=seam_worst,seam_cv_refinement=refinement)
        report[label]=dict(totals=totals,errors=quantiles(all_errors),by_composition=by_composition)
    return dict(source_sha256=SOURCE_SHA256,quantile_levels=[.5,.95,.99,1.],
                rectangles=report,validated_evolving_eos=False)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("source")
    print(json.dumps(audit(p.parse_args().source),indent=2))
