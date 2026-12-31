"""Diagnostic held-out source-node audit of a fixed-composition potential cell."""
import argparse
from collections import defaultdict
import json

import numpy as np

from stel_evo.opal_eos_reference import OpalEosReference,SOURCE_SHA256
from stel_evo.opal_helmholtz import OpalHelmholtzCell,OpalPressureIntegratedCell


# Deterministic nonoverlapping triplets in density and common T axes,
# outer corners in the fixed reference envelope from #35. The center of
# each 3x3 rectangle is omitted from the construction and compared only
# after the potential has been determined by its four corners.
QUANTILES=(.5,.95,.99,1.)


def summary(rows):
    if not rows:
        return None
    return {k:np.quantile([r[k] for r in rows],QUANTILES).tolist() for k in rows[0]}


def audit(path,method,offset):
    cls={"corner":OpalHelmholtzCell,"pressure":OpalPressureIntegratedCell}[method]
    ref=OpalEosReference(path)
    by_x=defaultdict(list)
    for block in ref.blocks():
        by_x[block[0].composition.x].append({n.temperature_k:n for n in block})
    errors, counts, failures = defaultdict(list),defaultdict(lambda:defaultdict(int)),defaultdict(int)
    worst={}
    identity=[]
    seams=[]
    seam_rejected=0
    rejected_cases=[]
    for x,blocks in by_x.items():
        for i in range(offset,len(blocks)-2,3):
            triple=blocks[i:i+3]
            temps=sorted(set(triple[0])&set(triple[1])&set(triple[2]))
            for j in range(offset,len(temps)-2,3):
                t0,tm,t1=temps[j:j+3]
                n=triple[1][tm]
                nodes=[b[t] for b in (triple[0],triple[2]) for t in (t0,t1)]
                if any(not 4e3<=a.temperature_k<=4e7 or not 1e-10<=a.density_cgs<=200 for a in nodes):
                    continue
                case=[x,n.density_cgs,n.temperature_k]
                band='cool_lt_1e5' if tm<1e5 else 'warm_lt_5e6' if tm<5e6 else 'hot_ge_5e6'
                keys=('all',band)
                for k in keys:counts[k]['total']+=1
                cell=cls(nodes)
                try:
                    point=cell.evaluate(n.density_cgs,tm)
                except ValueError as e:
                    failures[str(e)]+=1
                    rejected_cases.append(case)
                    for k in keys:counts[k]['unstable']+=1
                    continue
                vals={
                    'P_rel':abs(point.pressure_cgs/n.pressure_cgs-1),
                    'u_scaled':abs(point.energy_erg_g-n.energy_erg_g)/max(abs(n.energy_erg_g),n.pressure_cgs/n.density_cgs),
                    's_scaled':abs(point.entropy_erg_g_k-n.entropy_erg_g_k)/max(abs(n.entropy_erg_g_k),n.cv_erg_g_k),
                    'Cv_rel':abs(point.cv_erg_g_k/n.cv_erg_g_k-1),
                    'chi_rho_abs':abs(point.chi_rho-n.chi_rho),
                    'chi_t_abs':abs(point.chi_t-n.chi_t),
                    'Gamma1_abs':abs(point.gamma1-n.gamma1),
                    'nabla_ad_abs':abs(point.nabla_ad-n.nabla_ad),
                }
                for k in keys:errors[k].append(vals)
                for k,v in vals.items():
                    if k not in worst or v>worst[k][0]:worst[k]=[v,case]
                for k in keys:counts[k]['stable']+=1
                # Compare the two adjacent density cells at their shared
                # boundary. Thermal anchors differ in the pressure-based
                # construction, so continuity must not be presumed.
                try:
                    left,right=(cls([b[t] for b in pair for t in (t0,t1)]).evaluate(n.density_cgs,tm)
                                for pair in (triple[:2],triple[1:]))
                    seams.append(dict(
                        P_rel=abs(left.pressure_cgs-right.pressure_cgs)/n.pressure_cgs,
                        u_scaled=abs(left.energy_erg_g-right.energy_erg_g)/max(abs(n.energy_erg_g),n.pressure_cgs/n.density_cgs),
                        s_scaled=abs(left.entropy_erg_g_k-right.entropy_erg_g_k)/max(abs(n.entropy_erg_g_k),n.cv_erg_g_k),
                        Cv_rel=abs(left.cv_erg_g_k-right.cv_erg_g_k)/n.cv_erg_g_k,
                        Gamma1_abs=abs(left.gamma1-right.gamma1),
                    ))
                except ValueError:
                    seam_rejected+=1
                for radiation in (False,True):
                    try:
                        q=cell.evaluate(n.density_cgs,tm,include_radiation=radiation)
                        q2=cell.invert_pressure(q.pressure_cgs,tm,include_radiation=radiation)
                    except ValueError as e:
                        failures[str(e)]+=1
                        for k in keys:counts[k][f'inverse_rejected_rad_{radiation}']+=1
                        continue
                    for k in keys:counts[k][f'inverse_accepted_rad_{radiation}']+=1
                    h=1e-5
                    # Independent finite difference of u and s from the
                    # potential-derived evaluator in both dimensions.
                    rp,rm=[cell.evaluate(n.density_cgs*np.exp(d*h),tm,include_radiation=radiation) for d in (1,-1)]
                    tp,tt=[cell.evaluate(n.density_cgs,tm*np.exp(d*h),include_radiation=radiation) for d in (1,-1)]
                    identity.append(dict(
                        density_relative_inverse=abs(q2.density_cgs/n.density_cgs-1),
                        maxwell_abs=abs((rp.energy_erg_g-rm.energy_erg_g)/(2*h)*n.density_cgs/q.pressure_cgs-(1-q.chi_t)),
                        cv_relative_fd=abs((tp.energy_erg_g-tt.energy_erg_g)/(2*h*tm*q.cv_erg_g_k)-1),
                        entropy_relative_fd=abs((tp.entropy_erg_g_k-tt.entropy_erg_g_k)/(2*h*q.cv_erg_g_k)-1),
                    ))
    return dict(source_sha256=SOURCE_SHA256,method=method,offset=offset,quantile_levels=QUANTILES,
                counts=counts,error_quantiles={k:summary(v) for k,v in errors.items()},
                worst_errors=worst,rejections=failures,rejected_cases=rejected_cases,
                seam_accepted=len(seams),seam_rejected=seam_rejected,seam_error_quantiles=summary(seams),
                finite_difference_identity_quantiles=summary(identity),
                validated_evolving_eos=False)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('source')
    p.add_argument('--method',choices=('corner','pressure'),default='corner')
    p.add_argument('--offset',type=int,choices=(0,1),default=0);a=p.parse_args()
    print(json.dumps(audit(a.source,a.method,a.offset),indent=2))
