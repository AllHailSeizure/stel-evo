"""Source-aware, observational archive mass and energy localization, no historical reconstruction."""
import argparse
from dataclasses import dataclass
from decimal import Decimal, localcontext
from hashlib import sha256
import json
import math
from pathlib import Path
import numpy as np
from verify_mesa_builder_constraints import authenticate
from verify_mesa_full_faces import verify, RAW_TOL, ENERGY_TOL

OLD_FACE_SHA='896455e8577d03e5d9a1d4699fa536bf26e0acefbb15be73874575d17c05320e'
OLD_SOURCE={
 'star/private/profile_getval.f90':'2f5a5d3a843d278494676d1115c112f36d64b5aa32d1e2ddbcea7d5493c3cf7f',
 'star/private/star_utils.f90':'ad28cd48b6ff3b16d10533f551fb37f05e3fdfd48f9aaeac4cd8ee1ef5fbc7c4',
 'star/defaults/controls.defaults':'17bf71e95489ce8840d828b3d298f38a93c74e275e55d16850630b27175ea805',
}
CURRENT_CONTEXT={
 'star/private/hydro_energy.f90':'5ffffe7a035f5c0d3f8db03691d13a7b46d9fa8f526940869f98624120ff4a98',
 'star/private/eps_grav.f90':'9f76d4460b067e0dd485628664cf5d63afc6ea4bee52287a5c967d611be89726',
}
SUM_GATE=1e-12


def d(x):return Decimal.from_float(float(x))


@dataclass(frozen=True)
class Interval:
    lo:Decimal
    hi:Decimal
    @classmethod
    def exact(cls,x):return cls(d(x),d(x))
    def contains(self,x):return self.lo<=d(x)<=self.hi
    def __add__(self,b):return Interval(self.lo+b.lo,self.hi+b.hi)
    def __sub__(self,b):return Interval(self.lo-b.hi,self.hi-b.lo)
    def __mul__(self,b):
        v=[x*y for x in (self.lo,self.hi) for y in (b.lo,b.hi)];return Interval(min(v),max(v))
    def __truediv__(self,b):
        if b.lo<=0<=b.hi:raise ValueError('interval includes zero divisor')
        v=[x/y for x in (self.lo,self.hi) for y in (b.lo,b.hi)];return Interval(min(v),max(v))
    def rounded(self):
        # Full ulp per floating operation, conservative for round-to-nearest.
        # Conditional on binary64 and independently specified log error bound.
        e=max(d(math.ulp(float(self.lo))),d(math.ulp(float(self.hi))))
        return Interval(self.lo-e,self.hi+e)
    def values(self):return [float(self.lo),float(self.hi)]


def logdq_interval(logdq):
    x=d(logdq);e=d(math.ulp(float(logdq)))
    # Source safe_log10 underlying compiler/libm unknown; conditional bound on
    # original logged log10 (one ulp), NOT claimed exact inverse of Fortran.
    return Interval(Decimal(10)**(x-e),Decimal(10)**(x+e))


def source_mass(q,dmfrac,xm,ms):
    # Conditional M_center=0: ordinary multiplication then add exact zero.
    m=(q*xm).rounded()
    mid_q=(q-(dmfrac/Interval.exact(2.)).rounded()).rounded()
    mid=(mid_q*xm).rounded();mid=(mid/ms).rounded()
    return m,mid


def mass_pair(q0,q1,logdq0,logdq1,m0,m1,mid0,mid1,star_mass,msun):
    with localcontext() as ctx:
        ctx.prec=90
        ms=Interval.exact(msun)
        # Header star_mass is a mass ratio. Original ratio division uncertainty
        # and our reconstructed multiplication are independent conservative ulps.
        xm=(Interval.exact(star_mass).rounded()*ms).rounded()
        q0i,q1i=Interval.exact(q0),Interval.exact(q1)
        a,b=logdq_interval(logdq0),logdq_interval(logdq1)
        qnext=(q0i-a).rounded()
        mo,mid_o=source_mass(q0i,a,xm,ms)
        mi,mid_i=source_mass(q1i,b,xm,ms)
        mi_rec,mid_i_rec=source_mass(qnext,b,xm,ms)
        dm=(a*xm).rounded();dm_mid=((a+b)*xm/Interval.exact(2.)).rounded()
        # Independent recurred q, not using actual q1 for predicted differences.
        rec_face=(mo-mi_rec).rounded()
        rec_mid=((mid_o-mid_i_rec).rounded()*ms).rounded()
        diff=float(m0)-float(m1);diff_mid=(float(mid0)-float(mid1))*float(msun)
        conditions={'q_recurrence':qnext.contains(q1),'outer_mass_source':mo.contains(m0),'inner_mass_source':mi.contains(m1),'outer_midpoint_source':mid_o.contains(mid0),'inner_midpoint_source':mid_i.contains(mid1),'face_difference_rounded_prediction':rec_face.contains(diff),'midpoint_difference_rounded_prediction':rec_mid.contains(diff_mid)}
        return dict(conditions=conditions,face_rounding_consistent=all(conditions[k] for k in ('q_recurrence','outer_mass_source','inner_mass_source','face_difference_rounded_prediction')),midpoint_rounding_consistent=all(conditions[k] for k in ('q_recurrence','outer_midpoint_source','inner_midpoint_source','midpoint_difference_rounded_prediction')),source_q_next=qnext.values(),source_outer_mass=mo.values(),source_inner_mass=mi.values(),source_outer_midpoint=mid_o.values(),source_inner_midpoint=mid_i.values(),source_stable_dm=dm.values(),source_stable_dm_mid=dm_mid.values(),recurrence_face_difference=rec_face.values(),recurrence_midpoint_difference=rec_mid.values(),actual_face_difference=diff,actual_midpoint_difference=diff_mid,face_difference_error_enclosure=(rec_face-dm).values(),midpoint_difference_error_enclosure=(rec_mid-dm_mid).values())


def summed(values):
    x=[float(i) for i in values];a=math.fsum(x)
    with localcontext() as ctx:
        ctx.prec=90;b=float(sum((d(i) for i in x),Decimal(0)))
    r=abs(a-b)/abs(b) if b else (0. if a==0 else float('inf'))
    if not math.isfinite(r):raise ValueError('sum parity undefined')
    return dict(fsum=a,decimal_sum=b,relative=r,qualified=r<=SUM_GATE)


def source_component_sums(raw):
    # Raw archive components; nonnuclear neutrinos signed as loss. No inferred
    # non-logged term or adjustment to original combined gate.
    out={}
    for k,v in raw.items():
        out[k]=dict(net=summed(v),positive=summed([x for x in v if x>0]),negative=summed([x for x in v if x<0]))
    return out


def audit(new,old,profile,outer_eos,inner_eos,outer_opacity,inner_opacity,original,replay,report):
    original=authenticate(original,OLD_FACE_SHA)
    for path,h in OLD_SOURCE.items():authenticate(old/path,h)
    for path,h in CURRENT_CONTEXT.items():authenticate(new/path,h)
    verify(new,old,profile,outer_eos,inner_eos,outer_opacity,inner_opacity,replay)
    authenticate(replay,OLD_FACE_SHA)
    frozen=json.loads(original.read_text())
    if frozen['qualified'] or frozen['cell_meta']['global_energy_qualified']:raise ValueError('original negative gate changed')
    lines=profile.read_text().splitlines();header=dict(zip(lines[1].split(),lines[2].split()));x=np.genfromtxt(profile,names=True,skip_header=5)
    ms=float(header['msun']);stm=float(header['star_mass']);mstar=stm*ms
    rows=[]
    for i in range(776):
        a,b=x[i],x[i+1]
        ctrl=mass_pair(a['q'],b['q'],a['logdq'],b['logdq'],a['mass_grams'],b['mass_grams'],a['mmid'],b['mmid'],stm,ms)
        cell=frozen['cells'][i];face=frozen['faces'][i]
        rows.append(dict(outer_zone=i+1,inner_zone=i+2,original_cell_face_mass_relative=cell['geometry']['face_mass_difference'],original_cell_face_mass_pass=abs(cell['geometry']['face_mass_difference'])<=RAW_TOL,original_midpoint_relative=face['midpoint_mass_relative'],original_midpoint_pass=face['midpoint_geometry_qualified'],**ctrl))
    dm=10**x['logdq']*mstar
    raw={'nuclear_erg_s':dm*x['eps_nuc'],'gravothermal_logged_erg_s':dm*x['eps_grav'],'non_nuclear_neutrino_signed_erg_s':-dm*x['non_nuc_neu'],'actual_luminosity_change_erg_s':np.array([c['energy_actual_erg_s'] for c in frozen['cells']]),'original_source_erg_s':np.array([c['energy_source_erg_s'] for c in frozen['cells']]),'original_unknown_residual_erg_s':np.array([c['energy_residual_erg_s'] for c in frozen['cells']]),'single_instant_total_energy_erg':dm*x['total_energy']}
    sums=source_component_sums(raw)
    cell_fails=[q for q in rows if not q['original_cell_face_mass_pass']];mid_fails=[q for q in rows if not q['original_midpoint_pass']]
    per_cell=[dict(zone=i+1,**{k:float(v[i]) for k,v in raw.items()}) for i in range(777)]
    out=dict(scope='conditional source-defined binary64 mass rounding localization and single snapshot energy observability only; original negative preserved',original_report_sha256=OLD_FACE_SHA,original_qualified=False,original_gate_summary=frozen['cell_meta'],original_midpoint_geometry_pass_count=frozen['midpoint_geometry_qualified_faces'],original_cell_geometry_pass_count=frozen['cell_meta']['cell_geometry_qualified_count'],source_pins=OLD_SOURCE,conditional_new_source_pins=CURRENT_CONTEXT,conditional_assumptions=['binary64 operation roundoff; one full ulp per operation','source log10 error at most one binary64 ulp; unverified original compiler/libm','M_center=0, xmstar reconstructed from header star_mass and Msun','source set_qs initial decreasing recurrence conditional; no assumed historical invocation'],rows=rows,failed_cell_mass_differences=len(cell_fails),failed_midpoint_differences=len(mid_fails),failed_cell_mass_consistent_with_rounding=sum(r['face_rounding_consistent'] for r in cell_fails),failed_midpoint_consistent_with_rounding=sum(r['midpoint_rounding_consistent'] for r in mid_fails),all_face_rounding_consistent=sum(r['face_rounding_consistent'] for r in rows),all_midpoint_rounding_consistent=sum(r['midpoint_rounding_consistent'] for r in rows),central_boundary=dict(original=frozen['cells'][-1],source_q_recurrence_unavailable=True),component_sums=sums,per_cell_components=per_cell,sum_parity_qualified=all(v['qualified'] for c in sums.values() for v in c.values()),history_unavailable=['actual energy_eqn_option and inlist','start internal energy and composition','start spatial mass/radius/velocity and work flux','start nonnuclear neutrino rate','actual luminosity time-centering state','optional other heating/diffusion/phase/turbulent and boundary terms','exact old hydro_energy implementation not cached'],original_energy_gate_qualified=False,original_energy_gate_preserved=True,full_historical_energy_qualified=False,qualified=False)
    report.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('new','old','profile','outer_eos','inner_eos','outer_opacity','inner_opacity','original','replay','report'):p.add_argument('--'+k.replace('_','-'),type=Path,required=True,dest=k)
    audit(**vars(p.parse_args()))
