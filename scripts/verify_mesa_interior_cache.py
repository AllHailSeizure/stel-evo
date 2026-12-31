"""Frozen anchored source-only cache controls for finite interior; no BVP."""
import argparse
from collections import defaultdict,Counter
from hashlib import sha256
import json
import math
from pathlib import Path
import numpy as np
from scipy.interpolate import RectBivariateSpline,make_interp_spline,BSpline
from stel_evo.opal_opacity import SOURCE_SHA256
from stel_evo.mesa_core_reference import CRAD
from verify_mesa_core_profile import PROFILE_SHA,PROBE_SHA,composition,verify_versions
from verify_mesa_builder_constraints import ARCHIVE_SHA256,authenticate,builder_mix
from verify_mesa_composition_energy import AUTHOR_PINS
from verify_mesa_local_eos_grid import Q0,DQ,NQ,T0,DT,NT,local_indices,composition_axes,composition_weights,grid_state,local_spline
from verify_mesa_outer_eos import raw_source_batch,numerical_point,FIELDS
from verify_mesa_outer_opacity import anchored_indices,OuterConductivity,HIGH_DRIVER_SHA
from verify_mesa_profile_opacity import SOURCE_PINS,RS,XS,native,local,correction,harmonic,SIGMA
from verify_mesa_full_faces import OUTER_EOS_SHA,INNER_EOS_SHA,OUTER_KAP_SHA,INNER_KAP_SHA

ZONES=tuple(range(24,778));THIGH=3.88
PLAN_SHA='7539ecfb93498e09f4d46b8e4b3ecdb7081e2257d73bef5cb3e86be6cd3e3ece'
PLAN_FILE_SHA='5ab488fb7ae37a2ef41e4bfe32ad40c3081ea83374bc97ad9443fc850a3d2047'
DIRECT_ZONES=tuple(sorted(set(range(24,778,17))|{24,532,533,560,561,777}))
OFFSETS=((0.,0.),(-.25,0.),(.25,0.),(0.,-.25),(0.,.25),(-.75,-.75),(-.75,.75),(.75,-.75),(.75,.75))
PADS_E=(4,6);PADS_K=(6,8);SPLINE_TOL=1e-9;FD_TOL=1e-7;SOURCE_TOL=1e-3;RAW_OPACITY_TOL=.005;COND_FD_TOL=1e-6
ALL_FIELDS=('pressure','pgas','entropy','mu','cv','grada','energy','gamma1','chi_rho','chi_t','cp')


def digest(q):return sha256(json.dumps(q,separators=(',',':'),sort_keys=True,allow_nan=False).encode()).hexdigest()


def relative(a,b):
    if b==0 or not math.isfinite(a/b):raise ValueError('undefined source comparison')
    return a/b-1


def compare(a,b,keys):return {k:float(relative(a[k],b[k])) for k in keys}


def qp_to_rho(q,t):return q+2*t-12


def qp_to_R(q,t):return q-t+6


def source_x_bracket(x):
    j=int(np.searchsorted(XS,x,side='right'));i=j-1
    if not 0<=i<j<len(XS):raise ValueError('outside original Type1 composition support')
    w=(x-XS[i])/(XS[j]-XS[i]);return [(float(XS[i]),float(1-w)),(float(XS[j]),float(w))]


def valid_box(q,t,q0,t0):
    return q0-DQ<q<q0+DQ and t0-DT<t<t0+DT and t>=THIGH


def plan(profile,new,old):
    verify_versions(new,old)
    for p,h in SOURCE_PINS.items():authenticate(old/p,h)
    rows=np.genfromtxt(authenticate(profile,PROFILE_SHA),names=True,skip_header=5)
    if len(rows)!=777 or not np.array_equal(rows['zone'],np.arange(1,778)):raise ValueError('wrong original archive identities')
    rows=rows[23:];keys=tuple(rows['zone'].astype(int));axes=composition_axes(new);ts=np.loadtxt(old/'kap/preprocessor/logT_points_highT_8.7',skiprows=1)
    if keys!=ZONES or not all(rows['eos_frac_FreeEOS']==1) or not all(rows['kap_frac_highT']==1) or any(rows['kap_frac_Type2']!=0) or any(rows['kap_frac_Compton']!=0) or any(rows['kap_frac_op_mono']!=0):raise ValueError('mixed source route or frozen finite interior changed')
    if len(ts)!=138 or not np.all(np.diff(ts)>0):raise ValueError('incorrect old high-T axis')
    ekeys=defaultdict(set);kkeys=defaultdict(set);direct_ekeys={};direct_kkeys=defaultdict(dict);cases=[]
    for row in rows:
        z=int(row['zone']);comp,_=composition(row);q0=float(row['logRho'])-2*float(row['logT'])+12;t0=float(row['logT']);r0=qp_to_R(q0,t0);ew=composition_weights(axes,comp.X,comp.Z);kw=source_x_bracket(comp.X);stencils={}
        for pad in PADS_E:
            qi=local_indices(q0,Q0,DQ,NQ,pad);ti=local_indices(t0,T0,DT,NT,pad);stencils[f'e{pad}']=[qi,ti]
            for (Z,X),w in ew:ekeys[Z,X].update((i,j) for i in qi for j in ti)
        for pad in PADS_K:
            ri=anchored_indices(RS,r0,pad);ti=anchored_indices(ts,t0,pad);stencils[f'k{pad}']=[ri,ti]
            for X,w in kw:kkeys[X].update((i,j) for i in ri for j in ti)
        probes=[]
        for n,(dq,dt) in enumerate(OFFSETS):
            q=q0+dq*DQ;t=t0+dt*DT;eligible=valid_box(q,t,q0,t0);why=None if eligible else 'below frozen pure high-T boundary' if t<THIGH else 'unexpected candidate box rejection'
            if why=='unexpected candidate box rejection':raise ValueError(why)
            probes.append(dict(id=n,q=q,t=t,admitted=eligible,reason=why))
            if z in DIRECT_ZONES and n>0 and eligible:
                for (Z,X),w in ew:direct_ekeys[z,n,Z,X]=(q,t)
                for X,w in kw:direct_kkeys[X][z,n]=(qp_to_R(q,t),t)
        cases.append(dict(zone=z,q0=q0,t0=t0,logrho0=float(row['logRho']),X=comp.X,Z=comp.Z,zbar=float(row['zbar']),ew=ew,kw=kw,stencils=stencils,probes=probes))
    meta=dict(zones=list(ZONES),direct_zones=list(DIRECT_ZONES),offsets=OFFSETS,source_profile_sha256=PROFILE_SHA,eos_node_keys=[[Z,X,i,j] for (Z,X),ns in sorted(ekeys.items()) for i,j in sorted(ns)],opacity_node_keys=[[X,i,j] for X,ns in sorted(kkeys.items()) for i,j in sorted(ns)],direct_eos_keys=[list(k) for k in sorted(direct_ekeys)],direct_opacity_keys=[[X,*k] for X,d in sorted(direct_kkeys.items()) for k in sorted(d)],cases=cases)
    return rows,cases,ekeys,kkeys,direct_ekeys,direct_kkeys,ts,meta


class Tensor:
    def __init__(self,x,y,values):
        self.x=np.asarray(x);self.y=np.asarray(y);self.v=np.asarray(values)
        if len(self.x)<4 or len(self.y)<4 or not np.isfinite(self.v).all():raise ValueError('invalid local source grid')
        shape=self.v.shape;v=self.v.reshape(shape[0],shape[1],-1)
        self.spl=[RectBivariateSpline(self.x,self.y,v[:,:,i],kx=3,ky=3,s=0) for i in range(v.shape[-1])]
    def eval(self,x,y):
        if not self.x[0]<x<self.x[-1] or not self.y[0]<y<self.y[-1]:raise ValueError('outside strict anchored source grid')
        return tuple(np.array([float(s.ev(x,y,dx=dx,dy=dy)) for s in self.spl]) for dx,dy in ((0,0),(1,0),(0,1)))


class ClampedTensor:
    def __init__(self,r,t,data):
        self.r=np.asarray(r);self.t=np.asarray(t);a=make_interp_spline(self.r,data,axis=1,bc_type='clamped');b=make_interp_spline(self.t,a.c,axis=2,bc_type='clamped')
        # Vector-valued nested public BSpline evaluation is available in the
        # declared SciPy >=1.11 range. The second spline acts on the first
        # spline's coefficients, preserving both original clamped axes.
        self.r_knots,self.r_degree=a.t,a.k
        self.t_coefficients=b
    def eval(self,r,t):
        if not self.r[0]<=r<=self.r[-1] or not self.t[0]<t<self.t[-1]:raise ValueError('outside original conductivity spline')
        a=BSpline(self.r_knots,self.t_coefficients(t),self.r_degree,axis=0,extrapolate=False)
        b=BSpline(self.r_knots,self.t_coefficients(t,nu=1),self.r_degree,axis=0,extrapolate=False)
        return np.asarray(a(r)),np.asarray(a(r,nu=1)),np.asarray(b(r))


class FastConductivity:
    def __init__(self,path):
        self.ref=OuterConductivity(path);r=self.ref.r;t=self.ref.t
        # Original data at exact grid from the original independent source
        # read; first-axis piecewise polynomial at knots recovers the input.
        data=self.ref.spline(r)
        self.tensor=ClampedTensor(r,t,data);self.r=r;self.t=t;self.z=self.ref.z
    def evaluate(self,r,t,zbar):
        if not 1<zbar<2 or not self.t[0]<t<self.t[-1] or r>self.r[-1]:raise ValueError('outside frozen conductivity source domain')
        rc=max(r,float(self.r[0]));clip=rc!=r;v,dr,dt=self.tensor.eval(rc,t);z=math.log10(zbar);L,dr,dt=(float(np.interp(z,self.z,x)) for x in (v,dr,dt));dr=0. if clip else dr
        pot=16*SIGMA*10**(3*t-r-L)/3;w=z/math.log10(2);corr=(1-w)*correction(r,t,-.52,2.,10.,5.45,8.40,5.14,.45)+w*correction(r,t,-.46,1.25,2.5,6.50,8.57,6.20,.55)
        cond=pot*math.exp(corr[0]);return dict(pot=pot,cond=cond,dr=-1-dr+corr[1]/math.log(10),dt=3-dt+corr[2]/math.log(10),clipped=clip)


def add_cp(v,q,t):
    v=dict(v);rho=10**qp_to_rho(q,t);temp=10**t;v['cp']=v['cv']+v['pressure']*v['chi_t']**2/(rho*temp*v['chi_rho']);return v


def eos_point(v,dq,dt,q,t):
    a,ident=numerical_point(v,dq,dt,10**qp_to_rho(q,t),10**t);return add_cp(a,q,t),ident


def maxdiff(a,b):return float(np.max(abs(np.asarray(a)-np.asarray(b))/np.maximum(1.,abs(b))))


def grids(case,ec,kc,ts):
    out={}
    for pad in PADS_E:
        qi,ti=case['stencils'][f'e{pad}'];arr=np.zeros((len(qi),len(ti),4))
        for (z,x),w in case['ew']:
            ns=[ec[z,x,i,j] for i in qi for j in ti]
            if any('rejection'in q for q in ns):raise ValueError('required original FreeEOS source node rejected')
            arr+=w*np.array([r['table'] for r in ns]).reshape(arr.shape)
        out[f'e{pad}']=arr
    for pad in PADS_K:
        ri,ti=case['stencils'][f'k{pad}'];arr=np.zeros((len(ri),len(ti)))
        for x,w in case['kw']:
            ns=[kc[x,i,j] for i in ri for j in ti]
            arr+=w*np.array([r[1] for r in ns]).reshape(arr.shape)
        out[f'k{pad}']=arr
    return out


class Cell:
    def __init__(self,case,arrays,ts,cond):
        self.case=case;self.arrays={k:np.asarray(v) for k,v in arrays.items()};self.ts=np.asarray(ts);self.cond=cond;self.tensors={}
        for pad in PADS_E:
            qi,ti=case['stencils'][f'e{pad}'];self.tensors[f'e{pad}']=Tensor(Q0+DQ*np.asarray(qi),T0+DT*np.asarray(ti),self.arrays[f'e{pad}'])
        for pad in PADS_K:
            ri,ti=case['stencils'][f'k{pad}'];self.tensors[f'k{pad}']=Tensor(RS[list(ri)],self.ts[list(ti)],self.arrays[f'k{pad}'])
    def eval(self,q,t,pade=6,padk=8):
        c=self.case
        if not valid_box(q,t,c['q0'],c['t0']):raise ValueError('outside fixed finite interior candidate box')
        rho=qp_to_rho(q,t);R=qp_to_R(q,t);v,dq,dt=self.tensors[f'e{pade}'].eval(q,t);e,identity=eos_point(v,dq,dt,q,t)
        val,dr,dk=self.tensors[f'k{padk}'].eval(R,t);rad=10**float(val[0]);cc=self.cond.evaluate(rho,t,c['zbar']);eff,der=harmonic(rad,cc['cond'],[float(dr[0]),float(dk[0]-3*dr[0])],[cc['dr'],cc['dt']])
        return e,identity,dict(effective=float(eff),rad=rad,derivatives=np.asarray(der).tolist(),conductivity=cc),[v,dq,dt],[val,dr,dk]
    def audit(self,q,t):
        e,idn,k,ev,kv=self.eval(q,t);e4,_,k6,_,_=self.eval(q,t,pade=4,padk=6);c=self.case;rho=qp_to_rho(q,t);R=qp_to_R(q,t)
        qi,ti=c['stencils']['e6'];v,dq,dt,diff,fd=local_spline(q,t,qi,ti,self.arrays['e6']);ri,ti=c['stencils']['k8'];a,b,u,oe,ofd=local(RS[list(ri)],self.ts[list(ti)],self.arrays['k8'],R,t)
        es=max(maxdiff(x,y) for x,y in zip(ev,(v,dq,dt)));ks=max(maxdiff(x,y) for x,y in zip(kv,(np.array([a]),np.array([b]),np.array([u]))));cr=self.cond.ref.evaluate_outer(rho,t,c['zbar']);cc=k['conductivity'];cpar=max(maxdiff(cc[j],cr[j]) for j in ('pot','cond','dr','dt'));cpar=max(cpar,cr['independent_error'])
        h=1e-5;cfd=[];whole=[]
        # Derivatives of pure source operation, not continuation of physical
        # high-T route. Candidate eval stays strictly inside domain.
        for dr,dt,j,kk in ((h,0,'dr',0),(0,h,'dt',1)):
            p=self.cond.evaluate(rho+dr,t+dt,c['zbar'])['cond'];m=self.cond.evaluate(rho-dr,t-dt,c['zbar'])['cond'];cfd.append(abs((math.log10(p)-math.log10(m))/(2*h)-cc[j]))
            def k_at(rho_,t_):
                z=self.tensors['k8'].eval(rho_-3*t_+18,t_)[0][0];con=self.cond.evaluate(rho_,t_,c['zbar'])['cond'];rad=10**float(z);return 1/(1/rad+1/con)
            whole.append(abs((math.log10(k_at(rho+dr,t+dt))-math.log10(k_at(rho-dr,t-dt)))/(2*h)-k['derivatives'][kk]))
        padE=max(map(abs,compare(e,e4,ALL_FIELDS).values()));padK=abs(k['effective']/k6['effective']-1);controls=dict(eos_optimized_parity=es,eos_independent=max(diff),eos_fd=fd,opacity_optimized_parity=ks,opacity_independent=oe,opacity_fd=ofd,conductivity_parity=cpar,conductivity_fd=max(cfd),whole_effective_fd=max(whole),eos_padding=padE,opacity_padding=padK,thermodynamic_identity=max(idn.values()))
        passed=max(es,ks,max(diff),oe,cpar)<=SPLINE_TOL and max(fd,ofd)<=FD_TOL and max(cfd+whole)<=COND_FD_TOL and max(padE,padK,max(idn.values()))<=SOURCE_TOL
        return dict(eos=e,opacity=k,controls=controls,qualified=bool(passed))


def direct_eos(case,n,q,t,dc):
    v=np.zeros(4);qr=np.zeros(4);tr=np.zeros(4);T=10**t;ln10=math.log(10);pr=CRAD*T**4/3
    for (z,x),w in case['ew']:
        a=dc[case['zone'],n,z,x]
        if 'rejection'in a:raise ValueError('direct native offgrid source state rejected')
        v+=w*np.asarray(a['table']);ld=np.array([a['pressure']*a['chi_rho']/a['pgas'],a['energy_dlogrho']/a['energy'],a['entropy_dlogrho']/a['entropy'],0.]);lt=np.array([(a['pressure']*a['chi_t']-4*pr)/a['pgas'],a['cv']*T/a['energy'],a['entropy_dlogt']/a['entropy'],0.]);qr+=w*ln10*ld;tr+=w*ln10*(lt+2*ld)
    return eos_point(v,qr,tr,q,t)[0]


def native_batches(driver,new,ekeys,direct_ekeys):
    f,w=builder_mix(new);cache={};dc={};dr=defaultdict(dict)
    for key,qt in direct_ekeys.items():dr[key[2:]][key]=qt
    for (z,x),ns in sorted(ekeys.items()):
        eps=np.r_[x,1-x-z,z*f]/w;req={(z,x,i,j):(*grid_state(i,j),eps) for i,j in sorted(ns)};cache.update(raw_source_batch(driver,req))
        req={k:(10**qp_to_rho(q,t),10**t,eps) for k,(q,t) in sorted(dr[z,x].items())};dc.update(raw_source_batch(driver,req))
    return cache,dc


def high_batches(driver,raw,kkeys,direct_kkeys,ts):
    cache={};dc={}
    for x,ns in sorted(kkeys.items()):
        ns=sorted(ns);p=[(float(RS[i]),float(ts[j])) for i,j in ns]
        for start in range(0,len(ns),512):
            sub=ns[start:start+512];data=native(driver,raw,x,p[start:start+512]);cache.update({(x,*ij):v.tolist() for ij,v in zip(sub,data)})
        keys=sorted(direct_kkeys[x]);p=[direct_kkeys[x][k] for k in keys]
        for start in range(0,len(keys),512):
            data=native(driver,raw,x,p[start:start+512]);dc.update({(x,*k):v.tolist() for k,v in zip(keys[start:start+512],data)})
    return cache,dc


def verify(new,old,profile,driver,author_archive,author,high_raw,high_driver,outer_eos,inner_eos,outer_opacity,inner_opacity,planfile,cachefile,report,plan_only=False):
    rows,cases,ekeys,kkeys,de,dk,ts,meta=plan(profile,new,old);planhash=digest(meta)
    if planhash!=PLAN_SHA:raise ValueError('frozen interior source node/probe identities changed')
    planfile.write_text(json.dumps(meta,sort_keys=True,indent=2,allow_nan=False)+'\n')
    authenticate(planfile,PLAN_FILE_SHA)
    print('frozen plan',planhash,'EOS nodes',len(meta['eos_node_keys']),'opacity nodes',len(meta['opacity_node_keys']),'direct EOS',len(de),'direct opacity',sum(map(len,dk.values())),flush=True)
    if plan_only:return
    driver=authenticate(driver,PROBE_SHA).resolve(strict=True);authenticate(author_archive,ARCHIVE_SHA256)
    for f,h in AUTHOR_PINS.items():authenticate(author/f,h)
    high_raw=authenticate(high_raw,SOURCE_SHA256).resolve(strict=True);high_driver=authenticate(high_driver,HIGH_DRIVER_SHA).resolve(strict=True)
    oe=json.loads(authenticate(outer_eos,OUTER_EOS_SHA).read_text());ie=json.loads(authenticate(inner_eos,INNER_EOS_SHA).read_text());ok=json.loads(authenticate(outer_opacity,OUTER_KAP_SHA).read_text());ik=json.loads(authenticate(inner_opacity,INNER_KAP_SHA).read_text());prevE={r['zone']:r['pads'][-1]['prediction'] for r in oe['rows']};prevE.update({r['zone']:r['prediction'] for r in ie['rows']});prevK={r['zone']:r['pads'][-1]['effective'] for r in ok['rows']};prevK.update({r['zone']:r['effective_by_padding'][-1][1] for r in ik['rows']})
    ec,dec=native_batches(driver,new,ekeys,de);print('native EOS cache complete',len(ec),len(dec),flush=True)
    kc,dkc=high_batches(high_driver,high_raw,kkeys,dk,ts);print('native opacity cache complete',len(kc),len(dkc),flush=True)
    cond=FastConductivity(old/'kap/preprocessor/condtabl.d');results=[];cells=[]
    for row,c in zip(rows,cases):
        z=c['zone'];entry=dict(zone=z,probes=[])
        try:
            ga=grids(c,ec,kc,ts);cell=Cell(c,ga,ts,cond);cells.append(dict(case=c,arrays={k:v.tolist() for k,v in ga.items()}))
        except (ValueError,OverflowError,FloatingPointError) as exc:entry.update(rejected=str(exc),qualified=False);results.append(entry);continue
        for p in c['probes']:
            n=p['id'];q,t=p['q'],p['t'];o=dict(p)
            if not p['admitted']:entry['probes'].append(o);continue
            try:
                a=cell.audit(q,t);o.update(a)
                if n==0:
                    archive={k:float(row[k]) for k in FIELDS};err=compare(a['eos'],archive,FIELDS);ep=compare(a['eos'],prevE[z],FIELDS);ko=relative(a['opacity']['effective'],float(row['opacity']));kp=relative(a['opacity']['effective'],prevK[z]);o['archive']=dict(eos=err,prior_source_eos=ep,opacity=ko,prior_source_opacity=kp);o['qualified'] &= max(map(abs,list(err.values())+list(ep.values())+[ko,kp]))<=SOURCE_TOL
                elif z in DIRECT_ZONES:
                    exact=direct_eos(c,n,q,t,dec);er=compare(a['eos'],exact,ALL_FIELDS);radlog=sum(w*dkc[x,z,n][0] for x,w in c['kw']);rad=10**radlog;con=cell.cond.evaluate(qp_to_rho(q,t),t,c['zbar'])['cond'];kref=1/(1/rad+1/con);kr=relative(a['opacity']['effective'],kref);o['direct_native']=dict(eos=er,unrounded_high_opacity_effective=kr);o['qualified'] &= max(map(abs,er.values()))<=SOURCE_TOL and abs(kr)<=RAW_OPACITY_TOL
            except (ValueError,OverflowError,FloatingPointError,ZeroDivisionError) as exc:o.update(rejected=str(exc),qualified=False)
            entry['probes'].append(o)
        entry['qualified']=all(q.get('qualified',False) for q in entry['probes'] if q['admitted']);results.append(entry)
    # Candidate cache is saved separately; only reviewed qualified proof can
    # permit subsequent use. Original data not packaged or redistributed.
    payload=dict(plan_sha256=planhash,source_profile_sha256=PROFILE_SHA,zones=list(ZONES),opacity_t_axis=ts.tolist(),cells=cells,source_grid_eos=digest([[*k,v.get('table',v)] for k,v in sorted(ec.items())]),source_grid_opacity=digest([[*k,v] for k,v in sorted(kc.items())]))
    cachefile.write_text(json.dumps(payload,indent=2,sort_keys=True,allow_nan=False)+'\n');ch=sha256(cachefile.read_bytes()).hexdigest();allp=[q for r in results for q in r['probes']];ret=[q for q in allp if q['admitted']];out=dict(scope='finite-interior anchored numerical source cache only, no BVP',plan_sha256=planhash,cache_sha256=ch,native_source_eos_nodes=len(ec),native_source_opacity_nodes=len(kc),native_direct_eos_states=len(dec),native_direct_opacity_states=len(dkc),zone_count=len(results),qualified_zones=sum(r['qualified'] for r in results),admitted_probes=len(ret),excluded_probes=len(allp)-len(ret),qualified_probes=sum(q.get('qualified',False) for q in ret),direct_probes=sum('direct_native'in q for q in ret),eos_source_rejections=dict(Counter(v['rejection'] for v in ec.values() if 'rejection'in v)),rows=results,qualified=bool(len(cells)==len(ZONES) and all(r['qualified'] for r in results)))
    report.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+'\n')

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for n in ('new','old','profile','driver','author_archive','author','high_raw','high_driver','outer_eos','inner_eos','outer_opacity','inner_opacity','planfile','cachefile','report'):a.add_argument('--'+n.replace('_','-'),dest=n,type=Path,required=True)
    a.add_argument('--plan-only',action='store_true');verify(**vars(a.parse_args()))
