"""Actual archived r24.08.1 outer-layer source EOS, no global/default route."""
import argparse
from collections import defaultdict,Counter
from hashlib import sha256
import json
import math
from pathlib import Path
import subprocess
import numpy as np
from stel_evo.freeeos_mapping import FrozenFreeEosMixture
from stel_evo.mesa_core_reference import CRAD,CGAS
from verify_mesa_core_profile import PROFILE_SHA,PROBE_SHA,composition,physical_abundance,verify_versions
from verify_mesa_builder_constraints import ARCHIVE_SHA256,MASS_SHA,authenticate,builder_mix
from verify_mesa_composition_energy import AUTHOR_PINS
from verify_mesa_local_eos_grid import Q0,DQ,NQ,T0,DT,NT,local_indices,composition_axes,composition_weights,grid_state,local_spline
from verify_freeeos_reference import identity

OUTER_ZONES_SHA='fc49ed1e75ec3fa381fde01869e611da4cade67faf8888a7181fe6af50e498da'
NODE_KEYS_SHA='56446ed4e35dae13f934872159d68270208abc945e971e5aff1dde96cd9d6374'
NODE_COUNT=27284
LAYER_COUNT=560
PADS=(2,4,6)
BATCH=64
TOL=1e-3
FD_H=1e-5
NATIVE_FD_TOL=1e-5
REPEAT_TOL=1e-10
FIELDS=('pressure','pgas','entropy','mu','cv','grada')


def frozen_outer(profile,axes):
    p=authenticate(profile,PROFILE_SHA);lines=p.read_text().splitlines();header=dict(zip(lines[1].split(),lines[2].split()))
    x=np.genfromtxt(p,names=True,skip_header=5)
    if header.get('version_number')!='"r24.08.1"' or header.get('num_zones')!='777' or not np.array_equal(x['zone'],np.arange(1,778)):raise ValueError('wrong actual archived layer identities')
    rows=x[:LAYER_COUNT];zones=rows['zone'].astype(int)
    if sha256(','.join(map(str,zones)).encode()).hexdigest()!=OUTER_ZONES_SHA or not np.all(x['eos_frac_FreeEOS']==1):raise ValueError('frozen outer pure-source selection changed')
    requests=defaultdict(set);cases=[]
    for row in rows:
        comp,m=composition(row);rho=float(row['logRho']);t=float(row['logT']);q=rho-2*t+12;weights=composition_weights(axes,comp.X,comp.Z)
        for zx,w in weights:requests[zx].update((i,j) for i in local_indices(q,Q0,DQ,NQ,6) for j in local_indices(t,T0,DT,NT,6))
        cases.append((q,t,weights,m))
    flat=[[z,x,i,j] for (z,x),nodes in sorted(requests.items()) for i,j in sorted(nodes)]
    if len(flat)!=NODE_COUNT or sha256(json.dumps(flat,separators=(',',':')).encode()).hexdigest()!=NODE_KEYS_SHA:raise ValueError('frozen full outer source stencil inventory changed')
    return rows,cases,requests


def raw_source_batch(driver,requests):
    """Separate raw native identities and fail-closed per-state validation."""
    response={};rows=list(requests.items())
    for offset in range(0,len(rows),BATCH):
        batch=rows[offset:offset+BATCH];signals=[]
        for i,(_, (rho,t,eps)) in enumerate(batch,1):signals.append(f'{i} 1 {rho:.17g} {t:.17g} '+' '.join(f'{e:.17g}' for e in eps))
        try:
            p=subprocess.run([str(driver)],input='\n'.join(signals)+'\n',text=True,capture_output=True,timeout=90)
            if p.returncode:raise ValueError('native batch returned nonzero status')
            rr={}
            for line in p.stdout.splitlines():
                if line.startswith('RESULT '):
                    a=np.asarray(list(map(float,line.split()[1:])))
                    if a.shape!=(22,) or not np.isfinite(a[0]):raise ValueError("native batch malformed source row")
                    idx=int(a[0])
                    if not 1<=idx<=len(batch) or idx in rr or a[0]!=idx:raise ValueError('native batch malformed/repeated source ID')
                    rr[idx]=a
        except (ValueError,OverflowError,subprocess.TimeoutExpired) as exc:
            response.update((key,{'rejection':str(exc)}) for key,_ in batch);continue
        for i,(key,(rho,t,eps)) in enumerate(batch,1):
            if i not in rr:response[key]={'rejection':'native source ID missing'};continue
            try:
                a=rr[i]
                if not np.isfinite(a).all() or a[1]<0 or min(a[18],a[19])<=0:raise ValueError('native failed/nonfinite state')
                q=dict(pressure=math.exp(a[2]),chi_rho=float(a[3]),chi_t=float(a[4]),rho=math.exp(a[5]),rho_dlogrho=float(a[6]),rho_dlogt=float(a[7]),energy=float(a[8]),energy_dlogrho=float(a[9]),cv=float(a[10]/t),entropy=float(a[11]),entropy_dlogrho=float(a[12]),entropy_dlogt=float(a[13]),gamma1=float(a[14]),nabla_ad=float(a[17]),mu=float(1/a[18]),cp=float(a[21]))
                pg=q['pressure']-CRAD*t**4/3
                if min(pg,q['energy'],q['entropy'],q['cv'],q['cp'],q['chi_rho'],q['gamma1'],q['nabla_ad'],q['mu'],a[19])<=0 or abs(q['rho']/rho-1)>1e-8:raise ValueError('native source unstable/nonpositive or density inversion mismatch; no fallback')
                ident=max(identity(q,rho,t).values())
                if not math.isfinite(ident) or ident>TOL:raise ValueError('native source thermodynamic identity fails; no fallback')
                q['pgas']=pg;q['native_identity']=float(ident);q['table']=[math.log(pg),math.log(q['energy']),math.log(q['entropy']),q['mu']];response[key]=q
            except (ValueError,OverflowError,FloatingPointError,ZeroDivisionError) as exc:response[key]={'rejection':str(exc)}
    return response


def numerical_point(v,dq,dt,rho,temp):
    """Independent local generated source fields, radiation added once."""
    if not np.isfinite(np.r_[v,dq,dt]).all() or v[-1]<=0:raise ValueError('invalid local thermodynamic coordinates')
    pg,e,s=map(math.exp,v[:3]);pr=CRAD*temp**4/3;p=pg+pr;dld=dq/math.log(10);dlt=(dt-2*dq)/math.log(10)
    cr=pg*dld[0]/p;ct=(pg*dlt[0]+4*pr)/p;cv=e*dlt[1]/temp
    if min(pg,e,s,p,cv,cr)<=0:raise ValueError('unstable local source state')
    cp=cv+p*ct*ct/(rho*temp*cr);gamma1=cr+ct*ct*p/(rho*temp*cv);ad=p*ct/(rho*temp*cr*cp)
    if min(cp,gamma1,ad)<=0:raise ValueError('unstable local derived EOS state')
    ident=dict(maxwell_energy=abs(rho*e*dld[1]/p-(1-ct)),entropy_cv=abs(s*dlt[2]/cv-1),maxwell_entropy=abs(-rho*temp*s*dld[2]/p-ct))
    vals=dict(pressure=p,pgas=pg,entropy=s/CGAS,mu=float(v[-1]),cv=cv,grada=ad,energy=e,gamma1=gamma1,chi_rho=cr,chi_t=ct)
    if not np.isfinite(list(vals.values())+list(ident.values())).all():raise ValueError('nonfinite local EOS state')
    return {k:float(w) for k,w in vals.items()},{k:float(w) for k,w in ident.items()}


def compare_fields(a,b):return {k:float(a[k]/b[k]-1) for k in FIELDS}


def layer_numerical(row,case,cache):
    q,t,weights,mom=case;rho=10**float(row['logRho']);temp=10**t;obs={k:float(row[k]) for k in FIELDS};results=[]
    for pad in PADS:
        qi=local_indices(q,Q0,DQ,NQ,pad);ti=local_indices(t,T0,DT,NT,pad);v=np.zeros(4);dq=np.zeros(4);dt=np.zeros(4);checks=[];fds=[];missing=[]
        for zx,w in weights:
            for i in qi:
                for j in ti:
                    key=(*zx,i,j)
                    if 'rejection' in cache[key]:missing.append([*key,cache[key]['rejection']])
        if missing:results.append(dict(pad=pad,qualified=False,missing_nodes=missing));continue
        try:
            for zx,w in weights:
                a=np.array([[cache[(*zx,i,j)]['table'] for j in ti] for i in qi]);y,yq,yt,diff,fd=local_spline(q,t,qi,ti,a);v+=w*y;dq+=w*yq;dt+=w*yt;checks.extend(diff);fds.append(fd)
            pred,ident=numerical_point(v,dq,dt,rho,temp);err=compare_fields(pred,obs)
            qualified=max(ident.values())<=TOL and max(map(abs,err.values()))<=TOL
            results.append(dict(pad=pad,qualified=bool(qualified),prediction=pred,source_identity=ident,archive_relative=err,spline_independent=max(checks),spline_fd=max(fds)))
        except (ValueError,OverflowError,FloatingPointError,ZeroDivisionError) as exc:results.append(dict(pad=pad,qualified=False,rejection=str(exc)))
    refine=None
    if all('prediction' in v for v in results[-2:]):refine=compare_fields(results[-2]['prediction'],results[-1]['prediction'])
    qualify=results[-1]['qualified'] and refine is not None and max(map(abs,refine.values()))<=TOL
    return dict(zone=int(row['zone']),mass=float(row['mass']),logrho=float(row['logRho']),logT=t,logQ=q,source_X=float(row['x_mass_fraction_H']),source_Z=float(row['z_mass_fraction_metals']),isotope_moment_max=float(max(mom)),observed=obs,pads=results,pad4_vs6_relative=refine,numerical_qualified=bool(qualify))


def physical_fd(q,rho,t):
    c=q['center'];rp=q['rp'];rm=q['rm'];tp=q['tp'];tm=q['tm'];h=FD_H
    return dict(chi_rho=abs(math.log(rp['pressure']/rm['pressure'])/(2*h)-c['chi_rho']),chi_t=abs(math.log(tp['pressure']/tm['pressure'])/(2*h)-c['chi_t']),cv=abs((tp['energy']-tm['energy'])/(2*h*t*c['cv'])-1),entropy_cv=abs((tp['entropy']-tm['entropy'])/(2*h*c['cv'])-1),maxwell_energy=abs(rho*(rp['energy']-rm['energy'])/(2*h*c['pressure'])-(1-c['chi_t'])),maxwell_entropy=abs(-rho*t*(rp['entropy']-rm['entropy'])/(2*h*c['pressure'])-c['chi_t']))


def physical_all(driver,rows,table):
    request={};states={}
    for row in rows:
        z=int(row['zone']);rho=10**float(row['logRho']);t=10**float(row['logT']);ab=physical_abundance(row,table);mix=FrozenFreeEosMixture(ab);r=mix.density_to_atomic_reference(rho);states[z]=(r,t,mix)
        for tag,dr,dt in (('center',0,0),('rp',FD_H,0),('rm',-FD_H,0),('tp',0,FD_H),('tm',0,-FD_H)):
            rr=r*math.exp(dr);tt=t*math.exp(dt);q=math.log10(rr)-2*math.log10(tt)+12;lt=math.log10(tt)
            if not Q0<q<Q0+DQ*(NQ-1) or not T0<lt<T0+DT*(NT-1):raise ValueError('physical source finite difference outside original table axis')
            request[z,tag]=(rr,tt,mix.eps)
    native=raw_source_batch(driver,request);out={}
    for row in rows:
        z=int(row['zone']);r,t,mix=states[z];q={k:native[(z,k)] for k in ('center','rp','rm','tp','tm')};bad={k:v['rejection'] for k,v in q.items() if 'rejection' in v}
        if bad:out[z]=dict(physical_qualified=False,rejected=bad);continue
        c=q['center'];pred=dict(pressure=c['pressure'],pgas=c['pgas'],entropy=mix.specific_to_baryonic(c['entropy'])/CGAS,mu=c['mu']/mix.atomic_mass_factor,cv=mix.specific_to_baryonic(c['cv']),grada=c['nabla_ad']);err=compare_fields(pred,{k:float(row[k]) for k in FIELDS});fd=physical_fd(q,r,t)
        out[z]=dict(physical_qualified=bool(max(fd.values())<=NATIVE_FD_TOL),physical_native=pred,physical_relative_to_archive=err,physical_thermodynamic_fd=fd,physical_native_identity=max(x['native_identity'] for x in q.values()),atomic_density=r,atomic_factor=mix.atomic_mass_factor)
    return out,len(request)


def verify(new,old,profile,driver,author_archive,author,mass,report):
    verify_versions(new,old);authenticate(author_archive,ARCHIVE_SHA256);driver=authenticate(driver,PROBE_SHA).resolve(strict=True)
    for f,h in AUTHOR_PINS.items():authenticate(author/f,h)
    table={tuple(map(int,l.split()[:2])):float(l.split()[2]) for l in authenticate(mass,MASS_SHA).read_text().splitlines()[5:]};axes=composition_axes(new);rows,cases,requests=frozen_outer(profile,axes);f,w=builder_mix(new);cache={};repeat=[]
    for (z,x),nodes in sorted(requests.items()):
        eps=np.r_[x,1-x-z,z*f]/w;ns=sorted(nodes);req={(z,x,i,j):(*grid_state(i,j),eps) for i,j in ns};q=raw_source_batch(driver,req);cache.update(q)
        for k in (0,len(ns)//2,len(ns)-1):
            i,j=ns[k];key=(z,x,i,j);first=q[key];again=raw_source_batch(driver,{key:req[key]})[key]
            if 'rejection' in first or 'rejection' in again:
                repeat.append(dict(key=key,accepted=False,rejection=[first.get('rejection'),again.get('rejection')]))
            else:
                err=max(abs(a-b)/max(abs(a),abs(b),1.) for a,b in zip(first['table'],again['table']));repeat.append(dict(key=key,accepted=bool(err<=REPEAT_TOL),relative=float(err)))
    physical,nphysical=physical_all(driver,rows,table);outcomes=[]
    for row,case in zip(rows,cases):
        result=layer_numerical(row,case,cache);result.update(physical[result['zone']]);outcomes.append(result)
    bad=Counter(v['rejection'] for v in cache.values() if 'rejection' in v)
    grid_hash=sha256(json.dumps([[*k,v['table'] if 'table' in v else {'rejection':v['rejection']}] for k,v in sorted(cache.items())],separators=(',',':'),allow_nan=False).encode()).hexdigest()
    out=dict(scope='actual 560 outer archived r24.08.1 pure FreeEOS layers; original numerical MESA composition approximation vs separate physical isotope mapping, not global table/evolving EOS/stellar track',profile_sha256=PROFILE_SHA,zone_ids_sha256=OUTER_ZONES_SHA,original_node_keys_sha256=NODE_KEYS_SHA,source_driver_sha256=PROBE_SHA,source_archive_sha256=ARCHIVE_SHA256,mass_source_sha256=MASS_SHA,source_grid_sha256=grid_hash,source_nodes=len(cache),rejected_nodes=dict(bad),repeat=repeat,physical_source_points=nphysical,frozen=dict(pads=PADS,layer_count=LAYER_COUNT,node_count=NODE_COUNT,batch=BATCH,field_and_consistency_tol=TOL,physical_fd_h=FD_H,physical_fd_tol=NATIVE_FD_TOL,repeat_tol=REPEAT_TOL),numerical_qualified=sum(x['numerical_qualified'] for x in outcomes),physical_qualified=sum(x['physical_qualified'] for x in outcomes),rows=outcomes)
    out['qualified']=out['numerical_qualified']==LAYER_COUNT and out['physical_qualified']==LAYER_COUNT and all(q['accepted'] for q in repeat)
    report.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+'\n')


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for n in ('new','old','profile','driver','author_archive','author','mass','report'):a.add_argument('--'+n.replace('_','-'),dest=n,type=Path,required=True)
    verify(**vars(a.parse_args()))
