"""Actual outer archived opacity: old high-T and conditional current low-T preprocessing."""
import argparse
from collections import defaultdict,Counter
from hashlib import sha256
import json
import math
from pathlib import Path
import subprocess
import tarfile
from tempfile import TemporaryDirectory
import numpy as np
from scipy.interpolate import CubicSpline,CubicHermiteSpline,make_interp_spline
from stel_evo.opal_opacity import OpalGS98,GS98Composition,SOURCE_SHA256
from stel_evo.lowt_opacity import FergusonGS98,FERGUSON_SHA256
from verify_mesa_core_profile import PROFILE_SHA,verify_versions
from verify_mesa_builder_constraints import authenticate
from verify_mesa_profile_opacity import SOURCE_PINS,Conductivity,correction,harmonic,local,SIGMA

EOS_PROOF_SHA='075100de98a641eda63a86fc5d4dfc8c7145cc3b8ff90c659b97db5171408b29'
OUTER_ZONES_SHA='fc49ed1e75ec3fa381fde01869e611da4cade67faf8888a7181fe6af50e498da'
KAP_ARCHIVE_SHA='148124653fa74bb54fe0d919df7f3ee6beb617d8f6b153401e3e3b86a0efa3a3'
HIGH_DRIVER_SHA='6af3ed62402b9af2e631d7ae63e3a982ba37ecbe298ade18fbc61001a741113a'
LOW_DRIVER_SHA='74a4f6e6195cb04ba8c4aa85ef06bb3bf8bf5a81b45cc516f0bba2413b30cab0'
LOW_SOURCE_PINS={
'kap/preprocessor/src/ferguson.f90':'dff3e9351e898c3793e8798a31bc989b67628342fca2df37c238d08538e8c154',
'interp_2d/private/bipm_sg.f90':'b4147e7367099f0b72b44f0335077bb0b5bb06366c7c36ecb174f4d5eed86506',
'interp_1d/private/interp_1d_pm_sg.f90':'3dcde5726939b121ed456e7c518bf09983e18941e2d2bc1f38d2e23a84dc6148',
'interp_1d/public/interp_1d_def.f90':'188a821d65d3e3e16ed72d05056f31ebac8648cbdb6aea6c74fc343dee549649',
'utils/formats':'72242108eeafde40271475f8a855de4baf34373139c8bcd160b1915de59fd3e3',
'kap/preprocessor/inlist_lowT_fa05_gs98':'5dc561753212b0239a6421ca33b5b83abefa52ac4482372f42e83df81ea65cfd',
'kap/preprocessor/logT_points_lowT_2.7':'1a0adee60d4601165aea6764225d7bd056620cd991e9711fc46ccba406414d2e'}
NODE_KEYS_SHA='c608e728635e26e7ad18c75d38ae1c3d7d266b1ea014abd9b307ef0c66da76e0'
NODE_COUNT=4822
PADS=(2,4,6,8)
XS=(.5,.7)
Z=.02
TOL=1e-3
DIFF_TOL=1e-6
H=1e-5
BATCH=64


def anchored_indices(axis,value,pad):
    if pad not in PADS or not axis[0]<value<axis[-1]:raise ValueError('outside original numerical table axis')
    j=int(np.searchsorted(axis,value,side='right'))-1;n=2*pad+2
    if n>len(axis):raise ValueError('original axis smaller than requested stencil')
    start=max(0,min(j-pad,len(axis)-n));return tuple(range(start,start+n))


def axes_and_plan(new,old,profile,eos_proof):
    verify_versions(new,old);eos=json.loads(authenticate(eos_proof,EOS_PROOF_SHA).read_text())
    if not eos['qualified'] or eos['zone_ids_sha256']!=OUTER_ZONES_SHA:raise ValueError('wrong qualified actual outer EOS proof')
    for p,h in SOURCE_PINS.items():authenticate(old/p,h)
    for p,h in LOW_SOURCE_PINS.items():authenticate(new/p,h)
    rows=np.genfromtxt(authenticate(profile,PROFILE_SHA),names=True,skip_header=5)[:560];zones=rows['zone'].astype(int)
    if sha256(','.join(map(str,zones)).encode()).hexdigest()!=OUTER_ZONES_SHA or [x['zone'] for x in eos['rows']]!=zones.tolist():raise ValueError('outer opacity input layer identity mismatch')
    if not np.all(abs(rows['z_mass_fraction_metals']-Z)<=2e-12) or not np.all((rows['h1']>XS[0])&(rows['h1']<XS[1])) or not np.all(rows['kap_frac_Type2']==0) or not np.all(rows['kap_frac_Compton']==0) or not np.all(rows['kap_frac_op_mono']==0):raise ValueError('unsupported source composition/radiative component')
    axes={'high':(np.linspace(-8,1,37),np.loadtxt(old/'kap/preprocessor/logT_points_highT_8.7',skiprows=1)),'low':(np.linspace(-8,1,46),np.loadtxt(new/'kap/preprocessor/logT_points_lowT_2.7',skiprows=1))}
    if len(axes['high'][1])!=138 or len(axes['low'][1])!=105:raise ValueError('unexpected original source T axes')
    requests=defaultdict(set);cases=[]
    for row in rows:
        t=float(row['logT']);r=float(row['logRho'])-3*t+18;routes=tuple(route for route,key in [('high','kap_frac_highT'),('low','kap_frac_lowT')] if row[key]>0.)
        for route in routes:
            ra,ta=axes[route]
            for pad in PADS:
                for X in XS:requests[(route,X)].update((i,j) for i in anchored_indices(ra,r,pad) for j in anchored_indices(ta,t,pad))
        cases.append((r,t,routes))
    keys=[[route,X,i,j] for (route,X),nodes in sorted(requests.items()) for i,j in sorted(nodes)]
    if len(keys)!=NODE_COUNT or sha256(json.dumps(keys,separators=(',',':')).encode()).hexdigest()!=NODE_KEYS_SHA:raise ValueError('frozen actual source node inventory changed')
    return rows,cases,axes,requests


def unpack_ferguson(archive,directory):
    authenticate(archive,KAP_ARCHIVE_SHA);found=set()
    with tarfile.open(archive,'r|xz') as a:
        for m in a:
            name=m.name.split('/')[-1]
            if m.name!=f'kap_input_data/wichita/gs98/{name}' or name not in FERGUSON_SHA256:continue
            if not m.isfile() or name in found or m.size>20000:raise ValueError('invalid duplicate/current raw Ferguson archive member')
            b=a.extractfile(m).read()
            if sha256(b).hexdigest()!=FERGUSON_SHA256[name]:raise ValueError('Ferguson author bytes differ in pinned original MESA archive')
            (directory/name).write_bytes(b);found.add(name)
    if found!=set(FERGUSON_SHA256):raise ValueError('missing original cached Ferguson author files')
    return FergusonGS98(directory)


def steffen(x,y):
    """Independent representation of published Steffen safe slopes."""
    x=np.asarray(x,dtype=np.float32);y=np.asarray(y,dtype=np.float32);h=np.diff(x);s=np.diff(y)/h;d=np.zeros_like(y)
    if len(x)<4 or min(h)<=0:raise ValueError('invalid Steffen grid')
    p=(s[:-1]*h[1:]+s[1:]*h[:-1])/(h[:-1]+h[1:]);d[1:-1]=(np.copysign(1.,s[:-1])+np.copysign(1.,s[1:]))*np.minimum(np.minimum(abs(s[:-1]),abs(s[1:])),np.float32(.5)*abs(p))
    for i,j,k in ((0,0,1),(-1,-1,-2)):
        p=s[j]*(np.float32(1.)+h[j]/(h[j]+h[k]))-s[k]*h[j]/(h[j]+h[k]);d[i]=0. if p*s[j]<=0 else np.float32(2.)*s[j] if abs(p)>2*abs(s[j]) else p
    return CubicHermiteSpline(x.astype(float),y.astype(float),d.astype(float))


def smoothed(raw,ts):
    a=np.array(raw,dtype=np.float32,copy=True)
    for k in range(1,11):
        old=a.copy();n1=max(1,a.shape[1]-k//2)-1
        for j in range(len(ts)-1):
            if ts[j]>np.float32(3.3):break
            a[j,n1:]=(old[j,n1:]+old[j+1,n1:])/np.float32(2) if j==0 else (old[j-1,n1:]+old[j,n1:]+old[j+1,n1:])/np.float32(3)
    return a


def low_independent_table(raw,rs,ts,coordinate_func=None):
    rs=np.asarray(rs,dtype=np.float32);ts=np.asarray(ts,dtype=np.float32);a=smoothed(raw,ts);splines=[steffen(rs,row) for row in a]
    def eval(r,t):
        if coordinate_func is None:
            lr=np.float32(np.log10(np.float32(10.**r)));lt=np.float32(np.log10(np.float32(10.**(t-6))*np.float32(1e6)));lr=np.clip(lr,rs[0]+np.float32(1e-6),rs[-1]-np.float32(1e-6));lt=np.clip(lt,ts[0]+np.float32(1e-6),ts[-1]-np.float32(1e-6))
        else:
            lr,lt=map(np.float32,coordinate_func(r,t,rs,ts))
        j=int(np.searchsorted(ts,lt,side='right'))-1;lo=0 if j==0 else j-2 if j>=len(ts)-2 else j-1
        return float(steffen(ts[lo:lo+4],np.array([splines[k](lr) for k in range(lo,lo+4)],dtype=np.float32))(lt))
    return eval


def low_native(driver,raw,rs,ts,points,coordinate_func=None):
    txt=f'{len(rs)} {len(ts)} {len(points)}\n'+' '.join(map(str,rs))+'\n'+' '.join(map(str,ts))+'\n'+'\n'.join(' '.join(map(str,row)) for row in raw)+'\n'+''.join(f'{i} {r:.17g} {t:.17g}\n' for i,(r,t) in enumerate(points,1))
    p=subprocess.run([str(driver)],input=txt,text=True,capture_output=True,timeout=90)
    a=np.asarray([list(map(float,l.split()[1:])) for l in p.stdout.splitlines() if l.startswith('RESULT ')])
    if p.returncode or a.shape!=(len(points),3) or not np.isfinite(a).all() or not np.array_equal(a[:,0],np.arange(1,len(points)+1)):raise ValueError('conditional current source low-T native batch failed')
    independent=low_independent_table(raw,rs,ts,coordinate_func);out=[]
    for (r,t),(_,v,fmt) in zip(points,a):
        error=abs(v-independent(r,t))
        if error>DIFF_TOL or fmt!=float(format(v,'.3f')):out.append(dict(rejection='conditional current low-T independent Steffen/format mismatch',independent_error=float(error)))
        else:out.append(dict(value=float(fmt),raw=float(v),independent_error=float(error)))
    return out


def high_native(driver,raw,X,points):
    txt=''.join(f'{i} .02 {X:.17g} {t:.17g} {r:.17g}\n' for i,(r,t) in enumerate(points,1));p=subprocess.run([str(driver),str(raw)],input=txt,text=True,capture_output=True,timeout=90)
    a=np.asarray([list(map(float,l.split()[1:])) for l in p.stdout.splitlines() if l.startswith('RESULT ')])
    if p.returncode or a.shape!=(len(points),4) or not np.array_equal(a[:,0],np.arange(1,len(points)+1)):raise ValueError('old high-T native source batch failed/missing IDs')
    out=[]
    for _,v,w,fmt in a:
        if not np.isfinite([v,w,fmt]).all() or max(abs(v),abs(w),abs(fmt))>=9 or v!=w or fmt!=float(format(w,'.3f')):out.append(dict(rejection='old native source invalid/mismatch/unavailable; no fallback'))
        else:out.append(dict(value=float(fmt),raw=float(v),independent_error=0.))
    return out


class OuterConductivity(Conductivity):
    """Explicit old code table clamp, actual rho conversion/correction retained."""
    def evaluate_outer(self,r,t,zbar):
        if not 1<zbar<2 or not self.t[0]<t<self.t[-1] or r>self.r[-1]:raise ValueError('outside frozen original conductivity domain/conditional low-density clamp')
        rc=max(r,float(self.r[0]));clipped=rc!=r
        a=CubicSpline(self.t,self.spline(rc),axis=1,bc_type='clamped');vals=a(t);dt=a(t,1);dr=CubicSpline(self.t,self.spline(rc,1),axis=1,bc_type='clamped')(t)
        b=make_interp_spline(self.r,self.independent(t),axis=1,bc_type='clamped');error=max(float(np.max(abs(vals-b(rc)))),float(np.max(abs(dr-b(rc,nu=1)))),float(np.max(abs(dt-make_interp_spline(self.r,self.independent(t,nu=1),axis=1,bc_type='clamped')(rc)))))
        z=math.log10(zbar);L,dR,dT=(float(np.interp(z,self.z,v)) for v in (vals,dr,dt));dR=0. if clipped else dR
        pot=16*SIGMA*10**(3*t-r-L)/3;w=z/math.log10(2);corr=(1-w)*correction(r,t,-.52,2.,10.,5.45,8.40,5.14,.45)+w*correction(r,t,-.46,1.25,2.5,6.50,8.57,6.20,.55);cond=pot*math.exp(corr[0]);dlogr=-1-dR+corr[1]/math.log(10);dlogt=3-dT+corr[2]/math.log(10)
        if min(pot,cond)<=0 or error>DIFF_TOL:raise ValueError('conditional original conductivity independent check failed')
        return dict(pot=pot,cond=cond,dr=dlogr,dt=dlogt,clipped=bool(clipped),table_logrho=rc,independent_error=error)


def blend_weights(t):
    if t<=3.8:return 0.,0.
    if t>=3.88:return 1.,0.
    u=(t-3.8)/.08
    return u**3*(10-15*u+6*u*u),30*u*u*(1-u)**2/.08


def layer(row,case,axes,cache,raw_high,raw_low,con):
    r0,t0,routes=case;rho0=float(row['logRho']);x=float(row['h1']);zbar=float(row['zbar']);wX=(x-XS[0])/(XS[1]-XS[0]);observed=float(row['opacity']);b0,_=blend_weights(t0)
    if abs(b0-float(row['kap_frac_highT']))>1e-12 or abs(1-b0-float(row['kap_frac_lowT']))>1e-12:raise ValueError('original old runtime blend fractions differ from logged profile')
    def evaluate(rho,t,pad):
        r=rho-3*t+18;v={};checks=[];fds=[]
        for route in routes:
            ra,ta=axes[route];ri=anchored_indices(ra,r0,pad);ti=anchored_indices(ta,t0,pad);rr=ra[list(ri)];tt=ta[list(ti)];out=np.zeros(3)
            for X,w in zip(XS,(1-wX,wX)):
                nodes=[cache[(route,X,i,j)] for i in ri for j in ti]
                if any('rejection' in q for q in nodes):raise ValueError('required source node rejected/no fallback')
                grid=np.array([q['value'] for q in nodes]).reshape(len(ri),len(ti));a,b,c,e,f=local(rr,tt,grid,r,t);out+=w*np.array([a,b,c-3*b]);checks.append(e);fds.append(f)
            v[route]=out
        a,da=blend_weights(t)
        if len(v)==2:
            lo,hi=v['low'],v['high'];logkap=(1-a)*lo+a*hi;logkap[2]+=da*(hi[0]-lo[0])
        else:logkap=v[routes[0]]
        cond=con.evaluate_outer(rho,t,zbar);rad=10**logkap[0];eff,der=harmonic(rad,cond['cond'],logkap[1:],(cond['dr'],cond['dt']))
        return dict(rad=float(rad),effective=float(eff),derivatives=der.tolist(),conditional_conduction=cond,local_independent=max(checks),local_fd=max(fds),component_logkappa={k:float(v[0]) for k,v in v.items()})
    out=dict(zone=int(row['zone']),mass=float(row['mass']),logrho=rho0,logT=t0,logR=r0,observed=observed,source_X=x,source_Z=Z,high_fraction=b0,low_fraction=1-b0,routes=routes)
    pads=[]
    for pad in PADS:
        try:
            v=evaluate(rho0,t0,pad);v.update(pad=pad,archive_relative=v['effective']/observed-1);pads.append(v)
        except (ValueError,OverflowError,FloatingPointError) as exc:pads.append(dict(pad=pad,rejection=str(exc)))
    out['pads']=pads
    try:
        comp=GS98Composition(x,1-x-Z,Z);raw={}
        if 'high' in routes:raw['high']=raw_high.evaluate(10**rho0,10**t0,comp).kappa_cgs
        if 'low' in routes:raw['low']=raw_low.evaluate(10**rho0,10**t0,comp).kappa_cgs
        k=10**((1-b0)*math.log10(raw['low'])+b0*math.log10(raw['high'])) if len(raw)==2 else raw[routes[0]];cc=con.evaluate_outer(rho0,t0,zbar)['cond'];out['raw_radiative']=float(k);out['raw_conditional_effective']=float(1/(1/k+1/cc));out['raw_relative_to_archive']=out['raw_conditional_effective']/observed-1
    except (ValueError,OverflowError,FloatingPointError) as exc:out['raw_rejection']=str(exc)
    if 'effective' not in pads[-1] or 'effective' not in pads[-2]:out['qualified']=False;return out
    try:
        top=pads[-1];fd=[]
        for dr,dt,expected in ((H,0,top['derivatives'][0]),(0,H,top['derivatives'][1])):
            ap=evaluate(rho0+dr,t0+dt,8)['effective'];am=evaluate(rho0-dr,t0-dt,8)['effective'];fd.append(abs((math.log10(ap)-math.log10(am))/(2*H)-expected))
        padrel=abs(pads[-2]['effective']/top['effective']-1);cfd=[];cc=top['conditional_conduction']
        for dr,dt,k in ((H,0,'dr'),(0,H,'dt')):
            ap=con.evaluate_outer(rho0+dr,t0+dt,zbar)['cond'];am=con.evaluate_outer(rho0-dr,t0-dt,zbar)['cond'];cfd.append(abs((math.log10(ap)-math.log10(am))/(2*H)-cc[k]))
        out.update(pad6_vs8_relative=float(padrel),whole_effective_fd=max(fd),conduction_fd=max(cfd),qualified=bool(max(fd+cfd+[top['local_independent'],top['local_fd'],cc['independent_error']])<=DIFF_TOL and padrel<=TOL and abs(top['archive_relative'])<=TOL))
    except (ValueError,OverflowError,FloatingPointError) as exc:out.update(qualified=False,derivative_rejection=str(exc))
    return out


def verify(new,old,profile,eos_proof,kap_archive,high_raw,high_driver,low_driver,report,low_coordinates=None,coordinate_control=None):
    rows,cases,axes,requests=axes_and_plan(new,old,profile,eos_proof);high_raw=authenticate(high_raw,SOURCE_SHA256).resolve(strict=True);high_driver=authenticate(high_driver,HIGH_DRIVER_SHA).resolve(strict=True);low_driver=authenticate(low_driver,LOW_DRIVER_SHA).resolve(strict=True);raw_high=OpalGS98(high_raw);con=OuterConductivity(old/'kap/preprocessor/condtabl.d');cache={}
    with TemporaryDirectory() as tmp:
        raw_low=unpack_ferguson(kap_archive,Path(tmp))
        repeat=[]
        for (route,X),nodes in sorted(requests.items()):
            ra,ta=axes[route];ns=sorted(nodes)
            for k in range(0,len(ns),BATCH):
                sub=ns[k:k+BATCH];pts=[(ra[i],ta[j]) for i,j in sub]
                try:
                    if route=='high':vals=high_native(high_driver,high_raw,X,pts)
                    else:
                        ax,ts,rs=raw_low._axes;ix=int(np.where(ax==X)[0][0]);vals=low_native(low_driver,raw_low._grid[ix],rs,ts,pts,low_coordinates)
                except (ValueError,subprocess.TimeoutExpired,OverflowError,FloatingPointError) as exc:vals=[dict(rejection=str(exc)) for _ in sub]
                for (i,j),v in zip(sub,vals):cache[(route,X,i,j)]=v
            # Independent single-point order controls on each source/X group.
            for n in (0,len(ns)//2,len(ns)-1):
                i,j=ns[n];key=(route,X,i,j);pt=[(ra[i],ta[j])];a=cache[key]
                try:
                    if route=='high':b=high_native(high_driver,high_raw,X,pt)[0]
                    else:
                        ax,ts,rs=raw_low._axes;ix=int(np.where(ax==X)[0][0]);b=low_native(low_driver,raw_low._grid[ix],rs,ts,pt,low_coordinates)[0]
                except (ValueError,subprocess.TimeoutExpired,OverflowError,FloatingPointError) as exc:b={'rejection':str(exc)}
                if 'rejection' in a or 'rejection' in b:repeat.append(dict(key=key,qualified=False,reasons=[a.get('rejection'),b.get('rejection')]))
                else:
                    err=max(abs(a[k]-b[k]) for k in ('value','raw'));repeat.append(dict(key=key,qualified=bool(err<=1e-10),absolute=float(err)))
        results=[layer(row,case,axes,cache,raw_high,raw_low,con) for row,case in zip(rows,cases)]
    bad=Counter(v['rejection'] for v in cache.values() if 'rejection' in v)
    out=dict(scope='actual archived outer opacity; exact old high-T original source preprocessing, conditional CURRENT low-T (old implementation unavailable), original old runtime blend and conditional conductivity clamp; not physical opacity extrapolation or stellar evolution',profile_sha256=PROFILE_SHA,eos_proof_sha256=EOS_PROOF_SHA,zone_ids_sha256=OUTER_ZONES_SHA,kap_archive_sha256=KAP_ARCHIVE_SHA,source_node_keys_sha256=NODE_KEYS_SHA,high_driver_sha256=HIGH_DRIVER_SHA,conditional_current_low_driver_sha256=LOW_DRIVER_SHA,low_current_source_pins=LOW_SOURCE_PINS,source_nodes=len(cache),rejected_nodes=dict(bad),rejected_source_node_keys=[[*k,v] for k,v in sorted(cache.items()) if 'rejection' in v],source_repeat=repeat,source_values_sha256=sha256(json.dumps([[*k,v] for k,v in sorted(cache.items())],separators=(',',':'),allow_nan=False).encode()).hexdigest(),frozen=dict(pads=PADS,XS=XS,Z=Z,batch=BATCH,parity_tolerance=TOL,derivative_tolerance=DIFF_TOL,whole_fd=H),rows=results)
    out['qualified']=all(x['qualified'] for x in results) and all(x['qualified'] for x in repeat);out['qualified_layers']=sum(x['qualified'] for x in results)
    if coordinate_control is not None:out['coordinate_control']=coordinate_control
    report.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+'\n')


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for n in ('new','old','profile','eos_proof','kap_archive','high_raw','high_driver','low_driver','report'):a.add_argument('--'+n.replace('_','-'),dest=n,type=Path,required=True)
    verify(**vars(a.parse_args()))
