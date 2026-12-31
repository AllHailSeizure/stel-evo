"""Observational exact native-coordinate diagnostic; original low-T rejection preserved."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import numpy as np
from verify_mesa_outer_opacity import (axes_and_plan,unpack_ferguson,LOW_DRIVER_SHA,DIFF_TOL,BATCH,low_native,low_independent_table,smoothed,steffen,authenticate)

PREVIOUS_SHA='4858e9ce9a6e76c9732e9985971f34fe1ec40fc17a406adb21b5ed64a117530b'
DIAGNOSTIC_DRIVER_SHA='c7d9a0b86941fab7d5eac9707c273c5ba64547e197aaf1e9e98aa40951a9280a'


def independent_coords(r,t,rs,ts):
    lr=np.float32(np.log10(np.float32(10.**r)));lt=np.float32(np.log10(np.float32(10.**(t-6))*np.float32(1e6)))
    return float(np.clip(lr,rs[0]+np.float32(1e-6),rs[-1]-np.float32(1e-6))),float(np.clip(lt,ts[0]+np.float32(1e-6),ts[-1]-np.float32(1e-6)))


def diagnostic_batch(driver,raw,rs,ts,points):
    txt=f'{len(rs)} {len(ts)} {len(points)}\n'+' '.join(map(str,rs))+'\n'+' '.join(map(str,ts))+'\n'+'\n'.join(' '.join(map(str,row)) for row in raw)+'\n'+''.join(f'{i} {r:.17g} {t:.17g}\n' for i,(r,t) in enumerate(points,1))
    p=subprocess.run([str(driver)],input=txt,text=True,capture_output=True,timeout=90)
    a=np.asarray([list(map(float,l.split()[1:])) for l in p.stdout.splitlines() if l.startswith('RESULT ')])
    if p.returncode or a.shape!=(len(points),16) or not np.isfinite(a).all() or not np.array_equal(a[:,0],np.arange(1,len(points)+1)):raise ValueError('diagnostic source batch failed')
    rs=np.asarray(rs,dtype=np.float32);ts=np.asarray(ts,dtype=np.float32);smooth=smoothed(raw,ts);splines=[steffen(rs,row) for row in smooth];orig=low_independent_table(raw,rs,ts);out=[]
    for (r,t),row in zip(points,a):
        _,rawval,fmt,lr,lt,*tail=row;ix,iy,lo=(int(z)-1 for z in tail[:3]);rvalues=np.array(tail[3:7]);coefs=np.array(tail[7:11]);ri=int(np.searchsorted(rs,lr,side='right'))-1;ti=int(np.searchsorted(ts,lt,side='right'))-1;li=0 if ti==0 else ti-2 if ti>=len(ts)-2 else ti-1
        if (ix,iy,lo)!=(ri,ti,li):raise ValueError('independent interval indices differ')
        pyrp=np.array([splines[j](lr) for j in range(lo,lo+4)],dtype=np.float32);same=float(steffen(ts[lo:lo+4],pyrp)(lt));t_only=float(steffen(ts[lo:lo+4],rvalues.astype(np.float32))(lt));dx=lt-float(ts[iy]);poly=float(np.dot(coefs,[1.,dx,dx*dx,dx*dx*dx]));lr0,lt0=independent_coords(r,t,rs,ts);error=abs(rawval-orig(r,t));old=dict(rejection='conditional current low-T independent Steffen/format mismatch',independent_error=float(error)) if error>DIFF_TOL or fmt!=float(format(rawval,'.3f')) else dict(value=float(fmt),raw=float(rawval),independent_error=float(error))
        out.append(dict(original=old,native_raw=float(rawval),native_formatted=float(fmt),native_coordinates=[float(lr),float(lt)],independent_coordinates=[lr0,lt0],coordinate_delta=[float(lr-lr0),float(lt-lt0)],intervals_zero_based=[ix,iy,lo],native_R_values=rvalues.tolist(),independent_R_values=pyrp.astype(float).tolist(),native_T_coefficients=coefs.tolist(),same_coordinates_error=abs(float(rawval)-same),same_R_values_T_only_error=abs(float(rawval)-t_only),R_intermediate_error=float(np.max(abs(rvalues-pyrp))),native_polynomial_float64_error=abs(float(rawval)-poly)))
    return out


def verify(new,old,profile,eos_proof,kap_archive,low_driver,diagnostic_driver,previous,report):
    prior=json.loads(authenticate(previous,PREVIOUS_SHA).read_text());low_driver=authenticate(low_driver,LOW_DRIVER_SHA).resolve(strict=True);diagnostic_driver=authenticate(diagnostic_driver,DIAGNOSTIC_DRIVER_SHA).resolve(strict=True);_,_,axes,requests=axes_and_plan(new,old,profile,eos_proof)
    if prior['qualified'] or prior['qualified_layers']!=537 or prior['rejected_nodes']!={'conditional current low-T independent Steffen/format mismatch':385}:raise ValueError('wrong exact original rejection proof')
    outcomes=[];original_reject={tuple(q[:4]):q[4] for q in prior['rejected_source_node_keys'] if q[0]=='low'};diagnostic_reject={}
    with TemporaryDirectory() as tmp:
        op=unpack_ferguson(kap_archive,Path(tmp));ax,ts,rs=op._axes;ra,ta=axes['low']
        for (route,X),nodes in sorted(requests.items()):
            if route!='low':continue
            ix=int(np.where(ax==X)[0][0]);raw=op._grid[ix];ns=sorted(nodes)
            for k in range(0,len(ns),BATCH):
                sub=ns[k:k+BATCH];pts=[(ra[i],ta[j]) for i,j in sub];baseline=low_native(low_driver,raw,rs,ts,pts);diag=diagnostic_batch(diagnostic_driver,raw,rs,ts,pts)
                for (i,j),a,b in zip(sub,baseline,diag):
                    key=(route,X,i,j)
                    if a!=b['original']:raise ValueError('observational instrumentation changed original node result')
                    if 'rejection'in a:diagnostic_reject[key]=a
                    outcomes.append(dict(key=key,**b))
    if diagnostic_reject!=original_reject or len(outcomes)!=792:raise ValueError('actual original low-T rejected nodes or explicit errors changed')
    vals=dict(scope='observational-only exact native current low-T coordinate and intermediate comparison; original low-T rejection and 537 high-T evidence unchanged',original_report_sha256=PREVIOUS_SHA,original_low_driver_sha256=LOW_DRIVER_SHA,diagnostic_driver_sha256=DIAGNOSTIC_DRIVER_SHA,original_outcomes_unchanged=True,original_qualified_layers=prior['qualified_layers'],original_rejected_nodes=len(original_reject),all_low_nodes=len(outcomes),same_coordinates_within_original_tolerance=sum(x['same_coordinates_error']<=DIFF_TOL for x in outcomes),same_R_values_within_original_tolerance=sum(x['same_R_values_T_only_error']<=DIFF_TOL for x in outcomes),rows=outcomes)
    report.write_text(json.dumps(vals,indent=2,sort_keys=True,allow_nan=False)+'\n')


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for n in ('new','old','profile','eos_proof','kap_archive','low_driver','diagnostic_driver','previous','report'):a.add_argument('--'+n.replace('_','-'),dest=n,type=Path,required=True)
    verify(**vars(a.parse_args()))
