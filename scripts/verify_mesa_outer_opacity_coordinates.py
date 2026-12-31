"""Source-compatible independent current low-T coordinate calculation; old failure remains."""
import argparse
import ctypes
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from verify_mesa_outer_opacity import axes_and_plan,unpack_ferguson,verify as verify_opacity,authenticate
from verify_ferguson_outer_diagnostic import PREVIOUS_SHA

DIAGNOSTIC_SHA='0aed6f8a49933ce4dfdf709bfe8b5dd07340674864f29ee1371217f6b9ac8526'


def coordinate_calculator():
    """Independent libm single-precision operations, not native opacity interpolation."""
    try:
        log10f=ctypes.CDLL('libm.so.6').log10f
    except (OSError,AttributeError) as exc:raise ValueError('required independently callable libm log10f unavailable') from exc
    log10f.argtypes=[ctypes.c_float];log10f.restype=ctypes.c_float
    def calculate(r,t,rs,ts):
        rs=np.asarray(rs,dtype=np.float32);ts=np.asarray(ts,dtype=np.float32)
        rphys=np.float32(10.**r);t6=np.float32(10.**(t-6));lr=np.float32(log10f(float(rphys)));lt=np.float32(log10f(float(t6*np.float32(1e6))))
        lr=np.clip(lr,rs[0]+np.float32(1e-6),rs[-1]-np.float32(1e-6));lt=np.clip(lt,ts[0]+np.float32(1e-6),ts[-1]-np.float32(1e-6))
        return float(lr),float(lt)
    return calculate


def prevalidate(new,old,profile,eos_proof,kap_archive,diagnostic):
    prior=json.loads(authenticate(diagnostic,DIAGNOSTIC_SHA).read_text())
    if not prior['original_outcomes_unchanged'] or prior['original_report_sha256']!=PREVIOUS_SHA or prior['original_rejected_nodes']!=385:raise ValueError('wrong exact original diagnostic proof')
    _,_,axes,requests=axes_and_plan(new,old,profile,eos_proof);coords=coordinate_calculator();ra,ta=axes['low'];members={tuple(x['key']):x['native_coordinates'] for x in prior['rows']}
    mismatches=[];count=0;maximum=0.
    with TemporaryDirectory() as tmp:
        op=unpack_ferguson(kap_archive,Path(tmp));_,ts,rs=op._axes
        for (route,X),nodes in sorted(requests.items()):
            if route!='low':continue
            for i,j in sorted(nodes):
                key=(route,X,i,j);expected=members[key];a=coords(ra[i],ta[j],rs,ts);count+=1;maximum=max(maximum,max(abs(v-w) for v,w in zip(a,expected)))
                if list(a)!=expected:mismatches.append(dict(key=key,independent=a,native=expected))
    if count!=792 or count!=len(members):raise ValueError('frozen coordinate identity inventory changed')
    return coords,dict(qualified=not mismatches,nodes=count,exact_matches=count-len(mismatches),max_absolute=maximum,mismatches=mismatches)


def verify(new,old,profile,eos_proof,kap_archive,high_raw,high_driver,low_driver,previous,diagnostic,report):
    prior=json.loads(authenticate(previous,PREVIOUS_SHA).read_text())
    if prior['qualified'] or prior['qualified_layers']!=537 or prior['rejected_nodes']!={'conditional current low-T independent Steffen/format mismatch':385}:raise ValueError('wrong frozen previous low-T rejection')
    coords,pre=prevalidate(new,old,profile,eos_proof,kap_archive,diagnostic);control=dict(original_negative_sha256=PREVIOUS_SHA,original_diagnostic_sha256=DIAGNOSTIC_SHA,independent_coordinate_method='libm log10f and explicit float32 operations',exact_coordinate_prevalidation=pre,original_rejections_preserved=385)
    if not pre['qualified']:
        report.write_text(json.dumps(dict(scope='source coordinate identity precondition failed; no candidate native opacity execution',coordinate_control=control,qualified=False),indent=2,sort_keys=True,allow_nan=False)+'\n');return
    verify_opacity(new,old,profile,eos_proof,kap_archive,high_raw,high_driver,low_driver,report,low_coordinates=coords,coordinate_control=control)
    out=json.loads(report.read_text());high_old=[q for q in prior['rows'] if q['routes']==['high']];high_new=[q for q in out['rows'] if q['routes']==['high']];same=high_old==high_new and len(high_new)==537
    out['original_highT_537_exact_unchanged']=same;out['qualified']=out['qualified'] and same
    report.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+'\n')


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for n in ('new','old','profile','eos_proof','kap_archive','high_raw','high_driver','low_driver','previous','diagnostic','report'):a.add_argument('--'+n.replace('_','-'),dest=n,type=Path,required=True)
    verify(**vars(a.parse_args()))
