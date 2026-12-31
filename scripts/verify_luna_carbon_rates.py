"""Research-only authenticated primary LUNA evaluated carbon rate tables.

Caller provides exact versioned arXiv PDF, no automatic access/download or
production rate replacement. Poppler pdftotext is an optional research tool.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess

import numpy as np
from scipy.interpolate import PchipInterpolator
from stel_evo.hydrogen import REACTIONS,coefficients

SOURCE_URL='https://arxiv.org/pdf/2308.16098v1'
SOURCE_SHA='3d97c43496cf2ccb5ba9e4e81691b2e1570a91efa5676b8ca1a80df86a38eb26'
SOURCE_BYTES=403692
NODES=np.array([7,8,9,10,11,12,13,14,15,16,18,20,25,30,40],dtype=float)*1e6
NODES.setflags(write=False)
TABLE_ORDER=('low','median','high')
_RATE=r'([0-9]+\.[0-9]+)\s*×\s*10(−?\d+)'


def authenticate(path):
    raw=Path(path).read_bytes()
    if len(raw)!=SOURCE_BYTES or hashlib.sha256(raw).hexdigest()!=SOURCE_SHA or not raw.startswith(b'%PDF'):
        raise ValueError('LUNA supplemental PDF is not the pinned exact version')
    return raw


def parse_supplement(raw):
    if 'C(p, γ)' not in raw or 'Supplemental Material' not in raw:
        raise ValueError('unexpected supplemental document heading')
    tables={}
    for section,label in (('TABLE I.','c12p'),('TABLE II.','c13p')):
        if raw.count(section)!=1:raise ValueError('absent/ambiguous rate table')
        content=raw.split(section,1)[1].split('TABLE II.',1)[0]
        header='T9 Low Rate Median Rate High Rate'
        if content.count(header)!=1 or 'cm−3' not in content or 'mol−1' not in content:
            raise ValueError('unrecognized source rate table units/columns')
        block=content.split(header,1)[1]
        # Match complete three-value records; superscripts from -raw are
        # retained on each value's line, unlike first row of -layout.
        pattern=r'(?m)^\s*(0\.\d{3}|1\.000)\s+'+_RATE+r'\s+'+_RATE+r'\s+'+_RATE
        rows=[]
        for m in re.finditer(pattern,block):
            t9=float(m[1]);v=[float(m[i])*10.**int(m[i+1].replace('−','-')) for i in (2,4,6)]
            rows.append((t9*1e9,*v))
        # Verify complete source table count and exact current-domain subset.
        a=np.array(rows)
        if a.shape!=(40,4) or not np.isfinite(a).all() or np.any(a<=0) or np.any(np.diff(a[:,0])<=0):
            raise ValueError('malformed or incomplete supplemental rate table')
        a=a[(a[:,0]>=7e6)&(a[:,0]<=4e7)]
        if a.shape!=(15,4) or not np.array_equal(a[:,0],NODES) or np.any(np.diff(a[:,1:],axis=0)<=0) or np.any(np.diff(a[:,1:],axis=1)<=0):
            raise ValueError('rate table source nodes, uncertainty order or positivity mismatch')
        tables[label]=a
    # Independent reading of the source table's first/middle/last hot nodes.
    spots={'c12p':[(4.58e-23,4.77e-23,4.96e-23),(2.65e-16,2.76e-16,2.87e-16),(7.79e-10,8.11e-10,8.43e-10)],
           'c13p':[(1.66e-22,1.76e-22,1.86e-22),(9.90e-16,1.05e-15,1.11e-15),(2.96e-9,3.15e-9,3.32e-9)]}
    for label,a in tables.items():
        if not np.allclose(a[[0,8,14],1:],spots[label],rtol=2e-15,atol=0):
            raise ValueError('independently read source spot-check mismatch')
    return tables


def parse_pdf(path):
    pdf=authenticate(path)
    raw=subprocess.check_output(['pdftotext','-raw','-f','9','-l','9','-','-'],input=pdf).decode('utf-8')
    tables=parse_supplement(raw)
    # Independently read both columns with separate layout extraction on
    # unambiguous interior rows to crosscheck pairing and exponent signs.
    layout=subprocess.check_output(['pdftotext','-layout','-f','9','-l','9','-','-'],input=pdf).decode('utf-8')
    for t9 in (.015,.025,.040):
        src=[line for line in layout.splitlines() if len(re.findall(f'{t9:.3f}',line))>=2]
        if len(src)!=1:raise ValueError('layout cross-check row ambiguous')
        values=[float(a)*10.**int(b.replace('−','-')) for a,b in re.findall(_RATE,src[0])]
        expected=np.concatenate([tables[q][np.flatnonzero(NODES==t9*1e9)[0],1:] for q in ('c12p','c13p')])
        if len(values)!=6 or not np.allclose(values,expected,rtol=2e-15,atol=0):
            raise ValueError('parallel raw/layout table extraction disagrees')
    return tables


class EvaluatedCarbonTable:
    """Research-only positive ordered rate curves in explicit full hot nodes.

    Piecewise cubic interpolant of log(rate*T9^(2/3)) versus T9^(-1/3),
    factoring the leading nonresonant charged-particle scaling. No use
    of source thresholds or current rates to fit. No extrapolation.
    """
    def __init__(self,rows):
        a=np.array(rows,dtype=float,copy=True)
        if (a.ndim!=2 or a.shape[1]!=4 or len(a)<4 or not np.isfinite(a).all()
                or np.any(a<=0) or np.any(np.diff(a[:,0])<=0) or np.any(np.diff(a[:,1:],axis=0)<=0)
                or np.any(np.diff(a[:,1:],axis=1)<=0)):
            raise ValueError('invalid source rate table')
        self._t=a[:,0];self._rates=a[:,1:];self._t.setflags(write=False);self._rates.setflags(write=False)
        t9=self._t/1e9;x=t9**(-1/3)
        self._fit=PchipInterpolator(x[::-1],(np.log(self._rates)+2/3*np.log(t9)[:,None])[::-1],axis=0,extrapolate=False)

    def __call__(self,t):
        t=float(t)
        if not math.isfinite(t) or not self._t[0]<=t<=self._t[-1]:
            raise ValueError('temperature outside published table range; no extrapolation')
        i=np.flatnonzero(self._t==t)
        if len(i):return self._rates[i[0]].copy()
        t9=t/1e9
        q=np.exp(self._fit(t9**(-1/3))-2/3*math.log(t9))
        if not np.isfinite(q).all() or np.any(q<=0) or np.any(np.diff(q)<=0):
            raise ValueError('interpolated uncertainty bands unordered/nonfinite')
        return q


def table_artifact(tables):
    """Canonical numeric source subset, caller-owned file, never bundled."""
    payload=dict(schema_version=1,source_url=SOURCE_URL,source_sha256=SOURCE_SHA,
                 temperature_unit='K',rate_unit='cm^3 s^-1 mol^-1',columns=['temperature_k',*TABLE_ORDER],
                 tables={name:rows.tolist() for name,rows in tables.items()})
    return (json.dumps(payload,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n').encode('ascii')


def report(tables):
    source={};frozen={};errors=[];equilibrium=[]
    for label,a in tables.items():
        table=EvaluatedCarbonTable(a)
        index=REACTIONS.index(label) if label in REACTIONS else None
        if index is None:raise ValueError('frozen graph reaction label absent')
        old=np.array([coefficients(t)[index] for t in a[:,0]])
        source[label]=a.tolist();frozen[label]=old.tolist()
        # Leave each interior row out, keeping the actual endpoint domain.
        loo=[]
        for i in range(1,len(a)-1):
            fit=EvaluatedCarbonTable(np.delete(a,i,axis=0));q=fit(a[i,0]);loo.append(np.max(np.abs(q/a[i,1:]-1)))
        alternating=EvaluatedCarbonTable(a[::2]);alt=[np.max(np.abs(alternating(row[0])/row[1:]-1)) for row in a[1::2]]
        if max((*loo,*alt))>.015:
            raise ValueError('source interpolation holdout exceeds numerical 1.5%')
        dense=np.array([table(t) for t in np.geomspace(a[0,0],a[-1,0],1001)])
        if np.any(np.diff(dense,axis=0)<=0):raise ValueError('nonmonotone interpolated lab rate')
        errors.append(dict(reaction=label,loo_max_relative=max(loo),alternating_max_relative=max(alt),
                           old_median_relative=(old/a[:,2]-1).tolist(),old_within_published_band=((old>=a[:,1])&(old<=a[:,3])).tolist()))
    a,b=tables['c12p'],tables['c13p']
    for i,t in enumerate(a[:,0]):
        q=b[i,2]/a[i,2];old=frozen['c13p'][i]/frozen['c12p'][i]
        equilibrium.append(dict(t=float(t),source_median_number_ratio=q,old_rate_number_ratio=old,
                                conservative_cross_band_ratio_bounds=[b[i,1]/a[i,3],b[i,3]/a[i,1]],old_ratio_relative=old/q-1))
    return dict(scope='published R-matrix evaluated bare thermal rates, no screening, no network route',source_url=SOURCE_URL,
                source_sha256=SOURCE_SHA,source_numeric_subset=source,frozen_bare_rate=frozen,interpolation_errors=errors,
                equilibrium_number_ratio=equilibrium,production_route=False)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('pdf',type=Path);p.add_argument('--output',type=Path,required=True);p.add_argument('--export-table',type=Path);a=p.parse_args()
    tables=parse_pdf(a.pdf);result=report(tables)
    a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    if a.export_table:a.export_table.write_bytes(table_artifact(tables))
