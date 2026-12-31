"""Predeclared two-sample rank compatibility diagnostic, no route."""
from decimal import Decimal
from hashlib import sha256
from pathlib import Path
import argparse
import json,math,re
import numpy as np
from scipy.stats import betabinom

N=2048
M=50000
TEMPS=(5,6,7,8,9,10,11,12,13,14,15,16,18,20,25,30,40)
Q=(.16,.5,.84)
ALPHA=.05/(2*len(TEMPS)*len(Q))
PUBLISHED={"pg":("RatesMC_17O_pg.out","3f5c6ab60629b79eb0e15d97a939a89b94195f4e5942e9c3d184bc742e703d90"),
           "pa":("TMatch_17O_pa.out","277f3dac5d2b2b529a4ff2849423abd4b76e743b2adc2fd7d8a3b068c5cf587e")}

def source_output(path,expected):
    raw=Path(path).read_bytes()
    if sha256(raw).hexdigest()!=expected:raise ValueError("wrong published output")
    lines=raw.decode().splitlines()
    if not lines[2].strip()=="Samples = 50000":raise ValueError("wrong published sample count")
    out={}
    for line in lines[4:]:
        if not line.strip():continue
        fields=line.split()
        t=Decimal(fields[0])*1000
        if t in TEMPS:
            if t in out:raise ValueError("duplicate published temperature")
            out[int(t)]=tuple(Decimal(v) for v in fields[1:4])
    if tuple(out)!=TEMPS:raise ValueError("wrong published nodes")
    return out

def samples(path):
    data={}
    for m in re.finditer(r"T9 = ([\d.]+)\nSamples = (\d+)\n(.*?)(?:\n\n|\Z)",Path(path).read_text(),re.S):
        exact=Decimal(m[1])*1000
        if exact not in TEMPS:raise ValueError("sample temperature is not an exact required published node")
        t=int(exact);n=int(m[2]);x=np.asarray(list(map(float,m[3].split())))
        if t in data or n!=N or len(x)!=N or not np.isfinite(x).all() or min(x)<=0:raise ValueError("invalid source sample")
        data[t]=np.sort(x)
    if tuple(data)!=TEMPS:raise ValueError("wrong source sample temperature list")
    return data

def rank_limits(q):
    # GSL quantiles linearly interpolate bracketing order statistics
    # with zero-based q*(M-1); median is equivalent. Use both ranks
    # conservatively. Beta-binomial predictive includes finite M and N.
    k0=math.floor(q*(M-1))+1;k1=math.ceil(q*(M-1))+1
    return (int(betabinom.ppf(ALPHA/2,N,k0,M+1-k0)),
            int(betabinom.ppf(1-ALPHA/2,N,k1,M+1-k1)))

def compare(channel,published_dir,run_root):
    filename,digest=PUBLISHED[channel];pub=source_output(Path(published_dir)/filename,digest)
    directory=Path(run_root)/("published-"+channel);x=samples(directory/"RatesMC.samp")
    log=(directory/"RatesMC.log").read_text()
    if log.count("Temperature = ")!=len(TEMPS):raise ValueError("missing source log nodes")
    if "An integration error occured" in log or "An integration reached infinity" in log:raise ValueError("source integration error")
    if "Farewell!" not in (directory/"published-stdout.log").read_text():raise ValueError("source incomplete")
    rows=[]
    for T in TEMPS:
        for q,value in zip(Q,pub[T]):
            # Published text rounded to four significant digits; half last
            # decimal unit, also account output samples' finite text precision.
            half=abs(Decimal("0.5")*Decimal(10)**value.as_tuple().exponent)
            p0=float(value-half);p1=float(value+half)
            lower=int(np.searchsorted(x[T],p0,side="left"))
            upper=int(np.searchsorted(x[T],p1,side="right"))
            lo,hi=rank_limits(q)
            candidate=float(np.quantile(x[T],q))
            rows.append(dict(T_MK=T,quantile=q,published=float(value),candidate=candidate,
                             relative=candidate/float(value)-1,empirical_rank_interval=[lower,upper],
                             predictive_rank_interval=[lo,hi],compatible=lower<=hi and upper>=lo))
    warnings=[line.strip() for line in log.splitlines() if "had a positive energy" in line or "had a negative energy" in line or "Anderson-Darling test cannot" in line]
    return dict(channel=channel,rows=rows,compatible=sum(r["compatible"] for r in rows),
                source_sample_sha256=sha256((directory/"RatesMC.samp").read_bytes()).hexdigest(),
                source_output_sha256=sha256((directory/"RatesMC.out").read_bytes()).hexdigest(),
                threshold_warnings=warnings)

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("published_dir",type=Path)
    parser.add_argument("run_root",type=Path)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    out=[compare(c,args.published_dir,args.run_root) for c in ("pg","pa")]
    report=dict(scope="date-compatible RatesMC input comparison; not proof of original exact binary",
                source_draws=N,published_draws=M,simultaneous_family_alpha=.05,comparisons=102,
                records=out,all_compatible=all(q["compatible"]==51 for q in out))
    args.output.write_text(json.dumps(report,indent=2,sort_keys=True,allow_nan=False)+"\n",encoding="utf-8",newline="\n")
    print("compatible",[(q["channel"],q["compatible"]) for q in out])
    for z in out:
        print(z["channel"],"median min/max",min(r["relative"] for r in z["rows"] if r["quantile"]==.5),max(r["relative"] for r in z["rows"] if r["quantile"]==.5))
        print("misses",[(r["T_MK"],r["quantile"],r["relative"],r["empirical_rank_interval"],r["predictive_rank_interval"]) for r in z["rows"] if not r["compatible"]])
        print("warnings",z["threshold_warnings"])
