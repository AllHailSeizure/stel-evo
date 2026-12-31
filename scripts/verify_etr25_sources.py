"""Pinned ETR25 source/branch comparison; no production rate changes."""
import argparse
from decimal import Decimal,localcontext
from hashlib import sha256
import itertools
import json
import math
from pathlib import Path
import re
import subprocess

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
from stel_evo.hydrogen import coefficients,REACTIONS
from verify_physical_rate_sources import GRAPH

PDF_SHA="dc2bd1e5ca5e957da0aeff63b90e84a9f4aa43cd38e62a5f6f6b33d9148cc68e"
OUTPUT_HASHES={
    "TMatch_17O_pa.out":"277f3dac5d2b2b529a4ff2849423abd4b76e743b2adc2fd7d8a3b068c5cf587e",
    "RatesMC_17O_pg.out":"3f5c6ab60629b79eb0e15d97a939a89b94195f4e5942e9c3d184bc742e703d90",
}
HISTORY_SHA="7dcd6b5138515506ef55055eef0e13511ed0a8de33539efd27db20ebd871df1c"
TABLES={6:"pd",11:"he3he3",12:"he3he4",21:"o16p",23:"o17pg",24:"o17pa"}
NODES=(5,6,7,8,9,10,11,12,13,14,15,16,18,20,25,30,40)
YEAR=31557600.


def authenticate(path,digest):
    p=Path(path)
    if sha256(p.read_bytes()).hexdigest()!=digest:raise ValueError("source SHA256 mismatch: "+p.name)
    return p


def validate_rows(rows):
    if tuple(int(T) for T,*_ in rows)!=NODES:
        raise ValueError("missing/duplicate/out-of-order exact ETR25 temperature rows")
    if any(not 0<lo<=med<=hi or not fu>=1 for _,lo,med,hi,fu in rows):
        raise ValueError("invalid ETR25 percentile or factor uncertainty")
    return tuple(rows)


def parse_pdf_layout(text,number):
    """Read first five fixed logical columns of the actual paired table."""
    m=re.search(rf"Table {number}\. Total laboratory reaction rates[^\n]+",text)
    if m is None:raise ValueError("missing ETR25 table heading")
    body=text[m.end():text.index("N OTE",m.end())]
    rows=[]
    for line in body.splitlines():
        fields=line.split()
        if len(fields)!=10 or not re.fullmatch(r"0\.\d+",fields[0]):continue
        T=Decimal(fields[0])*1000
        if Decimal(5)<=T<=Decimal(40):
            rows.append((int(T),*(Decimal(v) for v in fields[1:5])))
    return validate_rows(rows)


def parse_pdf_raw(text,number):
    """Independent raw text extraction and anchored decimal row parser."""
    m=re.search(rf"Table {number}\. Total laboratory reaction rates",text)
    if m is None:raise ValueError("missing raw ETR25 table heading")
    # Raw source note starts with NOTE (no spaced layout font ligature).
    end=re.search(r"\nN\s*OTE",text[m.end():])
    if end is None:raise ValueError("missing raw source table terminator")
    body=text[m.end():m.end()+end.start()]
    pattern=r"(?m)^\s*(0\.\d{3})\s+([\d.]+E[+-]\d+)\s+([\d.]+E[+-]\d+)\s+([\d.]+E[+-]\d+)\s+([\d.]+E[+-]\d+)\s+"
    return validate_rows([(int(Decimal(t)*1000),*(Decimal(v) for v in (a,b,c,d)))
                          for t,a,b,c,d in re.findall(pattern,body)
                          if Decimal(".005")<=Decimal(t)<=Decimal(".040")])


def parse_author_output(path,expected_header):
    lines=Path(path).read_text().splitlines()
    if lines[0].strip()!=expected_header or lines[2].strip()!="Samples = 50000":
        raise ValueError("unexpected source machine output")
    rows=[]
    for line in lines[4:]:
        fields=line.split()
        if not fields:continue
        if len(fields)!=5:raise ValueError("invalid machine output data row")
        T=Decimal(fields[0])*1000
        if Decimal(5)<=T<=Decimal(40):
            rows.append((int(T),*(Decimal(v) for v in fields[1:])))
    return validate_rows(rows)


def independent_rate(name,T):
    with localcontext() as c:
        c.prec=60
        t=Decimal(T)/Decimal(1000)  # T is MK
        third=Decimal(1)/Decimal(3)
        tp=(t.ln()*third).exp()
        f=(Decimal(1),1/t,1/tp,tp,t,tp**5,t.ln())
        return float(sum(sum(Decimal(str(a))*b for a,b in zip(row["a"],f)).exp()
                         for row in GRAPH[name]["sets"]))


def source_curve(rows,column):
    """Diagnostic only, not a rate source change; strict no extrapolation."""
    t=np.asarray([r[0] for r in rows],dtype=float)
    val=np.asarray([float(r[column]) for r in rows])
    return PchipInterpolator(-t**(-1/3),np.log(val),extrapolate=False)


def withheld(rows):
    t=np.asarray([v[0] for v in rows],float);x=-t**(-1/3)
    errors=[]
    for i in range(1,len(t)-1):
        keep=np.arange(len(t))!=i
        for column in (1,2,3):
            a=np.log(np.asarray([float(v[column]) for v in rows]))
            fit=PchipInterpolator(x[keep],a[keep],extrapolate=False)
            errors.append(abs(math.exp(float(fit(x[i]))-a[i])-1))
    return max(errors)


def reservoir_diagnostic(rate,rho=100.,xp=.7,y4=.07,ye=.85):
    """Manufactured fixed reservoir, algebraic balances, not normalized star."""
    if min(rho,xp,y4,ye)<=0:raise ValueError("positive prescribed reservoir required")
    if any(not math.isfinite(v) or v<=0 for v in rate.values()):raise ValueError("positive bare rates required")
    p=.5*rho*xp*xp*rate["pp"]+.5*rho*rho*ye*xp*xp*rate["pep"]
    d=p/(rho*xp*rate["pd"])
    a=rho*rate["he3he3"];b=rho*y4*rate["he3he4"]
    he3=2*p/(b+math.sqrt(b*b+4*a*p))
    # Independent normalized scalar root and reaction balance check.
    he3_ind=he3*brentq(lambda z:(a*(he3*z)**2+b*he3*z)/p-1,0.,2.,xtol=1e-13)
    parity=abs(he3_ind/he3-1)
    if parity>1e-11:raise ValueError("independent reservoir root failed")
    cap16=rho*xp*rate["o16p"];cap17=rho*xp*rate["o17pa"]
    return dict(d_molar=d,he3_molar=he3,he3_mass_fraction_if_reservoir=3*he3,
        fraction_to_he3he4=b*he3/p,steady_o17_over_o16=cap16/cap17,
        o16_e_fold_year=1/(cap16*YEAR),o17_alpha_e_fold_year=1/(cap17*YEAR),
        pp_balance_residual=abs((a*he3*he3+b*he3)/p-1),
        independent_root_relative=parity)


def sensitivity(t,source_rows):
    frozen=dict(zip(REACTIONS,map(float,coefficients(t*1e6))))
    # All varied rates have exact source nodes, not independent probability
    # draws. Corner ranges are not a joint credible interval.
    values={name:tuple(float(v) for v in row[1:4]) for name,row in source_rows.items()
            if name in frozen}
    base=reservoir_diagnostic(frozen)
    median=reservoir_diagnostic(frozen|{k:v[1] for k,v in values.items()})
    corner=[reservoir_diagnostic(frozen|{k:values[k][i] for k,i in zip(values,inds)})
            for inds in itertools.product((0,2),repeat=len(values))]
    gamma=tuple(float(v) for v in source_rows["o17pg"][1:4])
    alpha=values["o17pa"]
    # Conditional branch once O17 captures a proton, regardless of how
    # little O17 exists. Correlated resonances are not modeled here.
    branch=dict(median=gamma[1]/(gamma[1]+alpha[1]),
        corner_low=gamma[0]/(gamma[0]+alpha[2]),corner_high=gamma[2]/(gamma[2]+alpha[0]))
    return dict(temperature_MK=t,frozen=base,median=median,
                median_relative={k:median[k]/base[k]-1 for k in ("d_molar","he3_molar","fraction_to_he3he4","steady_o17_over_o16")},
                independent_percentile_corners={k:[min(v[k] for v in corner),max(v[k] for v in corner)]
                       for k in ("d_molar","he3_molar","fraction_to_he3he4","steady_o17_over_o16")},
                conditional_omitted_gamma_branch=branch,
                trace_warning=(max(base["he3_mass_fraction_if_reservoir"],median["he3_mass_fraction_if_reservoir"])>.001))


def history_exposure(path,tables):
    p=authenticate(path,HISTORY_SHA)
    lines=p.read_text().splitlines();names=lines[5].split()
    data=np.asarray([[float(q) for q in line.split()] for line in lines[6:] if line.strip()])
    if data.shape!=(31,80):raise ValueError("actual author history shape changed")
    age=data[:,names.index("star_age")]*YEAR
    t=10**data[:,names.index("log_center_T")]/1e6
    rho=10**data[:,names.index("log_center_Rho")]
    x=data[:,names.index("center_h1")]
    o=data[:,names.index("center_o16")]
    if np.any(np.diff(age)<=0):raise ValueError("source history times must increase")
    mask=(t>=5)&(t<=40)
    idx=np.flatnonzero(mask)
    if not np.all(np.diff(idx)==1):raise ValueError("history temperature gaps cannot be bridged")
    tt,dd,xx,aa=t[mask],rho[mask],x[mask],age[mask]
    def interp(name,col):
        return np.exp(source_curve(tables[name],col)(-tt**(-1/3)))
    src=interp("o16p",2)*dd*xx
    old=np.array([coefficients(v*1e6)[REACTIONS.index("o16p")] for v in tt])*dd*xx
    dt=np.diff(aa)
    inside=(dd[:-1]<=200)&(dd[1:]<=200)&(dd[:-1]>=1)&(dd[1:]>=1)
    def exposure(v):
        a,b=v[:-1],v[1:];trap=(a+b)*dt/2
        # Alternative age-log-linear hazard approximation. Sparse history
        # difference is uncertainty diagnostic, not a convergence guarantee.
        logmean=np.asarray([(bb-aa)/(math.log(bb)-math.log(aa)) if abs(math.log(bb/aa))>1e-10
                         else (aa+bb)/2 for aa,bb in zip(a,b)])
        return dict(all_temperature_covered_trapezoid=float(trap.sum()),
            both_density_endpoints_inside_trapezoid=float(trap[inside].sum()),
            all_temperature_covered_loglinear=float((logmean*dt).sum()),
            both_density_endpoints_inside_loglinear=float((logmean*dt)[inside].sum()))
    branch=interp("o17pg",2)/(interp("o17pg",2)+interp("o17pa",2))
    def loglinear(name):
        rows=tables[name]
        axis=-np.asarray([v[0] for v in rows],float)**(-1/3)
        if np.any(-tt**(-1/3)<axis[0]) or np.any(-tt**(-1/3)>axis[-1]):
            raise ValueError("diagnostic history interpolation outside source")
        return np.exp(np.interp(-tt**(-1/3),axis,np.log([float(v[2]) for v in rows])))
    branch_linear=loglinear("o17pg")/(loglinear("o17pg")+loglinear("o17pa"))
    return dict(scope="actual published unmatched 1M MESA center history postprocessing; bare hazard, not trajectory",
        exact_rows=len(data),temperature_covered_rows=len(tt),intervals_both_density_endpoints_inside=int(sum(inside)),
        temperature_covered_age_year=[float(aa[0]/YEAR),float(aa[-1]/YEAR)],
        actual_center_o16_initial=float(o[0]),actual_center_o16_final=float(o[-1]),
        source_o16_exposure=exposure(src),frozen_o16_exposure=exposure(old),
        source_o16_low_exposure=exposure(interp("o16p",1)*dd*xx),
        source_o16_high_exposure=exposure(interp("o16p",3)*dd*xx),
        median_conditional_gamma_branch_minmax=[float(min(branch)),float(max(branch))],
        conditional_gamma_branch_loglinear_minmax=[float(min(branch_linear)),float(max(branch_linear))],
        conditional_gamma_branch_max_interpolant_absolute_change=float(max(abs(branch-branch_linear))))


def execute(pdf,output_dir,history):
    p=authenticate(pdf,PDF_SHA)
    def text(mode):
        return subprocess.run(["pdftotext",mode,str(p),"-"],capture_output=True,text=True,
                              check=True,timeout=60).stdout
    a,b=text("-layout"),text("-raw")
    tables={}
    for number,name in TABLES.items():
        rows=parse_pdf_layout(a,number)
        if rows!=parse_pdf_raw(b,number):raise ValueError("independent PDF extraction modes differ: "+name)
        tables[name]=rows
    for filename,header,name in (("TMatch_17O_pa.out","17O(p,a)14N","o17pa"),
                                  ("RatesMC_17O_pg.out","17O(p,g)18F","o17pg")):
        source=authenticate(Path(output_dir)/filename,OUTPUT_HASHES[filename])
        rows=parse_author_output(source,header)
        if rows!=tables[name]:raise ValueError("machine source/PDF mismatch: "+name)
    results={}
    for name,rows in tables.items():
        compared=[]
        for T,lo,med,hi,fu in rows:
            entry=dict(T_MK=T,low=float(lo),median=float(med),high=float(hi),factor_uncertainty=float(fu),
                # Actual percentiles vs the lognormal approximation; do not reconstruct.
                low_ratio_to_median_over_fu=float(lo*fu/med-1),
                high_ratio_to_median_times_fu=float(hi/(med*fu)-1))
            if name in REACTIONS:
                prev=float(coefficients(T*1e6)[REACTIONS.index(name)])
                direct=independent_rate(name,T)
                if abs(prev/direct-1)>1e-11:raise ValueError("frozen coefficient independent parity")
                entry.update(frozen=prev,relative_to_median=prev/float(med)-1,
                    in_published_band=float(lo)<=prev<=float(hi),
                    independent_coefficient_relative=prev/direct-1)
            compared.append(entry)
        results[name]=dict(rows=compared,withheld_interpolation_relative=withheld(rows))
    sens=[sensitivity(t,{name:rows[i] for name,rows in tables.items()}) for i,t in enumerate(NODES)]
    return dict(scope="ETR25 independent bare ground-state laboratory source diagnostic only; no runtime changes",
        pdf_sha256=PDF_SHA,author_output_sha256=OUTPUT_HASHES,history_sha256=HISTORY_SHA,
        table_results=results,reservoir_sensitivity=sens,history_exposure=history_exposure(history,tables))


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("pdf",type=Path);p.add_argument("author_outputs",type=Path)
    p.add_argument("history",type=Path);p.add_argument("--output",required=True,type=Path);a=p.parse_args()
    a.output.write_text(json.dumps(execute(a.pdf,a.author_outputs,a.history),indent=2,allow_nan=False)+"\n")
