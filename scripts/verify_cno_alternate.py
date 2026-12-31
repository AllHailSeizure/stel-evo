"""Research-only cold CNO alternate recycle and leakage network.

No production routing, full stellar evolution, or M3 acceptance. Bare
strong rates at exact ETR25 source nodes; independent original MESA
OHMT weak data interpolation for 18F/19Ne, no MESA executable claim.
"""
import argparse
from collections import Counter,defaultdict
from decimal import Decimal,localcontext
from hashlib import sha256,sha1
from pathlib import Path
import itertools
import json
import math
import subprocess

import numpy as np
from scipy.integrate import solve_ivp,trapezoid
from scipy.interpolate import RegularGridInterpolator

from extract_hydrogen_data import CHAPTERS
from verify_etr25_sources import PDF_SHA,parse_pdf_layout,parse_pdf_raw,authenticate
from stel_evo.hydrogen import coefficients,REACTIONS,MEV_PER_MOL
from verify_physical_rate_sources import GRAPH

REAC_SHA="24e1f37c502cf8521109b7dd91cb73d2d4acf38f94ffd1fe1fb1e4beec3ba862"
REAC_BLOB="a5c649c0ca5b1555323c7a5fa27a144eee056cff"
MASS_SHA="2f202b6407b9c47bcf390445c663d783280fb4636d44891ad8f902fe91f68959"
WEAK_SHA="269726fdbeff2227579d98b6dc58cc2667dd664bde7fec605cf15fc2464596f8"
WEAK_BLOB="e1340ac9eb0da3341dc295133b72b089e972981d"
SPEC=(("p",1,1),("he4",4,2),("c12",12,6),("n13",13,7),("c13",13,6),
      ("n14",14,7),("o15",15,8),("n15",15,7),("o16",16,8),("f17",17,9),
      ("o17",17,8),("f18",18,9),("o18",18,8),("f19",19,9),("ne19",19,10),("ne20",20,10))
NAMES=tuple(x[0] for x in SPEC);A=np.array([x[1] for x in SPEC]);Z=np.array([x[2] for x in SPEC])
BASE=("c12p","n13decay","c13p","n14p","o15decay","n15pa","n15pg","o16p","f17decay","o17pa")
NEW=(("o17pg",("p","o17"),("f18",),"none"),("f18weak",("f18",),("o18",),"table"),
     ("o18pa",("p","o18"),("he4","n15"),"none"),("o18pg",("p","o18"),("f19",),"none"),
     ("f18pa",("p","f18"),("he4","o15"),"none"),("f18pg",("p","f18"),("ne19",),"none"),
     ("ne19weak",("ne19",),("f19",),"table"),("f19pa",("p","f19"),("he4","o16"),"none"),
     ("f19pg",("p","f19"),("ne20",),"none"))
TABLES={21:"o16p",23:"o17pg",24:"o17pa",25:"o18pg",26:"o18pa",30:"f18pg",31:"f18pa"}
TEMPS=(10,15,20,30,40)
INITIAL={"p":.7,"he4":.28,"c12":.003,"n14":.004,"o16":.012,"o17":.001}
Y0=np.array([INITIAL.get(n,0.)/a for n,a in zip(NAMES,A)])
PRECURSOR=dict(INITIAL,o16=.013,o17=0.)
Y_PRE=np.array([PRECURSOR.get(n,0.)/a for n,a in zip(NAMES,A)])
Y0.setflags(write=False);Y_PRE.setflags(write=False)


def git_digest(raw):return sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()


def source_rates(path):
    raw=authenticate(path,REAC_SHA).read_bytes()
    if git_digest(raw)!=REAC_BLOB:raise ValueError("wrong REACLIB blob")
    rows=raw.decode("ascii").splitlines()
    if len(rows)%4:raise ValueError("invalid REACLIB record count")
    out=defaultdict(list)
    for i in range(0,len(rows),4):
        a,b=CHAPTERS[int(rows[i])];h=rows[i+1]
        n=tuple(h[j:j+5].strip() for j in range(5,35,5) if h[j:j+5].strip())
        if len(n)!=a+b:raise ValueError("invalid REACLIB reaction record")
        left=tuple(sorted(n[:a]));right=tuple(sorted(n[a:]))
        if not set(left)<=set(NAMES):continue
        coeff=tuple(Decimal(rows[i+2][j:j+13]) for j in range(0,52,13))+tuple(Decimal(rows[i+3][j:j+13]) for j in range(0,39,13))
        out[(left,right)].append((coeff,h[43:50].strip(),h[47]=="w",h[48]=="v"))
    return out


def eval_rate(records,T,include_reverse=False,allow_weak=False):
    with localcontext() as ctx:
        ctx.prec=60;t=Decimal(T)/1000;tp=(t.ln()/3).exp()
        f=(Decimal(1),1/t,1/tp,tp,t,tp**5,t.ln())
        vals=[sum(x*y for x,y in zip(a,f)).exp() for a,l,w,r in records if (allow_weak or not w) and (include_reverse or not r)]
        if not vals:return None
        return float(sum(vals))


def mass_table(path):
    raw=authenticate(path,MASS_SHA).read_text()
    data={(int(a),int(z)):Decimal(m) for line in raw.splitlines()[5:] for a,z,m in [line.split()]}
    return dict((n,data[a,z]) for n,a,z in SPEC)


def strong_source(pdf):
    pdf=authenticate(pdf,PDF_SHA)
    text=[subprocess.check_output(["pdftotext",mode,str(pdf),"-"],text=True,timeout=30) for mode in ("-layout","-raw")]
    data={}
    for number,name in TABLES.items():
        a=parse_pdf_layout(text[0],number);b=parse_pdf_raw(text[1],number)
        if a!=b:raise ValueError("independent ETR table parsers disagree")
        data[name]={row[0]:tuple(map(float,row[1:4])) for row in a}
    return data


class WeakSource:
    """Exact OHMT source logs, default MESA bilinear in T9 and logYeRho.

    No MESA clipping, no use outside source mesh. Nuclear rest mass
    energy gauge only, not electron chemical potential energy.
    """
    def __init__(self,path):
        raw=authenticate(path,WEAK_SHA).read_bytes()
        if git_digest(raw)!=WEAK_BLOB:raise ValueError("wrong weak source blob")
        lines=raw.decode("utf-8").splitlines()
        self.axes={};self.tables={};self.interps={}
        for species,product in (("f18","o18"),("ne19","f19")):
            indices=[i for i,l in enumerate(lines) if l.split()[:2]==[species,product] and "OHMT" in l]
            if len(indices)!=1:raise ValueError("wrong weak pair heading")
            i=indices[0]
            t=next(l.split()[1:] for l in lines[i:i+8] if l.strip().startswith("T9"))
            t=tuple(Decimal(v) for v in t)
            table=[];dens=None
            for label in ("lbeta+","leps-","lnu"):
                j=next(j for j in range(i,i+65) if label in lines[j] and "lYeRho" in lines[j] and lines[j].split()[-2:]==[species,product])
                rows=[lines[k].split() for k in range(j+1,j+12)]
                dd=tuple(Decimal(r[0]) for r in rows);z=tuple(tuple(Decimal(v) for v in r[1:]) for r in rows)
                if any(len(r)!=len(t) for r in z) or (dens is not None and dd!=dens):raise ValueError("weak table axes mismatch")
                dens=dd;table.append(z)
            self.axes[species]=(dens,t)
            self.tables[species]=table
            self.interps[species]=[RegularGridInterpolator((list(map(float,dens)),list(map(float,t))),np.array(z,float),bounds_error=True) for z in table]
    def value(self,species,T_MK,yerho):
        if not math.isfinite(yerho) or yerho<=0 or not math.isfinite(T_MK):raise ValueError("invalid weak source state")
        q=(math.log10(yerho),T_MK/1000)
        b,c,v=(10**float(f(q)) for f in self.interps[species])
        return b,c,v
    def decimal(self,species,T_MK,yerho):
        # Independent exact Decimal corners and interpolation; log rate
        # separately interpolated before exponentiation.
        with localcontext() as c:
            c.prec=55
            x=Decimal(str(yerho)).log10();y=Decimal(str(T_MK))/1000
            a,b=self.axes[species]
            def index(axis,v):
                if not axis[0]<=v<=axis[-1]:raise ValueError("weak source outside bounds")
                return next(i for i in range(len(axis)-1) if axis[i]<=v<=axis[i+1])
            i=index(a,x);j=index(b,y);f=(x-a[i])/(a[i+1]-a[i]);g=(y-b[j])/(b[j+1]-b[j])
            return tuple(float(Decimal(10)**((1-f)*(1-g)*z[i][j]+f*(1-g)*z[i+1][j]+(1-f)*g*z[i][j+1]+f*g*z[i+1][j+1])) for z in self.tables[species])
    def controls(self):
        err=[]
        for s in self.tables:
            for T,r in itertools.product((10.,15.,20.,40.,100.),(10.,30.,100.,150.)):
                a=self.value(s,T,r);b=self.decimal(s,T,r)
                err.extend(abs(x/y-1) for x,y in zip(a,b))
        if max(err)>1e-12:raise ValueError("independent weak source interpolation failed")
        for T,r in ((5.,100.),(10.,1.)):
            try:self.value("f18",T,r)
            except ValueError:continue
            raise ValueError("out-of-domain source admitted")
        return max(err)


def graph(masses,records,source,T,full):
    # Both controls use same ETR O16p/O17pa, so changes isolate new topology.
    rates=dict(zip(REACTIONS,map(float,coefficients(T*1e6))))
    reactions=[]
    for name in BASE:
        g=GRAPH[name];left=tuple(g["reactants"]);right=tuple(g["products"])
        reactions.append((name,left,right,"constant" if g["weak"]!="none" else "none",g["neutrino_mev"]))
    if full:reactions+= [(*x,0.) for x in NEW]
    out=[]
    for name,left,right,weak,nu in reactions:
        key=(tuple(sorted(left)),tuple(sorted(right)))
        if weak=="table":rate=None
        elif name in source:rate=source[name][T][1]
        elif name in rates:
            rate=rates[name]
            # Existing frozen numerical rates must reconstruct from the
            # independently parsed exact raw source; selected weak tag from
            # the existing graph, not arbitrary competing electron capture.
            if weak=="constant":
                tags={row["label"] for row in GRAPH[name]["sets"]}
                selected=[v for v in records[key] if v[1] in tags]
                direct=eval_rate(selected,T,allow_weak=True)
            else:direct=eval_rate(records[key],T)
            if direct is None or abs(rate/direct-1)>1e-12:raise ValueError("frozen REACLIB source mismatch "+name)
        else:rate=eval_rate(records[key],T)
        if weak!="table" and (rate is None or not math.isfinite(rate) or rate<=0):raise ValueError("missing active rate "+name)
        st=np.zeros(len(NAMES),dtype=int)
        for n,v in Counter(left).items():st[NAMES.index(n)]-=v
        for n,v in Counter(right).items():st[NAMES.index(n)]+=v
        if A@st!=0 or Z@st!=(-1 if weak!="none" else 0):raise ValueError("invalid reaction ledger")
        q=float(sum(masses[n] for n in left)-sum(masses[n] for n in right))
        out.append(dict(name=name,left=left,right=right,weak=weak,nu=nu,rate=rate,q=q,st=st))
    return out


def flux_vector(reactions,y,T,rho,weak):
    f=[];nu=[];split=[]
    ye=float(Z@y);yerho=rho*ye
    for g in reactions:
        if g["weak"]=="table":
            b,c,v=weak.value(g["left"][0],T,yerho)
            species=y[NAMES.index(g["left"][0])]
            f.append((b+c)*species);nu.append(v*species)
            split.extend((b*species,c*species))
        else:
            q=g["rate"]*rho**(len(g["left"])-1)
            for n,count in Counter(g["left"]).items():q*=y[NAMES.index(n)]**count/math.factorial(count)
            f.append(q);nu.append(q*g["nu"])
    return np.asarray(f),float(sum(nu)),np.asarray(split)


def independent_rhs(groups,values,T,rho,weak):
    """Explicit species updates, no candidate stoichiometric matrix."""
    y={n:float(v) for n,v in zip(NAMES,values)}
    ye=sum(z*y[n] for n,a,z in SPEC)
    f=[];nloss=0.;dd=dict.fromkeys(NAMES,0.);split=[]
    for g in groups:
        if g["weak"]=="table":
            b,c,v=weak.value(g["left"][0],T,rho*ye)
            pop=y[g["left"][0]];rate=(b+c)*pop;nloss+=v*pop
            split.extend((b*pop,c*pop))
        else:
            rate=g["rate"]*math.prod(y[n] for n in g["left"])*rho**(len(g["left"])-1)
            rate/=math.prod(math.factorial(m) for m in Counter(g["left"]).values())
            nloss+=g["nu"]*rate
        for n in g["left"]:dd[n]-=rate
        for n in g["right"]:dd[n]+=rate
        f.append(rate)
    return np.asarray([dd[n] for n in NAMES]),np.asarray(f),nloss,np.asarray(split)


def duration(T,rho,y0=Y0):
    # Predeclared fixture rule independent of the alternate branch:
    # cap at 1e16 s or the reference N14-limited timescale for a
    # nominal 0.02 proton abundance change. No fitted endpoint.
    cat=float(sum(y0[2:]));rate=float(coefficients(T*1e6)[REACTIONS.index("n14p")])
    return min(1e16,.02/(4*cat*rho*y0[0]*rate))


def integrate(reactions,masses,T,rho,weak,method,tol,independent=False,y0=Y0):
    ny=len(NAMES);nr=len(reactions);ns=2*sum(g["weak"]=="table" for g in reactions)
    st=np.column_stack([g["st"] for g in reactions])
    q=np.array([g["q"] for g in reactions]);mass=np.array([float(masses[n]) for n in NAMES])
    initial=np.r_[y0,np.zeros(nr+1+ns)]
    dt=duration(T,rho,y0)
    def ode(t,a):
        y=a[:ny]
        if independent:dy,f,nloss,split=independent_rhs(reactions,y,T,rho,weak)
        else:
            f,nloss,split=flux_vector(reactions,y,T,rho,weak);dy=st@f
        return dt*np.r_[dy,f,nloss,split]
    # Internal implicit Newton values may be signed; accepted states are
    # independently checked and never clipped or renormalized.
    sample=np.r_[0.,np.geomspace(1e-18,1.,1025)]
    sol=solve_ivp(ode,(0.,1.),initial,t_eval=sample,rtol=tol,atol=1e-23,method=method)
    if not sol.success:raise ValueError("cold trace evolution failed: "+sol.message)
    y=sol.y[:ny];ext=sol.y[ny:ny+nr];nu=sol.y[ny+nr];splits=sol.y[ny+nr+1:]
    if not np.isfinite(sol.y).all() or np.min(y)<-1e-17 or np.min(ext)<-1e-17 or np.min(nu)<-1e-17:
        raise ValueError("nonphysical accepted trace state")
    max_b=float(max(abs(A@y-1)))
    weak_mask=np.array([g["weak"]!="none" for g in reactions])
    max_z=float(max(abs(Z@y-Z@y0+np.sum(ext[weak_mask],axis=0))))
    max_recon=float(np.max(abs(y-y0[:,None]-st@ext)))
    gross=float(q@ext[:,-1]);loss=float(nu[-1]);heat=gross-loss
    rest=float(mass@(y0-y[:,-1]))
    rest_error=abs(gross-rest)/max(abs(gross),1e-20)
    # Atomic rest mass and neutrino bookkeeping is not a plasma EOS
    # chemical potential or gravothermal energy comparison.
    if max(max_b,max_z,max_recon)>1e-10 or rest_error>1e-5 or heat<0:raise ValueError("mass/charge/energy ledger failure")
    split_error=0.;j=0
    for i,g in enumerate(reactions):
        if g["weak"]=="table":
            split_error=max(split_error,float(max(abs(splits[j]+splits[j+1]-ext[i]))))
            j+=2
    if split_error>1e-12:raise ValueError("beta/capture split ledger")
    result=dict(duration_s=dt,method=method,nfev=sol.nfev,final_X=dict(zip(NAMES,map(float,A*y[:,-1]))),
                extent_mol_g=dict(zip([g["name"] for g in reactions],map(float,ext[:,-1]))),
                gross_erg_g=gross*MEV_PER_MOL,neutrino_erg_g=loss*MEV_PER_MOL,heat_erg_g=heat*MEV_PER_MOL,
                rest_mass_ledger_relative=rest_error,mass_ledger=max_b,charge_ledger=max_z,
                extent_reconstruction=max_recon,weak_split_ledger=split_error,
                minimum_accepted_Y=float(np.min(y)),minimum_proton_X=float(min(y[0])))
    j=0;details={}
    for g in reactions:
        if g["weak"]=="table":
            details[g["name"]]=dict(beta_plus_mol_g=float(splits[j,-1]),electron_capture_mol_g=float(splits[j+1,-1]));j+=2
    result["weak_splits"]=details
    return result,sol


def omitted_inventory(records,reactions,T,rho,sol,y0=Y0):
    """Sample integrated bare strong-channel leakage along actual trajectory.

    Not a continuous mathematical bound or validation of products absent
    from the explicit graph. pp reactions intentionally outside CNO-only.
    """
    active={(tuple(sorted(g["left"])),tuple(sorted(g["right"]))) for g in reactions}
    t=sol.t*duration(T,rho,y0);y=sol.y[:len(NAMES)]
    omitted=[];weak=[]
    for (left,right),sets in records.items():
        if (left,right) in active or not any(A[NAMES.index(n)]>=12 for n in left):continue
        if any(w for a,l,w,r in sets):weak.append(" + ".join(left)+" -> "+" + ".join(right))
        k=eval_rate(sets,T,include_reverse=True)
        if k is None:continue
        f=np.full(len(t),k*rho**(len(left)-1))
        for n,v in Counter(left).items():f*=y[NAMES.index(n)]**v/math.factorial(v)
        a=float(trapezoid(abs(f),t));ix=np.unique(np.r_[np.arange(0,len(t),2),len(t)-1]);b=float(trapezoid(abs(f[ix]),t[ix]))
        omitted.append(dict(channel=" + ".join(left)+" -> "+" + ".join(right),integrated_abs_mol_g=a,quadrature_relative=abs(a-b)/max(a,1e-100)))
    omitted.sort(key=lambda x:x["integrated_abs_mol_g"],reverse=True)
    return dict(sampled_channels=len(omitted),integrated_abs_mol_g=float(sum(v["integrated_abs_mol_g"] for v in omitted)),
                top=omitted[:5],unresolved_weak_channels=sorted(weak))


def compare(a,b):
    dx=max(abs(a["final_X"][n]-b["final_X"][n]) for n in NAMES)
    energy=max(abs(a[k]/b[k]-1) for k in ("gross_erg_g","neutrino_erg_g","heat_erg_g"))
    if dx>1e-8 or energy>1e-5:raise ValueError("independent evolution agreement failed")
    return dict(max_abs_final_X=dx,max_energy_relative=energy)


def experiment(masses,records,source,T,rho,weak,y0=Y0):
    base=graph(masses,records,source,T,False);full=graph(masses,records,source,T,True)
    control,_=integrate(base,masses,T,rho,weak,"BDF",2e-9,y0=y0)
    candidate,sol=integrate(full,masses,T,rho,weak,"BDF",2e-9,y0=y0)
    reference,_=integrate(full,masses,T,rho,weak,"Radau",2e-10,independent=True,y0=y0)
    compare_ref=compare(candidate,reference)
    fine,_=integrate(full,masses,T,rho,weak,"BDF",2e-10,y0=y0)
    compare_fine=compare(candidate,fine)
    audit=omitted_inventory(records,full,T,rho,sol,y0)
    act=sum(candidate["extent_mol_g"].values())
    audit["relative_to_integrated_active_events"]=audit["integrated_abs_mol_g"]/act
    diff={n:candidate["final_X"][n]-control["final_X"][n] for n in NAMES}
    return dict(T_MK=T,rho=rho,initial_X=dict(zip(NAMES,map(float,A*y0))),base=control,full=candidate,independent=compare_ref,
                refinement=compare_fine,omitted=audit,delta_X=diff,
                heat_relative=candidate["heat_erg_g"]/control["heat_erg_g"]-1)


def verify(rate,mass,pdf,weak_path):
    records=source_rates(rate);masses=mass_table(mass);source=strong_source(pdf);weak=WeakSource(weak_path)
    out=[]
    parity=weak.controls()
    for T,rho in itertools.product(TEMPS,(20.,100.)):
        row=experiment(masses,records,source,T,rho,weak)
        out.append(row)
        print("case",T,rho,"O17 delta",row["delta_X"]["o17"],"heat",row["heat_relative"],"omitted",row["omitted"]["relative_to_integrated_active_events"],flush=True)
    precursor=[]
    for T in (15,40):
        row=experiment(masses,records,source,T,100.,weak,Y_PRE)
        precursor.append(row)
        print("precursor",T,"O17 delta",row["delta_X"]["o17"],"heat",row["heat_relative"],flush=True)
    return dict(scope="research bare constant-T/rho CNO branch topology; not stellar evolution",
                source_hashes=dict(reaclib=REAC_SHA,masses=MASS_SHA,etr25=PDF_SHA,ohmt=WEAK_SHA),
                source_exact_etr_nodes=len(TABLES)*17,weak_independent_interpolation=parity,
                initial_X=INITIAL,cases=out,precursor_cases=precursor)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("rate","mass","pdf","weak"):p.add_argument(k,type=Path)
    p.add_argument("--output",type=Path,required=True);a=p.parse_args()
    report=verify(a.rate,a.mass,a.pdf,a.weak)
    with a.output.open("w",encoding="utf-8",newline="\n") as f:
        json.dump(report,f,indent=2,sort_keys=True,allow_nan=False);f.write("\n")
