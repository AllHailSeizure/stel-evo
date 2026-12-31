"""Original old MESA OPAL Type1 local preprocessing and conductivity audit."""
import argparse
from collections import defaultdict
from hashlib import sha256
import json
import math
from pathlib import Path
import subprocess
import numpy as np
from scipy.interpolate import CubicSpline,make_interp_spline
from stel_evo.mesa_core_reference import CRAD
from stel_evo.opal_opacity import OpalGS98,GS98Composition,SOURCE_SHA256
from verify_mesa_builder_constraints import authenticate,independent_opacity
from verify_mesa_core_profile import frozen_profile,composition,verify_versions,PROFILE_SHA,OLD_COMMIT,ZONES_SHA

SOURCE_PINS={
    "kap/preprocessor/src/opal_type1.f":"4fb8030815b007dab7a2cdfc246808246f8135f291373c792561c7581c104cc8",
    "utils/formats":"72242108eeafde40271475f8a855de4baf34373139c8bcd160b1915de59fd3e3",
    "kap/preprocessor/inlist_gs98":"974d58e2c9ccadf5eb9890ca24732bfaf50c00e030f66922c3f59086e58621cc",
    "kap/preprocessor/logT_points_highT_8.7":"708f06984740bca7d7a46d8cb39b71f5ca8a91033562f4b802c1d836429a61b5",
    "kap/preprocessor/src/fixed_metal.f":"0a7f96684e23c2e879ebdedefb89c187e0cc7ce1f1d6fcf3cba544ee8c494b8b",
    "kap/preprocessor/src/kap_support.f":"93bdd1cd513ef04814f500c07b330d78122867b75f811b633e051ad28e5dd423",
    "kap/private/kap_eval_fixed.f90":"6b7fd636c2ecaaadd7ecb6e60a4656b57ded2e93507f4ed7a5bdf789ea631dfa",
    "kap/private/load_kap.f90":"9a3f593bcb65420ee49e25129b76f750dea66726f19a3b21bfbc3ed74a9476b3",
    "kap/private/condint.f90":"c62e6321a64dc701f35f7ea83b527263c024a48f3d551432f5ef83390949779f",
    "kap/preprocessor/condtabl.d":"d5774685ffaae8ecbc7ad10bb360f53bac25520577c1ae5c5874223239219a61",
    "kap/private/kap_eval_support.f90":"ee42ad45f0911bba6f83125a8a6f5580ab0e31f8a1ed49fb8298065beae58f34",
}
PADS=(2,4,6,8)
XS=np.array([.35,.50,.70]) # admitted only the relevant interior nodes
RS=np.linspace(-8,1,37)
SIGMA=CRAD*2.99792458e10/4


def indices(axis,y,p):
    if not math.isfinite(y) or p not in PADS:raise ValueError("bad local grid request")
    j=int(np.searchsorted(axis,y,side="right"))-1;out=tuple(range(j-p,j+2+p))
    if out[0]<0 or out[-1]>=len(axis):raise ValueError("local opacity stencil crosses source boundary")
    return out


def native(driver,raw,x,points):
    driver=Path(driver).resolve(strict=True);raw=Path(raw).resolve(strict=True)
    txt="".join(f"{i} .02 {x:.17g} {t:.17g} {r:.17g}\n" for i,(r,t) in enumerate(points,1))
    p=subprocess.run([str(driver),str(raw)],input=txt,text=True,capture_output=True,timeout=90)
    a=np.asarray([list(map(float,l.split()[1:])) for l in p.stdout.splitlines() if l.startswith("RESULT ")])
    if (p.returncode or a.shape!=(len(points),4) or not np.isfinite(a).all() or not np.array_equal(a[:,0],np.arange(1,len(points)+1))
            or np.any(abs(a[:,1:])>=9)):raise ValueError("native source failure or unavailable source cell")
    if not np.array_equal(a[:,1],a[:,2]):raise ValueError("native raw direct vs original wrapper mismatch/fallback")
    # Original preprocessor writes F8.3. Independently reproduce decimal formatting.
    expected=np.array([float(format(v,".3f")) for v in a[:,2]])
    if not np.array_equal(a[:,3],expected):raise ValueError("original F8.3 and independent rounding disagree")
    return a[:,[1,3]]


def local(rr,tt,grid,r,t):
    if not rr[0]<r<rr[-1] or not tt[0]<t<tt[-1] or not np.isfinite(grid).all():raise ValueError("outside local opacity source cell")
    a=CubicSpline(tt,grid,axis=1);b=CubicSpline(rr,a(t),axis=0)
    p=b(r);pr=b(r,1);pt=CubicSpline(rr,a(t,1),axis=0)(r)
    c=make_interp_spline(rr,grid,axis=0);d=make_interp_spline(tt,c(r),axis=0)
    err=float(max(np.max(abs(p-d(t))),np.max(abs(pr-make_interp_spline(tt,c(r,nu=1),axis=0)(t))),np.max(abs(pt-d(t,nu=1)))))
    h=1e-5
    if not rr[0]<r-h<r+h<rr[-1] or not tt[0]<t-h<t+h<tt[-1]:raise ValueError("local derivative outside stencil")
    fd=float(max(np.max(abs(pr-(b(r+h)-b(r-h))/(2*h))),np.max(abs(pt-(CubicSpline(rr,a(t+h),axis=0)(r)-CubicSpline(rr,a(t-h),axis=0)(r))/(2*h)))))
    if err>1e-9 or fd>1e-7:raise ValueError("local opacity independent derivative disagreement")
    return p,pr,pt,err,fd


def correction(r,t,alpha,amplitude,b,r0,t0,sr,st):
    """Published Blouin form in logarithmic coordinates with analytic partials."""
    dr=r-r0;dt=t-t0;ca=math.cos(alpha);sa=math.sin(alpha)
    u=(dt*ca+dr*sa)/st;v=(dt*sa-dr*ca)/sr
    g=amplitude*math.exp(-u*u-v*v);th=math.tanh(b*(g-.5));H=.5*(1+th)
    def slope(du,dv):
        dg=-2*g*(u*du+v*dv);dH=.5*b*(1-th*th)*dg
        return -(H*dg+g*dH)/(1+g*H)
    return np.array([-math.log1p(g*H),slope(sa/st,-ca/sr),slope(ca/st,sa/sr)])


class Conductivity:
    """Original complete small table, no clamping outside admitted domain."""
    def __init__(self,path):
        lines=authenticate(path,SOURCE_PINS["kap/preprocessor/condtabl.d"]).read_text().splitlines()[1:]
        if len(lines)!=1080:raise ValueError("unexpected conductive source table size")
        z=[];tables=[];r=t=None
        for i in range(15):
            b=np.array(lines[i*72].split(),float);z.append(b[0]);ti=b[1:]
            a=np.asarray([np.array(l.split(),float) for l in lines[i*72+1:(i+1)*72]]);ri=a[:,0]
            if a.shape!=(71,30) or len(ti)!=29 or not np.isfinite(a).all():raise ValueError("bad conductive grid")
            if r is not None and (not np.array_equal(r,ri) or not np.array_equal(t,ti)):raise ValueError("conductivity axes changed")
            r,t=ri,ti;tables.append(a[:,1:])
        self.r,self.t,self.z=r,t,np.log10(z);data=np.asarray(tables)
        self.spline=CubicSpline(r,data,axis=1,bc_type="clamped")
        self.independent=make_interp_spline(t,data,axis=2,bc_type="clamped")

    def evaluate(self,r,t,zbar):
        if not 1<zbar<2 or not self.r[0]<r<self.r[-1] or not self.t[0]<t<self.t[-1]:raise ValueError("conductivity outside frozen source domain")
        a=CubicSpline(self.t,self.spline(r),axis=1,bc_type="clamped")
        vals=a(t);der_t=a(t,1);der_r=CubicSpline(self.t,self.spline(r,1),axis=1,bc_type="clamped")(t)
        b=make_interp_spline(self.r,self.independent(t),axis=1,bc_type="clamped")
        independent_r=b(r,nu=1);independent_t=make_interp_spline(self.r,self.independent(t,nu=1),axis=1,bc_type="clamped")(r)
        err=float(max(np.max(abs(vals-b(r))),np.max(abs(der_r-independent_r)),np.max(abs(der_t-independent_t))))
        z=math.log10(zbar);L,dR,dT=(float(np.interp(z,self.z,v)) for v in (vals,der_r,der_t))
        pot=16*SIGMA*10**(3*t-r-L)/3
        w=z/math.log10(2)
        corr=(1-w)*correction(r,t,-.52,2.,10.,5.45,8.40,5.14,.45)+w*correction(r,t,-.46,1.25,2.5,6.50,8.57,6.20,.55)
        cond=pot*math.exp(corr[0]);dr=-1-dR+corr[1]/math.log(10);dt=3-dT+corr[2]/math.log(10)
        if min(pot,cond)<=0 or err>1e-9:raise ValueError("invalid conductive source interpolation")
        return pot,cond,float(dr),float(dt),err,float(corr[0])


def harmonic(rad,cond,rad_der,cond_der):
    k=1/(1/rad+1/cond)
    return k,k/rad*np.asarray(rad_der)+k/cond*np.asarray(cond_der)


def verify(new,old,profile,raw,driver,report):
    verify_versions(new,old);authenticate(raw,SOURCE_SHA256)
    for p,h in SOURCE_PINS.items():authenticate(old/p,h)
    _,rows=frozen_profile(profile);ts=np.loadtxt(old/"kap/preprocessor/logT_points_highT_8.7",skiprows=1)
    if len(ts)!=138 or not np.all(np.diff(ts)>0):raise ValueError("bad original logT axis")
    req=defaultdict(set);cases=[]
    for row in rows:
        comp,_=composition(row);x=comp.X;t=float(row["logT"]);r=float(row["logRho"])-3*t+18
        j=int(np.searchsorted(XS,x,side="right"));i=j-1
        if not 0<=i<j<len(XS):raise ValueError("outside frozen Type1 X axis")
        w=(x-XS[i])/(XS[j]-XS[i]);ri=indices(RS,r,max(PADS));ti=indices(ts,t,max(PADS))
        for n in (i,j):req[n].update((a,b) for a in ri for b in ti)
        cases.append((r,t,(i,j),(1-w,w)))
    cache={};repeat=[]
    for n,ns in sorted(req.items()):
        ns=sorted(ns);pts=[(RS[i],ts[j]) for i,j in ns];vals=native(driver,raw,XS[n],pts)
        for k in (0,len(ns)//2,len(ns)-1):repeat.append(float(np.max(abs(vals[k]-native(driver,raw,XS[n],[pts[k]])[0]))))
        for (i,j),v in zip(ns,vals):cache[(n,i,j)]=v
    if max(repeat)>1e-10:raise ValueError("original source order dependence")
    op=OpalGS98(raw);ind=independent_opacity(raw)
    if not np.array_equal(op._grid,ind.values,equal_nan=True):raise ValueError("independent raw opacity parser disagreement")
    rd=[]
    for (n,i,j),v in cache.items():
        if RS[i] in op._axes[2] and ts[j] in op._axes[1] and XS[n] in op._axes[0]:
            a,b,c=(int(np.where(ax==u)[0][0]) for ax,u in zip(op._axes,(XS[n],ts[j],RS[i])))
            p=op._grid[a,b,c]
            if math.isfinite(p):rd.append((v-p).tolist())
    con=Conductivity(old/"kap/preprocessor/condtabl.d");result=[]
    for row,case in zip(rows,cases):
        r,t,ix,weights=case;rho=float(row["logRho"]);zbar=float(row["zbar"])
        pot,cond,cd,ct,ce,cor=con.evaluate(rho,t,zbar)
        h=1e-5
        fdcond=max(abs(cd-(math.log10(con.evaluate(rho+h,t,zbar)[1])-math.log10(con.evaluate(rho-h,t,zbar)[1]))/(2*h)),
                   abs(ct-(math.log10(con.evaluate(rho,t+h,zbar)[1])-math.log10(con.evaluate(rho,t-h,zbar)[1]))/(2*h)))
        if fdcond>1e-7:raise ValueError("conductivity derivative finite difference failed")
        X=float(row["x_mass_fraction_H"]);rawk=op.evaluate(10**rho,10**t,GS98Composition(X,1-X-.02,.02)).kappa_cgs
        rawind=10**float(ind((X,t,r)))
        if abs(rawk/rawind-1)>1e-12:raise ValueError("raw opacity interpolation disagreement")
        output=[];checks=[];fds=[];derivatives=[]
        for pad in PADS:
            ri=indices(RS,r,pad);ti=indices(ts,t,pad);rr=RS[list(ri)];tt=ts[list(ti)]
            v=np.zeros(2);dr=np.zeros(2);dt=np.zeros(2)
            for x,w in zip(ix,weights):
                values=np.asarray([[cache[(x,i,j)] for j in ti] for i in ri]);a,b,c,er,fd=local(rr,tt,values,r,t)
                v+=w*a;dr+=w*b;dt+=w*c;checks.append(er);fds.append(fd)
            rad=10**v; vals=[harmonic(k,cond,(a,b-3*a),(cd,ct)) for k,a,b in zip(rad,dr,dt)]
            output.append([i[0] for i in vals]);derivatives.append([i[1].tolist() for i in vals])
        actual=float(row["opacity"]);raw_effective=harmonic(rawk,cond,(0.,0.),(cd,ct))[0]
        result.append(dict(zone=int(row["zone"]),actual=actual,raw_radiative=rawk,raw_effective=raw_effective,conductive_potekhin=pot,
                           conductive_conditional_blouin=cond,conditional_log_correction=cor,conductive_independent=ce,conductive_fd=fdcond,
                           effective_by_padding=output,relative_raw_effective=raw_effective/actual-1,
                           relative_preprocessed=[v/actual-1 for v in output[-1]],local_derivatives=derivatives,
                           local_independent=max(checks),local_fd=max(fds)))
    out=dict(scope="same 217 frozen r24.08.1 layers, local source preprocessing, conditional default conduction, not full global table or M3 stellar evolution",
             profile_sha256=PROFILE_SHA,zone_ids_sha256=ZONES_SHA,mesa_old_commit=OLD_COMMIT,source_hashes=SOURCE_PINS,
             driver_sha256=sha256(Path(driver).read_bytes()).hexdigest(),source_raw_sha256=SOURCE_SHA256,pads=PADS,
             original_source_nodes=len(cache),fresh_repeat_max=max(repeat),raw_grid_matching_count=len(rd),raw_grid_log_delta_range=np.array([np.min(rd,axis=0),np.max(rd,axis=0)]).tolist(),rows=result)
    Path(report).write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+"\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for p in ("new","old","profile","raw","driver","report"):ap.add_argument("--"+p,type=Path,required=True)
    a=ap.parse_args();verify(**vars(a))
