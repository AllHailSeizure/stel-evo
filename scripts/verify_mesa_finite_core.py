"""Frozen finite-core outward IVP research control; preserve strict rejections."""
import argparse
import json
import math
from hashlib import sha256
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from stel_evo.mesa_core_reference import (
    CRAD,DQ,DT,METADATA,PADDING,Q0,T0,MesaCoreReference,
    _composition_weights,required_stencil,
)
from verify_mesa_core_profile import (
    OLD_COMMIT,PROFILE_SHA,PROBE_SHA,composition,frozen_profile,verify_versions,
)
from verify_mesa_builder_constraints import authenticate,builder_mix
from verify_mesa_local_eos_grid import source_batch,grid_state
from verify_mesa_profile_opacity import (
    Conductivity,RS,XS,SOURCE_PINS,SOURCE_SHA256,indices,local,native,
)

ZONES_SHA="bccbc712e7fe6415c25b2740ce56203cba5307f2dbfe358d4d211ea0c8571964"
GRID_SHA="859b0c2360ff1da0144ada31add86b58790f39642020d407744cc3329f31b225"
OPAL_DRIVER_SHA="6af3ed62402b9af2e631d7ae63e3a982ba37ecbe298ade18fbc61001a741113a"
G=6.67430e-8
C=2.99792458e10
SUBSTEPS=(1,2,4)
SENSITIVITY_DELTA=1e-5
SENSITIVITY_ZONES=(673,625)
OLD_AUDIT_PINS={
    "star/private/star_utils.f90":"ad28cd48b6ff3b16d10533f551fb37f05e3fdfd48f9aaeac4cd8ee1ef5fbc7c4",
    "star/private/hydro_temperature.f90":"790b728fe36691a74dabd0c74770008c04d945cc7a839300c4cea23b7736c36f",
    "star/defaults/controls.defaults":"17bf71e95489ce8840d828b3d298f38a93c74e275e55d16850630b27175ea805",
    "star/private/hydro_vars.f90":"5b3f1b2f3ab0c841ea4a58dff92db6706c75d11d04e8dfcdcd1aa4b885e9a9f5",
}
FIELDS=("radius","pressure","luminosity","temperature")


def maxabs(x):
    a=np.asarray(x);return float(np.max(np.abs(a))) if a.size else None


def midpoint_radius(inner,outer):return ((inner**3+outer**3)/2)**(1/3)


class Profile:
    def __init__(self,path):
        self.header,admitted=frozen_profile(path);self.full=np.genfromtxt(path,names=True,skip_header=5)
        rows=admitted[(admitted["mmid"]>=1e-4)&(admitted["mmid"]<=.9)]
        ids=rows["zone"].astype(int)
        if not np.array_equal(ids,np.arange(582,765)) or sha256(",".join(map(str,ids)).encode()).hexdigest()!=ZONES_SHA:
            raise ValueError("predeclared core zone interval changed")
        self.rows=rows[::-1];self.mass=float(self.header["msun"]);self.rs=float(self.header["rsun"]);self.ls=float(self.header["lsun"])
        self.inrows=self.full[self.rows["zone"].astype(int)] # next inward face
        self.comp=[composition(r)[0] for r in self.rows]
        self.faces=self.rows["mass_grams"]/self.mass;self.mids=self.rows["mmid"];self.inner=self.inrows["mass_grams"]/self.mass
        self.ri=self.inrows["radius_cm"];self.rf=self.rows["radius_cm"];self.rm=midpoint_radius(self.ri,self.rf)
        self.li=self.inrows["lum_erg_s"];self.lf=self.rows["lum_erg_s"];self.lm=(self.li+self.lf)/2
        self.heat=self.rows["eps_nuc"]+self.rows["eps_grav"]-self.rows["non_nuc_neu"]
        if not np.array_equal(self.inner[1:],self.faces[:-1]) or not np.all(self.inner<self.mids) or not np.all(self.mids<self.faces):
            raise ValueError("invalid staggered mesh")
        if np.any(self.rows["mix_type"]!=0) or np.any(self.rows["gradT"]!=self.rows["gradr"]):raise ValueError("nonradiative original interval")
        self.start=np.array([(self.rm[0]/self.rs)**3,math.log(float(self.rows[0]["pressure"])),
                             (self.li[0]+(self.mids[0]-self.inner[0])*self.mass*self.heat[0])/self.ls,
                             math.log(float(self.rows[0]["temperature"]))])

    def audit(self):
        r=self.rows;o=r[1:];i=r[:-1];
        dm=(o["mmid"]-i["mmid"])*self.mass
        # Between cell centers, use outer face of the inner cell, not cell midpoint.
        m=i["mass_grams"];radius=i["radius_cm"];pder=-G*m/(4*math.pi*radius**4)
        hp=maxabs((o["pressure"]-i["pressure"])/dm/pder-1)
        di=self.faces[:-1]-self.inner[:-1];do=self.faces[1:]-self.inner[1:];a=do/(do+di)
        P=a*i["pressure"]+(1-a)*o["pressure"];T=a*i["temperature"]+(1-a)*o["temperature"];K=a*i["opacity"]+(1-a)*o["opacity"]
        grad=(o["temperature"]-i["temperature"])/T/((o["pressure"]-i["pressure"])/P)
        gravrad=3*K*i["lum_erg_s"]*P/(16*math.pi*CRAD*C*G*m*T**4)
        gerr=maxabs(grad/i["gradr"]-1);rerr=maxabs(gravrad/i["gradr"]-1)
        # Independent continuum radiative pressure identity at actual midpoint state.
        rm=self.rm;M=self.mids*self.mass;L=self.lm;P=r["pressure"];T=r["temperature"];K=r["opacity"]
        dlnP=-G*M/(4*math.pi*rm**4*P);gradmid=3*K*L*P/(16*math.pi*CRAD*C*G*M*T**4)
        continuum=4*CRAD*T**4/3*dlnP*gradmid;direct=-K*L/(C*(4*math.pi*rm**2)**2)
        dmcell=(self.faces-self.inner)*self.mass;vol=4*math.pi/3*(self.rf**3-self.ri**3)
        ledger=self.lf-self.li-dmcell*self.heat;source_heat=float(np.sum(dmcell*self.heat))
        data=dict(hydrostatic_relative=hp,weighted_temperature_gradient_relative=gerr,weighted_radiative_formula_relative=rerr,
                  continuum_radiation_relative=maxabs(continuum/direct-1),total_pressure_relative=maxabs((r["pgas"]+r["prad"])/P-1),
                  radiation_pressure_relative=maxabs(r["prad"]/(CRAD*T**4/3)-1),
                  mass_midpoint_abs=maxabs((self.faces+self.inner)/2-self.mids),
                  volume_density_relative=maxabs(dmcell/vol/10**r["logRho"]-1),
                  archived_heat_integral=source_heat,archived_luminosity_ledger_relative=float(sum(ledger)/source_heat),
                  archived_luminosity_local_residual=maxabs(ledger/np.maximum(abs(self.lf-self.li),abs(dmcell*self.heat))),
                  max_velocity=maxabs(r["velocity"]),rotation_geometry_max=max(maxabs(r["fp_rot"]-1),maxabs(r["ft_rot"]-1)))
        if max(hp,gerr,rerr,data["continuum_radiation_relative"],data["radiation_pressure_relative"],data["volume_density_relative"])>1e-8:
            raise ValueError("fixed archive equation audit failed")
        return data


def source_grid(new,driver,profile,path):
    driver=authenticate(driver,PROBE_SHA).resolve(strict=True);pairs=set((z,x) for c in profile.comp for z,x,w in _composition_weights(c))
    qi=range(math.floor((-1.25-Q0)/DQ)-PADDING,math.floor((-.18-Q0)/DQ)+PADDING+2)
    ti=range(math.floor((6.5-T0)/DT)-PADDING,math.floor((7.3-T0)/DT)+PADDING+2)
    keys=[(i,j) for i in qi for j in ti];states=[grid_state(i,j) for i,j in keys];f,w=builder_mix(new)
    if not path.exists():
        out=[]
        for zi,xi in sorted(pairs):
            z=zi/50;x=xi/10;values=source_batch(driver,np.r_[x,1-x-z,z*f]/w,states)
            out.extend(([zi,xi,i,j],v.tolist()) for (i,j),v in zip(keys,values))
        path.write_text(json.dumps({"metadata":{**METADATA,"driver_sha256":PROBE_SHA},"nodes":out},separators=(",",":"),allow_nan=False)+"\n")
    ref=MesaCoreReference(path,GRID_SHA);checks=[]
    if ref.node_count!=31800:raise ValueError("unexpected bounded rectangular grid size")
    for zi,xi in sorted(pairs):
        z=zi/50;x=xi/10;eps=np.r_[x,1-x-z,z*f]/w
        for n in (0,len(keys)//2,len(keys)-1):
            i,j=keys[n];v=source_batch(driver,eps,[states[n]])[0];refv=np.array(ref._nodes[zi,xi,i,j]);checks.append(maxabs((v-refv)/np.maximum(1,abs(v))))
    if max(checks)>1e-9:raise ValueError("fresh native reference grid check failed")
    return ref,max(checks)


class SourceEOS:
    """Linear composition combination before local spline; independent package parity."""
    def __init__(self,ref):self.ref=ref;self.cache={}
    def calc(self,lr,lt,c):
        rho=10**lr;T=10**lt;q,t,qi,ti,weights=required_stencil(rho,T,c);key=(c,qi,ti)
        if key not in self.cache:
            values=sum(w*np.array([[self.ref._nodes[(z,x,i,j)] for j in ti] for i in qi]) for z,x,w in weights)
            self.cache[key]=CubicSpline(T0+np.array(ti)*DT,values,axis=1)
        b=self.cache[key];a=CubicSpline(Q0+np.array(qi)*DQ,b(t),axis=0);v=a(q);dq=a(q,1);dt=CubicSpline(Q0+np.array(qi)*DQ,b(t,1),axis=0)(q)
        pg,e,s=map(math.exp,v[:3]);pr=CRAD*T**4/3;p=pg+pr;dlnd=dq/math.log(10);dlnT=(dt-2*dq)/math.log(10)
        cr=pg*dlnd[0]/p;ct=(pg*dlnT[0]+4*pr)/p;cv=e*dlnT[1]/T;cp=cv+p*ct*ct/(rho*T*cr);ad=p*ct/(rho*T*cr*cp)
        resid=max(abs(rho*e*dlnd[1]/p-(1-ct)),abs(s*dlnT[2]/cv-1),abs(-rho*T*s*dlnd[2]/p-ct))
        if not np.isfinite([p,e,s,cr,cv,cp,ad,resid]).all() or min(p,e,s,cr,cv,cp,ad)<=0 or resid>1e-3:raise ValueError("fast source consistency/positivity")
        return p,ad,rho,resid
    def invert(self,p,T,c):
        lt=math.log10(T);lo=max(-.25,-1.25+2*lt-12)+1e-10;hi=min(2.3,-.18+2*lt-12)-1e-10
        if hi<=lo:raise ValueError("empty strict pressure inversion interval")
        f=lambda lr:math.log(self.calc(lr,lt,c)[0]/p)
        a,b=f(lo),f(hi)
        if not a<=0<=b:raise ValueError("pressure outside strict source bracket")
        lr=brentq(f,lo,hi,xtol=1e-11,rtol=1e-13);return self.calc(lr,lt,c)


class SourceOpacity:
    def __init__(self,old,driver,raw):
        authenticate(driver,OPAL_DRIVER_SHA);authenticate(raw,SOURCE_SHA256)
        self.ts=np.loadtxt(old/"kap/preprocessor/logT_points_highT_8.7",skiprows=1);ts=self.ts
        ri=range(indices(RS,-2.,8)[0],indices(RS,-1.1,8)[-1]+1);ti=range(indices(ts,6.5,8)[0],indices(ts,7.3,8)[-1]+1)
        ns=[(i,j) for i in ri for j in ti];self.nodes={}
        for i,x in enumerate(XS):
            vals=native(driver,raw,x,[(RS[a],ts[b]) for a,b in ns]);self.nodes.update({(i,a,b):v[1] for (a,b),v in zip(ns,vals)})
        if len(self.nodes)!=2142:raise ValueError("bounded opacity grid size changed")
        self.con=Conductivity(old/"kap/preprocessor/condtabl.d");self.cache={}
    def coordinates(self,lr,lt,x):
        R=lr-3*lt+18
        if not -2.<=R<=-1.1 or not 6.5<=lt<=7.3:raise ValueError(f"opacity outside strict source domain {R},{lt}")
        j=int(np.searchsorted(XS,x,side="right"));i=j-1
        if not 0<=i<j<len(XS):raise ValueError("opacity X outside source")
        w=(x-XS[i])/(XS[j]-XS[i]);ri=indices(RS,R,8);ti=indices(self.ts,lt,8)
        return R,i,j,w,ri,ti
    def eval(self,lr,lt,x,zbar):
        R,i,j,w,ri,ti=self.coordinates(lr,lt,x);key=(x,ri,ti)
        if key not in self.cache:
            v=np.asarray([[(1-w)*self.nodes[(i,a,b)]+w*self.nodes[(j,a,b)] for b in ti] for a in ri]);self.cache[key]=CubicSpline(self.ts[list(ti)],v,axis=1)
        kap=10**float(CubicSpline(RS[list(ri)],self.cache[key](lt))(R));_,cond,*_=self.con.evaluate(lr,lt,zbar);return 1/(1/kap+1/cond)
    def independent(self,lr,lt,x,zbar):
        r,i,j,w,ri,ti=self.coordinates(lr,lt,x);vals=[]
        for q in (i,j):
            a=np.asarray([[self.nodes[q,k,l] for l in ti] for k in ri]);v,*_=local(RS[list(ri)],self.ts[list(ti)],a,r,lt);vals.append(v)
        rad=10**((1-w)*vals[0]+w*vals[1]);_,cond,*_=self.con.evaluate(lr,lt,zbar);return float(1/(1/rad+1/cond))


def rk4(rhs,a,b,y,n):
    h=(b-a)/n
    for j in range(n):
        m=a+j*h;k1=rhs(m,y);k2=rhs(m+h/2,y+h*k1/2);k3=rhs(m+h/2,y+h*k2/2);k4=rhs(m+h,y+h*k3)
        y=y+h*(k1+2*k2+2*k3+k4)/6
    return y


class CoreIVP:
    def __init__(self,profile,eos,opacity):self.p=profile;self.e=eos;self.o=opacity;self.trial={}
    def rhs(self,m,y,i):
        p=self.p;u,lp,l,lt=y;self.trial=dict(m=float(m),zone=int(p.rows[i]["zone"]),state=np.asarray(y).tolist())
        if min(u,l)<=0 or not np.isfinite(y).all():raise ValueError("nonphysical trajectory")
        radius=p.rs*u**(1/3);P=math.exp(lp);T=math.exp(lt);_,ad,rho,_=self.e.invert(P,T,p.comp[i]);self.trial.update(rho=float(rho),T=float(T),pressure=float(P),logR=float(math.log10(rho)-3*math.log10(T)+18))
        kap=self.o.eval(math.log10(rho),math.log10(T),p.comp[i].X,float(p.rows[i]["zbar"]));L=l*p.ls
        grad=3*kap*L*P/(16*math.pi*CRAD*C*G*m*p.mass*T**4)
        if not 0<grad<ad:raise ValueError(f"left radiative supported domain at mass{m}, grad {grad}, ad {ad}")
        dlp=-G*m*p.mass*p.mass/(4*math.pi*radius**4*P)
        return np.array([3*p.mass/(4*math.pi*rho*p.rs**3),dlp,p.mass*p.heat[i]/p.ls,grad*dlp])
    def integrate(self,n,initial,stop):
        p=self.p;y=initial.copy();mids=[y.copy()];faces=[];i=0;failure=None
        try:
            for i in range(stop+1):
                fun=lambda m,y:self.rhs(m,y,i)
                if i>0:y=rk4(fun,p.inner[i],p.mids[i],y,n);mids.append(y.copy())
                if i==stop:break
                y=rk4(fun,p.mids[i],p.faces[i],y,n);faces.append(y.copy())
        except ValueError as exc:failure=dict(zone=int(p.rows[i]["zone"]),error=str(exc),trial=self.trial.copy())
        return np.asarray(mids),np.asarray(faces),failure
    def physical(self,a):
        p=self.p;a=np.asarray(a).reshape(-1,4);return np.c_[p.rs*np.cbrt(a[:,0]),np.exp(a[:,1]),a[:,2]*p.ls,np.exp(a[:,3])]
    def summary(self,n,mids,faces,failure):
        p=self.p;v=self.physical(mids);act=np.c_[p.rm,p.rows["pressure"],p.lm,p.rows["temperature"]][:len(v)]
        rv=v/act-1;fv=self.physical(faces);shell=[];energy=[]
        total=p.start[2]*p.ls;expected=[]
        for i in range(len(v)):
            if i>0:total+=(p.mids[i]-p.inner[i])*p.mass*p.heat[i]
            expected.append(total)
            if i<len(faces):
                total+=(p.faces[i]-p.mids[i])*p.mass*p.heat[i];energy.append(fv[i,2]/total-1)
            if 0<i<len(faces):
                _,_,rho,_=self.e.invert(v[i,1],v[i,3],p.comp[i]);volume=4*math.pi/3*(fv[i,0]**3-fv[i-1,0]**3)
                shell.append((p.faces[i]-p.inner[i])*p.mass/(volume*rho)-1)
        return dict(substeps=n,accepted_midpoints=len(v),accepted_faces=len(faces),failure=failure,
                    max_relative=dict(zip(FIELDS,np.max(abs(rv),axis=0).tolist())),last_relative=dict(zip(FIELDS,rv[-1].tolist())),
                    max_face_radius_relative=maxabs(fv[:,0]/p.rf[:len(fv)]-1),max_face_luminosity_relative=maxabs(fv[:,2]/p.lf[:len(fv)]-1),
                    prescribed_luminosity_mid_relative=maxabs(v[:,2]/expected-1),prescribed_luminosity_face_relative=maxabs(energy),
                    independent_shell_midpoint_mass_relative=maxabs(shell),
                    rows=[dict(zone=int(z["zone"]),mass=float(m),predicted=a.tolist(),actual=b.tolist()) for z,m,a,b in zip(p.rows,p.mids,v,act)])


def verify(new,old,profile,driver,opal_driver,raw,grid,report):
    verify_versions(new,old)
    for f,h in {**SOURCE_PINS,**OLD_AUDIT_PINS}.items():authenticate(old/f,h)
    p=Profile(profile);audit=p.audit();ref,repeat=source_grid(new,driver,p,grid);e=SourceEOS(ref);o=SourceOpacity(old,opal_driver,raw);ivp=CoreIVP(p,e,o)
    er=[];op=[]
    for k in range(0,len(p.rows),17):
        row=p.rows[k];c=p.comp[k];lr=float(row["logRho"]);lt=float(row["logT"]);v,ad,rho,_=e.calc(lr,lt,c);q=ref.evaluate(rho,10**lt,c)
        er.append(max(abs(v/q.pressure_cgs-1),abs(ad/q.nabla_ad-1)))
        z=float(row["zbar"]);op.append(abs(o.eval(lr,lt,c.X,z)/o.independent(lr,lt,c.X,z)-1))
    if max(er)>1e-9 or max(op)>1e-9:raise ValueError("optimized vs independent source route mismatch")
    runs=[];arrays=[]
    for n in SUBSTEPS:
        mid,face,failure=ivp.integrate(n,p.start,len(p.rows)-1);runs.append(ivp.summary(n,mid,face,failure));arrays.append(ivp.physical(mid))
    changes=[]
    for a,b in zip(arrays[:-1],arrays[1:]):
        n=min(len(a),len(b));changes.append(dict(zip(FIELDS,np.max(abs(b[:n]/a[:n]-1),axis=0).tolist())))
    # Fixed small symmetric conditioning diagnostic only, stops at zone625.
    selected=[int(np.where(p.rows["zone"]==z)[0][0]) for z in SENSITIVITY_ZONES];sensitivity=[]
    for field,index in (("lnP",1),("lnT",3)):
        for delta in (-SENSITIVITY_DELTA,SENSITIVITY_DELTA):
            initial=p.start.copy();initial[index]+=delta;mid,face,failure=ivp.integrate(2,initial,selected[-1]);v=ivp.physical(mid)
            outcomes={str(z):dict(zip(FIELDS,(np.log(v[k]/arrays[1][k])/delta).tolist())) for z,k in zip(SENSITIVITY_ZONES,selected) if k<len(v) and k<len(arrays[1])}
            sensitivity.append(dict(field=field,delta=delta,failure=failure,log_response_per_perturbation=outcomes))
    out=dict(scope="prescribed archived composition and net heating; finite outward core IVP, no fitting, strict support and no evolution",profile_sha256=PROFILE_SHA,
             old_commit=OLD_COMMIT,zones_sha256=ZONES_SHA,zone_count=len(p.rows),initial_mass=float(p.mids[0]),target_mass=float(p.mids[-1]),initial_state=p.start.tolist(),
             source_hashes=OLD_AUDIT_PINS,source_grid_sha256=GRID_SHA,source_nodes=ref.node_count,old_opal_source_nodes=len(o.nodes),
             fresh_native_source_relative=repeat,optimized_eos_vs_package_max=max(er),optimized_opacity_vs_independent_max=max(op),
             fixed_archive_equation_audit=audit,runs=runs,common_midpoint_refinement_relative=changes,sensitivity=sensitivity)
    report.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+"\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for n in ("new","old","profile","driver","opal_driver","raw","grid","report"):ap.add_argument("--"+n.replace("_","-"),dest=n,type=Path,required=True)
    a=ap.parse_args();verify(**vars(a))
