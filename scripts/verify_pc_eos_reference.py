"""Independent, opt-in author EOS source execution; never a runtime dependency.

Caller supplies the exact Potekhin-Chabrier source file. This script compiles
unaltered bytes with wrappers only; no third-party source redistribution,
installation, automatic download, or production EOS/screening route.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.optimize import brentq
from stel_evo.fully_ionized_reference import evaluate_hot_fermi
from stel_evo.hydrogen import Abundances, SpectatorIsotope
from stel_evo.screening_reference import mixed_pair_reference, mesa_2007_factor
from verify_cms_eos_reference import load_archive, exact_row, state_from_row

SOURCE_URL="https://www.ioffe.ru/astro/EIP/eos26.f"
SOURCE_SHA256="ff9d5c2b4368a39d203fe900124ddc5ba68361731cc8bac4f9c38dab4bd13bf1"
SOURCE_BYTES=96932
K=1.380649e-16
MU=1.66053906660e-24
NEAU=6.7483345e24

TOTAL_DRIVER="program pc_driver\nimplicit none\ninteger::n,ios,i,liqsol\nreal(8)::rho,t,temprad,dens,zmean,amean,z2mean,gam,chi,tpt,p,u,s,cv,chir,chit\nreal(8)::y(32),z(32),a(32)\ndo\nread(*,*,iostat=ios) n,rho,t\nif(ios<0) exit\nif(ios/=0 .or. n<1 .or.n>32) stop 1\nread(*,*) (y(i),z(i),a(i),i=1,n)\ncall MELANGE9(n,y,z,a,rho,t/315775._8,temprad,dens,zmean,amean,z2mean,gam,chi,tpt,liqsol,p,u,s,cv,chir,chit)\nwrite(*,'(14ES25.16E3,I3)') temprad,dens,zmean,amean,z2mean,gam,chi,tpt,p,u,s,cv,chir,chit,liqsol\nend do\nend program\n"
EXCESS_DRIVER="program excess_driver\nimplicit none\ninteger::n,ios,i\nreal(8)::rho,t,ne,rs,game,yi,ye,zmean,z2mean,z52,z53,z321,gam,fx,ux,px,sx,cx,ptx,prx,&\n       fc1,uc1,pc1,sc1,cv1,pdt1,pdr1,fc2,uc2,pc2,sc2,cv2,pdt2,pdr2,fmix,umix,pmix,cvmix,pdtmix,pdrmix\nreal(8)::y(32),z(32),a(32),w,tpt,rsi,fql,uql,pql,cvql,pdtql,pdrql\nreal(8),parameter::pi=3.1415926535897932384626433832795_8,mu=1.66053906660e-24_8,neau=6.7483345e24_8\n! y here is baryonic molar abundance X/A (not rescaled); all positive species retained.\ndo\nread(*,*,iostat=ios) n,rho,t\nif(ios<0) exit\nif(ios/=0 .or. n<1 .or.n>32) stop 1\nread(*,*) (y(i),z(i),a(i),i=1,n)\nyi=sum(y(1:n)); ye=sum(y(1:n)*z(1:n)); ne=rho/mu*ye/neau\nrs=(.75_8/pi/ne)**(1._8/3);game=315775._8/(rs*t)\nzmean=ye/yi;z2mean=sum(y(1:n)*z(1:n)**2)/yi\nz52=sum(y(1:n)*z(1:n)**2.5_8)/yi;z53=sum(y(1:n)*z(1:n)**(5._8/3))/yi\nz321=sum(y(1:n)*z(1:n)*(z(1:n)+1)**1.5_8)/yi\nfx=0;ux=0;px=0;cx=0;ptx=0;prx=0\nif(game*z53>=175) stop 2\ndo i=1,n\n if(y(i)<=0) cycle\n gam=game*z(i)**(5._8/3)\n call eosfi22(0,a(i),z(i),rs,gam,fc1,uc1,pc1,sc1,cv1,pdt1,pdr1,fc2,uc2,pc2,sc2,cv2,pdt2,pdr2)\n ! EOSFI22 FC1 excludes the separate quantum-liquid term in FC2.\n tpt=gam/sqrt(rs)*sqrt(3._8/1822.88848_8/a(i))/z(i)**(7._8/6)\n rsi=3._8*(gam/tpt)**2\n call liqubc(rsi,tpt,fql,uql,pql,cvql,pdtql,pdrql)\n fx=fx+y(i)*(fc1+fql);ux=ux+y(i)*(uc1+uql);px=px+y(i)*(pc1+pql);cx=cx+y(i)*(cv1+cvql)\n ptx=ptx+y(i)*(pdt1+pdtql);prx=prx+y(i)*(pdr1+pdrql)\nend do\ncall cormix(rs,game,zmean,z2mean,z52,z53,z321,fmix,umix,pmix,cvmix,pdtmix,pdrmix)\nwrite(*,'(10ES26.17E3)') fx+yi*fmix,ux+yi*umix,px+yi*pmix,cx+yi*cvmix,ptx+yi*pdtmix,prx+yi*pdrmix, &\n    fx,yi*fmix,game,game*z53\nend do\nend program\n"


def authenticate(path):
    raw=Path(path).read_bytes()
    if len(raw)!=SOURCE_BYTES or hashlib.sha256(raw).hexdigest()!=SOURCE_SHA256:
        raise ValueError('author EOS source exact bytes mismatch')
    return raw


def compile_drivers(root,source,compiler,compiler_args,cc):
    (root/'eos26.f').write_bytes(authenticate(source))
    (root/'total.f90').write_text(TOTAL_DRIVER,encoding='ascii')
    (root/'excess.f90').write_text(EXCESS_DRIVER,encoding='ascii')
    subprocess.run([compiler,*compiler_args,'-O2','-std=legacy','-ffixed-line-length-72','-c','eos26.f'],cwd=root,check=True,timeout=90)
    for driver in ('total','excess'):
        subprocess.run([compiler,*compiler_args,'-O2','-c',driver+'.f90'],cwd=root,check=True,timeout=90)
        subprocess.run([cc,'eos26.o',driver+'.o','-l:libgfortran.so.5','-l:libquadmath.so.0','-lm','-o',driver],cwd=root,check=True,timeout=90)


def inventory(y):
    """Explicit X/A molar abundances keyed by (Z,A); exact baryonic sum."""
    if (not y or len(y)>32 or any(type(z) is not int or type(a) is not int or not 1<=z<=a
                                 or not math.isfinite(v) or v<0 for (z,a),v in y.items())
            or abs(math.fsum(a*v for (_,a),v in y.items())-1)>1e-12):
        raise ValueError('invalid explicit baryonic inventory')
    ni=math.fsum(y.values());ye=math.fsum(z*v for (z,_),v in y.items())
    if ni<=0 or ye<=0:raise ValueError('invalid ion/electron inventory')
    return ni,ye


def react(y,p1,p2,d):
    """Positive-pair compound perturbation, conserving A and Z at fixed V,T."""
    ni,ye=inventory(y)
    if not math.isfinite(d) or d<0:raise ValueError('invalid pair perturbation')
    result=dict(y)
    for p in (p1,p2):
        if p not in y or y[p]<=0:raise ValueError('absent reactant in source control')
        result[p]-=d
    output=tuple(a+b for a,b in zip(p1,p2));result[output]=result.get(output,0)+d
    _,new_ye=inventory(result)
    if abs(new_ye-ye)>1e-13:
        raise ValueError('pair perturbation changed electron count')
    return result


def _state(r,t):
    # Deliberately bounded research grid, no source extrapolation or all-
    # phase claims. Full ionization is an assumption even within this grid.
    if not (math.isfinite(r) and math.isfinite(t) and .9<=r<=1100 and 4.9e6<=t<=4.1e7):
        raise ValueError('outside bounded research source grid')


def execute(exe,r,t,y,*,total):
    _state(r,t)
    ni,_=inventory(y)
    rows=[(v/ni if total else v,z,a) for (z,a),v in sorted(y.items()) if v>0]
    if total and min(v for v,_,_ in rows)<1e-7:
        raise ValueError('positive species below source MELANGE9 number cutoff')
    inputs=f'{len(rows)} {r:.17g} {t:.17g}\n'+' '.join(' '.join(f'{v:.17g}' for v in row) for row in rows)+'\n'
    out=subprocess.run([str(exe)],input=inputs,text=True,capture_output=True,check=True,timeout=10)
    try:result=np.array([float(v) for v in out.stdout.split()])
    except ValueError as exc:raise ValueError('unexpected native source diagnostics') from exc
    if len(result)!=(15 if total else 10) or not np.isfinite(result).all():
        raise ValueError('invalid native source output')
    return result


def total_state(exe,r,t,y):
    a=execute(exe,r,t,y,total=True)
    rad,dens,zbar,abar,z2,gam,eta,tpt,p,u,s,cv,chir,chit,phase=a
    if phase!=0 or min(dens,zbar,abar,p,cv,chir,chit)<=0:
        raise ValueError('non-liquid or unstable source state')
    ne=dens*NEAU;ni=ne/zbar;rho=ni*abar*MU
    scale=K*ni*t
    return dict(input_rho=r,actual_rho=rho,pressure=p*scale,energy=u*scale/rho,entropy=s*scale/(rho*t),
                cv=cv*scale/(rho*t),helmholtz=(u-s)*scale/rho,chi_rho=chir,chi_t=chit,
                gamma1=chir+chit**2*p/cv,eta=eta,gamma=gam,ion_quantum=tpt,radiation_pressure=rad*scale)


def exact_density(exe,r,t,y):
    rr=brentq(lambda x:total_state(exe,x,t,y)['actual_rho']/r-1,r*.98,r*1.02,xtol=1e-12,rtol=1e-13)
    q=total_state(exe,rr,t,y)
    if abs(q['actual_rho']/r-1)>1e-10:raise ValueError('native density match unresolved')
    return q


def excess_state(exe,r,t,y):
    return execute(exe,r,t,y,total=False)


def pair_h(exe,r,t,y,p1,p2,h):
    # Five-point forward derivative; product may initially have zero abundance.
    f=[excess_state(exe,r,t,react(y,p1,p2,i*h))[0] for i in range(5)]
    return -(48*(f[1]-f[0])-36*(f[2]-f[0])+16*(f[3]-f[0])-3*(f[4]-f[0]))/(12*h)


def cms_audit(exe,archive):
    data=load_archive(archive);res=[]
    for name,x in [('H',1.),('He',0.),('Y275',.725)]:
        y={(1,1):x,(2,4):(1-x)/4};ab=Abundances.from_mass_fractions({'p':x,'he4':1-x})
        for lt in (6.75,7.,7.55):
            for lr in (0.,1.,2.,2.75,3.):
                r,t=10**lr,10**lt
                q=exact_density(exe,r,t,y)
                cms=state_from_row(exact_row(data[name],lt,lr),radiation=False)
                base=evaluate_hot_fermi(r,t,ab,radiation=False) if r<=200 else None
                eps=1e-4
                a=exact_density(exe,r*math.exp(eps),t,y);b=exact_density(exe,r*math.exp(-eps),t,y)
                c=exact_density(exe,r,t*math.exp(eps),y);d=exact_density(exe,r,t*math.exp(-eps),y)
                p_fd=r*(a['helmholtz']-b['helmholtz'])/(2*eps)
                s_fd=-(c['helmholtz']-d['helmholtz'])/(2*eps*t)
                cv_fd=(c['energy']-d['energy'])/(2*eps*t)
                chir_fd=math.log(a['pressure']/b['pressure'])/(2*eps)
                chit_fd=math.log(c['pressure']/d['pressure'])/(2*eps)
                res.append(dict(name=name,rho=r,t=t,source=q,cms_pressure=cms['pressure_cgs'],cms_gamma1=cms['gamma1'],
                    pc_rel_pressure=q['pressure']/cms['pressure_cgs']-1,pc_gamma1_abs=q['gamma1']-cms['gamma1'],
                    base_rel_pressure=base.pressure_cgs/cms['pressure_cgs']-1 if base else None,
                    fd_p=p_fd/q['pressure']-1,fd_s=s_fd/q['entropy']-1,fd_cv=cv_fd/q['cv']-1,
                    fd_chir=chir_fd-q['chi_rho'],fd_chit=chit_fd-q['chi_t']))
    return res


def composition(h):
    x=Abundances.from_mass_fractions({'p':h,'he4':.98-h,'c12':.006,'n14':.004,'o16':.006},
         spectators=(SpectatorIsotope('ne20',20,10,-7.04,.003,'manufactured'),SpectatorIsotope('fe56',56,26,-60.6,.001,'manufactured')))
    y={(1,1):h,(2,4):(.98-h)/4,(6,12):.006/12,(7,14):.004/14,(8,16):.006/16,(10,20):.003/20,(26,56):.001/56}
    return x,y


def excess_audit(exe):
    items=[]
    for h in (.7,.5,.2,.05):
        x,y=composition(h);yi,ye=inventory(y)
        for r,t in [(1,4e7),(20,1e7),(114.186,14.6307e6),(200,5e6),(564.157,18.8223e6),(1000,2e7)]:
            q=excess_state(exe,r,t,y);eps=1e-4
            pfd=(excess_state(exe,r*math.exp(eps),t,y)[0]-excess_state(exe,r*math.exp(-eps),t,y)[0])/(2*eps)
            ufd=-(excess_state(exe,r,t*math.exp(eps),y)[0]-excess_state(exe,r,t*math.exp(-eps),y)[0])/(2*eps)
            for p1,p2 in [((1,1),(1,1)),((1,1),(6,12)),((1,1),(7,14)),((1,1),(8,16)),((2,4),(2,4))]:
                steps=[1e-5,1e-6,1e-7]
                vals=[pair_h(exe,r,t,y,p1,p2,s) for s in steps]
                d=dict(hydrogen=h,rho=r,t=t,pair=[*p1,*p2],excess_free_energy_per_baryon=q[0],pressure_derivative_error=pfd-q[2],energy_derivative_error=ufd-q[1],source_gamma=q[9],steps=steps,source_h=vals,
                       max_step_difference=max(abs(np.asarray(vals)-vals[-1])),mesa_h=math.log(mesa_2007_factor(r,t,1/yi,ye/yi,p1[0],p2[0])))
                if r<=200:
                    a=mixed_pair_reference(r,t,x,z1=p1[0],a1=p1[1],z2=p2[0],a2=p2[1]);d.update(weak_classical_h=a.weak_classical_h,weak_fermi_h=a.weak_fermi_h,composed_h=a.electron_response_h)
                items.append(d)
    return items


def report(source,archive,compiler,compiler_args,cc):
    with tempfile.TemporaryDirectory(prefix='pc-eos-reference-') as temp:
        root=Path(temp);compile_drivers(root,source,compiler,compiler_args,cc)
        cms=cms_audit(root/'total',archive);excess=excess_audit(root/'excess')
    if len(cms)!=45 or len(excess)!=120:
        raise ValueError('incomplete native source matrix')
    # Numerical sanity only: do not mistake these for physical acceptance.
    for key,tol in [('fd_p',.002),('fd_s',.001),('fd_cv',2e-7),('fd_chir',.0002),('fd_chit',2e-7)]:
        if max(abs(q[key]) for q in cms)>tol:raise ValueError(f'native total derivative diagnostic unresolved: {key}')
    for key,tol in [('pressure_derivative_error',1e-8),('energy_derivative_error',1e-8),('max_step_difference',1e-7)]:
        if max(abs(q[key]) for q in excess)>tol:raise ValueError(f'native excess diagnostic unresolved: {key}')
    return dict(scope='source EOS comparator only; no production, not matched MESA',source_url=SOURCE_URL,source_sha256=SOURCE_SHA256,
                compiler=subprocess.check_output([compiler,'--version'],text=True).splitlines()[0],cms_comparison=cms,excess_pair_comparison=excess)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('source',type=Path);parser.add_argument('cms_archive',type=Path)
    parser.add_argument('--compiler',default='gfortran');parser.add_argument('--compiler-arg',action='append',default=[])
    parser.add_argument('--cc',default='gcc');parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();result=report(args.source,args.cms_archive,args.compiler,args.compiler_arg,args.cc)
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
