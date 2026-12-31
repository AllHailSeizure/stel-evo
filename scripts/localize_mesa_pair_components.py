"""Replay six frozen PC pair controls and attribute existing source differences."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import tempfile
import numpy as np

from stel_evo import coulomb_reference as c
from verify_mesa_hot_core_burning import authenticated,inventory,raw_network,PARENTS,ARCHIVE,scalar
from verify_mesa_actual_pair_screening import measured,fixed_steps
from verify_pc_eos_reference import compile_drivers,excess_state,react,inventory as pc_inventory,SOURCE_SHA256

ORIGINAL_SHA='7fa945ddca13cc9f4b05f37d0f1bfb8eb4083615fc56449df9e00ce2390d69a4'
ZONES=(607,635,663)
PAIRS=('he3he3','he3he4')
TERMS=('classical_ion','electron_ion','electron_xc','quantum_ion','mixture')
# Independent wrapper of unchanged author subroutines; not a replacement EOS.
DRIVER="""program component_driver
implicit none
integer::n,ios,i
real(8)::rho,t,yi,ye,ne,rs,game,gam,zmean,z2mean,z52,z53,z321,fxc,uxc,pxc,cvxc,sxc,pdtxc,pdrxc,&
 fion,uion,pion,cvii,pdtii,pdrii,fscr,uscr,pscr,cvscr,pdtscr,pdrscr,&
 tpt,rsi,fql,uql,pql,cvql,pdtql,pdrql,fmix,umix,pmix,cvmix,pdtmix,pdrmix,f(5)
real(8)::y(32),z(32),a(32)
real(8),parameter::pi=3.1415926535897932384626433832795_8,mu=1.66053906660e-24_8,neau=6.7483345e24_8
do
read(*,*,iostat=ios) n,rho,t
if (ios<0) exit
if (ios/=0.or.n<1.or.n>32) stop 1
read(*,*) (y(i),z(i),a(i),i=1,n)
yi=sum(y(1:n)); ye=sum(y(1:n)*z(1:n))
ne=rho/mu*ye/neau
rs=(.75_8/pi/ne)**(1._8/3)
game=315775._8/(rs*t)
zmean=ye/yi;z2mean=sum(y(1:n)*z(1:n)**2)/yi
z52=sum(y(1:n)*z(1:n)**2.5_8)/yi
z53=sum(y(1:n)*z(1:n)**(5._8/3))/yi
z321=sum(y(1:n)*z(1:n)*(z(1:n)+1)**1.5_8)/yi
if(game*z53>=175) stop 2
f=0
call EXCOR7(rs,game,fxc,uxc,pxc,cvxc,sxc,pdtxc,pdrxc)
f(3)=ye*fxc
do i=1,n
 if(y(i)<=0) cycle
 gam=game*z(i)**(5._8/3)
 call FITION9(gam,fion,uion,pion,cvii,pdtii,pdrii)
 call FSCRliq8(rs,game,z(i),fscr,uscr,pscr,cvscr,pdtscr,pdrscr)
 tpt=gam/sqrt(rs)*sqrt(3._8/1822.88848_8/a(i))/z(i)**(7._8/6)
 rsi=3._8*(gam/tpt)**2
 call LIQUBC(rsi,tpt,fql,uql,pql,cvql,pdtql,pdrql)
 f(1)=f(1)+y(i)*fion
 f(2)=f(2)+y(i)*fscr
 f(4)=f(4)+y(i)*fql
end do
call CORMIX(rs,game,zmean,z2mean,z52,z53,z321,fmix,umix,pmix,cvmix,pdtmix,pdrmix)
f(5)=yi*fmix
write(*,'(7ES26.17E3)') f,rs,game
end do
end program
"""


def prepare_native(root,source,compiler,args,cc):
    compile_drivers(root,source,compiler,args,cc)
    (root/'components.f90').write_text(DRIVER,encoding='ascii')
    subprocess.run([compiler,*args,'-O2','-c','components.f90'],cwd=root,check=True,timeout=90)
    subprocess.run([cc,'eos26.o','components.o','-l:libgfortran.so.5','-l:libquadmath.so.0','-lm','-o','components'],cwd=root,check=True,timeout=90)


def source_components(root,r,t,y):
    pc_inventory(y)
    rows=[(v,z,a) for (z,a),v in sorted(y.items()) if v>0]
    inputs=f'{len(rows)} {r:.17g} {t:.17g}\n'+' '.join(' '.join(f'{v:.17g}' for v in row) for row in rows)+'\n'
    out=subprocess.run([str(root/'components')],input=inputs,text=True,capture_output=True,check=True,timeout=10)
    vals=np.array([float(v) for v in out.stdout.split()])
    if vals.shape!=(7,) or not np.isfinite(vals).all():raise ValueError('native component source output')
    return vals[:5],float(vals[5]),float(vals[6])


def candidate_components(r,t,y):
    # Existing PC2013 candidate terms only, no alternative formula.
    ni,ye=c._validate_inventory(y);ne=r/c.M_U_CGS*ye
    rs=(3/(4*math.pi*ne))**(1/3)/c._BOHR
    g=c.E_ESU**2/(c._BOHR*rs*c.K_B_CGS*t)
    pf=c._HBAR*(3*math.pi**2*ne)**(1/3);xr=pf/(c.M_E_CGS*c.C_CGS)
    tf=c.M_E_CGS*c.C_CGS**2/c.K_B_CGS*xr*xr/(math.sqrt(1+xr*xr)+1)
    theta=t/tf
    classical=math.fsum(v*c._ocp(g*z**(5/3)) for (z,a),v in y.items() if v)
    elec_ion=math.fsum(v*c._electron_ion(g,rs,xr,z) for (z,a),v in y.items() if v)
    electron=ye*c._electron_xc(g,theta)
    quantum=math.fsum(v*(c._HBAR*math.sqrt(4*math.pi*c.E_ESU**2*z*z*ne/(z*a*c.M_U_CGS))/(c.K_B_CGS*t))**2/24 for (z,a),v in y.items() if v)
    mixing=ni*c._mixing(g,[(z,v/ni) for (z,a),v in y.items() if v])
    return np.array([classical,elec_ion,electron,quantum,mixing]),rs,g,xr


def derivative(vals,h):
    return -math.fsum(w*(v-vals[0]) for w,v in zip((48,-36,16,-3),vals[1:]))/(12*h)


def step_record(root,r,t,y,p1,p2,h,prior_source,prior_candidate,h_index):
    source=[];cand=[];coord=[];source_old=[];candidate_old=[];same_coord_ei=[]
    for i in range(5):
        q=react(y,p1,p2,i*h)
        a,rs,g=source_components(root,r,t,q)
        b,crs,cg,cxr=candidate_components(r,t,q)
        native_old=float(excess_state(root/'excess',r,t,q)[0]);py_old=c._excess(r,t,q)
        if abs(math.fsum(a)-native_old)>1e-12 or abs(math.fsum(b)-py_old)>1e-12:raise ValueError('component sum does not reconstruct original excess')
        source.append(a);cand.append(b);source_old.append(native_old);candidate_old.append(py_old)
        # Existing candidate formula at the exact native coordinates only;
        # do not fit or replace any factor. Native FSCRliq8 XRS literal is
        # single precision 0.0140047 in the exact original source.
        native_xr=float(np.float32(.0140047))/rs
        same_coord_ei.append(math.fsum(v*c._electron_ion(g,rs,native_xr,z) for (z,_),v in q.items() if v))
        coord.append(dict(native_rs=rs,native_gamma=g,candidate_rs=crs,candidate_gamma=cg,candidate_xr=cxr,native_xr=native_xr))
    # Repeat original distinct native/candidate accumulation exactly.
    f=source_old
    sh=-(48*(f[1]-f[0])-36*(f[2]-f[0])+16*(f[3]-f[0])-3*(f[4]-f[0]))/(12*h)
    ch=derivative(candidate_old,h)
    if sh!=prior_source or ch!=prior_candidate:raise ValueError('original frozen pair derivative did not repeat')
    ns=[derivative(np.asarray(source)[:,j],h) for j in range(5)]
    py=[derivative(np.asarray(cand)[:,j],h) for j in range(5)]
    same=derivative(same_coord_ei,h)
    if abs(math.fsum(ns)-sh)>1e-7 or abs(math.fsum(py)-ch)>1e-7:raise ValueError('component derivative sum does not reconstruct old h')
    return dict(step=h,index=h_index,original_native_h=sh,original_candidate_h=ch,
                source_h=dict(zip(TERMS,ns)),candidate_h=dict(zip(TERMS,py)),candidate_minus_source=dict(zip(TERMS,[b-a for a,b in zip(ns,py)])),
                source_component_sum_delta=math.fsum(ns)-sh,candidate_component_sum_delta=math.fsum(py)-ch,
                source_state_terms=np.asarray(source).tolist(),candidate_state_terms=np.asarray(cand).tolist(),
                exact_source_coordinate_candidate_electron_ion_h=same,
                source_coordinate_formula_difference=same-ns[1],coordinate_only_difference=py[1]-same,
                coordinates=coord)


def run(profile,definition,rate,massfile,original,pc,compiler,compiler_arg,cc,report):
    previous=json.loads(authenticated(original,ORIGINAL_SHA))
    rows,t,r,_,_,_=inventory(profile,definition)
    _,n,m,_=raw_network(rate,massfile)
    prior=[a for a in previous['records'] if a['zone'] in ZONES and a['pair'] in PAIRS]
    if len(prior)!=6 or [a['zone'] for a in prior if not a['pc']['qualified']]!=[635,635]:raise ValueError('frozen original pair outcomes changed')
    results=[]
    with tempfile.TemporaryDirectory(prefix='pc-actual-components-') as temp:
        root=Path(temp);prepare_native(root,Path(pc),compiler,compiler_arg,cc)
        for a in prior:
            j=a['zone']-1;row=rows[j];x={s:float(row[q]) for s,q in zip(PARENTS,ARCHIVE)}
            _,y,*_=measured(x,n,m);p1=tuple(a['pair1']);p2=tuple(a['pair2'])
            steps=fixed_steps(y,p1,p2)
            if list(steps)!=a['pc']['steps']:raise ValueError('frozen perturbation width drift')
            entries=[step_record(root,float(r[j]),float(t[j]),y,p1,p2,step,a['pc']['native_h'][k],a['pc']['candidate_h'][k],k) for k,step in enumerate(steps)]
            h=entries[0]['original_candidate_h']-entries[0]['original_native_h']
            if (abs(h)<=1e-4)!=a['pc']['gates']['h']:raise ValueError('original pair h gate drift')
            results.append(dict(zone=j+1,pair=a['pair'],original_qualified=a['pc']['qualified'],original_h_difference=h,components=entries))
    result=dict(scope='observational component attribution; exact previous gate retained; no candidate source change',original_sha256=ORIGINAL_SHA,author_source_sha256=SOURCE_SHA256,compiler=subprocess.check_output([compiler,'--version'],text=True).splitlines()[0],results=results)
    Path(report).write_text(json.dumps(result,sort_keys=True,indent=2,allow_nan=False,default=scalar)+'\n')
    for q in results:print(q['zone'],q['pair'],q['original_h_difference'],q['components'][0]['candidate_minus_source'])


if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('profile','definition','rate','massfile','original','pc','compiler','report'):p.add_argument('--'+k,required=True)
    p.add_argument('--compiler-arg',action='append',default=[]);p.add_argument('--cc',default='gcc')
    run(**vars(p.parse_args()))
