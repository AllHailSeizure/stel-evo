"""Optional native reference harness: compile two immutable upstream MESA files.

No upstream code stored in STEL-EVO. Test harness defines only the specific
screen_info fields, basic math and pre_z cube roots consumed by this routine.
No full MESA executable or screening implementation is emulated by the harness.
"""
import argparse
from dataclasses import asdict
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from stel_evo.hydrogen import Abundances,SpectatorIsotope
from stel_evo.screening_reference import mesa_2007_factor,mixed_pair_reference

COMMIT="c8c202662922a22b3efefa824473ad615c623afd"
SOURCES={"const/public/const_def.f90":"a709c4c5f757a0dc4cdc5451929ee566efc39d4b30be2f7d09c321e13cba827d",
         "rates/private/screen_chugunov.f90":"0ae97adff443cc034f38e410ddd6efc6f487a4e85cca8f17cb9af3c28fa8614d",
         "rates/test/test_output":"107c17cb2301f5910a50ab8c212c84ba5c256d359e586b7bf4865f1c561e7c7a"}

HARNESS='module math_lib\nuse const_def, only: dp, pi\nimplicit none\ncontains\npure real(dp) function pow(a,b)\nreal(dp),intent(in)::a,b\npow=a**b\nend function\npure real(dp) function cospi(a)\nreal(dp),intent(in)::a\ncospi=cos(pi*a)\nend function\npure real(dp) function sinpi(a)\nreal(dp),intent(in)::a\nsinpi=sin(pi*a)\nend function\nend module\nmodule math_def\nuse const_def, only: dp\nimplicit none\ntype z_cache\nreal(dp)::z1_3\nend type\ntype(z_cache)::pre_z(1:118)\nend module\nmodule rates_def\nuse const_def, only: dp\nimplicit none\ntype screen_info\nreal(dp)::den,temp,abar,zbar,rr,ntot,a_e\nend type\nend module\n'
DRIVER="program verify_screen\nuse const_def, only: dp, pi4, amu\nuse math_def\nuse rates_def\nuse screening_chugunov\nimplicit none\ntype(screen_info)::sc\nreal(dp)::z1,z2,a1,a2,screen,dt,dd\ninteger::i,ios,ierr\ndo i=1,118\npre_z(i)%z1_3=real(i,dp)**(1._dp/3._dp)\nend do\ndo\nread(*,*,iostat=ios) sc%temp,sc%den,sc%abar,sc%zbar,z1,z2,a1,a2\nif(ios<0) exit\nif(ios/=0) stop 1\nsc%rr=sc%den/sc%abar\nsc%ntot=sc%rr/amu\nsc%a_e=(3._dp/(pi4*sc%zbar*sc%ntot))**(1._dp/3._dp)\ncall eval_screen_chugunov(sc,z1,z2,a1,a2,screen,dt,dd,ierr)\nwrite(*,'(3ES26.17E3,I4)') screen,dt,dd,ierr\nend do\nend program\n"


def authenticated(mesa_root):
    result={}
    for path,digest in SOURCES.items():
        raw=subprocess.check_output(['git','-C',str(mesa_root),'cat-file','blob',f'{COMMIT}:{path}'],
                                    env={**os.environ,'GIT_NO_REPLACE_OBJECTS':'1'})
        if hashlib.sha256(raw).hexdigest()!=digest:
            raise ValueError(f'upstream exact-source hash mismatch: {path}')
        result[path]=raw
    return result


def compile_run(mesa_root,compiler,compiler_args,cc,states):
    sources=authenticated(mesa_root)
    with tempfile.TemporaryDirectory(prefix='screening-native-') as temp:
        root=Path(temp)
        for path,raw in sources.items():
            if path.endswith('.f90'):(root/Path(path).name).write_bytes(raw)
        (root/'harness.f90').write_text(HARNESS,encoding='ascii')
        (root/'driver.f90').write_text(DRIVER,encoding='ascii')
        subprocess.run([compiler,*compiler_args,'-O2','-ffree-line-length-none','-c','const_def.f90','harness.f90',
                        'screen_chugunov.f90','driver.f90'],cwd=root,check=True,timeout=90)
        # Use system GCC linker and Fortran runtime SONAME; avoids installing
        # compiler development files just to run this isolated ABI harness.
        subprocess.run([cc,'const_def.o','harness.o','screen_chugunov.o','driver.o','-l:libgfortran.so.5',
                        '-l:libquadmath.so.0','-lm','-o','screen'],cwd=root,check=True,timeout=90)
        inputs=''.join(f'{t:.17g} {r:.17g} {abar:.17g} {zbar:.17g} {z1} {z2} {a1} {a2}\n'
                       for r,t,abar,zbar,z1,z2,a1,a2 in states)
        out=subprocess.run([str(root/'screen')],input=inputs,text=True,capture_output=True,cwd=root,check=True,timeout=60)
    values=np.loadtxt(out.stdout.splitlines(),ndmin=2)
    if values.shape!=(len(states),4) or not np.isfinite(values).all() or np.any(values[:,3]!=0):
        raise ValueError('native source failed')
    return values[:,:3]


def fixture(h):
    return Abundances.from_mass_fractions({'p':h,'he4':.98-h,'c12':.006,'n14':.004,'o16':.006},
                spectators=(SpectatorIsotope('ne20',20,10,-7.04,.003,'manufactured control'),
                            SpectatorIsotope('fe56',56,26,-60.6,.001,'manufactured control')))


def moments(x):
    yi=math.fsum((*x.Y,*(s.Y for s in x.spectators)))
    return 1/yi,x.electron_fraction/yi


def numerical_derivative(fun,x):
    d=x*1e-4
    return (-fun(x+2*d)+8*fun(x+d)-8*fun(x-d)+fun(x-2*d))/(12*d)


def report(mesa_root,compiler,compiler_args,cc):
    states=[(10**4.5306372623742392,10**7.7110722845770692,4.0312406826287210,2.0156203413143605,2,6,4,12),
            (100,15e6,1,1,1,1,1,1)]
    mixture=[]
    for h in (.7,.5,.2,.05):
        x=fixture(h);abar,zbar=moments(x)
        for r in (1.,20.,100.,114.186,200.):
            for t in (5e6,14.6307e6,40e6):
                for z1,a1,z2,a2 in ((1,1,1,1),(1,1,6,12),(1,1,7,14),(1,1,8,16),(2,4,2,4)):
                    s=(r,t,abar,zbar,z1,z2,a1,a2)
                    states.append(s)
                    q=mixed_pair_reference(r,t,x,z1=z1,a1=a1,z2=z2,a2=a2)
                    mixture.append(dict(h=h,rho=r,t=t,pair=[z1,a1,z2,a2],**asdict(q)))
    native=compile_run(mesa_root,compiler,compiler_args,cc,states)
    errors=[];derivative_errors=[]
    for state,y in zip(states,native,strict=True):
        r,t,abar,zbar,z1,z2,*_=state
        def value(rr,tt):return mesa_2007_factor(rr,tt,abar,zbar,z1,z2)
        candidate=value(r,t)
        errors.append(abs(candidate/y[0]-1))
        dt=numerical_derivative(lambda tt:value(r,tt),t)
        dr=numerical_derivative(lambda rr:value(rr,t),r)
        derivative_errors.append(max(abs(dt-y[1])*t,abs(dr-y[2])*r)/y[0])
    for q,y in zip(mixture,native[2:],strict=True):q['native_mesa_factor']=float(y[0])
    golden=np.array([2.3827727933330571,-4.6135154522099626e-8,2.3297997100016832e-5])
    if max(errors)>2e-12 or max(derivative_errors)>2e-8 or np.max(np.abs(native[0]/golden-1))>2e-12:
        raise ValueError('independent native parity failed')
    return dict(scope='native exact subroutine with minimal test harness; not a full MESA build; mixed states manufactured',
                source_commit=COMMIT,source_sha256=SOURCES,compiler=subprocess.check_output([compiler,'--version'],text=True).splitlines()[0],
                native_states=len(states),max_relative_factor_error=max(errors),
                max_dimensionless_derivative_error=max(derivative_errors),golden_native=native[0].tolist(),
                pure_h_native_factor=float(native[1,0]),mixture=mixture,production_route=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('mesa_root',type=Path)
    parser.add_argument('--compiler',default='gfortran');parser.add_argument('--compiler-arg',action='append',default=[])
    parser.add_argument('--cc',default='gcc');parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    result=report(args.mesa_root,args.compiler,args.compiler_arg,args.cc)
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
