"""Independent hot truncated isentropic hydrostatic comparison, research only.

Candidate log-density DOP853 and actual native author EOS enthalpy Radau.
No MESA full-star track, nuclear burning, atmosphere or production routing.
"""
import argparse
import tempfile
import math,json
import numpy as np
from scipy.integrate import solve_ivp,quad
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
from stel_evo.coulomb_reference import evaluate_hot_coulomb,invert_hot_coulomb_pressure
from stel_evo.microphysics import G_CGS
from verify_pc_eos_reference import exact_density,composition,compile_drivers,SOURCE_SHA256
from pathlib import Path
H=.05; RC=564.157;TC=18.8223e6;RB=150.;RM=900.
comp,y=composition(H)

def candidate(r,t):
 q=evaluate_hot_coulomb(r,t,comp,radiation=False)
 return dict(pressure=q.pressure_cgs,energy=q.internal_energy_erg_g,entropy=q.entropy_erg_g_k,gamma1=q.gamma1)

def solve_temp(ev,r,s,tguess):
    t0=tguess*math.exp(-.2);t1=tguess*math.exp(.2)
    return math.exp(brentq(lambda v:ev(r,math.exp(v))['entropy']/s-1,math.log(t0),math.log(t1),xtol=5e-13,rtol=1e-13))

class Table:
 def __init__(self,ev,rb,tb,n,*,rho_max=RM):
    if type(n) is not int or n<8 or not 0<rb<rho_max or tb<=0:
      raise ValueError("invalid isentrope table bounds")
    self.rb=rb;self.tb=tb;self.n=n;self.rho_max=rho_max
    self.ss=ev(rb,tb)['entropy'];self.lrho=np.linspace(math.log(rb),math.log(rho_max),n)
    data=[]
    for l in self.lrho:
      r=math.exp(l);t=solve_temp(ev,r,self.ss,tb*(r/rb)**(2/3));q=ev(r,t);data.append((r,t,q['pressure'],q['energy'],q['entropy'],q['gamma1']))
    d=np.array(data);self.data=d
    if not np.isfinite(d).all() or np.any(d<=0) or np.any(np.diff(d[:,2])<=0):
      raise ValueError("nonmonotone/nonpositive isentrope table")
    self.lp=PchipInterpolator(self.lrho,np.log(d[:,2]),extrapolate=False);self.lt=PchipInterpolator(self.lrho,np.log(d[:,1]),extrapolate=False);self.lu=PchipInterpolator(self.lrho,np.log(d[:,3]),extrapolate=False);self.g=self.lp.derivative()
    hh=[0.]
    for a,b in zip(self.lrho[:-1],self.lrho[1:]):hh.append(hh[-1]+quad(lambda l:math.exp(float(self.lp(l))-l)*float(self.g(l)),a,b,epsabs=1.,epsrel=1e-10)[0])
    self.hh=PchipInterpolator(self.lrho,hh,extrapolate=False);self.lr_of_h=PchipInterpolator(hh,self.lrho,extrapolate=False)
    self.entropy_max_rel=max(abs(d[:,4]/self.ss-1))
    self.table_gamma_error=max(abs(np.array(self.g(self.lrho))/d[:,5]-1))
 def pressure(self,l):return math.exp(float(self.lp(l)))


def solve_candidate(tab,rc):
 if not tab.rb<rc<=tab.rho_max:raise ValueError("central density outside isentrope table")
 lrc=math.log(rc);pc=tab.pressure(lrc);gc=float(tab.g(lrc));rs=math.sqrt(pc/(4*math.pi*G_CGS*rc*rc));ms=4*math.pi*rc*rs**3
 us=math.exp(float(tab.lu(lrc)));lo=math.log(tab.rb/rc)
 def ode(x,y):
    u,v,e,w,j=y;lr=min(lrc,max(float(tab.lrho[0]),lrc+min(0.,max(lo,u))));p=tab.pressure(lr)/pc;r=math.exp(lr-lrc);g=float(tab.g(lr));u0=math.exp(float(tab.lu(lr)))/us
    return [-v*r/(x*x*g*p),x*x*r,x*x*r*u0,-v*x*r,x*x*p]
 def event(x,y):return y[0]-lo
 event.terminal=True;event.direction=-1
 x0=1e-5
 initial=[-x0*x0/(6*gc),x0**3/3,x0**3/3,-x0**5/15,x0**3/3]
 sol=solve_ivp(ode,(x0,30),initial,events=event,rtol=1e-10,atol=1e-12,method='DOP853',max_step=.05)
 if not sol.success or len(sol.t_events[0])!=1:raise RuntimeError('candidate shoot failed')
 x=sol.t_events[0][0];u,v,e,w,j=sol.y_events[0][0];return result(tab,rc,pc,rs,ms,us,x,v,e,w,j)


def solve_native(tab,rc):
 if not tab.rb<rc<=tab.rho_max:raise ValueError("central density outside isentrope table")
 lrc=math.log(rc);pc=tab.pressure(lrc);hc=float(tab.hh(lrc));rs=math.sqrt(hc/(4*math.pi*G_CGS*rc));ms=4*math.pi*rc*rs**3;us=math.exp(float(tab.lu(lrc)))
 def ode(x,y):
    h,v,e,w,j=y;lr=min(lrc,max(float(tab.lrho[0]),float(tab.lr_of_h(max(0.,min(1.,h))*hc))));p=tab.pressure(lr)/pc;r=math.exp(lr-lrc);u0=math.exp(float(tab.lu(lr)))/us
    return [-v/(x*x),x*x*r,x*x*r*u0,-v*x*r,x*x*p]
 def event(x,y):return y[0]
 event.terminal=True;event.direction=-1
 x0=1e-5
 initial=[1-x0*x0/6,x0**3/3,x0**3/3,-x0**5/15,x0**3/3]
 sol=solve_ivp(ode,(x0,30),initial,events=event,rtol=1e-10,atol=1e-12,method='Radau',max_step=.05)
 if not sol.success or len(sol.t_events[0])!=1:raise RuntimeError('native shoot failed')
 x=sol.t_events[0][0];h,v,e,w,j=sol.y_events[0][0];return result(tab,rc,pc,rs,ms,us,x,v,e,w,j)


def result(tab,rc,pc,rs,ms,us,x,v,e,w,j):
    R=rs*x;M=ms*v;U=ms*us*e;W=G_CGS*ms*ms/rs*w;integratedP=4*math.pi*pc*rs**3*j
    surface=4*math.pi*R**3*tab.pressure(math.log(tab.rb));virial=(3*integratedP+W-surface)/abs(W)
    return dict(central_density=rc,central_temperature=math.exp(float(tab.lt(math.log(rc)))),central_pressure=pc,mass=M,radius=R,thermal_energy=U,grav_energy=W,pressure_integral=integratedP,boundary_surface_term=surface,virial_residual=virial,entropy_relative_residual=tab.entropy_max_rel,table_gamma_relative=tab.table_gamma_error)


def match(tab,solver,target):
    lo,hi=math.log(tab.rb*1.25),math.log(tab.rho_max*.98)
    root=math.exp(brentq(lambda z:solver(tab,math.exp(z))['mass']/target-1,lo,hi,xtol=1e-11,rtol=1e-12))
    return solver(tab,root)


def run_sphere(exe):
    def native(r,t):return exact_density(exe,r,t,y)
    ss=native(RC,TC)['entropy'];tb=solve_temp(native,RB,ss,TC*(RB/RC)**(2/3));pb=native(RB,tb)['pressure'];rbc=invert_hot_coulomb_pressure(pb,tb,comp,radiation=False)
    tabs=[]
    for n in (32,64,128):
      print('table',n,flush=True);tabs.append((Table(native,RB,tb,n),Table(candidate,rbc,tb,n)))
    target=solve_native(tabs[-1][0],RC)['mass']
    rows=[]
    for native_tab,candidate_tab in tabs:
      n=native_tab.n;print('solve',n,flush=True);a=match(native_tab,solve_native,target);b=match(candidate_tab,solve_candidate,target)
      rows.append(dict(nodes=n,source=a,candidate=b,difference={k:b[k]/a[k]-1 for k in ('central_density','central_temperature','mass','radius','thermal_energy','grav_energy','pressure_integral')}))
      print(rows[-1],flush=True)
    out=dict(scope='manufactured uniform fully convective truncated hot sphere, no nuclear evolution',composition={str(k):v for k,v in y.items()},central_source_rho=RC,central_source_T=TC,source_boundary_density=RB,candidate_boundary_density=rbc,boundary_pressure=pb,boundary_temperature=tb,target_mass=target,results=rows)
    for row in rows:
      if max(abs(row[k]['mass']/target-1) for k in ('source','candidate'))>1e-8:
        raise ValueError('fixed mass match failed')
      if max(abs(row[k]['virial_residual']) for k in ('source','candidate'))>1e-6:
        raise ValueError('hydrostatic virial diagnostic failed')
      if max(abs(row[k]['entropy_relative_residual']) for k in ('source','candidate'))>1e-9:
        raise ValueError('isentropic reference table failed')
    keys=('central_density','central_temperature','radius','thermal_energy','grav_energy','pressure_integral')
    for side in ('source','candidate'):
      if max(abs(rows[-1][side][k]/rows[-2][side][k]-1) for k in keys)>1e-5:
        raise ValueError('density-table refinement failed')
    if max(abs(rows[-1]['difference'][k]) for k in keys)>1e-3:
        raise ValueError('local native source hydrostatic comparison failed')
    return out


def main(source,compiler,args,cc):
    with tempfile.TemporaryDirectory(prefix='hot-coulomb-sphere-') as temp:
        root=Path(temp);compile_drivers(root,source,compiler,args,cc)
        return dict(source_sha256=SOURCE_SHA256,**run_sphere(root/'total'))


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('source',type=Path)
    ap.add_argument('--compiler',default='gfortran');ap.add_argument('--compiler-arg',action='append',default=[])
    ap.add_argument('--cc',default='gcc');ap.add_argument('--output',type=Path,required=True);a=ap.parse_args()
    out=main(a.source,a.compiler,a.compiler_arg,a.cc)
    a.output.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n',encoding='utf-8')
