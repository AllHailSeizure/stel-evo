"""Local hot fully ionized Coulomb Helmholtz research model.

Independent implementation of published equations (PC2013 Appendix A/B/C,
PC2009 addendum), not the author-code EOS. Explicit isotope/Y_i inventory,
classical ions with lowest Wigner correction, no ionization, photons opt-in.
No stellar-structure or nuclear rate route. Thermal U excludes rest/binding.
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit, roots_legendre

from .hydrogen import A,Z,Abundances,E_ESU
from .microphysics import K_B_CGS,M_U_CGS,C_CGS,A_RAD_CGS
from .ionization_reference import H_CGS,M_E_CGS

_HBAR=H_CGS/(2*math.pi)
_BOHR=_HBAR**2/(M_E_CGS*E_ESU**2)


def _domain(r,t):
    r,t=float(r),float(t)
    if not (math.isfinite(r) and math.isfinite(t) and 1<=r<=1000 and 5e6<=t<=4e7):
        raise ValueError('hot Coulomb research numerical domain 1..1000 g/cm3, 5..40 MK')
    return r,t


def _species(comp):
    if not isinstance(comp,Abundances):raise TypeError('explicit isotope composition required')
    return {(int(z),int(a)):float(y) for a,z,y in zip(A,Z,comp.Y) if y>0}|{(s.Z,s.A):s.Y for s in comp.spectators if s.Y>0}


def _validate_inventory(y):
    if (not y or any(type(z) is not int or type(a) is not int or not 1<=z<=min(a,26)
                     or not math.isfinite(v) or v<0 for (z,a),v in y.items())
            or abs(math.fsum(a*v for (_,a),v in y.items())-1)>1e-12):
        raise ValueError('invalid explicit baryonic inventory (charges 1..26)')
    ni=math.fsum(y.values());ye=math.fsum(z*v for (z,_),v in y.items())
    if ni<=0 or ye<=0:raise ValueError('invalid ion/electron inventory')
    return ni,ye


def _ocp(g):
    # PC2013 B.1, updated classical OCP coefficients; all g in hot research range.
    a1,a2,b1,b2,b3,b4=-.907347,.62849,.0045,170.,-8.4e-5,.0037
    a3=-math.sqrt(3)/2-a1/math.sqrt(a2)
    return (a1*(math.sqrt(g*(g+a2))-a2*math.asinh(math.sqrt(g/a2)))
            +2*a3*(math.sqrt(g)-math.atan(math.sqrt(g)))
            +b1*(g-b2*math.log1p(g/b2))+b3/2*math.log1p(g*g/b4))


def _electron_xc(g,theta):
    # PC2013 A.1, Ichimaru et al 1987 electron fluid fit.
    t2=theta**2;t4=t2*t2
    a=(9/(4*math.pi**2))**(1/3)*math.tanh(1/theta)*(.75+3.04363*t2-.09227*theta**3+1.7035*t4)/(1+8.31051*t2+5.1105*t4)
    croot=math.sqrt(theta)*math.tanh(1/math.sqrt(theta))
    b=(.341308+12.0708*t2+1.148889*t4)/(1+10.495346*t2+1.326623*t4)*croot
    d=(.614925+16.996055*t2+1.489056*t4)/(1+10.10935*t2+1.22184*t4)*croot
    f=(.539409+2.522206*t2+.178484*t4)/(1+2.555501*t2+.146319*t4)*theta*math.tanh(1/theta)
    gcoef=.872496+.025248*math.exp(-1/theta)
    aa=b-gcoef*d;bb=a-gcoef;cc=2-d*d/f;dd=math.sqrt(4*f-d*d)
    sg=math.sqrt(g)
    # Difference of arctangents via stable positive denominator identity.
    atan_delta=math.atan2(2*f*sg*dd,dd*dd+d*(2*f*sg+d))
    return (-gcoef*g-2*aa*sg/f+2*(d*bb+cc*aa)/(f*dd)*atan_delta
            -(bb/f-d*aa/f**2)*math.log1p(f*g+d*sg))


def _electron_ion(g,rs,xrel,z):
    # PC2013 C.1, electron polarization contribution.
    cdh=z/math.sqrt(3)*((1+z)**1.5-1-z**1.5)
    ctf=(18/175)*(12/math.pi)**(2/3)*z**(7/3)*(1-z**(-1/3)+.2*z**(-.5))
    a=1.11*z**.475;b=.2+.078*math.log(z)**2;nu=1.16+.08*math.log(z)
    ratio=z/rs
    g1=1+.78*math.sqrt(g/z)/(1+g*ratio**3)
    g2=1+(z-1)/9*(1+1/(.001*z*z+2*g))*rs**3/(1+6*rs*rs)
    h1=(1+xrel*xrel/5)/(1+.18*z**(-.25)*xrel+.37*z**(-.5)*xrel*xrel+xrel*xrel/5)
    return -g*(cdh*math.sqrt(g)+ctf*a*g**nu*g1*h1)/(1+(b*math.sqrt(g)+a*g2*g**nu/rs)/math.sqrt(1+xrel*xrel))


def _mixing(g,x):
    # PC2009 addendum Eq.9–12 / PC2013 Eq.34, polarizable electron correction.
    m=lambda p:math.fsum(w*z**p for z,w in x)
    z1,z2,z52,z53=m(1),m(2),m(2.5),m(5/3)
    # Equal-charge isotopes are physically one component here.
    variance=math.fsum(w*(z-z1)**2 for z,w in x)
    if variance==0:return 0.
    d=1+variance/z1**2
    # Stable denominator 1-alpha even near equal-charge limit.
    minusalpha=-math.expm1(-.2*math.log1p(variance/z1**2))
    alpha=1-minusalpha
    z321=math.fsum(w*z*(z+1)**1.5 for z,w in x)
    delta=(z321-(z2+z1)**1.5/math.sqrt(z1))/z52
    # At machine-roundoff trace proportions the correction magnitude tends
    # smoothly to < 1e-13. Fall back to the exact zero-variance limit only
    # when the term is below floating point roundoff on these moments.
    if abs(delta)<5e-15:return 0.
    a=(2.6*delta+14*delta**3)/minusalpha
    beta=1.5/alpha-1;b=.0117*d*d*a
    q=(g*z53)**alpha
    if a<0:raise ValueError('negative mixing fit coefficient')
    return g**1.5*z52/math.sqrt(3)*delta/((1+a*q)*(1+b*q)**beta)


def _excess(r,t,y):
    ni,ye=_validate_inventory(y)
    ne=r/M_U_CGS*ye
    rs=(3/(4*math.pi*ne))**(1/3)/_BOHR
    g=E_ESU**2/(_BOHR*rs*K_B_CGS*t)
    pf=_HBAR*(3*math.pi**2*ne)**(1/3);xr=pf/(M_E_CGS*C_CGS)
    tf=M_E_CGS*C_CGS**2/K_B_CGS*xr*xr/(math.sqrt(1+xr*xr)+1)
    theta=t/tf
    # Wigner-Kirkwood leading term only (PC2013 B.3); eta below .15.
    # No high-density quantum-liquid extrapolation; explicit max ion coupling.
    terms=[];etas=[];gs=[]
    for (z,a),v in y.items():
        if not v:continue
        gi=g*z**(5/3);eta=_HBAR*math.sqrt(4*math.pi*E_ESU**2*z*z*ne/(z*a*M_U_CGS))/(K_B_CGS*t)
        etas.append(eta);gs.append(gi)
        terms.append(v*(_ocp(gi)+_electron_ion(g,rs,xr,z)+eta*eta/24))
    if max(etas)>.15 or max(gs)>80 or xr>.2:
        raise ValueError('Coulomb research fit outside admitted coupling/quantum/relativity bounds')
    x=[(z,v/ni) for (z,_),v in y.items() if v]
    result=math.fsum(terms)+ye*_electron_xc(g,theta)+ni*_mixing(g,x)
    if not math.isfinite(result):raise ValueError('nonfinite excess free energy')
    return result


def excess_free_energy(r,t,composition):
    """Dimensionless F_ex/(N_b kT), exact declared isotope mixture."""
    r,t=_domain(r,t)
    return _excess(r,t,_species(composition))


# Fixed Gauss-Legendre quadrature on sqrt(kinetic energy/kT), eta in [-50,12].
# Full relativistic ideal-electron kinematics; no positron creation.
_z,_w=roots_legendre(192)
_z=(_z+1)*math.sqrt(12+80)/2;_w=_w*math.sqrt(12+80)/2
_z.setflags(write=False);_w.setflags(write=False)
_X=_z*_z;_WX=2*_w*_X/math.gamma(1.5)
_X.setflags(write=False);_WX.setflags(write=False)


def _electron_integrals(eta,t):
    if not -50<=eta<=12:raise ValueError('electron eta outside extended numerical bracket')
    tau=K_B_CGS*t/(M_E_CGS*C_CGS**2)
    w=tau*_X
    weight_n=(1+w)*np.sqrt(1+w/2)
    weight_p=(1+w/2)**1.5*(2/3)*_X
    weight_u=weight_n*_X
    # Derivatives of the relativistic phase-space factors at fixed eta.
    din=w*(1/(1+w)+.25/(1+w/2))
    dip=.75*w/(1+w/2)
    f=expit(eta-_X);df=f*expit(_X-eta)
    n=float(_WX@(weight_n*f));p=float(_WX@(weight_p*f));u=float(_WX@(weight_u*f))
    dn=float(_WX@(weight_n*df));du=float(_WX@(weight_u*df))
    nt=float(_WX@(weight_n*din*f));pt=float(_WX@(weight_p*dip*f));ut=float(_WX@(weight_u*din*f))
    return n,p,u,dn,du,nt,pt,ut


def _ideal_components(r,t,y):
    ni,ye=_validate_inventory(y);nb=r/M_U_CGS;ne=nb*ye
    s=2*(math.sqrt(2*math.pi*M_E_CGS*K_B_CGS*t)/H_CGS)**3
    target=ne/s
    def root(eta):return _electron_integrals(eta,t)[0]/target-1
    if root(-50)>=0 or root(12)<=0:raise ValueError('electron neutrality outside extended eta bracket')
    eta=brentq(root,-50,12,xtol=1e-13,rtol=1e-14)
    n,p,u,dn,du,nt,pt,ut=_electron_integrals(eta,t)
    if abs(n/target-1)>1e-10:raise ValueError('electron neutrality unresolved')
    kt=K_B_CGS*t
    # Number derivative at fixed density determines eta_T; electron pressure
    # derivative with respect to eta equals n*kT by the grand potential.
    eta_t=-(1.5*n+nt)/dn
    pe=kt*s*p;ue=kt*s*u
    pe_r=ne*kt*n/dn
    pe_t=kt*s*(2.5*p+pt+n*eta_t)
    cv_e=kt*s*(2.5*u+ut+du*eta_t)/(r*t)
    pi=nb*kt*ni
    fi=0.
    for (_,a),v in y.items():
        if not v:continue
        nn=nb*v;lam=H_CGS/math.sqrt(2*math.pi*a*M_U_CGS*kt)
        fugacity=nn*lam**3
        if fugacity>.01:raise ValueError('classical ion fugacity outside validated bounds')
        fi+=nn*kt*(math.log(fugacity)-1)
    free=(fi+ne*kt*eta-pe)/r
    energy=(1.5*pi+ue)/r
    return (pi+pe,energy,free,(energy-free)/t,1.5*pi/(r*t)+cv_e,
            pi+pe_r,pi+pe_t,eta)


def _excess_derivatives(r,t,y,step):
    # Fourth-order centered first/second and mixed partials in log coordinates.
    f0=_excess(r,t,y);h=step
    q={}
    for i in (-2,-1,0,1,2):
        for j in (-2,-1,0,1,2):
            q[i,j]=f0 if i==j==0 else _excess(r*math.exp(i*h),t*math.exp(j*h),y)
    c={-2:1,-1:-8,1:8,2:-1}
    fx=math.fsum(c[i]*(q[i,0]-f0) for i in c)/(12*h)
    fy=math.fsum(c[j]*(q[0,j]-f0) for j in c)/(12*h)
    fxx=math.fsum(w*(q[i,0]-f0) for i,w in ((-2,-1),(-1,16),(1,16),(2,-1)))/(12*h*h)
    fyy=math.fsum(w*(q[0,j]-f0) for j,w in ((-2,-1),(-1,16),(1,16),(2,-1)))/(12*h*h)
    fxy=math.fsum(c[i]*c[j]*(q[i,j]-q[i,0]-q[0,j]+f0) for i in c for j in c)/(144*h*h)
    return f0,fx,fy,fxx,fyy,fxy


@dataclass(frozen=True)
class HotCoulombState:
    density_cgs: float
    temperature_k: float
    radiation: bool
    pressure_cgs: float
    internal_energy_erg_g: float
    helmholtz_erg_g: float
    entropy_erg_g_k: float
    cv_erg_g_k: float
    chi_rho: float
    chi_t: float
    gamma1: float
    nabla_ad: float
    electron_eta: float
    excess_free_energy_per_baryon: float
    excess_pressure_per_baryon: float
    excess_energy_per_baryon: float


def evaluate_hot_coulomb(r,t,composition,*,radiation):
    """Bounded thermodynamic candidate, *local only*, fixed composition.

    Total pressure/energy/entropy/Cv and derivatives share one excess
    Helmholtz potential. Radiation separate; no nuclear binding or ionization.
    Relative electron ideal EOS integrals include exact relativistic motion.
    """
    r,t=_domain(r,t);y=_species(composition)
    if type(radiation) is not bool:raise ValueError('explicit radiation bool required')
    p,u,f,s,cv,pr,pt,eta=_ideal_components(r,t,y)
    f0,fx,fy,fxx,fyy,fxy=_excess_derivatives(r,t,y,.001)
    k=K_B_CGS/M_U_CGS;kt=k*t
    p+=r*kt*fx;u-=kt*fy;f+=kt*f0;s-=k*(f0+fy);cv-=k*(fy+fyy)
    pr+=r*kt*(fx+fxx);pt+=r*kt*(fx+fxy)
    if radiation:
        photon=A_RAD_CGS*t**4/3
        p+=photon;u+=3*photon/r;f-=photon/r;s+=4*photon/(r*t)
        cv+=12*photon/(r*t);pt+=4*photon
    if not all(math.isfinite(v) for v in (p,u,f,s,cv,pr,pt)) or min(p,u,cv,pr,pt)<=0:
        raise ValueError('unstable or nonfinite screened thermal state')
    xr,xt=pr/p,pt/p;g3=p*xt/(r*t*cv);g1=xr+xt*g3
    return HotCoulombState(r,t,radiation,p,u,f,s,cv,xr,xt,g1,g3/g1,eta,f0,fx,-fy)


def positive_pair_chemical_screen(r,t,composition,*,pair1,pair2,step=1e-7):
    """Local positive-ion chemical-potential excess from same Helmholtz model.

    Integer (Z,A) reactant pairs; compound Z/A added at fixed total baryons
    and charge. Not pep, capture, or an actual weak reaction product.
    """
    r,t=_domain(r,t);y=_species(composition)
    if type(pair1) is not tuple or type(pair2) is not tuple or len(pair1)!=2 or len(pair2)!=2:
        raise ValueError('explicit charged (Z,A) pairs required')
    if any(p not in y or y[p]<=0 for p in (pair1,pair2)):
        raise ValueError('diagnostic requires positive declared reactants')
    if not math.isfinite(step) or not 1e-9<=step<=1e-5:
        raise ValueError('pair derivative step outside numerical bounds')
    def f(d):
        q=dict(y)
        for p in (pair1,pair2):q[p]-=d
        out=tuple(a+b for a,b in zip(pair1,pair2));q[out]=q.get(out,0)+d
        return _excess(r,t,q)
    f0=f(0.)
    return -math.fsum(w*(f(i*step)-f0) for i,w in ((1,48),(2,-36),(3,16),(4,-3)))/(12*step)


def _maximum_density(t,y):
    # Fit cutoffs monotone in rho at fixed composition/T. Include the
    # actual worst derivative stencil corner rather than silently enlarging
    # its approximation domain, and leave minimal floating-point margin.
    _,ye=_validate_inventory(y)
    ne=ye/M_U_CGS;tt=t*math.exp(-.002);kt=K_B_CGS*tt
    ae=(3/(4*math.pi*ne))**(1/3);g=E_ESU**2/(ae*kt)
    xr=_HBAR*(3*math.pi**2*ne)**(1/3)/(M_E_CGS*C_CGS)
    gi=max(g*z**(5/3) for (z,_),v in y.items() if v>0)
    eta=max(_HBAR*math.sqrt(4*math.pi*E_ESU**2*z*ne/(a*M_U_CGS))/kt
            for (z,a),v in y.items() if v>0)
    margin=math.exp(-.002)*(1-2e-12)
    return min(1000.,margin*(80/gi)**3,margin*(.15/eta)**2,margin*(.2/xr)**3)


def invert_hot_coulomb_pressure(pressure_cgs,t,composition,*,radiation):
    """Invert fixed-composition pressure only in the bounded numerical domain."""
    p=float(pressure_cgs);t=float(t)
    if not math.isfinite(p) or p<=0:raise ValueError('positive finite pressure required')
    _domain(1.,t);y=_species(composition)
    rmax=_maximum_density(t,y)
    if rmax<=1:raise ValueError("empty admitted density bracket")
    def residual(logr):
        r=math.exp(logr)
        # Avoid floating endpoint drift from exp(log(1000)).
        r=min(rmax,max(1.,r))
        return evaluate_hot_coulomb(r,t,composition,radiation=radiation).pressure_cgs/p-1
    lo,hi=0.,math.log(rmax)
    a,b=residual(lo),residual(hi)
    if abs(a)<=2e-12:return 1.
    if abs(b)<=2e-12:return rmax
    if not a<0<b:raise ValueError('pressure outside hot Coulomb density bracket')
    return math.exp(brentq(residual,lo,hi,xtol=1e-12,rtol=1e-13))
