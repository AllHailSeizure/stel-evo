"""Fixed-composition, cell-local Helmholtz reference built from OPAL nodes.

These are research interpolants, not the author OPAL evaluator or a production
stellar EOS. In the direct method, four supplied same-composition corners define a bicubic
potential in ln(rho), ln(T). First derivatives match pressure and entropy;
the mixed derivative matches chi_T. All thermodynamic outputs derive from
that one potential, not separately interpolated columns. Second derivatives
need not match the tabulated Cv/chi_rho or be continuous across cells.
The pressure-integrated alternative uses an integrated bicubic pressure field.
Use the authenticated exact-node reader for actual source data. The OPAL
composition/energy convention is retained, never relabeled.
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.optimize import brentq

from .microphysics import A_RAD_CGS, positive
from .opal_eos_reference import OpalEosNode, OpalEosComposition


# Values of cubic Hermite basis columns are ordered (f0, f1, f'0, f'1).
_H = np.array([[1., 0., 0., 0.], [0., 0., 1., 0.],
               [-3., 3., -2., -1.], [2., -2., 1., 1.]])


@dataclass(frozen=True)
class HelmholtzPoint:
    composition: OpalEosComposition
    density_cgs: float
    temperature_k: float
    pressure_cgs: float
    energy_erg_g: float
    entropy_erg_g_k: float
    free_energy_erg_g: float
    cv_erg_g_k: float
    denergy_drho: float
    chi_rho: float
    chi_t: float
    gamma1: float
    nabla_ad: float
    include_radiation: bool


class OpalHelmholtzCell:
    """Interpolate one prescribed complete rectangle at exact source X,Z.

    Reject other compositions, missing corners, outside-cell values and
    unstable evaluated states. No claim of global stability of an entire
    cell. No interpolation in composition or selection between cells.
    """

    def _setup(self, nodes):
        nodes = tuple(nodes)
        if len(nodes) != 4 or any(not isinstance(n, OpalEosNode) for n in nodes):
            raise ValueError("four OPAL EOS nodes required")
        self.composition = nodes[0].composition
        if any(n.composition != self.composition for n in nodes):
            raise ValueError("cell requires identical source composition")
        rho = sorted({positive(n.density_cgs, "density") for n in nodes})
        t = sorted({positive(n.temperature_k, "temperature") for n in nodes})
        lookup = {(n.density_cgs,n.temperature_k): n for n in nodes}
        if len(rho) != 2 or len(t) != 2 or len(lookup) != 4:
            raise ValueError("four distinct corners of a density-temperature rectangle required")
        self.density_bounds = tuple(rho)
        self.temperature_bounds = tuple(t)
        self._dx = math.log(rho[1]/rho[0])
        self._dy = math.log(t[1]/t[0])
        if not (math.isfinite(self._dx) and math.isfinite(self._dy)
                and self._dx > 0 and self._dy > 0):
            raise ValueError("unresolved cell coordinates")
        origin = lookup[rho[0],t[0]]
        self._u0 = origin.energy_erg_g
        self._s0 = origin.entropy_erg_g_k
        return rho,t,lookup

    def __init__(self,nodes):
        rho,t,lookup=self._setup(nodes)
        # Gauge f'=f-u0+T*s0. Keep f' local to avoid subtracting huge energy
        # and entropy offsets in the polynomial; restore u0,s0 on output.
        data = np.empty((4,4))
        for i, r in enumerate(rho):
            for j, temp in enumerate(t):
                n = lookup[r,temp]
                v = n.pressure_cgs/r
                data[i,j] = (n.energy_erg_g-self._u0)-temp*(n.entropy_erg_g_k-self._s0)
                data[i+2,j] = self._dx*v
                data[i,j+2] = -self._dy*temp*(n.entropy_erg_g_k-self._s0)
                data[i+2,j+2] = self._dx*self._dy*v*n.chi_t
                if n.pressure_cgs <= 0:
                    raise ValueError("nonpositive corner pressure")
        if not np.all(np.isfinite(data)):
            raise ValueError("nonfinite free-energy corner data")
        self._coeff = _H @ data @ _H.T
        if not np.all(np.isfinite(self._coeff)):
            raise ValueError("nonfinite Helmholtz polynomial")
        self._coeff.setflags(write=False)

    def _coords(self, rho, t):
        rho,t = positive(rho,"density"),positive(t,"temperature")
        if not (self.density_bounds[0] <= rho <= self.density_bounds[1]
                and self.temperature_bounds[0] <= t <= self.temperature_bounds[1]):
            raise ValueError("state outside exact Helmholtz cell")
        x=math.log(rho/self.density_bounds[0])/self._dx
        y=math.log(t/self.temperature_bounds[0])/self._dy
        return x,y

    def _derivatives(self,x,y):
        px=np.array([1.,x,x*x,x*x*x]); py=np.array([1.,y,y*y,y*y*y])
        dx=np.array([0.,1.,2*x,3*x*x])/self._dx
        dy=np.array([0.,1.,2*y,3*y*y])/self._dy
        ddx=np.array([0.,0.,2.,6*x])/self._dx**2
        ddy=np.array([0.,0.,2.,6*y])/self._dy**2
        a=self._coeff
        return np.array([px@a@py, dx@a@py, px@a@dy,
                         ddx@a@py, dx@a@dy, px@a@ddy])

    @staticmethod
    def _radiation(rho,t):
        # f_photon=-a*T^4/(3*rho) in erg/g (LTE), exact derivatives
        # in log coordinates of the SAME potential; never double-add.
        f=-A_RAD_CGS*t**4/(3*rho)
        return f*np.array([1.,-1.,4.,1.,-4.,16.])

    def evaluate(self, density_cgs, temperature_k, *, include_radiation=False):
        r,t=float(density_cgs),float(temperature_k)
        x,y=self._coords(r,t)
        if type(include_radiation) is not bool:
            raise ValueError("include_radiation must be explicit boolean")
        d=self._derivatives(x,y)
        # Adding photons must not hide a nonphysical gas interpolant.
        if not np.all(np.isfinite(d)) or d[1]<=0 or d[1]+d[3]<=0 or d[2]-d[5]<=0:
            raise ValueError("unstable or nonfinite gas Helmholtz state")
        if include_radiation:
            d+=self._radiation(r,t)
        f,fx,fy,fxx,fxy,fyy=d
        p=r*fx
        cv=(fy-fyy)/t
        if not np.all(np.isfinite(d)) or p<=0 or cv<=0 or fx+fxx<=0:
            raise ValueError("unstable or nonfinite Helmholtz state")
        chir=(fx+fxx)/fx
        chit=fxy/fx
        gamma1=chir+chit**2*fx/(t*cv)
        ad=chit*fx/(gamma1*t*cv)
        vals=(p,self._u0+f-fy,self._s0-fy/t,
              self._u0-t*self._s0+f,cv,(fx-fxy)/r,chir,chit,gamma1,ad)
        if not np.all(np.isfinite(vals)) or gamma1<=0:
            raise ValueError("unstable or nonfinite derived Helmholtz state")
        return HelmholtzPoint(self.composition,r,t,*map(float,vals),bool(include_radiation))

    def _pressure_derivative_coefficients(self,y):
        a=self._coeff@np.array([1.,y,y*y,y*y*y])
        return np.array([a[1]/self._dx+2*a[2]/self._dx**2,
                         2*a[2]/self._dx+6*a[3]/self._dx**2,3*a[3]/self._dx])

    def invert_pressure(self, pressure_cgs, temperature_k, *, include_radiation=False):
        """Invert within this cell only; prove monotone pressure on isotherm.

        For fixed y, f_x+f_xx is polynomial in normalized x.
        Its minimum on [0,1] is checked at both ends and interior stationary points.
        The photon pressure is density-independent at fixed T. This is a
        polynomial monotonicity check in binary64, not interval arithmetic.
        """
        p,t=positive(pressure_cgs,"pressure"),positive(temperature_k,"temperature")
        _,y=self._coords(self.density_bounds[0],t)
        if type(include_radiation) is not bool:
            raise ValueError("include_radiation must be explicit boolean")
        # Preserve the existing gas+radiation EOS inversion conditioning
        # guard: near-cancellation leaves unresolved density.
        if include_radiation and (p-A_RAD_CGS*t**4/3)/p<1e-8:
            raise ValueError("radiation pressure leaves unresolved or nonpositive gas pressure")
        q=self._pressure_derivative_coefficients(y)
        if not np.all(np.isfinite(q)):
            raise ValueError("nonfinite isotherm pressure derivative")
        probes=[0.,1.]
        for v in np.polynomial.polynomial.polyroots(np.polynomial.polynomial.polyder(q)):
            if v.imag==0 and 0<v.real<1:
                probes.append(float(v.real))
        if min(np.polynomial.polynomial.polyval(probes,q))<=0:
            raise ValueError("pressure not strictly increasing throughout cell isotherm")
        def density(x):
            if x==0:
                return self.density_bounds[0]
            if x==1:
                return self.density_bounds[1]
            return self.density_bounds[0]*math.exp(x*self._dx)

        def residual(x):
            rho=density(x)
            fx=self._derivatives(x,y)[1]
            if include_radiation:
                fx+=self._radiation(rho,t)[1]
            return rho*fx-p

        low,high=residual(0.),residual(1.)
        if not (math.isfinite(low) and math.isfinite(high) and low<=0<=high):
            raise ValueError("pressure outside cell bracket")
        x=brentq(residual,0.,1.,xtol=1e-14)
        return self.evaluate(density(x),t,include_radiation=include_radiation)


class OpalPressureIntegratedCell(OpalHelmholtzCell):
    """Local alternative potential, anchored in pressure and Cv derivatives.

    Fit v=P/rho bicubically using exact P, chi_rho, chi_T corners. Estimate
    its mixed derivative by averaging two independent face secants. At the
    low-density isochor interpolate Cv linearly in ln(T) and integrate
    du=Cv dT and ds=Cv dT/T from the low-T corner. Integrate v in ln(rho)
    to reconstruct the potential on the rest of the cell. Unlike direct
    interpolation of rounded u-Ts, only a single source energy and entropy
    offset is used. Both methods preserve thermodynamic identities locally.
    Adjacent cells may have different thermal anchors and discontinuities;
    this is a diagnostic, not a global or composition-changing EOS.
    """

    def __init__(self,nodes):
        rho,t,lookup=self._setup(nodes)
        v, vx, vy = [np.empty((2,2)) for _ in range(3)]
        for i,r in enumerate(rho):
            for j,temp in enumerate(t):
                n=lookup[r,temp]
                v[i,j]=n.pressure_cgs/r
                vx[i,j]=v[i,j]*(n.chi_rho-1)
                vy[i,j]=v[i,j]*n.chi_t
        if np.any(v<=0) or not np.all(np.isfinite([v,vx,vy])):
            raise ValueError("invalid pressure derivative corners")
        # Average the two cross-derivative estimates based on independently
        # supplied pressure slopes. No calibration to an interior point.
        vxy=.5*((vx[:,1]-vx[:,0])[:,None]/self._dy +
                (vy[1,:]-vy[0,:])[None,:]/self._dx)
        data=np.block([[v,self._dy*vy],[self._dx*vx,self._dx*self._dy*vxy]])
        self._coeff=_H@data@_H.T
        self._coeff.setflags(write=False)
        self._cv0=positive(lookup[rho[0],t[0]].cv_erg_g_k,"anchor Cv")
        self._cv_slope=(positive(lookup[rho[0],t[1]].cv_erg_g_k,"anchor Cv")-self._cv0)/self._dy
        if not np.all(np.isfinite(self._coeff)) or not math.isfinite(self._cv_slope):
            raise ValueError("nonfinite integrated Helmholtz polynomial")

    def _pressure_derivative_coefficients(self,y):
        v=self._coeff@np.array([1.,y,y*y,y*y*y])
        return v+np.r_[np.polynomial.polynomial.polyder(v)/self._dx,0.]

    def _derivatives(self,x,y):
        a=self._coeff
        px=np.array([1.,x,x*x,x*x*x]); py=np.array([1.,y,y*y,y*y*y])
        dx=np.array([0.,1.,2*x,3*x*x])/self._dx
        dy=np.array([0.,1.,2*y,3*y*y])/self._dy
        ddy=np.array([0.,0.,2.,6*y])/self._dy**2
        integ=self._dx*np.array([x,x*x/2,x*x*x/3,x*x*x*x/4])
        ly=y*self._dy
        temp=self.temperature_bounds[0]*math.exp(ly)
        cv=self._cv0+self._cv_slope*ly
        # Exact thermal anchor integrals; y*exp(y)-expm1(y) is O(y²).
        delta=math.expm1(ly)
        moment=ly*math.exp(ly)-delta if ly>=1e-4 else sum(
            (k-1)*ly**k/math.factorial(k) for k in range(2,7))
        u=self.temperature_bounds[0]*(self._cv0*delta+self._cv_slope*moment)
        entropy=self._cv0*ly+.5*self._cv_slope*ly**2
        return np.array([u-temp*entropy+integ@a@py, px@a@py,
                         -temp*entropy+integ@a@dy, dx@a@py,
                         px@a@dy,-temp*(entropy+cv)+integ@a@ddy])
