"""Bounded rectangular fixed-mixture potential diagnostic; not a production EOS."""
import math

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import quad

from .microphysics import positive
from .opal_eos_reference import OpalEosNode
from .opal_helmholtz import HelmholtzPoint, OpalHelmholtzCell


class OpalSharedAnchorPatch:
    """Integrate a C2 spline of P/(rho*T) in log density.

    A single low-density Cv spline and the low-temperature source energy
    and entropy constants define the thermal anchor for the whole patch.
    Unlike adjacent local cells, all internal seams share one potential.
    No independent stitching of patches or compositions, whole-patch
    stability certification, pressure inversion, or evolution coupling.
    """

    def __init__(self, nodes):
        nodes = tuple(nodes)
        if not nodes or any(not isinstance(n, OpalEosNode) for n in nodes):
            raise ValueError("OPAL nodes required")
        self.composition = nodes[0].composition
        if any(n.composition != self.composition for n in nodes):
            raise ValueError("identical source composition required")
        rs = sorted({positive(n.density_cgs, "density") for n in nodes})
        ts = sorted({positive(n.temperature_k, "temperature") for n in nodes})
        lookup = {(n.density_cgs, n.temperature_k): n for n in nodes}
        if (min(len(rs),len(ts)) < 4 or len(lookup) != len(nodes)
                or len(nodes) != len(rs)*len(ts)):
            raise ValueError("complete rectangular patch with >=4 nodes on both axes required")
        self.density_bounds = rs[0],rs[-1]
        self.temperature_bounds = ts[0],ts[-1]
        self._x = np.log(np.asarray(rs)/rs[0])
        self._y = np.log(np.asarray(ts)/ts[0])
        q = np.array([[positive(lookup[r,t].pressure_cgs,"pressure")/r/t
                      for t in ts] for r in rs])
        self._q = CubicSpline(self._x,q,axis=0,extrapolate=False)
        self._qi = self._q.antiderivative()
        self._cv = CubicSpline(self._y,[positive(lookup[rs[0],t].cv_erg_g_k,"Cv")
                                      for t in ts],extrapolate=False)
        self._cvi = self._cv.antiderivative()
        n0=lookup[rs[0],ts[0]]
        self._u0=n0.energy_erg_g
        self._s0=n0.entropy_erg_g_k
        if not math.isfinite(self._u0) or not math.isfinite(self._s0):
            raise ValueError("nonfinite thermal anchor")
        # Integrate each anchor interval separately using adaptive
        # quadrature. Cache cumulative values to avoid re-integrating a
        # long temperature axis per query. The integrand is a cubic times
        # an exponential and the independent manufactured tests verify it.
        self._thermal_integrals=[0.]
        for lo,hi in zip(self._y[:-1],self._y[1:]):
            self._thermal_integrals.append(self._thermal_integrals[-1]+self._thermal_integral(lo,hi))

    def _thermal_integral(self,lo,hi):
        return quad(lambda y:float(self._cv(y))*math.exp(y),lo,hi,
                    epsabs=0.,epsrel=1e-12)[0]

    def evaluate(self,density_cgs,temperature_k,*,include_radiation=False):
        r,t=positive(density_cgs,"density"),positive(temperature_k,"temperature")
        if not (self.density_bounds[0]<=r<=self.density_bounds[1]
                and self.temperature_bounds[0]<=t<=self.temperature_bounds[1]):
            raise ValueError("query outside shared-anchor patch")
        if type(include_radiation) is not bool:
            raise ValueError("include_radiation must be explicit boolean")
        x=math.log(r/self.density_bounds[0])
        y=math.log(t/self.temperature_bounds[0])
        # Exact axis endpoints: use the normalized construction coordinates
        # rather than potentially one ulp different scalar log values.
        x=float(np.clip(x,self._x[0],self._x[-1]))
        y=float(np.clip(y,self._y[0],self._y[-1]))
        q=CubicSpline(self._y,self._q(x),extrapolate=False)
        qx=CubicSpline(self._y,self._q(x,1),extrapolate=False)
        I=CubicSpline(self._y,self._qi(x)-self._qi(0.),extrapolate=False)
        cv0=self._cv(y)
        s0=self._s0+self._cvi(y)-self._cvi(0.)
        idx=min(len(self._y)-2,np.searchsorted(self._y,y,side="right")-1)
        u0=self._u0+self.temperature_bounds[0]*(self._thermal_integrals[idx]+
                                                self._thermal_integral(self._y[idx],y))
        # f = u_anchor - T*s_anchor + T*integral(q dx).
        f=u0-t*s0+t*I(y)
        fx=t*q(y)
        fy=-t*s0+t*(I(y)+I(y,1))
        fxx=t*qx(y)
        fxy=t*(q(y)+q(y,1))
        fyy=-t*(s0+cv0)+t*(I(y)+2*I(y,1)+I(y,2))
        d=np.array([f,fx,fy,fxx,fxy,fyy])
        # Direct cancellation-resistant gas outputs from the same potential.
        u=u0-t*I(y,1)
        s=s0-I(y)-I(y,1)
        cv=cv0-I(y,1)-I(y,2)
        if not np.all(np.isfinite(d)) or fx<=0 or fx+fxx<=0 or cv<=0:
            raise ValueError("unstable or nonfinite gas patch state")
        if include_radiation:
            rad=OpalHelmholtzCell._radiation(r,t)
            d+=rad
            u+=rad[0]-rad[2]
            s-=rad[2]/t
            cv+=(rad[2]-rad[5])/t
            f,fx,fy,fxx,fxy,fyy=d
        chir=(fx+fxx)/fx
        chit=fxy/fx
        gamma1=chir+chit**2*fx/(t*cv)
        ad=chit*fx/(gamma1*t*cv)
        vals=(r*fx,u,s,f,cv,(fx-fxy)/r,chir,chit,gamma1,ad)
        if (not np.all(np.isfinite(vals)) or gamma1<=0 or cv<=0
                or fx<=0 or fx+fxx<=0):
            raise ValueError("unstable or nonfinite derived patch state")
        return HelmholtzPoint(self.composition,r,t,*map(float,vals),include_radiation)
