"""Independent n=3 manufactured gas-only interior/grey match reference.

No STEL-EVO or STEL-ATM imports. All dimensional constants, case parameters,
reference methods and acceptance settings are fixed before production solves.
This is not a real stellar model or atmosphere calibration.
"""
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp


CONSTANTS_ID = "stel-grey-cgs-2022-v1"
CONSTANTS = {"k_B":1.380649e-16,"m_u":1.66053906892e-24,"G":6.67430e-8,
             "c":2.99792458e10,"sigma_SB":5.670374419e-5}
LEGACY_M_U = 1.66053906660e-24
XI = 6.8
TAU = 10.0
RHO_C = 100.
T_C = 2e7
XYZ = (.70,.28,.02)
MU = 1/(2*XYZ[0]+.75*XYZ[1]+.5*XYZ[2])
XI_START = 1e-4
CASE_ID = "n3-xi6.8-tau10-constant-grey-manufactured-v1"
RUNS = (
    {"name":"base","center_fraction":1e-3,"tolerance":1e-7,"mesh_points":128,"points":501},
    {"name":"fine","center_fraction":1e-4,"tolerance":1e-10,"mesh_points":256,"points":1001},
    {"name":"perturbed","center_fraction":1e-4,"tolerance":1e-10,"mesh_points":256,"points":1001},
)
MAX_NODES = 10000
PERTURB = {"mass_g":1.01,"pressure_cgs":1.01,"luminosity_erg_s":.99,
           "temperature_k":.995}
REFERENCE_REL = 1e-9
PROFILE_REL = 1e-4
ENDPOINT_REL = 1e-6
MATCH_REL = 1e-10
MAX_GAMMA = .01
MAX_THICKNESS_R = .01
MAX_ATMOSPHERE_M = 1e-6


def _series(x):
    # Even-in-radius Lane-Emden series, m=-xi^2 theta'.
    x=np.asarray(x,dtype=float)
    theta=1-x*x/6+3*x**4/120-57*x**6/15120
    mass=x**3/3-3*x**5/30+57*x**7/2520
    return np.array([theta,mass])


def lane_emden(method):
    """Direct (theta, integrally enclosed mass) IVP, independent of BVP variables."""
    def rhs(x,y):
        theta,mass=y
        return [-mass/x**2, x*x*theta**3]
    result=solve_ivp(rhs,(XI_START,XI),_series(XI_START),method=method,
                     rtol=2e-13,atol=(1e-15,1e-19),dense_output=True)
    if not result.success:
        raise RuntimeError(result.message)
    if result.y[0,-1]<=0:
        raise ValueError("truncated reference outside positive Lane-Emden solution")

    def evaluate(x):
        r=np.asarray(x,dtype=float)
        if not np.all(np.isfinite(r)) or np.any(r<0) or np.any(r>XI):
            raise ValueError("reference coordinate outside frozen interval")
        flat=r.reshape(-1)
        y=np.empty((2,len(flat)))
        inner=flat<XI_START
        y[:,inner]=_series(flat[inner])
        if np.any(~inner):
            y[:,~inner]=result.sol(flat[~inner])
        return y.reshape((2,*r.shape))
    return evaluate


def geometry(ptop,teff,kappa,mass,radius,gravity):
    """Direct tau-space depth quadrature; no ATM production geometry imports."""
    def inverse_density(tau):
        T=teff*(.75*(tau+2/3))**.25
        P=ptop+gravity*tau/kappa
        return CONSTANTS["k_B"]*T/(MU*CONSTANTS["m_u"]*P*kappa)
    depth,error=quad(inverse_density,0.,TAU,epsabs=1e-4,epsrel=1e-11,limit=100)
    if error>1e-5*depth:
        raise ValueError("independent thickness quadrature failed")
    upper=4*math.pi*(radius+depth)**2*TAU/kappa
    return {"depth_cm":depth,"depth_over_R":depth/radius,"atm_mass_M":upper/mass}


def dimensions(evaluate):
    theta,m=map(float,evaluate(XI))
    P_C=RHO_C*CONSTANTS["k_B"]*T_C/(MU*CONSTANTS["m_u"])
    a=math.sqrt(4*P_C/(4*math.pi*CONSTANTS["G"]*RHO_C**2))
    R=a*XI
    M=4*math.pi*RHO_C*a**3*m
    P=P_C*theta**4
    T=T_C*theta
    rho=RHO_C*theta**3
    g=CONSTANTS["G"]*M/R**2
    Teff=T/(.75*(TAU+2/3))**.25
    F=CONSTANTS["sigma_SB"]*Teff**4
    L=4*math.pi*R**2*F
    epsilon=L/M
    # Uniform heating and constant opacity give nabla_rad=1/4.
    a_rad=4*CONSTANTS["sigma_SB"]/CONSTANTS["c"]
    kappa=4*math.pi*a_rad*CONSTANTS["c"]*CONSTANTS["G"]*T_C**4/(3*P_C*epsilon)
    ptop=P-g*TAU/kappa
    gamma=kappa*F/(CONSTANTS["c"]*g)
    if ptop<=0 or gamma>MAX_GAMMA:
        raise ValueError("reference violates atmospheric pressure or Gamma bound")
    geom=geometry(ptop,Teff,kappa,M,R,g)
    if geom["depth_over_R"]>MAX_THICKNESS_R or geom["atm_mass_M"]>MAX_ATMOSPHERE_M:
        raise ValueError("reference violates thin/light layer bound")
    return dict(theta=theta,dimensionless_mass=m,a=a,P_C=P_C,R=R,M=M,P=P,T=T,
                rho=rho,g=g,Teff=Teff,F=F,L=L,epsilon=epsilon,kappa=kappa,
                Ptop=ptop,Gamma=gamma,**geom)


def reference():
    first=lane_emden("DOP853")
    second=lane_emden("Radau")
    expected=dimensions(first)
    alternate=dimensions(second)
    comparison={k:abs(alternate[k]/expected[k]-1)
                for k in ("theta","dimensionless_mass")}
    if max(comparison.values())>REFERENCE_REL:
        raise ValueError("independent endpoint reference methods disagree")
    return first, expected, comparison


def profile(evaluate,ref,xi):
    theta,m=evaluate(xi)
    mass=4*math.pi*RHO_C*ref["a"]**3*m
    return {"radius_cm":ref["a"]*np.asarray(xi),"mass_g":mass,
            "pressure_cgs":ref["P_C"]*theta**4,"temperature_k":T_C*theta,
            "density_cgs":RHO_C*theta**3,"luminosity_erg_s":ref["epsilon"]*mass}


def report():
    _,expected,comparison=reference()
    return {"case":CASE_ID,"constants_id":CONSTANTS_ID,"constants_cgs":CONSTANTS,
            "xi":XI,"tau":TAU,"rho_c":RHO_C,"T_c":T_C,"XYZ":XYZ,"mu":MU,
            "runs":RUNS,"max_nodes":MAX_NODES,"perturb":PERTURB,
            "reference_endpoint":expected,"independent_relative_errors":comparison,
            "reference_recipe_sha256":hashlib.sha256(
                Path(__file__).read_text(encoding="utf-8").encode("utf-8")).hexdigest(),
            "gates":{"reference_endpoint":REFERENCE_REL,"profile":PROFILE_REL,
                     "fine_endpoint":ENDPOINT_REL,"match":MATCH_REL,"Gamma":MAX_GAMMA,
                     "thickness_R":MAX_THICKNESS_R,"atmosphere_mass_M":MAX_ATMOSPHERE_M}}


if __name__=="__main__":
    print(json.dumps(report(),indent=2,allow_nan=False))
