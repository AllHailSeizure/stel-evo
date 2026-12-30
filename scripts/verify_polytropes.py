"""Frozen verification cases for M1. Run against the installed distribution."""
import math
import numpy as np
from stel_evo.polytropes import solve, physical_profile, G_CGS
from lane_emden_reference import surface_reference, integrate_reference


def measure():
    report={}
    for n in (0,1,5):
        rows=[]
        for tol, center in [(1e-6,.001),(1e-8,.001),(1e-10,.001),(1e-10,.01),(1e-10,.0001)]:
            s=solve(n, points=101, rtol=tol, center=center)
            x=s.xi
            if n==0:
                t=1-x*x/6
                radius=math.sqrt(6)
                mu=radius**3/3
            elif n==1:
                t=np.sinc(x/math.pi)
                radius=math.pi
                mu=math.pi
            else:
                t=(1+x*x/3)**(-.5)
                radius=mu=None
                assert s.status=="truncated"
            row={"rtol":tol,"center":center,"profile":float(np.max(np.abs(s.theta-t)))}
            if radius:
                assert s.status=="surface"
                row.update(radius=abs(x[-1]/radius-1),mass=abs(s.mu[-1]/mu-1))
            rows.append(row)
        for row in rows[2:]:
            assert max(row[k] for k in row if k not in ("rtol","center"))<=1e-7
        reference=[]
        for h in (.004,.002,.001):
            profile, found=integrate_reference(n,h)
            xr,tr,vr=np.asarray(profile).T
            exact=1-xr*xr/6 if n==0 else (np.sinc(xr/math.pi) if n==1 else (1+xr*xr/3)**(-.5))
            error=float(np.max(abs(tr-exact)))
            assert found==(n!=5)
            reference.append(error)
        assert reference[-1]<=1e-6
        report[str(n)]={"production":rows,"independent_profile_errors":reference}
    for n in (1.5,3):
        refs=[surface_reference(n,h) for h in (.004,.002,.001)]
        fine=np.array(refs[-1])
        ref_error=float(np.max(np.abs(np.array(refs[-2])/fine-1)))
        assert ref_error<=1e-6
        rows=[]
        for tol in (1e-6,1e-8,1e-10):
            s=solve(n,rtol=tol)
            assert s.status=="surface"
            rows.append(float(np.max(np.abs(np.array([s.xi[-1],s.mu[-1]])/fine-1))))
        assert rows[-1]<=1e-6
        # Refinement either reduces discrepancy or reaches the independently
        # measured reference uncertainty floor.
        assert rows[-1] <= max(rows[0],ref_error)
        report[str(n)]={"reference":refs,"reference_relative_refinement":ref_error,"production_errors":rows}
    K=1e13
    rho=10.
    s=solve(1,points=4001)
    p=physical_profile(s,K,rho)
    a=math.sqrt(K/(2*math.pi*G_CGS))
    expected_r=math.pi*a
    expected_m=4*math.pi**2*a**3*rho
    radius_error=abs(p.radius_cm[-1]/expected_r-1)
    mass_error=abs(p.mass_g[-1]/expected_m-1)
    assert max(radius_error,mass_error)<=1e-7
    f=4*math.pi*p.radius_cm**2*p.density_cgs
    integrated=np.sum((f[1:]+f[:-1])*np.diff(p.radius_cm)/2)
    quadrature_error=abs(integrated/p.mass_g[-1]-1)
    assert quadrature_error<=1e-4
    slope=np.gradient(p.pressure_cgs,p.radius_cm)
    interior=(s.xi>=.05*s.xi[-1]) & (s.xi<=.95*s.xi[-1])
    residual=float(np.max(np.abs(slope[interior]/(-p.density_cgs*p.gravity_cgs)[interior]-1)))
    assert residual<=1e-3
    # n=0 uniform density: independent analytic mass and pressure difference.
    u=solve(0,points=4001)
    r=u.xi/u.xi[-1]*expected_r
    m=4*math.pi*rho*(expected_r/u.xi[-1])**3*u.mu
    expected_m_uniform=4*math.pi*rho*r**3/3
    mass_uniform=float(np.max(abs(m-expected_m_uniform))/expected_m_uniform[-1])
    # hydrostatic pressure from numerical integral of rho*g (inward from surface)
    integrand=np.divide(G_CGS*rho*m,r*r,out=np.zeros_like(r),where=r>0)
    dp=(integrand[1:]+integrand[:-1])*np.diff(r)/2
    pressure=np.r_[np.cumsum(dp[::-1])[::-1],0.]
    expected_p=2*math.pi*G_CGS*rho**2*(expected_r**2-r*r)/3
    pressure_uniform=float(np.max(abs(pressure-expected_p))/expected_p[0])
    assert max(mass_uniform,pressure_uniform)<=1e-7
    # n=3 mass independent of central density, radii change.
    s3=solve(3)
    p3=physical_profile(s3,K,rho)
    q3=physical_profile(s3,K,rho*8)
    degeneracy=abs(p3.mass_g[-1]/q3.mass_g[-1]-1)
    scaling=abs(p3.radius_cm[-1]/q3.radius_cm[-1]/2-1)
    assert max(degeneracy,scaling)<=1e-12
    assert p.mass_g[0]==0 and np.all(np.diff(p.mass_g)>=0)
    report["physical"]={"radius":radius_error,"mass":mass_error,"mass_quadrature":quadrature_error,"hydrostatic":residual,"uniform_mass":mass_uniform,"uniform_pressure":pressure_uniform,"n3_mass":degeneracy,"n3_radius_scaling":scaling}
    return report


if __name__=="__main__":
    import argparse
    import json
    from pathlib import Path
    parser=argparse.ArgumentParser()
    parser.add_argument("--plot", type=Path, help="write profile comparison SVG")
    args=parser.parse_args()
    print(json.dumps(measure(),indent=2))
    if args.plot:
        colors=["#c43b45","#d08b31","#229c83","#3260ac","#744eb0"]
        lines=['<svg xmlns="http://www.w3.org/2000/svg" width="800" height="500" viewBox="0 0 800 500">','<rect width="800" height="500" fill="white"/>','<text x="70" y="35" font-size="22">Lane-Emden static equilibrium: dimensionless profiles</text>','<path d="M 70 70 V 425 H 750" fill="none" stroke="black"/>','<text x="388" y="466">xi</text>','<text x="12" y="66">theta</text>']
        for i in range(11):
            x=70+68*i
            lines.append(f'<text x="{x}" y="445" font-size="12">{i}</text>')
        for i in range(6):
            y=425-71*i
            lines.append(f'<text x="35" y="{y}" font-size="12">{i/5:.1f}</text>')
        for i,n in enumerate((0,1,1.5,3,5)):
            sol=solve(n)
            c=colors[i]
            pts=" ".join(f"{70+68*x:.2f},{425-355*y:.2f}" for x,y in zip(sol.xi,sol.theta))
            lines.append(f'<polyline points="{pts}" fill="none" stroke="{c}" stroke-width="2"/>')
            reference,_=integrate_reference(n,.001)
            xr,tr,_=np.asarray(reference).T
            for x,y in zip(xr[::250],tr[::250]):
                lines.append(f'<circle cx="{70+68*x:.2f}" cy="{425-355*y:.2f}" r="2" fill="{c}"/>')
            lines.append(f'<text x="620" y="{85+20*i}" fill="{c}" font-size="15">n={n}</text>')
        lines.append('<text x="70" y="485" font-size="12">Solid: adaptive mass formulation; dots: independent fixed-step second-order equation. n=5 truncated at xi=10.</text></svg>')
        args.plot.write_text("\n".join(lines),encoding="utf-8")
