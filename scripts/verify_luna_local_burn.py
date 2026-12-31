"""Independent local mixed-source carbon-rate graph and energy-ledger audit."""
import argparse
from collections import Counter
from decimal import Decimal,localcontext
from importlib.resources import files
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from stel_evo.hydrogen import Abundances,REACTIONS,coefficients,evaluate,burn
from stel_evo.luna_carbon_rates import LunaCarbonRates

DATA=json.loads(files('stel_evo').joinpath('hydrogen_rates.json').read_text())
ISOS=DATA['isotopes'];RX=DATA['reactions'];NAMES=tuple(q['name'] for q in ISOS)
MOLAR=1.602176634e-6*6.02214076e23
A=np.array([q['A'] for q in ISOS]);Z=np.array([q['Z'] for q in ISOS])


def old_rate(r,t):
    with localcontext() as ctx:
        ctx.prec=50;v=Decimal(str(t))/Decimal(10**9);root=(v.ln()/3).exp()
        return float(sum((a+b/v+c/root+d*root+e*v+f*root**5+g*v.ln()).exp()
                         for a,b,c,d,e,f,g in ([Decimal(str(x)) for x in row['a']] for row in r['sets'])))


def source_interpolate(rows,t,band):
    """Independent monotone cubic Hermite formula on the published coordinates."""
    a=np.array(rows);j=('low','median','high').index(band)+1
    i=np.flatnonzero(a[:,0]==t)
    if len(i):return a[i[0],j]
    t9=a[:,0]/1e9;x=t9[::-1]**(-1/3);y=(np.log(a[:,j])+2/3*np.log(t9))[::-1]
    h=np.diff(x);d=np.diff(y)/h;m=np.zeros(len(y))
    for i in range(1,len(y)-1):
        if d[i-1]*d[i]>0:
            w1=2*h[i]+h[i-1];w2=h[i]+2*h[i-1];m[i]=(w1+w2)/(w1/d[i-1]+w2/d[i])
    def endpoint(h1,h2,d1,d2):
        v=((2*h1+h2)*d1-h1*d2)/(h1+h2)
        if v*d1<=0:return 0.
        if d1*d2<0 and abs(v)>3*abs(d1):return 3*d1
        return v
    m[0]=endpoint(h[0],h[1],d[0],d[1]);m[-1]=endpoint(h[-1],h[-2],d[-1],d[-2])
    q=(t/1e9)**(-1/3)
    if not x[0]<=q<=x[-1]:raise ValueError('oracle no extrapolation')
    i=min(len(h)-1,int(np.searchsorted(x,q)-1));s=(q-x[i])/h[i]
    val=(2*s**3-3*s*s+1)*y[i]+(s**3-2*s*s+s)*h[i]*m[i]+(-2*s**3+3*s*s)*y[i+1]+(s**3-s*s)*h[i]*m[i+1]
    return math.exp(val-2/3*math.log(t/1e9))


def oracle_graph(rho,y,rates):
    dydt=np.zeros(len(y));flux=[];gross=nu=pp=cno=0.
    masses={q['name']:q['atomic_mass_excess_mev'] for q in ISOS}
    ye=math.fsum(z*v for z,v in zip(Z,y))
    for r,k in zip(RX,rates):
        names=r['reactants'];f=k*rho**(len(names)-1)
        if r['weak']=='capture':f*=rho*ye
        for n in names:f*=y[NAMES.index(n)]
        for n,num in Counter(names).items():f/=math.factorial(num)
        flux.append(f)
        for n in names:dydt[NAMES.index(n)]-=f
        for n in r['products']:dydt[NAMES.index(n)]+=f
        q=math.fsum(masses[n] for n in names)-math.fsum(masses[n] for n in r['products'])
        neut=r['neutrino_mev'];gross+=f*q;nu+=f*neut
        if r['group']=='pp':pp+=f*(q-neut)
        else:cno+=f*(q-neut)
    return np.array(flux),dydt,np.array([gross,nu,pp,cno])


def verify_case(raw,artifact,t,dt,bands):
    table=LunaCarbonRates(artifact,c12_band=bands[0],c13_band=bands[1])
    comp=Abundances.from_mass_fractions({'p':.7,'he4':.28,'c12':.003,'c13':.002,'n14':.001,'o16':.014})
    rates=np.array([old_rate(r,t) for r in RX]);default=coefficients(t);changed=coefficients(t,luna_carbon=table)
    for name,band in zip(('c12p','c13p'),bands):rates[REACTIONS.index(name)]=source_interpolate(raw['tables'][name],t,band)
    changed_indices=[REACTIONS.index(n) for n in ('c12p','c13p')]
    keep=[j for j in range(len(RX)) if j not in changed_indices]
    if not np.array_equal(default[keep],changed[keep]):raise ValueError('unexpected frozen rate change')
    rate_error=float(np.max(np.abs(changed/rates-1)))
    f,dy,e=oracle_graph(100,comp.Y,rates)
    observed=evaluate(100,t,comp,screening='none',luna_carbon=table)
    err=lambda x,y,scale:float(np.max(np.abs(x-y)/np.maximum(np.abs(y),scale)))
    local_flux=err(observed.flux,f,1e-100);local_rhs=err(observed.dydt,dy,1e-25)
    def ode(_,state):
        _,dy,e=oracle_graph(100,state[:len(A)],rates)
        return np.r_[dy,e]
    oracle=solve_ivp(ode,(0,dt),np.r_[comp.Y,0.,0.,0.,0.],method='Radau',rtol=2e-11,atol=1e-24)
    if not oracle.success:raise ValueError('independent Radau step failed')
    end=oracle.y[:,-1];q=burn(100,t,comp,dt,screening='none',luna_carbon=table)
    old=burn(100,t,comp,dt,screening='none')
    ref_energy=end[-4:]*MOLAR
    observed_energy=np.array([q.gross_erg_g,q.reaction_neutrino_erg_g,q.pp_heat_erg_g,q.cno_heat_erg_g])
    yerr=err(q.abundances.Y,end[:len(A)],1e-16);eerr=err(observed_energy,ref_energy,1e-10)
    half=burn(100,t,comp,dt/2,screening='none',luna_carbon=table)
    resumed=burn(100,t,half.abundances,dt/2,screening='none',luna_carbon=table)
    restart=err(resumed.abundances.Y,q.abundances.Y,1e-16)
    if q.luna_carbon_sha256!=table.sha256 or q.luna_carbon_bands!=bands:raise ValueError('local source provenance lost')
    if max(rate_error,local_flux,local_rhs)>1e-5 or max(yerr,eerr,restart)>1e-4 or q.max_baryon_drift>1e-10 or q.energy_residual>1e-5:
        raise ValueError('independent local mixed-source numerical gate failed')
    return dict(t=t,rho=100.,duration=dt,bands=bands,rate_max_relative=rate_error,local_flux_relative=local_flux,local_rhs_scaled=local_rhs,
                final_y_scaled=yerr,integrated_energy_relative=eerr,restart_y_scaled=restart,baryon_drift=q.max_baryon_drift,mass_energy_residual=q.energy_residual,
                observed_energy_erg_g=observed_energy.tolist(),new_heat=q.heat_erg_g,old_heat=old.heat_erg_g,heat_relative=q.heat_erg_g/old.heat_erg_g-1,
                cno_heat_relative=q.cno_heat_erg_g/old.cno_heat_erg_g-1,carbon12_final=float(q.abundances.X[NAMES.index('c12')]),carbon13_final=float(q.abundances.X[NAMES.index('c13')]))


def report(artifact):
    raw=json.loads(artifact);cases=[]
    for t in (7e6,10.5e6,15e6,25e6,40e6):
        cases.append(verify_case(raw,artifact,t,1e11,('median','median')))
    for bands in (('low','high'),('high','low')):cases.append(verify_case(raw,artifact,15e6,1e11,bands))
    return dict(scope='local mixed-source bare rate verification, not full stellar evolution',source_sha256=raw['source_sha256'],cases=cases)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('table',type=Path);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    result=report(a.table.read_bytes());a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
