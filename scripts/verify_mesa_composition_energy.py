"""Frozen, source-defined H→He composition-energy derivative; no evolution route."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import subprocess
import numpy as np
from stel_evo.mesa_core_reference import (MesaCoreComposition,CONVENTION,required_stencil,_spline)
from stel_evo.freeeos_mapping import FrozenFreeEosMixture,ATOMIC_MASS_U
from stel_evo.hydrogen import SPECIES,MASS_EXCESS,REACTIONS,Q_MEV,NU_MEV,MEV_PER_MOL
from stel_evo.microphysics import C_CGS
from verify_mesa_finite_core import Profile,source_grid,GRID_SHA,ZONES_SHA,maxabs
from verify_mesa_core_profile import (PROFILE_SHA,PROBE_SHA,verify_versions,physical_abundance)
from verify_mesa_builder_constraints import (ARCHIVE_SHA256,MASS_SHA,authenticate,builder_mix)
from verify_freeeos_reference import identity

SOURCE_PINS={
    'star/private/eps_grav.f90':'9f76d4460b067e0dd485628664cf5d63afc6ea4bee52287a5c967d611be89726',
    'star/defaults/controls.defaults':'4f78755140a6156b71c787a63f45cafbe6f3bb50daf5959c70704a8e4fedc4a5',
}
AUTHOR_PINS={
    'include/ionization.h':'4ca51bd306ca6e1680c10aa0e240400b90ddde9909dfa1396726b1aa80ad06e9',
    'include/constants.h':'65968a6fade0336e16be98ebaf63e603f8e1d16d9ce022dc7f5b6f9b5484287e',
    'src/free_eos_detailed.f':'c450939a506fda15bd62fd2f42c113ffcff63dc70fada7015fdb4cc0a63222d3',
    'src/fermi_dirac.f':'4f6b9cc7d350ec058635d9ebf6e5e18f06371775d6a13c7a8c1ef94604a3019f',
}
STEPS=(1e-4,5e-5,2.5e-5)
ADMISSION={
    1e-4:(158,'3bfb978d549dd10e8601a13dd432b010e813ca363998aa346e32f2ea7f0be0bc'),
    5e-5:(164,'5c7481d80388db2942191eaeb3b3f37c388aae0557d71d3f0fbc5425630abbb9'),
    2.5e-5:(171,'b0194b820918fa1caf8993bdb6d9a368aa75c8d0c28d0aa7c57d73fcbfa7d37c'),
}
# FreeEOS original author units/constants, not modern substitutions.
H2_GAUGE_PER_MOL=.5*6.6260693e-27*2.99792458e10*6.0221415e23*3.61183e4
DX_MASS_FACTOR=ATOMIC_MASS_U[SPECIES.index('p')]-ATOMIC_MASS_U[SPECIES.index('he4')]/4
FD_TOL=1e-5
ANALYTIC_TOL=1e-6
TABLE_NATIVE_TOL=1e-3
ILLUSTRATIVE_DT=1e12


def source_derivative_weights(X,weights):
    """Independent product-rule derivative of original blended quadratics."""
    nodes=np.array([n/10 for _,n,_ in weights[:4]])
    h=nodes[2]-nodes[1];c=(X-nodes[1])/h
    if not 0<=c<=1:raise ValueError('composition interval')
    def lagrange(a):
        val=[];der=[]
        for i,x in enumerate(a):
            others=[y for j,y in enumerate(a) if j!=i];den=math.prod(x-y for y in others)
            val.append(math.prod(X-y for y in others)/den)
            der.append(sum(math.prod(X-y for k,y in enumerate(others) if k!=j) for j in range(len(others)))/den)
        return np.array(val),np.array(der)
    a,da=lagrange(nodes[:3]);b,db=lagrange(nodes[1:]);a=np.r_[a,0.];b=np.r_[0.,b];da=np.r_[da,0.];db=np.r_[0.,db]
    val=(1-c)*a+c*b;der=(1-c)*da+c*db+(b-a)/h
    out=[]
    for offset in (0,4):
        zweight=math.fsum(w for _,_,w in weights[offset:offset+4]);observed=np.array([w for _,_,w in weights[offset:offset+4]])
        if maxabs(observed-zweight*val)>1e-12:raise ValueError('independent composition weight parity failed')
        out.extend(zweight*der)
    out=np.asarray(out)
    if abs(math.fsum(out))>1e-12:raise ValueError('composition derivative weights do not sum to zero')
    return out


def analytic_energy(ref,rho,temp,c):
    q,t,qi,ti,weights=required_stencil(rho,temp,c);dw=source_derivative_weights(c.X,weights);logs=[]
    for z,x,_ in weights:
        arr=np.asarray([[ref._nodes[(z,x,i,j)] for j in ti] for i in qi]);v,_,_=_spline(q,t,qi,ti,arr);logs.append(float(v[1]))
    loge=math.fsum(v*w for v,(_,_,w) in zip(logs,weights));e=math.exp(loge)
    # Center logs before weighted derivative to avoid subtracting common large scale.
    dlog=math.fsum((v-logs[0])*w for v,w in zip(logs,dw));return e,e*dlog


def offset_physical(xh):return H2_GAUGE_PER_MOL*xh # Y_H1=X_H1/A_H1, A_H1=1

def offset_numerical(xh,mass_h):return H2_GAUGE_PER_MOL*xh/mass_h

def source_chain_derivative(C,e,dloge_rho,de_x):
    return C*de_x+DX_MASS_FACTOR*(e+dloge_rho)


def rel(a,b):return abs(a-b)/max(abs(a),abs(b),1.)

def signed(a,b):return (a-b)/max(abs(b),1.)

def interval(values):
    a=np.asarray(values,dtype=float)
    if not a.size or not np.isfinite(a).all():raise ValueError('empty/nonfinite comparison')
    return [float(a.min()),float(a.max())]


def admitted(p,ref):
    result={};excluded={}
    for dx in STEPS:
        selected=[];bad=[]
        for i,(row,c) in enumerate(zip(p.rows,p.comp)):
            try:
                for s in (-1,1):
                    cp=MesaCoreComposition(c.X+s*dx,c.Z,CONVENTION);_,_,qi,ti,w=required_stencil(10**row['logRho'],row['temperature'],cp)
                    if any((z,x,a,b) not in ref._nodes for z,x,_ in w for a in qi for b in ti):raise ValueError('missing existing source grid node')
                selected.append(i)
            except ValueError as exc:bad.append((int(row['zone']),str(exc)))
        ids=','.join(str(int(p.rows[i]['zone'])) for i in selected);actual=(len(selected),sha256(ids.encode()).hexdigest())
        if actual!=ADMISSION[dx]:raise ValueError('frozen composition eligibility changed')
        result[dx]=selected;excluded[dx]=bad
    return result,excluded


def physical(row,dx,mass_table):
    r=row.copy();r['h1']+=dx;r['he4']-=dx
    if min(r['h1'],r['he4'])<0:raise ValueError('negative isotope fraction')
    return FrozenFreeEosMixture(physical_abundance(r,mass_table))


def numerical_eps(c,dx,f,w):
    x=c.X+dx;return np.r_[x,1-x-c.Z,c.Z*f]/w


def native_states(driver,requests):
    """Original author executable, independent diverse composition/state batches."""
    driver=authenticate(driver,PROBE_SHA).resolve(strict=True);out={};max_identity=0.
    items=list(requests.items())
    for offset in range(0,len(items),64):
        batch=items[offset:offset+64];lines=[]
        for idx,(_, (rho,temp,eps)) in enumerate(batch,1):
            lines.append(f'{idx} 1 {rho:.17g} {temp:.17g} '+' '.join(f'{v:.17g}' for v in eps))
        p=subprocess.run([str(driver)],input='\n'.join(lines)+'\n',text=True,capture_output=True,timeout=90)
        d=np.asarray([[float(v) for v in l.split()[1:]] for l in p.stdout.splitlines() if l.startswith('RESULT ')])
        if p.returncode or d.shape!=(len(batch),22) or not np.isfinite(d).all() or not np.array_equal(d[:,0],np.arange(1,len(batch)+1)) or (d[:,1]<0).any():raise ValueError('invalid native diverse-state output')
        for (key,(rho,temp,eps)),a in zip(batch,d):
            q=dict(pressure=math.exp(a[2]),chi_rho=a[3],chi_t=a[4],rho=math.exp(a[5]),rho_dlogrho=a[6],rho_dlogt=a[7],energy=a[8],energy_dlogrho=a[9],cv=a[10]/temp,entropy=a[11],entropy_dlogrho=a[12],entropy_dlogt=a[13],gamma1=a[14],nabla_ad=a[17],mu=1/a[18],cp=a[21])
            if min(q['energy'],q['pressure'],q['rho'],q['cv'],q['cp'],q['entropy'],q['mu'],q['nabla_ad'])<=0 or abs(q['rho']/rho-1)>1e-8:raise ValueError('invalid native physical state')
            error=max(identity(q,rho,temp).values());max_identity=max(max_identity,error)
            if error>1e-3:raise ValueError('native thermodynamic consistency failed')
            out[key]=q
    return out,max_identity


def nuclear_ledger():
    q=(MASS_EXCESS[SPECIES.index('p')]-MASS_EXCESS[SPECIES.index('he4')]/4)*MEV_PER_MOL
    chain=sum(n*Q_MEV[REACTIONS.index(r)] for r,n in [('pp',2),('pd',2),('he3he3',1)])*MEV_PER_MOL/4
    nu=sum(n*NU_MEV[REACTIONS.index(r)] for r,n in [('pp',2),('pd',2),('he3he3',1)])*MEV_PER_MOL/4
    rest=DX_MASS_FACTOR*C_CGS**2
    if max(rel(q,chain),rel(q,rest))>1e-8:raise ValueError('neutral atomic rest mass ledger failed')
    return dict(gross_neutral_mass_per_consumed_X=q,gross_ppI_stoichiometric_chain=chain,gross_mass_factor=rest,relative_chain=rel(q,chain),relative_mass_factor=rel(q,rest),candidate_ppI_neutrino_per_consumed_X=nu,
                note='stoichiometric check only; no actual network trajectory, heat rate or neutrino closure')


def verify(new,old,profile,driver,grid,author_archive,author,mass,report):
    verify_versions(new,old);authenticate(author_archive,ARCHIVE_SHA256)
    for p,h in SOURCE_PINS.items():authenticate(new/p,h)
    for p,h in AUTHOR_PINS.items():authenticate(author/p,h)
    mass_table={tuple(map(int,l.split()[:2])):float(l.split()[2]) for l in authenticate(mass,MASS_SHA).read_text().splitlines()[5:]}
    p=Profile(profile);ref,repeat=source_grid(new,driver,p,grid);selected,excluded=admitted(p,ref);common=selected[STEPS[0]];f,w=builder_mix(new)
    # Build every request only after source-coordinate admission is frozen.
    req={};mixtures={};baserho={};temps={}
    using=sorted(set().union(*map(set,selected.values())))
    for i in using:
        row,c=p.rows[i],p.comp[i];rho=10**float(row['logRho']);temp=float(row['temperature']);baserho[i]=rho;temps[i]=temp
        mix=physical(row,0.,mass_table);mixtures[i,0.]=mix;rat=mix.density_to_atomic_reference(rho)
        req[i,0.,'numerical']=(rho,temp,numerical_eps(c,0.,f,w));req[i,0.,'physical']=(rat,temp,mix.eps)
        for dx in STEPS:
            if i not in selected[dx]:continue
            for d in (-dx,dx):
                m=physical(row,d,mass_table);mixtures[i,d]=m;at=m.density_to_atomic_reference(rho)
                # Strict original hot source domain; no silently widened isotope route.
                for r in (at,rat):
                    lr=math.log10(r);lt=math.log10(temp);q=lr-2*lt+12
                    if not(-.25<=lr<=2.3 and 6.5<=lt<=7.3 and -1.25<=q<=-.18):raise ValueError('physical atomic source state outside frozen support')
                req[i,d,'numerical']=(rho,temp,numerical_eps(c,d,f,w));req[i,d,'physical']=(at,temp,m.eps);req[i,d,'physical_fixed_atomic_density']=(rat,temp,m.eps)
    states,native_identity=native_states(driver,req)
    rows={};analytic=[];base_parity=[];source_value=[];mass_factor_parity=[]
    for dx in STEPS:
        result=[]
        for i in selected[dx]:
            row,c=p.rows[i],p.comp[i];rho=baserho[i];temp=temps[i];e,de=analytic_energy(ref,rho,temp,c);pub=ref.evaluate(rho,temp,c).energy_cgs
            base_parity.append(rel(e,pub));native0=states[i,0.,'numerical']['energy'];source_value.append(signed(pub,native0))
            num=[];tab=[];phy=[];phy_raw=[];fixed=[];factors=[]
            for d in (-dx,dx):
                cp=MesaCoreComposition(c.X+d,c.Z,CONVENTION);tab.append(ref.evaluate(rho,temp,cp).energy_cgs)
                num.append(states[i,d,'numerical']['energy']);m=mixtures[i,d];factors.append(m.atomic_mass_factor)
                raw=m.specific_to_baryonic(states[i,d,'physical']['energy']);phy_raw.append(raw);phy.append(raw-offset_physical(float(row['h1'])+d))
                fixed.append(states[i,d,'physical_fixed_atomic_density']['energy'])
            fd=lambda a:(a[1]-a[0])/(2*dx)
            table_fd=fd(tab);source_fd=fd(num);native_raw=fd(phy_raw);native_neutral=fd(phy)
            m0=mixtures[i,0.];phys0=states[i,0.,'physical'];chain=source_chain_derivative(m0.atomic_mass_factor,phys0['energy'],phys0['energy_dlogrho'],fd(fixed))-H2_GAUGE_PER_MOL
            mass_factor_parity.append(abs(fd(factors)/DX_MASS_FACTOR-1))
            neutral_table=table_fd-H2_GAUGE_PER_MOL/w[0];neutral_source=source_fd-H2_GAUGE_PER_MOL/w[0]
            analytic.append(rel(table_fd,de))
            physbase=m0.specific_to_baryonic(phys0['energy']);neutralbase=physbase-offset_physical(float(row['h1']))
            result.append(dict(zone=int(row['zone']),table=table_fd,native_numerical=source_fd,native_physical_raw=native_raw,native_physical_neutral=native_neutral,analytic=de,physical_chain=chain,
                derivative_table_native=signed(table_fd,source_fd),derivative_physical_numerical_neutral=signed(native_neutral,neutral_source),derivative_table_neutral=signed(neutral_table,neutral_source),
                analytic_fd_error=rel(table_fd,de),physical_chain_error=rel(native_neutral,chain),physical_gauge_error=rel(native_raw-native_neutral,H2_GAUGE_PER_MOL),
                numerical_endpoint_eps=(native0-num[0])/ILLUSTRATIVE_DT,table_endpoint_eps=(pub-tab[0])/ILLUSTRATIVE_DT,
                physical_endpoint_raw_eps=(physbase-phy_raw[0])/ILLUSTRATIVE_DT,physical_endpoint_neutral_eps=(neutralbase-phy[0])/ILLUSTRATIVE_DT,
                physical_centered_eps=((neutralbase-phy[0])+(neutralbase-phy[0]))/(2*ILLUSTRATIVE_DT)))
        rows[dx]=result
    if max(base_parity)>1e-12 or max(mass_factor_parity)>1e-8:raise ValueError('source value or mass-factor parity failed')
    common_ids={int(p.rows[i]['zone']) for i in common};summaries={};previous={};convergence={}
    for dx in STEPS:
        actual=rows[dx];keys=[k for k in actual[0] if k!='zone'];summaries[str(dx)]={k:interval([a[k] for a in actual]) for k in keys}
        matched={a['zone']:a for a in actual if a['zone'] in common_ids}
        if len(matched)!=len(common_ids):raise ValueError('common derivative support changed')
        if previous:
            convergence[str(dx)]={k:max(rel(a[k],previous[z][k]) for z,a in matched.items()) for k in ('table','native_numerical','native_physical_raw','native_physical_neutral','physical_chain')}
        previous=matched
    gates=dict(table_analytic_fd=max(analytic)<=ANALYTIC_TOL,physical_chain=max(a['physical_chain_error'] for aa in rows.values() for a in aa)<=FD_TOL,
               symmetric_step_convergence=max(v for d in convergence.values() for v in d.values())<=FD_TOL,
               numerical_table_native=max(abs(a['derivative_table_native']) for aa in rows.values() for a in aa)<=TABLE_NATIVE_TOL)
    gates={name:bool(value) for name,value in gates.items()}
    output=dict(scope='fixed baryonic H1–He4 exchange derivative only; numerical MESA source and exact physical isotope author EOS remain separate; no evolution',
                profile_sha256=PROFILE_SHA,zones_sha256=ZONES_SHA,grid_sha256=GRID_SHA,source_grid_repeat=repeat,source_pins=SOURCE_PINS,author_pins=AUTHOR_PINS,
                admission={str(dx):dict(count=len(selected[dx]),sha256=ADMISSION[dx][1],excluded=excluded[dx]) for dx in STEPS},common_count=len(common),steps=STEPS,native_state_count=len(states),native_identity_max=native_identity,
                h2_offset_per_mol=H2_GAUGE_PER_MOL,mass_factor_derivative=DX_MASS_FACTOR,mass_factor_fd_max=max(mass_factor_parity),analytic_value_parity_max=max(base_parity),numerical_value_relative_range=interval(source_value),
                derivation_thresholds=dict(analytic=ANALYTIC_TOL,fd=FD_TOL,table_native=TABLE_NATIVE_TOL),gates=gates,summary=summaries,common_step_convergence=convergence,nuclear_ledger=nuclear_ledger(),illustrative_dt=ILLUSTRATIVE_DT)
    report.write_text(json.dumps(output,indent=2,sort_keys=True,allow_nan=False)+'\n')


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for n in ('new','old','profile','driver','grid','author_archive','author','mass','report'):a.add_argument('--'+n.replace('_','-'),dest=n,type=Path,required=True)
    verify(**vars(a.parse_args()))
