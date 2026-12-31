"""Actual full archived 1-Msun face geometry and radiative/convection-flux consistency audit.

No relaxed/evolving model, no inferred convective closure. All temperature,
geometry, luminosity, mass, composition and heating inputs are archived.
"""
import argparse
from collections import Counter
from hashlib import sha256
import json
import math
from pathlib import Path
import numpy as np
from stel_evo.mesa_core_reference import CRAD
from verify_mesa_core_profile import PROFILE_SHA,verify_versions
from verify_mesa_builder_constraints import authenticate
from verify_mesa_finite_core import OLD_AUDIT_PINS,G,C

OUTER_EOS_SHA='075100de98a641eda63a86fc5d4dfc8c7145cc3b8ff90c659b97db5171408b29'
INNER_EOS_SHA='01e1141cfa89547188a489dd8e83e1ff9826514d91a0396245c0b0a18d961e43'
INNER_KAP_SHA='a52533da05fec83338fc9b238a57f3a7c95c66b0cfc89b34667b331c3761ae05'
OUTER_KAP_SHA='bc20b9563d8c7e2feb6c9bee5027918963d87b0386837b17e3d345bdaed1b9eb'
FACE_IDS_SHA="83a75ad76825c02e0900bc42503c2abdf0e46897b1503504e46391d9ec75b0d8"
RAW_TOL=1e-6
SOURCE_TOL=1e-3
ENERGY_TOL=1e-6
COMPONENT_FLOOR=1e-3
ENERGY_DISPLAY_FLOOR=1e-12


def rel(a,b):
    if b==0:
        if a==0:return 0.
        raise ValueError('undefined relative residual at nonzero prediction/zero target')
    return float(a/b-1.)


def face_formula(p_outer,p_inner,t_outer,t_inner,k_outer,k_inner,ad_outer,ad_inner,dm_outer,dm_inner,m,r,L):
    # Original old get_face_weights: inner cell k is weighted by outer
    # dm(k-1), not its own dm; weighted source variables are face values.
    if min(p_outer,p_inner,t_outer,t_inner,k_outer,k_inner,ad_outer,ad_inner,dm_outer,dm_inner,m,r,L)<=0:raise ValueError('nonpositive archived face state')
    a=dm_outer/(dm_outer+dm_inner);b=1-a;dm=.5*(dm_outer+dm_inner)
    p=a*p_inner+b*p_outer;t=a*t_inner+b*t_outer;k=a*k_inner+b*k_outer;ad=a*ad_inner+b*ad_outer
    # Outer-minus-inner differences, outward increasing mass coordinate.
    dp=p_outer-p_inner;dT=t_outer-t_inner
    if dp>=0 or dT>=0:raise ValueError('nondecreasing archived pressure/temperature toward surface')
    dpm=-G*m/(4*math.pi*r**4);grad=(dT/t)/(dp/p);pr=CRAD*t**4/3;gradr=p*k*L/(16*math.pi*C*G*m*pr)
    lrad=L*grad/gradr;lconv=L-lrad
    # Separate independent diffusion equation directly from finite volume
    # temperature difference; it does not reuse hydrostatic gradient ratio.
    dprdm=4*CRAD*t**3*dT/(3*dm);lrad_direct=-(4*math.pi*r*r)**2*C*dprdm/k
    return dict(alpha_inner=float(a),dm_mid=float(dm),pressure_face=float(p),temperature_face=float(t),opacity_face=float(k),grad_ad_face=float(ad),grad_rad_face=float(gradr),grad_temperature=float(grad),hydrostatic_relative=rel(dp/dm,dpm),lum_rad=float(lrad),lum_conv=float(lconv),lum_rad_direct_diffusion=float(lrad_direct))


def face_residual(calc,row,ls):
    L=float(row['lum_erg_s']);rad=float(row['lum_rad'])*ls;conv=float(row['lum_conv'])*ls;ad=float(row['gradr']-row['gradr_sub_grada'])
    values=dict(hydrostatic=calc['hydrostatic_relative'],grad_temperature=rel(calc['grad_temperature'],float(row['gradT'])),grad_ad_face=rel(calc['grad_ad_face'],ad),grad_rad_face=rel(calc['grad_rad_face'],float(row['gradr'])),lum_rad_fraction=(calc['lum_rad']-rad)/L,lum_conv_fraction=(calc['lum_conv']-conv)/L,lum_rad_direct_fraction=(calc['lum_rad_direct_diffusion']-rad)/L,archive_split_fraction=(rad+conv-L)/L)
    components={}
    for key,target in [('lum_rad',rad),('lum_conv',conv),('lum_rad_direct_diffusion',rad)]:
        if abs(target)>=COMPONENT_FLOOR*abs(L):components[key]=rel(calc[key],target)
    return dict(signed={k:float(v) for k,v in values.items()},component_relative_if_non_tiny=components,maximum_absolute=max(map(abs,list(values.values())+list(components.values()))))


def source_fields(outer_eos,inner_eos,outer_opacity,inner_opacity):
    o=json.loads(authenticate(outer_eos,OUTER_EOS_SHA).read_text());i=json.loads(authenticate(inner_eos,INNER_EOS_SHA).read_text());k=json.loads(authenticate(outer_opacity,OUTER_KAP_SHA).read_text());ki=json.loads(authenticate(inner_opacity,INNER_KAP_SHA).read_text())
    if not o['qualified'] or not k['qualified'] or not k['original_highT_537_exact_unchanged'] or not k['coordinate_control']['exact_coordinate_prevalidation']['qualified']:raise ValueError('wrong frozen upstream outer source qualification')
    outer={r['zone']:r for r in o['rows']};inner={r['zone']:r for r in i['rows']};ko={r['zone']:r for r in k['rows']};kin={r['zone']:r for r in ki['rows']}
    if set(outer)!=set(range(1,561)) or set(ko)!=set(outer) or set(inner)!=set(range(561,778)) or set(kin)!=set(inner):raise ValueError('source archived 777 identity mismatch')
    fields={}
    for z,r in outer.items():
        if r['numerical_qualified'] and r['physical_qualified'] and ko[z]['qualified']:
            p=r['pads'][-1]['prediction'];c=ko[z]['pads'][-1];fields[z]=dict(p=p['pressure'],ad=p['grada'],cv=p['cv'],k=c['effective'],conditional_low='low' in ko[z]['routes'],source='outer')
        else:fields[z]=dict(rejection='upstream outer numerical EOS or opacity gate failed')
    for z,r in inner.items():
        p=r['prediction'];kk=kin[z];fields[z]=dict(p=p['pressure'],ad=p['grada'],cv=p['cv'],k=kk['effective_by_padding'][-1][1],conditional_low=False,source='earlier hot')
    return fields


def cell_geometry_and_energy(rows,header):
    ms=float(header['msun']);mstar=float(header['star_mass'])*ms;Lsurf=float(rows[0]['lum_erg_s']);out=[]
    masses=rows['mass_grams'];r=rows['radius_cm'];lum=rows['lum_erg_s'];dq=10**rows['logdq'];dm=dq*mstar
    mi=np.r_[masses[1:],0.];ri=np.r_[r[1:],0.];li=np.r_[lum[1:],0.];midmass=rows['mmid']*ms
    vol=4*math.pi/3*(r-ri)*(r*r+r*ri+ri*ri);rho=10**rows['logRho'];heat=rows['eps_nuc']+rows['eps_grav']-rows['non_nuc_neu'];actual=lum-li;src=dm*heat;res=actual-src
    if min(dm)<=0 or min(vol)<=0 or min(rho)<=0:raise ValueError('invalid full archived cell geometry')
    for j,row in enumerate(rows):
        den=max(abs(actual[j]),abs(src[j]));display=max(den,ENERGY_DISPLAY_FLOOR*Lsurf);err=float(res[j]/den) if den>0 else 0. if res[j]==0 else None
        if err is None:raise ValueError('zero energy denominator with nonzero residual')
        g=dict(face_mass_difference=rel(masses[j]-mi[j],dm[j]),midpoint_mass_absolute_over_Mstar=float((midmass[j]-.5*(masses[j]+mi[j]))/mstar),volume_density=rel(dm[j]/vol[j],rho[j]))
        out.append(dict(zone=int(row['zone']),geometry=g,geometry_qualified=bool(max(map(abs,g.values()))<=RAW_TOL),energy_actual_erg_s=float(actual[j]),energy_source_erg_s=float(src[j]),energy_residual_erg_s=float(res[j]),energy_relative_unfloored=err,energy_relative_display_floor=float(res[j]/display),local_energy_qualified=bool(abs(err)<=ENERGY_TOL)))
    total_source=math.fsum(src);gl=math.fsum(res)/max(abs(total_source),1.)
    meta=dict(mstar=mstar,msun=ms,rsun=float(header['rsun']),lsun=float(header['lsun']),Lsurf=Lsurf,dq_sum=float(math.fsum(dq)),mass_sum_relative=rel(math.fsum(dm),masses[0]),global_source_luminosity=float(total_source),global_archived_luminosity_change=float(math.fsum(actual)),global_energy_residual=float(gl),global_energy_qualified=bool(abs(gl)<=ENERGY_TOL),cell_geometry_qualified_count=sum(q['geometry_qualified'] for q in out),cell_local_energy_qualified_count=sum(q['local_energy_qualified'] for q in out))
    return dm,out,meta


def verify(new,old,profile,outer_eos,inner_eos,outer_opacity,inner_opacity,report):
    verify_versions(new,old)
    for p,h in OLD_AUDIT_PINS.items():authenticate(old/p,h)
    p=authenticate(profile,PROFILE_SHA);lines=p.read_text().splitlines();header=dict(zip(lines[1].split(),lines[2].split()));rows=np.genfromtxt(p,names=True,skip_header=5)
    if header.get('version_number')!='"r24.08.1"' or header.get('num_zones')!='777' or not np.array_equal(rows['zone'],np.arange(1,778)):raise ValueError('wrong full actual profile identity')
    if not all(np.all(np.diff(rows[k])<0) for k in ('mass_grams','radius_cm','mmid')) or max(abs(rows['velocity']))!=0 or max(abs(rows['fp_rot']-1))!=0 or max(abs(rows['ft_rot']-1))!=0:raise ValueError('source geometry/velocity/rotation unsupported')
    if Counter(rows['mix_type'].astype(int))!={0:259,1:518}:raise ValueError('frozen actual convective/radiative geometry changed')
    fields=source_fields(outer_eos,inner_eos,outer_opacity,inner_opacity);dm,cells,meta=cell_geometry_and_energy(rows,header);ls=meta['lsun'];faces=[]
    for j in range(1,len(rows)):
        a,b=rows[j-1],rows[j];z=int(b['zone']);m=float(b['mass_grams']);r=float(b['radius_cm']);L=float(b['lum_erg_s']);to=float(a['temperature']);ti=float(b['temperature']);dmo=float(dm[j-1]);dmi=float(dm[j]);source_a,source_b=fields[z-1],fields[z];mdiff=(float(a['mmid'])-float(b['mmid']))*meta['msun'];mass_mid_relative=rel(mdiff,.5*(dmo+dmi))
        out=dict(zone=z,face_mass=m,face_radius=r,face_luminosity=L,archived_mix_type=int(b['mix_type']),actual_midpoint_mass_difference=mdiff,midpoint_mass_relative=mass_mid_relative,midpoint_geometry_qualified=bool(abs(mass_mid_relative)<=RAW_TOL),conditional_low_source=bool(source_a.get('conditional_low') or source_b.get('conditional_low')))
        try:
            arch=face_formula(float(a['pressure']),float(b['pressure']),to,ti,float(a['opacity']),float(b['opacity']),float(a['grada']),float(b['grada']),dmo,dmi,m,r,L);ar=face_residual(arch,b,ls);out.update(raw_archive=arch,raw_residual=ar,raw_qualified=bool(ar['maximum_absolute']<=RAW_TOL))
        except (ValueError,OverflowError,FloatingPointError) as exc:out.update(raw_qualified=False,raw_rejection=str(exc))
        if 'rejection'in source_a or 'rejection'in source_b:out.update(source_qualified=False,source_rejection='unqualified adjacent original source cell')
        else:
            try:
                src=face_formula(source_a['p'],source_b['p'],to,ti,source_a['k'],source_b['k'],source_a['ad'],source_b['ad'],dmo,dmi,m,r,L);sr=face_residual(src,b,ls);out.update(source_reconstructed=src,source_residual=sr,source_qualified=bool(sr['maximum_absolute']<=SOURCE_TOL),source_adjacent_centers=[source_a,source_b])
            except (ValueError,OverflowError,FloatingPointError) as exc:out.update(source_qualified=False,source_rejection=str(exc))
        faces.append(out)
    if len(faces)!=776 or sha256(','.join(str(q['zone']) for q in faces).encode()).hexdigest()!=FACE_IDS_SHA:raise ValueError('full actual face count/identity changed')
    out=dict(scope='full exact archived geometry and numerical source center-to-face consistency across actual older 1Msun; prescribed temperatures/luminosity/composition/heating, not independently solved convection or relaxed/evolving star',profile_sha256=PROFILE_SHA,face_ids_sha256=FACE_IDS_SHA,inner_eos_sha256=INNER_EOS_SHA,outer_eos_sha256=OUTER_EOS_SHA,inner_opacity_sha256=INNER_KAP_SHA,outer_opacity_sha256=OUTER_KAP_SHA,old_face_source_pins=OLD_AUDIT_PINS,frozen=dict(zones=777,faces=776,raw_tol=RAW_TOL,source_tol=SOURCE_TOL,energy_tol=ENERGY_TOL,energy_display_floor_fraction=ENERGY_DISPLAY_FLOOR,non_tiny_lum_component_fraction=COMPONENT_FLOOR,Newtonian_G=G,velocity_rotation_verified=True),cell_meta=meta,cells=cells,raw_qualified_faces=sum(q['raw_qualified'] for q in faces),midpoint_geometry_qualified_faces=sum(q['midpoint_geometry_qualified'] for q in faces),source_qualified_faces=sum(q['source_qualified'] for q in faces),conditional_low_faces=sum(q['conditional_low_source'] for q in faces),faces=faces)
    out['qualified']=bool(out['raw_qualified_faces']==776 and out['midpoint_geometry_qualified_faces']==776 and out['source_qualified_faces']==776 and meta['cell_geometry_qualified_count']==777 and meta['cell_local_energy_qualified_count']==777 and meta['global_energy_qualified'])
    report.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+'\n')


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for n in ('new','old','profile','outer_eos','inner_eos','outer_opacity','inner_opacity','report'):a.add_argument('--'+n.replace('_','-'),dest=n,type=Path,required=True)
    verify(**vars(a.parse_args()))
