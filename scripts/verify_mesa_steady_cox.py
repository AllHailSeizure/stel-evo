"""Conditional current-source Cox transport, not reconstruction of historical TDC."""
import argparse
from collections import Counter
from decimal import Decimal,localcontext
from hashlib import sha256
import json
import math
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from verify_mesa_builder_constraints import authenticate
from verify_mesa_full_faces import G,C,CRAD,OUTER_EOS_SHA,OUTER_KAP_SHA
from verify_mesa_core_profile import PROFILE_SHA

FACE_SHA='896455e8577d03e5d9a1d4699fa536bf26e0acefbb15be73874575d17c05320e'
ENERGY_SHA='d95233ec20f9817a072d9495f7af4bf4e7be3c725a5e8f1bbde65c63b72125df'
OLD_PINS={'star/private/star_utils.f90':'ad28cd48b6ff3b16d10533f551fb37f05e3fdfd48f9aaeac4cd8ee1ef5fbc7c4','star/private/profile_getval.f90':'2f5a5d3a843d278494676d1115c112f36d64b5aa32d1e2ddbcea7d5493c3cf7f','star/defaults/controls.defaults':'17bf71e95489ce8840d828b3d298f38a93c74e275e55d16850630b27175ea805'}
CURRENT_PINS={'turb/private/mlt.f90':'7837296cacb59a9f96375da8166a077613ca13d32734ec484529c2c8a598bfc2','turb/private/tdc.f90':'7d653824883b736a241943da0a103117a94b6095156c72df9cf4af911e4a13b9'}
A0=2.25;ALPHA=2.;THICK=10.;CUBIC_GATE=1e-12;PARITY_GATE=1e-10;GRAD_GATE=1e-3;FLUX_GATE=1e-3;COMPONENT_FLOOR=1e-3;VEL_GATE=1e-2


def cubic(delta):
    if not math.isfinite(delta) or delta<=0:raise ValueError('positive finite convective cubic input required')
    scale=min(delta,math.sqrt(delta),math.cbrt(delta/A0))
    if scale<=0:raise ValueError('unrepresentable convective cubic scale')
    c1=scale/delta;c2=c1*scale;c3=A0*c2*scale
    def f(y):return ((c3*y+c2)*y+c1)*y-1
    y=brentq(f,0.,2.,xtol=1e-14,rtol=1e-14,maxiter=150)
    return scale*y,abs(f(y))


def cardano(delta):
    # Independent high-precision reference to source's closed-form cubic
    # root. Extra precision determined solely by δ exponent, not agreement.
    v=Decimal.from_float(delta);a=Decimal('2.25')
    with localcontext() as ctx:
        ctx.prec=min(500,90+max(0,-v.adjusted()))
        two=Decimal(2);three=Decimal(3)
        f=-two+9*a+27*a*a*v
        f1=(f+(f*f+4*(-1+3*a)**3).sqrt())**(1/three)
        f2=two*two**(1/three)*(1-3*a)/f1
        g=(Decimal(4)**(1/three)*f1+f2-two)/(6*a)
    if g<=0:raise ValueError('independent analytic cubic root not positive')
    return float(g)


def cox(P,T,rho,kappa,g,Lambda,gradr,grada,cp=None,chit=None,chir=None):
    if not all(math.isfinite(q) and q>0 for q in (P,T,rho,kappa,g,gradr,grada)) or not math.isfinite(Lambda) or Lambda<0:raise ValueError('invalid source face thermodynamic state')
    s=gradr-grada;tau=kappa*rho*Lambda
    if s<=0:
        return dict(mix_type=0,gradT=gradr,Y=gradr-grada,conv_vel=0.,D=0.,lum_conv_fraction=0.,lum_rad_fraction=1.,tau_effective_mixing_length=tau,internal_qualified=True)
    if Lambda<=0 or tau<THICK:raise ValueError('unstable source face outside optically thick Cox mixing-length domain')
    if any(q is None or not math.isfinite(q) or q<=0 for q in (cp,chit,chir)):raise ValueError('unstable source face lacks admitted positive Cp, chiT, chiRho')
    Q=chit/chir;kc=cp*g*Lambda**2*rho*math.sqrt(Q*rho/(2*P))/9;kr=(4/3)*CRAD*C*T**3/(kappa*rho);A=kc/kr;delta=A*A*s
    gamma,res=cubic(delta);ref=cardano(delta);gerr=abs(gamma/ref-1)
    # Evaluate ratios without gamma**3 overflow, same cubic coefficients.
    c1=gamma/delta;c2=c1*gamma;zeta=A0*c2*gamma
    Yr=s*(c1+c2);grad=grada+Yr
    explicit=(1-zeta)*gradr+zeta*grada
    grad_ref=grada+s*((ref/delta)*ref+ref/delta)
    v=ALPHA*math.sqrt(Q*P/(8*rho))*gamma/A;D=v*Lambda/3
    lc=zeta*s/gradr;lr=grad/gradr
    residuals=dict(cubic_scaled=res,cardano_relative=gerr,gradient_reference_relative=abs(grad/grad_ref-1),explicit_source_gradient_relative=abs(grad/explicit-1),flux_partition=abs(lc+lr-1),flux_ratio=abs(lc-(1-lr)))
    iq=res<=CUBIC_GATE and max(v for k,v in residuals.items() if k!='cubic_scaled')<=PARITY_GATE and 0<=zeta<=1+PARITY_GATE
    # Current source limiter is effectively unbounded conditional old default.
    return dict(mix_type=1,gradT=grad,Y=Yr,conv_vel=v,D=D,lum_conv_fraction=lc,lum_rad_fraction=lr,tau_effective_mixing_length=tau,Q=Q,Cp=cp,chiT=chit,chiRho=chir,Kc=kc,Kr=kr,A=A,delta=delta,Gamma=gamma,Gamma_cardano=ref,Zeta=zeta,internal_residuals=residuals,internal_qualified=bool(iq))


def relvalue(candidate,actual):
    if actual==0:return 0. if candidate==0 else None
    return candidate/actual-1


def compare(model,row,face,ls):
    observed=float(row['conv_vel']);logd=float(row['log_mlt_D_mix']);D=0. if observed==0 and logd<=-98 else 10**logd
    actual_c=float(row['lum_conv'])*ls/face['face_luminosity'];actual_r=float(row['lum_rad'])*ls/face['face_luminosity'];actual_grad=float(row['gradT']);actual_Y=actual_grad-(float(row['gradr'])-float(row['gradr_sub_grada']))
    er=dict(gradient=relvalue(model['gradT'],actual_grad),conv_vel=relvalue(model['conv_vel'],observed),D=relvalue(model['D'],D),conv_fraction=model['lum_conv_fraction']-actual_c,rad_fraction=model['lum_rad_fraction']-actual_r,superadiabatic_absolute=model['Y']-actual_Y,superadiabatic_relative=relvalue(model['Y'],actual_Y))
    component={}
    for key,actual in (('lum_conv_fraction',actual_c),('lum_rad_fraction',actual_r)):
        if abs(actual)>=COMPONENT_FLOOR:component[key]=relvalue(model[key],actual)
    gates=dict(label=model['mix_type']==int(row['mix_type']),gradient=er['gradient'] is not None and abs(er['gradient'])<=GRAD_GATE,flux=max(abs(er['conv_fraction']),abs(er['rad_fraction']))<=FLUX_GATE and all(v is not None and abs(v)<=FLUX_GATE for v in component.values()),velocity=er['conv_vel'] is not None and abs(er['conv_vel'])<=VEL_GATE,diffusion=er['D'] is not None and abs(er['D'])<=VEL_GATE)
    return dict(actual=dict(gradT=actual_grad,Y=actual_Y,conv_vel=observed,D=D,log_mlt_D_mix=logd,conv_fraction=actual_c,rad_fraction=actual_r,mix_type=int(row['mix_type'])),signed_errors=er,relative_non_tiny_flux_components=component,gates=gates,qualified=bool(model['internal_qualified'] and all(gates.values())))


def cp_center(row,source):
    p=source['pressure'];t=float(row['temperature']);rho=10**float(row['logRho']);cr=source['chi_rho'];ct=source['chi_t'];cv=source['cv']
    if min(p,t,rho,cr,ct,cv)<=0 or not all(map(math.isfinite,(p,t,rho,cr,ct,cv))):raise ValueError('nonpositive/nonfinite source thermodynamic derivatives')
    return cv+p*ct*ct/(rho*t*cr),ct,cr


def audit(new,old,profile,faces,energy,outer_eos,outer_opacity,report):
    for n,h in OLD_PINS.items():authenticate(old/n,h)
    for n,h in CURRENT_PINS.items():authenticate(new/n,h)
    fr=json.loads(authenticate(faces,FACE_SHA).read_text());en=json.loads(authenticate(energy,ENERGY_SHA).read_text())
    if fr['qualified'] or en['qualified'] or not en['original_energy_gate_preserved'] or len(fr['faces'])!=776 or fr['source_qualified_faces']!=776:raise ValueError('original qualified source/negative archive gate invariant failed')
    oe=json.loads(authenticate(outer_eos,OUTER_EOS_SHA).read_text());op=json.loads(authenticate(outer_opacity,OUTER_KAP_SHA).read_text())
    e={r['zone']:r for r in oe['rows']};k={r['zone']:r for r in op['rows']}
    if set(e)!=set(range(1,561)) or set(k)!=set(e):raise ValueError('unexpected frozen source outer centers')
    p=authenticate(profile,PROFILE_SHA);h=p.read_text().splitlines();header=dict(zip(h[1].split(),h[2].split()));rows=np.genfromtxt(p,names=True,skip_header=5)
    if len(rows)!=777 or not np.array_equal(rows['zone'],np.arange(1,778)):raise ValueError('wrong actual profile zone IDs')
    ls=float(header['lsun']);output=[]
    for face in fr['faces']:
        z=face['zone'];a,b=rows[z-2],rows[z-1];src=face['source_reconstructed'];w=src['alpha_inner'];rho=w*10**float(b['logRho'])+(1-w)*10**float(a['logRho']);P=src['pressure_face'];T=src['temperature_face'];kap=src['opacity_face'];gradr=src['grad_rad_face'];grada=src['grad_ad_face'];Lamb=float(b['mlt_mixing_length']);g=G*face['face_mass']/face['face_radius']**2;hp=P/(g*rho);alt=math.sqrt(P/G)/rho;tau=kap*rho*Lamb
        out=dict(zone=z,actual_mix_type=int(b['mix_type']),source_unstable=bool(gradr>grada),conditional_lowT=face['conditional_low_source'],P=P,T=T,rho=rho,kappa_effective=kap,gradr=gradr,grada=grada,g=g,Lambda=Lamb,tau_effective_mixing_length=tau,archive_lambda_over_conditional_2Hp=Lamb/(ALPHA*min(hp,alt)),source_conditional_Hp=hp,source_conditional_alternate_Hp=alt)
        cp=ct=cr=None
        if z in e and z-1 in e and all(e[i]['numerical_qualified'] and k[i]['qualified'] for i in (z-1,z)):
            xo=cp_center(a,e[z-1]['pads'][-1]['prediction']);xi=cp_center(b,e[z]['pads'][-1]['prediction']);cp,ct,cr=(w*xx+(1-w)*yy for xx,yy in zip(xi,xo))
            kaprad=w*k[z]['pads'][-1]['rad']+(1-w)*k[z-1]['pads'][-1]['rad'];out['tau_photon_radiative_source']=kaprad*rho*Lamb
        try:
            model=cox(P,T,rho,kap,g,Lamb,gradr,grada,cp,ct,cr)
            obs=compare(model,b,face,ls);out.update(model=model,comparison=obs,qualified=obs['qualified'])
        except (ValueError,OverflowError,ZeroDivisionError) as exc:out.update(rejected=str(exc),qualified=False)
        output.append(out)
    ids=sha256(','.join(str(r['zone']) for r in output).encode()).hexdigest()
    if ids!=fr['face_ids_sha256'] or len(output)!=776:raise ValueError('frozen actual face ID mismatch')
    result=dict(scope='conditional current-source steady Cox / TDC fallback; prescribed archive geometry/temperature/luminosity/mixing length; no historical TDC or energy reconstruction',source_face_sha256=FACE_SHA,prior_energy_negative_sha256=ENERGY_SHA,old_source_pins=OLD_PINS,current_source_pins=CURRENT_PINS,conditional=dict(alpha=ALPHA,criterion='Schwarzschild (actual inlist unknown)',velocity_limiter='unbounded conditional old default',thick_tau=THICK,cubic_gate=CUBIC_GATE,parity_gate=PARITY_GATE,gradient_gate=GRAD_GATE,flux_gate=FLUX_GATE,component_floor_fraction=COMPONENT_FLOOR,velocity_diffusion_gate=VEL_GATE),face_ids_sha256=ids,faces=output,rejections=dict(Counter(q['rejected'] for q in output if 'rejected' in q)),qualified_count=sum(q['qualified'] for q in output),admitted_count=sum('model' in q for q in output),internal_qualified_count=sum(q['model']['internal_qualified'] for q in output if 'model' in q),source_unstable_count=sum(q['source_unstable'] for q in output),actual_label_counts=dict(Counter(q['actual_mix_type'] for q in output)),gate_pass_counts=dict(Counter(key for q in output if 'comparison' in q for key,v in q['comparison']['gates'].items() if v)),original_energy_gate_preserved=True,full_historical_convection_qualified=False,qualified=all(q['qualified'] for q in output))
    report.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('new','old','profile','faces','energy','outer_eos','outer_opacity','report'):p.add_argument('--'+k.replace('_','-'),type=Path,required=True,dest=k)
    audit(**vars(p.parse_args()))
