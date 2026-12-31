"""Observation-only source gradient and velocity decomposition; original negative invariant."""
import argparse
from decimal import Decimal,localcontext
import json
import math
from pathlib import Path
import numpy as np
from verify_mesa_builder_constraints import authenticate
from verify_mesa_steady_cox import audit, A0, ALPHA, G, VEL_GATE, PARITY_GATE
from verify_mesa_core_profile import PROFILE_SHA
COX_SHA='c05f4719d031aa460daf713d9e62ed011aa832565f9f886585957dcd195422d0'
CURRENT_EXTRA={'star/private/mix_info.f90':'99b856783b44304e0d739ee3adbb065537f266a116a188ae3480b2415a4908a0','star/private/turb_info.f90':'74af2ec21c22460ccb041c904a54e9a0f228187a677b0c423875347e0ef4d5ed'}
MATH_GATE=1e-12;VELOCITY_DIAGNOSTIC_GATE=1e-6

def d(x):return Decimal.from_float(float(x))

def high_precision(delta,gamma,gradr,grada,zeta,grad):
    if min(delta,gamma,gradr,grada)<=0 or gradr<=grada:raise ValueError('positive unstable cubic required')
    v=d(delta);g=d(gamma);r=d(gradr);a=d(grada);A=Decimal('2.25')
    with localcontext() as ctx:
        ctx.prec=min(500,90+max(0,-v.adjusted()))
        two=Decimal(2);three=Decimal(3);f=-two+9*A+27*A*A*v
        f1=(f+(f*f+4*(-1+3*A)**3).sqrt())**(1/three)
        ref=(Decimal(4)**(1/three)*f1+two*two**(1/three)*(1-3*A)/f1-two)/(6*A)
        if ref<=0:raise ValueError('invalid independent high-precision root')
        zref=A*ref**3/v;zround=A*g**3/v
        explicit_ref=(1-zref)*r+zref*a
        stable_ref=a+(r-a)*(ref**2+ref)/v
        explicit_round=(1-zround)*r+zround*a
        # Independent source expression at candidate root versus exact root;
        # this isolates amplified root error separately from finite arithmetic.
        explicit_binary=(1.-zeta)*gradr+zeta*grada
        original_rel=abs(grad/explicit_binary-1.)
        eb=d(explicit_binary);root_part=(explicit_round-explicit_ref)/explicit_ref
        arithmetic_part=(eb-explicit_round)/explicit_ref
        total=(eb-explicit_ref)/explicit_ref
        cubic_res=(A*ref**3+ref**2+ref-v)/v
        root_res=(A*g**3+g**2+g-v)/v
        rerr=(g/ref-1);exact_identity=(explicit_ref/stable_ref-1)
        stable_relative=d(grad)/stable_ref-1
        closure=abs(root_part+arithmetic_part-total)
        return dict(original_explicit_gradient=explicit_binary,original_explicit_relative=original_rel,original_1_minus_zeta=1-zeta,gradr_over_grada=gradr/grada,reference_Gamma=float(ref),reference_Zeta=float(zref),reference_one_minus_Zeta=float(1-zref),reference_scaled_cubic_residual=float(cubic_res),reference_exact_gradient_explicit=float(explicit_ref),reference_exact_gradient_stable=float(stable_ref),reference_exact_identity_relative=float(exact_identity),original_stable_vs_reference_relative=float(stable_relative),rounded_root_signed_relative=float(rerr),rounded_root_scaled_residual=float(root_res),same_rounded_root_high_precision_gradient=float(explicit_round),same_rounded_root_one_minus_zeta=float(1-zround),rounded_root_amplification=float(root_part),binary_arithmetic_part=float(arithmetic_part),total_explicit_vs_reference=float(total),decomposition_closure=float(closure),mathematical_qualified=bool(abs(cubic_res)<=MATH_GATE and abs(exact_identity)<=MATH_GATE and abs(stable_relative)<=PARITY_GATE and closure<=MATH_GATE))


def velocity_observation(model,face,oldrow):
    v=float(oldrow['conv_vel']);lm=float(oldrow['mlt_mixing_length']);mltd=10**float(oldrow['log_mlt_D_mix']);dmix=10**float(oldrow['log_D_mix']);dconv=10**float(oldrow['log_D_conv'])
    h=face['raw_archive']['pressure_face']/(model['g']*model['rho']);alt=math.sqrt(face['raw_archive']['pressure_face']/G)/model['rho'];H=min(h,alt)
    if min(v,lm,mltd,dmix,dconv,H)<=0 or not all(map(math.isfinite,(v,lm,mltd,dmix,dconv,H))):raise ValueError('nonpositive or invalid archived positive mixing fields')
    raw_v=3*mltd/lm;eff_v=3*dmix/(ALPHA*H);mv=model['model']['conv_vel'];orig=mv/v-1
    return dict(archive_conv_vel=v,archive_mlt_D=mltd,archive_D_mix=dmix,archive_nonrotation_D_conv=dconv,archive_Lambda=lm,source_old_archive_scale_height=H,archive_Lambda_over_conditional_2H=lm/(ALPHA*H),D_mix_over_mlt_D=dmix/mltd,D_conv_over_mlt_D=dconv/mltd,correlated_raw_velocity_from_mlt_D=raw_v,conditional_effective_velocity_from_D_mix=eff_v,model_raw_velocity_over_correlated_raw_archive=mv/raw_v-1,conditional_effective_vs_logged_relative=eff_v/v-1,archive_raw_vs_logged_velocity_relative=raw_v/v-1,original_model_vs_logged_relative=orig,conditional_effective_qualified=bool(abs(eff_v/v-1)<=VELOCITY_DIAGNOSTIC_GATE))


def verify(new,old,profile,faces,energy,outer_eos,outer_opacity,original,replay,report):
    for path,h in CURRENT_EXTRA.items():authenticate(new/path,h)
    original=authenticate(original,COX_SHA)
    audit(new,old,profile,faces,energy,outer_eos,outer_opacity,replay);authenticate(replay,COX_SHA)
    prev=json.loads(original.read_text());fr=json.loads(faces.read_text());f={r['zone']:r for r in fr['faces']}
    if prev['qualified'] or prev['qualified_count']!=695 or prev['admitted_count']!=774 or prev['internal_qualified_count']!=706 or prev['gate_pass_counts']['velocity']!=763:raise ValueError('prior conditional negatives altered')
    a=np.genfromtxt(authenticate(profile,PROFILE_SHA),names=True,skip_header=5);obs={int(q['zone']):q for q in a}
    out=[]
    for r in prev['faces']:
        z=r['zone'];m=r.get('model');entry=dict(zone=z,original_qualified=r['qualified'],original_rejection=r.get('rejected'),original_actual_mix_type=r['actual_mix_type'])
        if m is not None and m['mix_type']==1:
            g=high_precision(m['delta'],m['Gamma'],r['gradr'],r['grada'],m['Zeta'],m['gradT'])
            if g['original_explicit_relative']!=m['internal_residuals']['explicit_source_gradient_relative']:raise ValueError('reconstructed original binary64 expression changed')
            v=velocity_observation(r,f[z],obs[z])
            if v['original_model_vs_logged_relative']!=r['comparison']['signed_errors']['conv_vel']:raise ValueError('reconstructed original velocity residual changed')
            entry.update(source_gradient_localization=g,velocity_observation=v,original_internal_qualified=m['internal_qualified'],original_velocity_qualified=r['comparison']['gates']['velocity'])
        out.append(entry)
    admitted=[r for r in out if 'source_gradient_localization' in r]
    if len(admitted)!=516 or len(out)!=776:raise ValueError('wrong frozen admitted source cases')
    badg=[r for r in admitted if not r['original_internal_qualified']];badv=[r for r in admitted if not r['original_velocity_qualified']]
    result=dict(scope='observation-only source numeric subtraction/root decomposition and conditional current effective velocity definition; prior negative preserved',original_sha256=COX_SHA,original_qualified=False,original_qualified_count=prev['qualified_count'],original_rejection_counts=prev['rejections'],original_internal_failures=len(badg),original_velocity_failures=len(badv),conditional_current_source_pins=CURRENT_EXTRA,mathematical_gate=MATH_GATE,conditional_velocity_diagnostic_gate=VELOCITY_DIAGNOSTIC_GATE,all_math_qualified=sum(q['source_gradient_localization']['mathematical_qualified'] for q in admitted),original_failed_math_identity_now_located=sum(q['source_gradient_localization']['mathematical_qualified'] for q in badg),conditional_effective_velocity_matches=sum(q['velocity_observation']['conditional_effective_qualified'] for q in admitted),original_failed_velocity_definition_matches=sum(q['velocity_observation']['conditional_effective_qualified'] for q in badv),rows=out,original_gates_retained=True,full_historical_transport_qualified=False,qualified=False)
    report.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for n in ('new','old','profile','faces','energy','outer_eos','outer_opacity','original','replay','report'):p.add_argument('--'+n.replace('_','-'),dest=n,type=Path,required=True)
    verify(**vars(p.parse_args()))
