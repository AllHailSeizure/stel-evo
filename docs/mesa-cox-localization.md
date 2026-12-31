# Frozen observational localization of steady Cox numeric/velocity negatives

After reviewed #85, re-run exact prior report and require byte-identical
SHA256 c05f4719d031aa460daf713d9e62ed011aa832565f9f886585957dcd195422d0.
Preserve every original 776-face record, including 2 thin exclusions,
68 explicit-source-gradient parity failures, 11 velocity failures and
695/776 qualification. No revised physical acceptance, τ expansion, α
fit, mixing assumption or historical TDC reconstruction.

For all 516 originally admitted unstable faces only, independently evaluate
current exact source cubic in high-precision Decimal (precision 90 plus
negative δ exponent, max500). Use exact representations of frozen binary64
δ, gradr, grada, Γ. Recompute Cardano root in Decimal without conversion
to binary64, verify normalized cubic residual ≤1e−12 and high-precision
explicit source `(1−Zeta)*gradr+Zeta*grada` versus cancellation-stable
`grada+(gradr−grada)*(Γ²+Γ)/δ` (relative ≤1e−12). Compare independently
stable root gradient against original stable binary64 gradient ≤1e−10.
Retain original explicit binary64 value and require its original parity
error exactly equal to frozen report. Evaluate high-precision source
explicit expression at the **same rounded original Γ**, separately
high-precision reference Γ. Decompose binary64 explicit gradient error
into rounded-root amplification and binary64 Zeta/multiply/subtract
rounding (normalization by independent exact-root explicit value). Report
absolute and signed terms, input ∇rad/∇ad, 1−Zeta and exact residual.
No post hoc promotion of 68 original failures even if mathematical
identity qualifies under high precision; no claims about exact old native
Fortran or historical transport. Synthetic high-efficiency cancellation
and independent root controls plus genuine perturbed root negative.

Old exact profile_getval source definitions: `log_mlt_D_mix` = log10
s%mlt_D, `log_D_mix` = log10 s%D_mix, `log_D_conv` = log10
s%D_mix_non_rotation when convective, `conv_vel` = s%conv_vel. Old exact
`set_scale_height` weighted face P,rho and min(Hp,alt); old defaults alpha=2,
no known actual inlist. Current r26.4.1 pinned `turb_info` stores actual
MLT D separately; `mix_info` initially D_mix=mlt_D, conv_vel=mlt_vc,
then mixing modifications, final conv_vel=3 D_mix/(alpha_mlt scale_height).
Exact old mix_info not cached; this is conditional explanation only.
For 516 original admitted positive convective rows, compare raw archive
velocity derived from 3*mlt_D/archived Λ to Cox velocity; because model
D=vΛ/3, this comparison is correlated with previous D gate and not an
independent observation. Separately compute conditional effective
velocity from logged D_mix and independently old-source reconstructed
archive face Hp/alternate height, alpha=2, no fitting or inferred
modification; compare logged conv_vel ≤1e−6 relative. Record separate
D_mix/mlt_D and nonrotation D_conv/mlt_D ratios, candidate raw vs effective
archive differences, original velocity gates and counts. No new Cox
calculation for thin faces. Source conditional comparison does not infer
specific old mixing history or alter the original failure. Keep overall
M3 energy/transport and physical gates unresolved. No production code.

## Actual observational localization; original negative preserved

Original #85 output replayed byte-identically; new source report SHA256
`3549b7619ec225d938cdb97eecb47ad638d324411c251cf894b230583b4c71e9`.
All 516 original admitted unstable faces satisfy independent
high-precision mathematical controls; all 68 previous explicit-expression
failures included. Exact Decimal normalized cubic residual ≤8.9741e−89,
exact source explicit/stable identity ≤1.1205e−82, original stable
binary64 gradient vs independent high precision ≤4.1182e−15. The
68 original failing faces have ∇rad/∇ad 117039.60–1388694.74 with
1−Zeta 7.75367e−10–1.27765e−7. Their amplified original rounded-root
contribution ranges −6.44282e−10 to +3.57934e−10; separate arithmetic
contribution −2.37037e−10 to +1.45671e−10; original explicit source
expression vs exact-root relative difference −8.16817e−10 to +2.34817e−10.
Rounded-root amplification dominates 60/68 failures, with decomposition
closure ≤1e−99. This establishes the conditional stable mathematical law
without making the original separately frozen explicit-expression gate
pass. The old native implementation, source configuration and historical
state remain unverified.

The velocity investigation **does not qualify**. On all 516 admitted
convective faces archive D_mix/mlt_D and D_conv/mlt_D span
0.9868473018–1.187588817; both logged ratios equal at these faces. Raw
velocity derived from archived mlt_D/Λ differs from independent Cox raw
velocity by −1.21175e−4 to +4.06783e−5, correlated with the already tested
D relation, not independently validating observed velocity. Exact old
archive face scale-height reconstruction gives Λ/(2H)
0.9999999999999978–1.0000000000000004. Conditional current effective
velocity from archived D_mix and 2H differs from archived conv_vel by
−0.00822116329303535 to −0.003708761737464039: **0/516 meet the frozen
1e−6 diagnostic tolerance**. The original 11 failures (zones17–23,
529–532) have D_mix/mlt_D 1.00627185–1.18758882 and conditional effective
velocity errors −0.00728181 to −0.00502047. This is partial localization of
different logged fields, not an exact-old-source explanation or inferred
correction. Exact old mixing implementation and time-history remain
unavailable; no fitted α, denominator change or threshold relaxation.

All previous failures remain: 2 thin, 68 explicit expression, 11 raw
velocity, 695/776 overall; original historical energy false and raw
geometry gates unchanged. No Cox candidate entered rejected thin faces.
Two independent synthetic tests passed. Next separate independently
verified source-stencil cache for fixed-composition finite interior
zones24–777, before any coupled BVP. Do not use unresolved velocity as
historical physics closure. No full stellar model or M3 claim.
