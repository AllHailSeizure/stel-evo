"""Authenticate only released MESA reference evidence, no executable claim.

Research-author SPYRES archive digests are pinned independently to their
public release. Raw rates are further checked against authoritative exact
MESA Git bytes or LFS OIDs; published histories are actual author-run MESA
outputs but are not a same-physics matched STEL-EVO trajectory.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path,PurePosixPath
import re
import shlex
import subprocess
import tarfile

import numpy as np

from stel_evo.hydrogen import E_ESU
from stel_evo.microphysics import K_B_CGS,M_U_CGS

MESA_COMMIT="c8c202662922a22b3efefa824473ad615c623afd"
PUBLISHER_COMMIT="e8f174be6069c875c66cae97033b8042324a115b"
RATES_ARCHIVE=(21917169,"d63ea012afe07fd6a2a8ccd03d96c31b4566d67d45b39918b8ba1d89ceac2fd9")
RATES_MANIFEST_SHA="60a1d0cc1fdac07db275e33a5195eb6877b4efafc1b2fa6b1f62edd241ecfb96"
HISTORY_ARCHIVE=(308800505,"0d3ce7d5a9167faedf95ec0f0a388f51ab889452daeb1082d0ccc0336aa2f912")
HISTORY_MANIFEST_SHA="4c790d2c179ced9becb9d578353fc58e24c461765a2541012efbeadadb5d3366"
CASE="runs/star/1M_pre_ms_to_wd/"
HISTORY_PATH=CASE+"LOGS_to_end_core_h_burn/history.data"
INLISTS=tuple(CASE+"inlists/"+p for p in ("inlist_start","inlist_start_header",
                                         "inlist_to_end_core_h_burn","inlist_to_end_core_h_burn_header"))
SELECTED=frozenset(("PROVENANCE.json","SUMMARY_TABLE.md",CASE+"LOGS_start/history.data",HISTORY_PATH,
                    CASE+"command.txt",CASE+"testhub.yml",*INLISTS))
_LFS=re.compile(rb"version https://git-lfs.github.com/spec/v1\noid sha256:([0-9a-f]{64})\nsize (\d+)\n")


def sha(raw): return hashlib.sha256(raw).hexdigest()


def read_manifest(raw,digest):
    if sha(raw)!=digest:
        raise ValueError("pinned publisher manifest checksum mismatch")
    result={}
    for line in raw.decode("ascii").splitlines():
        if not line or line.startswith("#"):continue
        h,n,p=line.split("\t");n=int(n)
        rel=PurePosixPath(p)
        if (p in result or rel.is_absolute() or ".." in rel.parts or not rel.parts
                or "\\" in p or not re.fullmatch(r"[0-9a-f]{64}",h) or n<0):
            raise ValueError("unsafe/duplicate publisher manifest member")
        result[p]=(n,h)
    return result


def check_archive(path,expected):
    p=Path(path)
    with p.open("rb") as f:
        h=hashlib.file_digest(f,"sha256").hexdigest()
    if (p.stat().st_size,h)!=expected:
        raise ValueError("pinned publisher archive checksum mismatch")


def _zstd_stream(path):
    # Optional research tool only; not a required runtime/package dependency.
    try: import zstandard
    except ImportError as exc:
        raise RuntimeError("install optional zstandard package for this archival audit") from exc
    return zstandard.ZstdDecompressor().stream_reader(open(path,"rb"),closefd=True)


def pinned_source_bytes(mesa_root,relative):
    """Read the immutable authoritative Git blob, never the worktree/index."""
    p=PurePosixPath(relative)
    if p.is_absolute() or ".." in p.parts or "\\" in relative or not p.parts:
        raise ValueError("unsafe MESA source path")
    try:
        return subprocess.check_output(["git","-C",str(mesa_root),"cat-file","blob",
                                        f"{MESA_COMMIT}:{p.as_posix()}"],
                                       env={**os.environ,"GIT_NO_REPLACE_OBJECTS":"1"},stderr=subprocess.DEVNULL)
    except subprocess.CalledProcessError as exc:
        raise ValueError(f"missing authoritative MESA Git blob: {relative}") from exc


def verify_rate_stream(stream,expected,mesa_root):
    """Read actual archive members, compare to both manifest and MESA authority."""
    actual={}
    with tarfile.open(fileobj=stream,mode="r|") as tf:
        for m in tf:
            p=m.name
            if not m.isfile() or p not in expected or p in actual:
                raise ValueError(f"unexpected or unsafe raw rate member: {p}")
            n,h=expected[p]
            if m.size!=n:raise ValueError(f"raw rate length mismatch: {p}")
            raw=tf.extractfile(m).read()
            if sha(raw)!=h: raise ValueError(f"raw rate content checksum mismatch: {p}")
            source=pinned_source_bytes(mesa_root,"data/"+p);oid=_LFS.fullmatch(source)
            if oid:
                if oid[1].decode()!=h or int(oid[2])!=n:
                    raise ValueError(f"MESA LFS source OID mismatch: {p}")
                kind="MESA LFS SHA256"
            else:
                if source!=raw:raise ValueError(f"MESA ordinary source bytes mismatch: {p}")
                kind="MESA ordinary Git bytes"
            actual[p]=dict(sha256=h,bytes=n,source=kind)
    if set(actual)!=set(expected):raise ValueError("missing raw rate archive members")
    return actual


def extract_history_stream(stream,expected,selected=SELECTED):
    """Extract only named case evidence into memory; no filesystem extraction."""
    if not set(selected)<=set(expected):raise ValueError("missing selected history manifest members")
    extracted={}
    with tarfile.open(fileobj=stream,mode="r|") as tf:
        for m in tf:
            p=m.name
            if p not in selected:continue
            if not m.isfile() or p in extracted:raise ValueError(f"unsafe/duplicate selected history member: {p}")
            n,h=expected[p]
            if m.size!=n:raise ValueError(f"selected history length mismatch: {p}")
            raw=tf.extractfile(m).read()
            if sha(raw)!=h:raise ValueError(f"selected history checksum mismatch: {p}")
            extracted[p]=raw
    if set(extracted)!=set(selected):raise ValueError("missing selected history archive evidence")
    return extracted


NEEDED=("model_number","num_zones","star_age","star_mass","center_h1","center_he4","center_c12","center_o16",
        "log_L","log_R","log_Teff","log_center_T","log_center_Rho","mass_conv_core",
        "conv_mx1_top","conv_mx1_bot","conv_mx2_top","conv_mx2_bot","pp","cno","log_rel_run_E_err")


def parse_history(raw):
    lines=raw.decode("ascii").splitlines()
    header=dict(zip(lines[1].split(),shlex.split(lines[2]),strict=True))
    columns=lines[5].split()
    if len(set(columns))!=len(columns) or not set(NEEDED)<=set(columns):
        raise ValueError("missing/duplicate MESA history columns")
    a=np.loadtxt(lines[6:],ndmin=2)
    if a.shape[1]!=len(columns) or len(a)<2 or not np.isfinite(a).all():
        raise ValueError("invalid MESA history data")
    v={k:a[:,j] for j,k in enumerate(columns)}
    if (np.any(np.diff(v["model_number"])<=0) or np.any(np.diff(v["star_age"])<=0)
            or any(np.any((v[k]<0)|(v[k]>1)) for k in ("center_h1","center_he4","center_c12","center_o16"))
            or np.any(v["star_mass"]<=0)):
        raise ValueError("invalid history ordering or abundance")
    if header.get("version_number")!="r26.4.1":raise ValueError("unexpected MESA history release")
    return header,v


def cross(v,key,target,*,descending):
    x=v[key]
    hit=np.flatnonzero((x[:-1]>=target)&(x[1:]<target) if descending else (x[:-1]<target)&(x[1:]>=target))
    if len(hit)!=1:raise ValueError("source event is absent or ambiguous; no extrapolation")
    i=int(hit[0]);weight=(target-x[i])/(x[i+1]-x[i])
    return dict(kind="linear interpolation in sampled source coordinate",
                coordinate=key,target=target,model_bracket=[int(v["model_number"][i]),int(v["model_number"][i+1])],
                age_bracket_yr=[float(v["star_age"][i]),float(v["star_age"][i+1])],
                coordinate_bracket=[float(x[i]),float(x[i+1])],
                values=summarize({k:(1-weight)*v[k][i]+weight*v[k][i+1] for k in NEEDED}))


def weak_screen_lower_bound(q):
    """Bound candidate classical Debye gate from only known central species.

    All other baryonic species have nonnegative ion/electron charge moments;
    omitting them can only decrease the candidate formula's pair exponent.
    This is not the physical Chugunov screening used by the published run.
    """
    x,y,c,o=(float(q[k]) for k in ("center_h1","center_he4","center_c12","center_o16"))
    rho=10**float(q["log_center_Rho"]);t=10**float(q["log_center_T"])
    ye=x+.5*(y+c+o)
    moment_lower=ye+x+y+3*c+4*o
    fac=E_ESU**2/(K_B_CGS*t)*math.sqrt(4*math.pi*E_ESU**2*rho*moment_lower/(M_U_CGS*K_B_CGS*t))
    return dict(c12_p_exponent_lower=6*fac,o16_p_exponent_lower=8*fac,
                c12_p_known_active=x>0 and c>0,o16_p_known_active=x>0 and o>0,
                nominal_hot_domain=bool(1<=rho<=200 and 5e6<=t<=4e7),
                known_species_baryonic_fraction=x+y+c+o,
                exceeds_candidate_weak_gate=((x>0 and c>0 and 6*fac>.2) or (x>0 and o>0 and 8*fac>.2)))


def summarize(q):
    """Documented history units: log10 solar L/R, K and cgs central density."""
    return dict(age_since_pre_ms_start_yr=float(q["star_age"]),mass_msun=float(q["star_mass"]),
                center_h1=float(q["center_h1"]),center_he4=float(q["center_he4"]),
                luminosity_lsun=10**float(q["log_L"]),radius_rsun=10**float(q["log_R"]),
                teff_k=10**float(q["log_Teff"]),central_temperature_k=10**float(q["log_center_T"]),
                central_density_cgs=10**float(q["log_center_Rho"]),
                convective_core_mass_msun=float(q["mass_conv_core"]),
                # This ratio is for whole-star MESA luminosity categories,
                # not an integrated core profile and not a normalized gate.
                whole_star_pp_over_pp_plus_cno=1/(1+10**float(q["cno"]-q["pp"])),
                first_two_convective_region_mass_fraction=float(q["conv_mx1_top"]-q["conv_mx1_bot"]+
                                                               q["conv_mx2_top"]-q["conv_mx2_bot"]),
                log10_relative_running_energy_error=float(q["log_rel_run_E_err"]),
                candidate_classical_weak_screen_lower_bound=weak_screen_lower_bound(q))


def analyze_history(extracted,mesa_root):
    p=json.loads(extracted["PROVENANCE.json"])
    if (p["mesa"]["git_commit"]!=MESA_COMMIT or p["mesa"]["archive_md5"]!="994fd28f38da92efc80e38ca11d8317b"
            or p["run_configuration"]["inlists_modified"] or p["run_configuration"]["step_caps_applied"]):
        raise ValueError("published MESA source/run provenance mismatch")
    case=p["cases"]["star/1M_pre_ms_to_wd"]
    if case["testhub_sha256"]!=sha(extracted[CASE+"testhub.yml"]) or case["command_sha256"]!=sha(extracted[CASE+"command.txt"]):
        raise ValueError("published case provenance digest mismatch")
    for name in INLISTS:
        source=pinned_source_bytes(mesa_root,"star/test_suite/1M_pre_ms_to_wd/"+PurePosixPath(name).name)
        if source!=extracted[name]:raise ValueError(f"MESA pinned inlist mismatch: {name}")
    header,v=parse_history(extracted[HISTORY_PATH])
    if v["center_h1"][-1]>1e-4:raise ValueError("published test did not reach stated H depletion endpoint")
    events=[cross(v,"center_h1",h,descending=True) for h in (.5,.2,.05)]
    events.append(dict(kind="actual final recorded row",model_number=int(v["model_number"][-1]),
                       values=summarize({k:v[k][-1] for k in NEEDED})))
    bounds=[(int(v["model_number"][i]),weak_screen_lower_bound({k:v[k][i] for k in NEEDED}))
            for i in range(len(v["model_number"]))]
    rejects=[dict(model_number=n,**q) for n,q in bounds if q["nominal_hot_domain"] and q["exceeds_candidate_weak_gate"]]
    return dict(scope="external standard-MESA sanity reference; unmatched winds, mixing, age-zero and source physics",
                locally_executed_mesa=False,mesa_1m_source_case="1M_pre_ms_to_wd/LOGS_to_end_core_h_burn",
                source_provenance=dict(mesa=p["mesa"],sdk_and_compiler=p["sdk_and_compiler"],run_configuration=p["run_configuration"],case=case),
                history_header=header,history_rows=len(v["model_number"]),all_four_inlists_byte_identical=True,
                max_upward_center_h1_sample_difference=float(np.max(np.diff(v["center_h1"]))),
                recorded_events=events,known_active_classical_screen_rejects_inside_nominal_domain=rejects,
                central_density_200_boundary=cross(v,"log_center_Rho",np.log10(200),descending=False),
                source_profiles_included=False,held_out_3m_examined=False,matched_acceptance_gate_closed=False,
                history_selected_sha256={k:sha(raw) for k,raw in extracted.items()})


def make_report(mesa_root,rates_archive,rates_manifest,history_archive,history_manifest):
    root=Path(mesa_root)
    rev=subprocess.check_output(["git","-C",str(root),"rev-parse","HEAD"],text=True).strip()
    if rev!=MESA_COMMIT:raise ValueError("MESA source checkout not at pinned exact commit")
    check_archive(rates_archive,RATES_ARCHIVE);check_archive(history_archive,HISTORY_ARCHIVE)
    r=read_manifest(Path(rates_manifest).read_bytes(),RATES_MANIFEST_SHA)
    h=read_manifest(Path(history_manifest).read_bytes(),HISTORY_MANIFEST_SHA)
    with _zstd_stream(rates_archive) as f: actual=verify_rate_stream(f,r,root)
    if len(actual)!=92:raise ValueError("unexpected pinned raw rates file count")
    with _zstd_stream(history_archive) as f: extracted=extract_history_stream(f,h)
    return dict(mesa_commit=MESA_COMMIT,publisher_commit=PUBLISHER_COMMIT,
                rates_archive_sha256=RATES_ARCHIVE[1],rates_manifest_sha256=RATES_MANIFEST_SHA,
                history_archive_sha256=HISTORY_ARCHIVE[1],history_manifest_sha256=HISTORY_MANIFEST_SHA,
                authenticated_rate_source_files=actual,raw_rates_hydrated_from_github_lfs=False,
                actual_mesa_source_build_complete=False,standard_1m_history=analyze_history(extracted,root))


if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("mesa_root",type=Path);ap.add_argument("rates_archive",type=Path)
    ap.add_argument("rates_manifest",type=Path);ap.add_argument("history_archive",type=Path);ap.add_argument("history_manifest",type=Path)
    ap.add_argument("--output",type=Path,required=True);args=ap.parse_args()
    report=make_report(args.mesa_root,args.rates_archive,args.rates_manifest,args.history_archive,args.history_manifest)
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8")
