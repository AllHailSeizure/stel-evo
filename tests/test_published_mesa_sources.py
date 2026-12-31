"""Source archive integrity, MESA authority checks and sparse event parsing."""
import io
from pathlib import Path
import tarfile
import subprocess

import verify_published_mesa_sources as audit

import numpy as np
import pytest

from verify_published_mesa_sources import (NEEDED,check_archive,cross,extract_history_stream,
                                         parse_history,read_manifest,sha,verify_rate_stream,weak_screen_lower_bound)


def archive(entries):
    b=io.BytesIO()
    with tarfile.open(fileobj=b,mode='w') as t:
        for name,raw in entries:
            item=tarfile.TarInfo(name);item.size=len(raw);t.addfile(item,io.BytesIO(raw))
    b.seek(0);return b


def test_actual_rates_archive_bytes_match_authoritative_file_or_lfs_pointer(tmp_path,monkeypatch):
    rows=[('rates_data/a',b'ordinary'),('rates_data/b',b'external bytes')]
    expected={name:(len(raw),sha(raw)) for name,raw in rows}
    def git(*args):return subprocess.check_output(["git","-C",str(tmp_path),*args],stderr=subprocess.DEVNULL)
    git("init");git("config","user.name","Fixture");git("config","user.email","fixture@example.invalid")
    root=tmp_path/'data/rates_data';root.mkdir(parents=True)
    (root/'a').write_bytes(rows[0][1])
    n,d=expected[rows[1][0]]
    p=root/'b'
    pointer=f'version https://git-lfs.github.com/spec/v1\noid sha256:{d}\nsize {n}\n'
    p.write_bytes(pointer.encode())
    git("add",".");git("commit","-m","pin reference")
    monkeypatch.setattr(audit,"MESA_COMMIT",git("rev-parse","HEAD").decode().strip())
    # Mutable working-tree files and even a newly committed source cannot
    # substitute for incoming data and the independently pinned object.
    (root/'a').write_bytes(b'wrong___');p.write_bytes(pointer.replace(d,'0'*64).encode())
    git("add",".");git("commit","-m","change worktree")
    result=verify_rate_stream(archive(rows),expected,tmp_path)
    assert result['rates_data/a']['source']=='MESA ordinary Git bytes'
    assert result['rates_data/b']['source']=='MESA LFS SHA256'
    monkeypatch.setattr(audit,"MESA_COMMIT",git("rev-parse","HEAD").decode().strip())
    with pytest.raises(ValueError,match='OID mismatch'):
        verify_rate_stream(archive(rows[1:]),{rows[1][0]:expected[rows[1][0]]},tmp_path)
    with pytest.raises(ValueError,match='ordinary source bytes mismatch'):
        verify_rate_stream(archive(rows),expected,tmp_path)
    monkeypatch.setattr(audit,"MESA_COMMIT",git("rev-parse","HEAD^").decode().strip())
    with pytest.raises(ValueError,match='content checksum'):
        verify_rate_stream(archive([(rows[0][0],b'wrong___'),rows[1]]),expected,tmp_path)
    with pytest.raises(ValueError,match='missing'):
        verify_rate_stream(archive(rows[:1]),expected,tmp_path)
    with pytest.raises(ValueError,match='unsafe'):
        verify_rate_stream(archive([('../unsafe',b'bad'),*rows]),expected,tmp_path)


def test_manifest_and_selected_history_checks(tmp_path):
    raw=b'hello';expected={'selected':(5,sha(raw))}
    line=f'{sha(raw)}\t5\tselected\n'.encode()
    assert read_manifest(line,sha(line))==expected
    with pytest.raises(ValueError,match='checksum'):
        read_manifest(line,'0'*64)
    unsafe=line.replace(b'selected',b'../selected')
    with pytest.raises(ValueError,match='unsafe'):
        read_manifest(unsafe,sha(unsafe))
    result=extract_history_stream(archive([('unrelated',b'private hold-out not read'),('selected',raw)]),expected,{'selected'})
    assert result=={'selected':raw}
    with pytest.raises(ValueError,match='checksum'):
        extract_history_stream(archive([('selected',b'world')]),expected,{'selected'})
    p=tmp_path/'data';p.write_bytes(raw);check_archive(p,(5,sha(raw)))
    with pytest.raises(ValueError,match='archive checksum'):
        check_archive(p,(6,sha(raw)))


def test_sparse_history_log_units_and_crossing_bracket():
    defaults=dict(model_number=2,num_zones=100,star_age=1.,star_mass=1.,center_h1=.7,center_he4=.28,center_c12=.005,center_o16=.01,
                  log_L=0.,log_R=0.,log_Teff=3.,log_center_T=7.,log_center_Rho=2.,mass_conv_core=0.,
                  conv_mx1_top=1.,conv_mx1_bot=.98,conv_mx2_top=0.,conv_mx2_bot=0.,pp=0.,cno=-2.,log_rel_run_E_err=-8.)
    rows=[defaults,dict(defaults,model_number=10,star_age=11.,center_h1=.3,center_he4=.68,log_L=2.,log_center_Rho=3.)]
    header='1\nversion_number\n"r26.4.1"\n\n'+' '.join(str(i+1) for i in range(len(NEEDED)))+'\n'+' '.join(NEEDED)+'\n'
    body='\n'.join(' '.join(str(r[k]) for k in NEEDED) for r in rows)
    _,v=parse_history((header+body).encode())
    event=cross(v,'center_h1',.5,descending=True)
    assert event['model_bracket']==[2,10]
    assert event['age_bracket_yr']==[1.,11.]
    q=event['values']
    assert q['center_h1']==pytest.approx(.5)
    assert q['age_since_pre_ms_start_yr']==pytest.approx(6.)
    assert q['luminosity_lsun']==pytest.approx(10.)  # interpolate logged quantity, not linear L
    assert q['central_density_cgs']==pytest.approx(10**2.5)
    assert q['first_two_convective_region_mass_fraction']==pytest.approx(.02)
    assert q['whole_star_pp_over_pp_plus_cno']==pytest.approx(1/1.01)
    b=weak_screen_lower_bound(defaults)
    assert b['c12_p_known_active'] and b['o16_p_known_active'] and b['exceeds_candidate_weak_gate']
    assert b['o16_p_exponent_lower']/b['c12_p_exponent_lower']==pytest.approx(8/6)
    with pytest.raises(ValueError,match='absent or ambiguous'):
        cross(v,'center_h1',.1,descending=True)
    with pytest.raises(ValueError,match='release'):
        parse_history((header.replace('r26.4.1','r24.08.1')+body).encode())
    v['center_h1']=np.array([.2,.1]);
    with pytest.raises(ValueError,match='absent or ambiguous'):
        cross(v,'center_h1',.5,descending=True)
