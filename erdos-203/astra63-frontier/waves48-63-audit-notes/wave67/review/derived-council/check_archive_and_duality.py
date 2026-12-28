#!/usr/bin/env python3
"""Verify pinned Wave67/Wave64 archives and the H3 complement involution.

Usage: python3 -B -O check_archive_and_duality.py W67.zip W64.zip
No package code imported or executed. Only hashes, shapes, and direct grid predicates.
"""
import hashlib
import json
import sys
import zipfile
from pathlib import PurePosixPath

W67_HASH='21a48fa85bb03c3fab071fa0e386fc749432335839a3acebc44c0a6a912d8e64'
W64_HASH='8b97000002e34b8475c56a4f8cead1dfb3d6ae3211fdcb2614325e24b017c5a0'
def need(ok,msg):
    if not ok: raise RuntimeError(msg)

def check_archive(filename,expected,expected_count):
    with open(filename,'rb') as f:
        digest=hashlib.file_digest(f,'sha256').hexdigest()
    need(digest==expected,'archive digest mismatch')
    with zipfile.ZipFile(filename) as z:
        members=z.infolist()
        names=[i.filename for i in members]
        need(len(names)==expected_count+1 and len(set(names))==len(names),'bad entry census')
        need(all(not i.is_dir() and not PurePosixPath(i.filename).is_absolute()
                 and '..' not in PurePosixPath(i.filename).parts for i in members),'bad member name')
        need(z.testzip() is None,'CRC error')
        manifest={}
        for row in z.read('SHA256SUMS.txt').decode('utf-8').splitlines():
            if not row.strip(): continue
            h,p=row.split(maxsplit=1)
            p=p.removeprefix('*').removeprefix('./')
            need(p not in manifest,'duplicate manifest entry '+p)
            manifest[p]=h
        need(set(manifest)==set(names)-{'SHA256SUMS.txt'},'manifest mismatch')
        for p,h in manifest.items():
            need(hashlib.sha256(z.read(p)).hexdigest()==h,'entry digest mismatch '+p)
        print(f'ARCHIVE PASS: SHA-256={digest}, physical={len(names)}, manifest={len(manifest)}/{expected_count}, CRC valid')
        return manifest

def norm(S): return tuple(sorted(S))
def shape(sets): return tuple(map(len,sets))
def cover_ok(sets,m,q):
    A,B,C,D=sets
    return all((x+y)%q in C or (x+m*y)%q in D for x in A for y in B)

def transform(sets,q):
    A,B,C,D=sets
    F=set(range(q))
    return (norm(F-set(C)),norm((-y)%q for y in B),norm(F-set(A)),norm(D))

def sample_checks(filename):
    with zipfile.ZipFile(filename) as z:
        rec=json.loads(z.read('01_h3_reciprocal_9_candidates/h3_all10_reciprocal_summary.json'))
    surviving=[i for i in rec['candidates'] if i['status']=='SURVIVES']
    need(len(surviving)==5 and sum(i['full_normalized_covers'] for i in surviving)==552,'bad summary')
    for i in surviving:
        sets=tuple(map(tuple,i['sample_cover']))
        q,m=i['q'],i['m']
        need(shape(sets)==tuple(i['tuple']) and all(len(set(s))==len(s) and sum(s)%q==0 for s in sets),'bad sample size/centering')
        need(cover_ok(sets,m,q),'bad sample coverage')
        transformed=transform(sets,q)
        need(cover_ok(transformed,(1-m)%q,q),'duality fails on sample')
        need(transform(transformed,q)==sets,'duality not involution')
        need(all(sum(s)%q==0 for s in transformed),'duality loses centering')
        for lam in range(1,q):
            dilate=lambda ss: tuple(norm((lam*x)%q for x in S) for S in ss)
            need(dilate(transformed)==transform(dilate(sets),q),'duality not equivariant')
        partner=[j for j in surviving if (j['q'],j['m'],tuple(j['tuple']))==(q,(1-m)%q,shape(transformed))]
        if partner:
            need(len(partner)==1 and partner[0]['orbit_sizes']==i['orbit_sizes'] and partner[0]['full_normalized_covers']==i['full_normalized_covers'],'recorded orbit mismatch')
        print(f"ROW {i['row']} q={q} m={m}: direct {len(sets[0])*len(sets[1])}/{len(sets[0])*len(sets[1])}; transform {shape(transformed)} m'={(1-m)%q}; partner {partner[0]['row'] if partner else 'outside supplied census'}")

if __name__=='__main__':
    need(len(sys.argv)==3,'expected W67 and W64 archive paths')
    check_archive(sys.argv[1],W67_HASH,25)
    m64=check_archive(sys.argv[2],W64_HASH,392)
    sample_checks(sys.argv[1])
    print('W64 required replay input references (not a replay):')
    for p,h in sorted(m64.items()):
        if ('wave_64/w64_s3/replay_inputs/' in p or
            'wave_64/w64_s4/s17_in95' in p or
            'wave_62/w62_s5_dir2_s19/s19_in95_100_sb_w62.tsv' in p or
            'wave_63/w63_s5_S18/s18_' in p or
            'wave_62/w62_s4_dir2_s18/s18_sb_closed_cumulative_w62.tsv' in p):
            print(h+'  '+p)
