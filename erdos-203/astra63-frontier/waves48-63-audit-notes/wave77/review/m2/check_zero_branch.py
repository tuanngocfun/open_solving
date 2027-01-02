#!/usr/bin/env python3
"""Diagnostic patch on exact submitted T01 only: restore zero e2, visit no nonzero rays."""
import hashlib,json,sys
from pathlib import Path

def need(c,msg):
    if not c:raise ValueError(msg)

p=Path(sys.argv[1]);source=p.read_text();ledger=json.loads(Path(sys.argv[2]).read_text())
need(hashlib.sha256(p.read_bytes()).hexdigest()=='c63a8a93e3964f7fdebb299b2c2f82f813007716abb77d572c239411fbe6ba75', 'expected source sha')
a='dfs(E0, 3, None)';b='for u, v in valid_rays:\n';need(source.count(a)==1 and source.count(b)==1,'patch mismatch')
ns={'__name__':'corrected_zero_only'};exec(compile(source.replace(a,'dfs(extend_state(E0, 2, [0]*4, t), 3, None)').replace(b,'for u, v in []:\n'),str(p),'exec'),ns)
keys=[e for e in ledger['keys'] if e['status'] in ('LOCAL_COVER','HOLD_HIGHER_NULLITY','KNOWN_LOCAL_COVER_HIGHER_NULLITY')];out=[]
need(len(keys)==22,'key count');
for r in keys:
    t,q,m=tuple(r['shape']),r['q'],r['m'];z=ns['enumerate_key_exact'](t,q,m);out.append(z);print(t,q,m,z['normalized_covers'],z['elapsed_ms'],flush=True)
need(sum(z['normalized_covers'] for z in out)==0,'nonzero actual zero-weight2 cover count')
print('PASS corrected zero-weight2 branch excludes all 22 keys')
