#!/usr/bin/env python3
"""Exact square extraction, independent bounded SymPy factor search, no unsupported cert claim."""
from pathlib import Path
import json,sys,math
import sympy as sp
def need(c,m):
 if not c:raise ValueError(m)
rows=[json.loads(s) for s in Path(sys.argv[1]).read_text().splitlines() if s.startswith('{')]
need(len(rows)==48,'rows')
complete=0;pseen=set();parts=[]
for r in rows:
 n=int(r['residual'])
 if n==1:continue
 root=math.isqrt(n)
 if root*root!=n:root=n;mult=1
 else:mult=2
 fs={int(p):int(e)*mult for p,e in sp.factorint(root,limit=200000).items()}
 need(math.prod(p**e for p,e in fs.items())==n,'product row '+str(r['row']))
 known={str(p):e for p,e in fs.items() if sp.isprime(p)}
 cof={str(p):e for p,e in fs.items() if not sp.isprime(p)}
 pseen.update(map(int,known));complete+=not cof
 if cof:parts.append(r['row'])
 print(json.dumps({'row':r['row'],'square_mult':mult,'factorization':known,'unresolved':cof,'complete_probable':not cof}),flush=True)
print(json.dumps({'scoped_residual_count':45,'complete_probable':complete,'partial_rows':parts,'distinct_reported_primes':len(pseen),'above64_pseudoprime_status_only':sum(p>=2**64 for p in pseen)}),flush=True)
