#!/usr/bin/env python3
import json, hashlib, itertools, sys
from pathlib import Path
from math import prod
root=Path(sys.argv[1])
review=Path(sys.argv[2])
prior=Path(sys.argv[3])
def require(c, msg):
    if not c: raise ValueError(msg)
def read(path): return json.loads(path.read_text())
# Independent direct product of geometric factors, not polynomial inversion.
p=13
A={1,2,11,12}
B=set(range(p))-{6,7}
C={0,1,2,6,7,11,12}
D={4,5,6,7,8,9}
uncovered=[(x,y) for x in A for y in B if (x+y)%p not in C and (x+2*y)%p not in D]
require(not uncovered,'q13 uncovered')
def geometric_moments(S,n):
    a=[1]+[0]*n
    for x in sorted(S):
        a=[sum(a[i-j]*pow(x,j,p) for j in range(i+1))%p for i in range(n+1)]
    return a
a=geometric_moments(A,15)
b=geometric_moments(B,15)
require([a[i] for i in (6,8,12,14)]==[7,3,1,5],'A moments')
require([b[i] for i in (12,14)]==[1,3],'B moments')
# Regenerate symbolic formal coordinate-count diagnostics without using implementation.
tuples=[(4,11,7,6),(2,2,2,2),(3,3,3,3),(4,4,4,4),(5,5,5,5),(3,5,4,4),(4,6,5,5)]
count=sum(k>x or k>y for (x,y,_,_) in tuples for k in range(2,7))
contra=sum(any(w%2==0 for w in range(alpha+1,k+1)) for alpha in (2,3,4) for k in range(2,7))
require((count,contra)==(17,7),'counts')
# Check pinned support exactly equals historical source, row memberships and multiplicities.
pin=read(root/'w104_h3_pinned_support_48.json')
prev=read(prior)
require(hashlib.sha256(prior.read_bytes()).hexdigest()==pin['source_ledger_sha256'],'source hash')
old={str(r['row_index']):set(int(p) for p in r['bad_primes']) for r in prev['rows']}
new={k:set(int(p) for p in v.get('bad_primes',v.get('primes'))) for k,v in pin['rows'].items()}
require(old==new,'row support differs')
union=set().union(*new.values())
require(union==set(map(int,pin['primes'])),'union')
cert=pin['row_32_cofactor_certificate']
require(prod(map(int,cert['factors']))==int(cert['product']),'row32 product')
require(set(map(int,cert['factors']))<=new['32'],'row32 membership')
actual=read(review/'all48.json')
rows=actual['rows']
require([r['row_index'] for r in rows]==list(range(1,49)),'actual membership')
diffs=[]
for x,y in zip(rows,prev['rows']):
    if x!=y: diffs.append({'row':x['row_index'],'fields':sorted(k for k in x.keys()|y.keys() if x.get(k)!=y.get(k))})
require(not diffs,'row field diffs '+str(diffs))
require(actual['summary']==prev['summary'],'summary')
require(actual['status']=='PASS' and actual['summary']['total_unfactored_cofactors']==0,'status')
# independently evaluate live-root univariate polys and check no duplication.
import sympy as sp
m=sp.Symbol('m')
counts=0
for r in rows:
    fp=sp.Poly(r['fp_expr'],m)
    pairs=set()
    for d in r['live_branches']:
        q,t=d['q'],d['m']
        require(q in new[str(r['row_index'])] and 0<=t<q,'root scope')
        val=0
        for c in fp.all_coeffs(): val=(val*t+int(c))%q
        require(val==0,'live root')
        require((q,t) not in pairs,'duplicate')
        pairs.add((q,t)); counts+=1
    require(len(pairs)==r['live_count'],'live count')
print(json.dumps({'q13_grid_points':len(A)*len(B),'uncovered':uncovered,'A_complete_homogeneous':a,'B_complete_homogeneous':b,'active_slot_diagnostics':count,'formal_recurrence_contradictions':contra,'source_hash':pin['source_ledger_sha256'],'support_rows':len(old),'distinct_primes':len(union),'incidences':sum(map(len,new.values())),'row32_product_verified':True,'replay_rows':len(rows),'row_field_differences':diffs,'live_roots_verified':counts,'summary':actual['summary'],'status':'PASS'},indent=2))
