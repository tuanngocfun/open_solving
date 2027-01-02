#!/usr/bin/env python3
"""Independent finite mathematical contract oracle.
Usage: python -B jtree_contract.py INCOMING [CPP_BINARY]
No assumptions about factor tables, residue domains or min-cost calculation are imported.
"""
import copy
import hashlib
import itertools
import json
import math
from pathlib import Path
import random
import sys
sys.path.insert(0, sys.argv[1])
import w100_jtree_cert_v2 as s

def req(cond,msg):
    if not cond:
        raise AssertionError(msg)

def primes(L):
    g=math.gcd(2**L-1,3**L-1)
    p=2
    ps=[]
    while p*p<=g:
        if g%p==0:
            ps.append(p)
            while g%p==0:g//=p
        p+=1 if p==2 else 2
    if g>1:ps.append(g)
    return ps

def bits(points,p):
    ret={0:0}
    for i,(a,b) in enumerate(points):
        r=(-pow(pow(2,a,p)*pow(3,b,p),-1,p))%p
        ret[r]=ret.get(r,0)|(1<<i)
    return ret

def union(items):
    u=0
    for i in items:u|=i
    return u

def brute(L,points,bags,edges):
    ps=primes(L)
    bins=[bits(points,p) for p in ps]
    H=sum(max(map(int.bit_count,b.values())) for b in bins)
    loc={p:i for i,p in enumerate(ps)}
    bags=[[loc[p] for p in b] for b in bags]
    seps=[sorted(set(bags[i])&set(bags[j])) for i,j in edges]
    maxupper=0
    maxcover=0
    count=0
    for selected in itertools.product(*(tuple(set(b.values())) for b in bins)):
        bound=sum(union(selected[i] for i in b).bit_count() for b in bags)-sum(union(selected[i] for i in sep).bit_count() for sep in seps)
        actual=union(selected).bit_count()
        req(actual<=bound, "tree union bound")
        maxupper=max(maxupper,bound)
        maxcover=max(maxcover,actual)
        count+=1
    return ps,H,H-maxupper,maxcover,count

def cert_hash(c):
    return hashlib.sha256(json.dumps({k:v for k,v in c.items() if k!="cert_sha256"},sort_keys=True,separators=(",",":"),ensure_ascii=True).encode()).hexdigest()

def rehash(c):
    c["cert_sha256"]=cert_hash(c)
    return c

rng=random.Random(10200)
count=0
assignments=0
strict=0
dual=0
owner_cases=0
duplicates_cases=0
empty_cases=0
rows=[]
for L in (1,4,5,6,12,18,24,30,36,48,60):
    ps=primes(L)
    for width in (1,2,3,4):
        for k in range(3):
            n=[0,3,5][k]
            pts=sorted((rng.randrange(min(L,5)),rng.randrange(min(L,5))) for _ in range(n))
            if k==2:pts[-1]=pts[-2]
            pts.sort()
            if k==0:
                bags=[[p] for p in ps]
                edges=[]
            elif k==1:
                centers=ps[:min(width,max(0,len(ps)-1))]
                bags=[sorted(centers+[p]) for p in ps[len(centers):]]
                edges=[(i,i+1) for i in range(len(bags)-1)]
            else:
                bags=[ps[i:i+width+1] for i in range(0,len(ps),width+1)]
                edges=[(i,i+1) for i in range(len(bags)-1)]
            _,H,C,actual,qty=brute(L,pts,bags,edges)
            # choose last containing bag independently, not default first owner
            owner={p:max(i for i,b in enumerate(bags) if p in b) for p in ps}
            c=s.build_jtree_cert_v2(L,pts,bags,edges,width,owner)
            req(c['H']==H and c['min_cost']==C and c['n']==len(pts),'objective mismatch')
            req(c['strict_unsat']==(C>H-len(pts)),'strict gate')
            req(not c['strict_unsat'] or actual<len(pts),'finite full cover contradiction')
            req(c["cert_sha256"]==cert_hash(c),'canonical digest')
            ok,err=s.verify_jtree_cert_v2(c,sys.argv[2] if len(sys.argv)>2 else None)
            req(ok,err)
            count+=1
            assignments+=qty
            strict+=c['strict_unsat']
            owner_cases+=bool(ps)
            duplicates_cases+=len(set(pts))<len(pts)
            empty_cases+=not pts
            dual+=len(sys.argv)>2
            rows.append((L,width,k,H,C,actual,qty))
# Ordinary consistency controls on a genuine certificate with all fields populated.
L=12
c=s.build_jtree_cert_v2(L,[(0,0),(1,0),(2,0),(3,0)],[[5,7],[7,13]],[(0,1)],1)
controls={}
variants={
  "extra": lambda x:x.update(unrelated=1),
  "float_point":lambda x:x["points"][0].__setitem__(0,0.0),
  "float_prime":lambda x:x["prime_records"][0].__setitem__("p",5.0),
  "boolean_count":lambda x:x.__setitem__("H",True),
  "wrong_n":lambda x:x.__setitem__("n",5),
  "wrong_threshold":lambda x:x.__setitem__("H_minus_n",x["H_minus_n"]+1),
  "wrong_witness":lambda x:x.__setitem__("witness_D",x["witness_D"]+1),
  "wrong_owner":lambda x:x["prime_owner_bag"].__setitem__("5",1),
  "wrong_separator":lambda x:x["separators"].__setitem__("0-1",[]),
  "wrong_dp_digest":lambda x:x.__setitem__("dp_table_digest","0"*64),
  "wrong_residue":lambda x:x["witness_r"].__setitem__("5",5),
  "missing_pool_record":lambda x:x["prime_records"].pop(),
}
for name,modify in variants.items():
    d=copy.deepcopy(c)
    modify(d)
    ok,err=s.verify_jtree_cert_v2(rehash(d))
    req(not ok,f"bad metadata accepted: {name}")
    controls[name]=err
# Plain mathematical API quirks, not certificate exceptions.
coerced=s.build_jtree_cert_v2(12,[(0.25,0)],[[5,7],[7,13]],[(0,1)],1)
req(coerced["points"]==[[0,0]] and s.verify_jtree_cert_v2(coerced)[0],"builder coercion behavior")
print(json.dumps({
    "valid_cases":count,"assignments":assignments,"strict_cases":strict,
    "empty_point_cases":empty_cases,"duplicate_point_cases":duplicates_cases,
    "valid_arbitrary_owner_cases":owner_cases,"dual_cases":dual,
    "controls":controls,"builder_coerces_fractional_point":True,
    "rows":rows},indent=2,sort_keys=True))
