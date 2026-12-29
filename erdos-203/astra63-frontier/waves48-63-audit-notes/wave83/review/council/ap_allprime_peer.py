"""Independent verifier of named mandatory rows, exact integer contradictions,
and all-prime AP witnesses. No import from the generator."""
from collections import Counter
from itertools import product, combinations
from pathlib import Path
import json
def need(cond,*msg):
    if not cond:raise ValueError(msg)
base=Path(__file__).resolve().parent.parent/'m6_ap'
expected_witnesses={(-10,-9),(-10,9),(-9,10),(9,10)}
count=Counter(); rhs_seen=set(); all_witnesses=set()
for k in range(1,5):
    records=json.loads((base/f'ap_all_large_prime_k{k}.json').read_text())
    c0=set(range(k-9,10-k));d0=set(range(-k,k+1))
    active=tuple((f,z) for f,S in [('C',c0),('D',d0)] for z in range(-10,11) if z not in S)
    need(len(active)==22,k)
    expected={x for n in range(3) for x in combinations(active,n)}
    seen=set()
    for rec in records:
        need(rec['k']==k,k)
        extra=tuple(tuple(x) for x in rec['extra'])
        need(extra in expected and extra not in seen,k,extra)
        seen.add(extra)
        C=c0|{z for f,z in extra if f=='C'}
        D=d0|{z for f,z in extra if f=='D'}
        # Mathematically forced rows reconstructed directly from pair membership.
        if rec['status']=='contradiction':
            v=Counter();bval=0; used=set()
            for a,b,f,z,coef in rec['terms']:
                need(type(coef)==int and coef!=0 and (a,b) not in used,k,extra,a,b,coef)
                used.add((a,b));need(a in range(-5,6) and b in range(-5,6),a,b)
                s=a+b;d=a-b
                need((s in C) != (d in D),'not mandatory',k,extra,a,b)
                need((f,z)==(('C',s) if s in C else ('D',d)),k,extra,a,b,f,z)
                v[('A',a)]+=coef;v[('B',b)]+=coef if f=='C' else -coef;v[(f,z)]-=coef
                bval+=(-b*coef if f=='D' else 0)
            need(not any(v.values()) and bval==rec['rhs'] and 0<abs(bval)<23, k,extra,v,bval)
            count['contradictions']+=1;rhs_seen.add(abs(bval))
        elif rec['status']=='cover_all_depth':
            need(k==1 and len(extra)==2 and all(f=='C' for f,z in extra),rec)
            ex=tuple(z for f,z in extra);need(ex in expected_witnesses and ex not in all_witnesses,rec)
            all_witnesses.add(ex)
            miss=[(a,b) for a,b in product(range(-5,6),repeat=2) if a+b not in C]
            need(miss==[tuple(x) for x in rec['missing_pairs']] and len(miss)==3 and {a-b for a,b in miss}==D,rec)
            # Direct all-pair construction check for several higher digits and primes.
            for q in (23,29,31,101):
                for r in (2,3,4):
                    for t in (0,1,q-1,q,q*q+1):
                        n=q**r;m=-1+q*t
                        ds={(a+m*b)%n for a,b in miss}
                        need(len(ds)==len(D) and {z%q for z in ds}=={z%q for z in D},q,r,t)
                        need(all((a+b)%n in {c%n for c in C} or (a+m*b)%n in ds for a,b in product(range(-5,6),repeat=2)),q,r,t)
                        count['cover_samples']+=1
            count['cover_families']+=1
        else:raise ValueError(rec)
    need(seen==expected,k,len(seen),len(expected))
    count['active_configurations']+=len(records)
need(all_witnesses==expected_witnesses,all_witnesses)
need(count['active_configurations']==1016 and count['contradictions']==1012 and count['cover_families']==4,count)
print(json.dumps(dict(counts=count,absolute_rhs_values=sorted(rhs_seen),witness_families=sorted(all_witnesses)),indent=2))
