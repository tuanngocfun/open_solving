#!/usr/bin/env python3
"""Independent checks of inherited AP and q17 finite certificates; no source import."""
from collections import defaultdict, Counter
from itertools import product, combinations
from pathlib import Path
import argparse,json
def require(v):
    if not v: raise ValueError('failed invariant')
def cb(k): return set(range(k-9,10-k)), set(range(-k,k+1))
def verify_terms(c,d,terms,expected,omit=None):
    sums=defaultdict(int); seen=set(); u=0
    for x,y,f,z,w in terms:
        require(all(type(a) is int for a in (x,y,z,w)) and w and -5<=x<=5 and -5<=y<=5)
        require((x,y,f,z) not in seen and (f,z)!=omit)
        seen.add((x,y,f,z))
        require((f=='C' and z==x+y and z in c and x-y not in d) or (f=='D' and z==x-y and z in d and x+y not in c))
        sums['A',x]+=w; sums['B',y]+=w if f=='C' else -w; sums[f,z]-=w
        if f=='D': u+=w*y
    require(not any(sums.values()) and u==expected and 0<abs(u)<23)
def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--repo',type=Path,required=True); ap.add_argument('--out',type=Path,required=True); a=ap.parse_args()
    b=a.repo/'erdos-203/astra63-frontier/waves48-63-audit-notes'
    n=Counter(); pairs=list(product(range(-5,6),repeat=2)); families=[]
    for k in range(1,5):
        c0,d0=cb(k); additions=[(f,z) for f,s in [('C',c0),('D',d0)] for z in range(-10,11) if z not in s]
        want={frozenset(x) for j in range(3) for x in combinations(additions,j)}; seen=set()
        for row in json.loads((b/f'wave83/review/m6_ap/ap_all_large_prime_k{k}.json').read_text()):
            ex=frozenset(map(tuple,row['extra'])); require(ex in want and ex not in seen and row['k']==k);seen.add(ex)
            c=c0|{z for f,z in ex if f=='C'}; d=d0|{z for f,z in ex if f=='D'}
            require(all(x+y in c or x-y in d for x,y in pairs))
            if row['status']=='contradiction':
                verify_terms(c,d,row['terms'],-row['rhs']);n['contradictions']+=1;n['terms']+=len(row['terms'])
                if len(ex)<=1:n['zero_one']+=1;n['zero_one_terms']+=len(row['terms'])
            else:
                missing=[(x,y) for x,y in pairs if x+y not in c]; require(row['status']=='cover_all_depth' and k==1 and len(missing)==3 and {x-y for x,y in missing}==d)
                require(len({x-y for x,y in missing})==len(missing));families.append(sorted(z for f,z in ex));n['families']+=1
        require(seen==want);n['configurations']+=len(seen)
    data=json.loads((b/'wave85/review/ap/independent_ap.json').read_text())['extension']
    want={(k,f,z) for k in range(1,5) for f,s in zip('CD',cb(k)) for z in s}
    for row in data['certificates']:
        k=row['k']; f,z=row['omitted_label'];want.remove((k,f,z));verify_terms(*cb(k),row['terms'],row['u'],(f,z));n['duplicates']+=1;n['duplicate_terms']+=len(row['terms'])
    require(not want)
    for s in json.loads((b/'wave79/review/q17/independent_q17.json').read_text()):
        seen=set()
        for e in s['entries']:
            A,B,C,D=map(set,e['cover']); key=tuple(frozenset(x) for x in (A,B,C,D));require(key not in seen);seen.add(key)
            require([len(x) for x in (A,B,C,D)]==s['shape'] and all(0<=z<17 for t in (A,B,C,D) for z in t))
            cells=list(product(A,B)); require(all((x+y)%17 in C or (x+s['m']*y)%17 in D for x,y in cells)); n['q17_pairs']+=len(cells)
            sums=defaultdict(int);rhs=0;ts=set()
            for x,y,z,w in e['certificate']['rows']:
                require(x in A and y in B and (x+y)%17==z and z in C and (x+s['m']*y)%17 not in D and w%17 and (x,y,z) not in ts)
                ts.add((x,y,z)); sums['A',x]+=w;sums['B',y]+=w;sums['C',z]-=w;rhs-=w*((x+y-z)//17);n['q17_terms']+=1
            require(all(x%17==0 for x in sums.values()) and rhs%17==e['certificate']['rhs_mod17'] and rhs%17!=0);n['q17_covers']+=1
    require(n['configurations']==1016 and n['contradictions']==1012 and n['terms']==8009 and n['duplicates']==80 and n['duplicate_terms']==570 and n['q17_covers']==224 and n['q17_terms']==4330)
    out=dict(status='PASS',counts=dict(n),families=families);a.out.write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__': main()
