#!/usr/bin/env python3
"""Third-party exact check of W85 AP certificates; no submitted checker imports."""
import argparse
import json
from collections import Counter
from itertools import product
from pathlib import Path

def require(ok, text):
    if not ok:
        raise ValueError(text)

def base(k):
    return set(range(k-9,10-k)),set(range(-k,k+1))

def validate(k,C,D,terms,omitted=None):
    # Represent the exact coefficients of sum of mandatory equations at m=-1
    # by a dense vector, with each A,B,C,D variable occupying separate index.
    columns=[(f,z) for f,Z in [('A',range(-5,6)),('B',range(-5,6)),('C',sorted(C)),('D',sorted(D))] for z in Z]
    col={z:i for i,z in enumerate(columns)}
    v=[0]*len(columns)
    seen=set()
    U=0
    for x,y,f,z,c in terms:
        require(type(x) is int and type(y) is int and type(z) is int and type(c) is int,'non-integer term')
        require(-5<=x<=5 and -5<=y<=5 and c!=0,'term outside range')
        require(f in ('C','D') and (f,z)!=omitted,'invalid or duplicated-output label')
        key=(x,y,f,z);require(key not in seen,'duplicate term')
        seen.add(key)
        if f=='C':
            require(z==x+y and z in C and x-y not in D,'not C-only')
        else:
            require(z==x-y and z in D and x+y not in C,'not D-only')
            U+=c*y
        v[col['A',x]]+=c
        v[col['B',y]]+=c if f=='C' else -c
        v[col[f,z]]-=c
    require(all(a==0 for a in v),'coefficient dependency failed')
    require(0<abs(U)<23,'not a unit for all primes q>=23')
    return U

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--repo',type=Path,required=True)
    parser.add_argument('--certificate',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    a=parser.parse_args()
    data=json.loads(a.certificate.read_text())['extension']
    missing={(k,f,z) for k in range(1,5) for f,Z in zip(('C','D'),base(k)) for z in Z}
    count=0;terms=0;hist=Counter()
    for row in data['certificates']:
        k=row['k']; f,z=row['omitted_label']
        require((k,f,z) in missing,'unexpected/duplicate omitted label')
        missing.remove((k,f,z))
        U=validate(k,*base(k),row['terms'],(f,z))
        require(U==row['u'],'stored tilt coefficient mismatch')
        count+=1;terms+=len(row['terms']);hist[abs(U)]+=1
    require(not missing and count==80 and terms==570,'duplicate-slot census mismatch')
    require(hist==Counter({int(k):v for k,v in data['units'].items()}),'unit histogram mismatch')
    # Independently verify zero and one distinct active new projected labels.
    old_count=0;old_terms=0
    path=a.repo/'erdos-203/astra63-frontier/waves48-63-audit-notes/wave83/review/m6_ap'
    for k in range(1,5):
        C,D=base(k)
        pending={()}|{((f,z),) for f,Z in [('C',C),('D',D)] for z in range(-10,11) if z not in Z}
        for row in json.loads((path/f'ap_all_large_prime_k{k}.json').read_text()):
            extras=tuple(map(tuple,row['extra']))
            if len(extras)>1:continue
            require(extras in pending and row['k']==k and row['status']=='contradiction','bad old certificate')
            pending.remove(extras)
            Cnew=C|{z for f,z in extras if f=='C'};Dnew=D|{z for f,z in extras if f=='D'}
            U=validate(k,Cnew,Dnew,row['terms'])
            require(U==-row['rhs'],'old unit mismatch')
            old_count+=1;old_terms+=len(row['terms'])
        require(not pending,'missing active zero/one-label case')
    require(old_count==92,'wrong original case count')
    # Test every nontrivial residue m=-1 mod q for r=2,3 plus delayed r=4.
    samples=0;missing_pairs={}
    for extra in (-9,9):
        C=set(range(-8,9))|{extra}; pairs=[(x,y) for x,y in product(range(-5,6),repeat=2) if x+y not in C]
        require(len(pairs)==4 and Counter(x-y for x,y in pairs)==Counter({-1:1,0:2,1:1}),'wrong projected difference census')
        require({(x,y) for x,y in pairs if x-y==0}=={(-5,-5),(5,5)},'wrong diagonal lift pairs')
        missing_pairs[str(extra)]=pairs
        for q in (23,29,31,47):
            for r in (2,3,4):
                Q=q**r
                ti=range(1,q**(r-1)) if r<4 else (1,q,q*q, q**(r-1)-1)
                for t in ti:
                    m=-1+q*t
                    D={(x+m*y)%Q for x,y in pairs}
                    require(len(D)==4 and Counter(z%q for z in D)==Counter({q-1:1,0:2,1:1}),'construction failed')
                    require(all((x+y)%Q in {c%Q for c in C} or (x+m*y)%Q in D for x,y in product(range(-5,6),repeat=2)),'cover failed')
                    samples+=1
    out={'status':'PASS','duplicate_cases':count,'duplicate_terms':terms,'duplicate_units':dict(hist),'zero_and_one_new_cases':old_count,'zero_and_one_new_terms':old_terms,'construction_samples':samples,'construction_missing_pairs':missing_pairs}
    a.out.write_text(json.dumps(out,sort_keys=True,separators=(',',':'))+'\n');print(json.dumps(out,sort_keys=True))
if __name__=='__main__':main()
