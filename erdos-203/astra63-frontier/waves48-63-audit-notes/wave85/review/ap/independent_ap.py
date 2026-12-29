#!/usr/bin/env python3
"""Independent sparse exact arithmetic audit and one-extra multiplicity extension."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from math import gcd, lcm
import argparse,json

def need(x,msg):
    if not x: raise ValueError(msg)

def forced_rows(k,extras=(),omit=()):
    A=range(-5,6)
    C=set(range(k-9,10-k))|{z for f,z in extras if f=='C'}
    D=set(range(-k,k+1))|{z for f,z in extras if f=='D'}
    rows={}
    for x,y in product(A,A):
        cs=x+y in C; ds=x-y in D
        need(cs or ds,'uncovered base')
        if cs==ds: continue
        f,z=('C',x+y) if cs else ('D',x-y)
        if (f,z) in omit: continue
        rows[(x,y,f,z)]={('A',x):1,('B',y):1 if cs else -1,(f,z):-1}
    return rows,C,D

def audit(base):
    counts=Counter();units=Counter(); constructions=[]
    for k in range(1,5):
        _,C,D=forced_rows(k)
        add=[(f,z) for f,Z in (('C',C),('D',D)) for z in range(-10,11) if z not in Z]
        pending={frozenset(a) for n in range(3) for a in combinations(add,n)}
        need(len(pending)==254,'config count')
        for item in json.loads((base/f'wave83/review/m6_ap/ap_all_large_prime_k{k}.json').read_text()):
            extra=frozenset(map(tuple,item['extra']))
            need(item['k']==k and extra in pending,'unexpected config')
            pending.remove(extra); rows,C,D=forced_rows(k,extra); counts['configurations']+=1
            if item['status']=='contradiction':
                v=Counter();u=0;used=set()
                for x,y,f,z,c in item['terms']:
                    key=(x,y,f,z)
                    need(key in rows and key not in used and type(c) is int and c!=0,'bad mandatory term')
                    used.add(key)
                    for label,coeff in rows[key].items():v[label]+=c*coeff
                    if f=='D':u+=y*c
                    counts['terms']+=1
                need(not any(v.values()) and u==-item['rhs'] and 0<abs(u)<23,'bad unit')
                units[abs(u)]+=1;counts['contradictions']+=1;counts[f'extras_{len(extra)}']+=1
            else:
                need(item['status']=='cover_all_depth','bad status')
                missing=[(x,y) for x,y in product(range(-5,6),repeat=2) if x+y not in C]
                need(k==1 and len(extra)==2 and len(missing)==len(D)==3 and {x-y for x,y in missing}==D,'bad construction')
                need(all(f=='C' for f,z in extra) and sorted(missing)==sorted(map(tuple,item['missing_pairs'])),'bad construction labels')
                constructions.append(sorted(z for f,z in extra))
        need(not pending,'missing configurations')
    need(counts['configurations']==1016 and counts['contradictions']==1012 and counts['terms']==8009,'audit totals')
    need(sorted(constructions)==[[-10,-9],[-10,9],[-9,10],[9,10]],'constructive families')
    return {'counts':dict(counts),'units':dict(units),'constructions':sorted(constructions)}

def q17(base):
    count=terms=0;global_keys=set()
    for item in json.loads((base/'wave79/review/q17/independent_q17.json').read_text()):
        m=item['m'];expected=tuple(item['shape'])
        need(type(m) is int and 2<=m<=16,'invalid m')
        for e in item['entries']:
            raw=e['cover'];A,B,C,D=map(set,raw)
            need(tuple(map(len,raw))==tuple(map(len,(A,B,C,D)))==expected,'bad shape')
            need(all(type(z) is int and 0<=z<17 for Z in raw for z in Z),'bad label')
            key=(m,expected,tuple(tuple(sorted(Z)) for Z in (A,B,C,D)))
            need(key not in global_keys,'duplicate cover');global_keys.add(key)
            need(all((x+y)%17 in C or (x+m*y)%17 in D for x,y in product(A,B)),'bad cover')
            mandatory={(x,y,(x+y)%17) for x,y in product(A,B) if (x+m*y)%17 not in D}
            need(len(mandatory)==e['strict_c_count'],'bad strict C count')
            v=Counter();used=set();rhs=0
            for x,y,z,c in e['certificate']['rows']:
                key=(x,y,z)
                need(key in mandatory and key not in used and type(c) is int and c%17,'invalid row')
                used.add(key);v['A',x]+=c;v['B',y]+=c;v['C',z]-=c
                rhs-=c*((x+y-z)//17);terms+=1
            need(all(c%17==0 for c in v.values()) and rhs%17==e['certificate']['rhs_mod17']!=0,'not contradiction')
            count+=1
    need((count,terms)==(224,4330),'q17 totals')
    return {'covers':count,'terms':terms}

def axpy(a,b,scale):
    for k,c in b.items():
        a[k]=a.get(k,F(0))+scale*c
        if a[k]==0: del a[k]

def cert_for(k,omit):
    # Eliminate base mandatory coefficient vectors over Q, tracking integer combination.
    rows,_,_=forced_rows(k,omit=(omit,))
    basis={}
    for key,x in rows.items():
        v={i:F(c) for i,c in x.items()};hist={key:F(1)}
        while v:
            p=min(v)
            if p not in basis:
                scale=1/v[p];v={i:c*scale for i,c in v.items()};hist={i:c*scale for i,c in hist.items()}
                basis[p]=(v,hist);break
            scale=-v[p];b,h=basis[p];axpy(v,b,scale);axpy(hist,h,scale)
        else:
            # scale to primitive integer combination; verify cancellation independently
            u=sum(c*key[1] for key,c in hist.items() if key[2]=='D')
            if not u:continue
            mul=lcm(*(c.denominator for c in hist.values()))
            co={key:int(c*mul) for key,c in hist.items()}
            g=gcd(*co.values());co={key:c//g for key,c in co.items()}
            u=sum(c*key[1] for key,c in co.items() if key[2]=='D')
            if not 0<abs(u)<23:continue
            check=Counter()
            for key,c in co.items():
                for label,b in rows[key].items():check[label]+=c*b
            need(not any(check.values()),'constructed certificate cancellation')
            return {'k':k,'omitted_label':omit,'u':u,'terms':[(*key,c) for key,c in sorted(co.items())]}
    return None

def extension():
    files=[];none=[]
    for k in range(1,5):
        _,C,D=forced_rows(k)
        for f,Z in [('C',C),('D',D)]:
            for z in sorted(Z):
                r=cert_for(k,(f,z))
                if r:files.append(r)
                else:none.append([k,f,z])
    # k1, extra C=9 or -9, duplicated D=0: explicit construction all nontrivial tilts
    samples=0
    for q,r in [(23,2),(23,5),(29,3),(101,4)]:
        M=q**r
        for t in {1,q**(r-1)-1,q**(r-2)}:
            m=-1+q*t
            for extra in [-9,9]:
                C=set(range(-8,9))|{extra}
                missing=[(a,b) for a,b in product(range(-5,6),repeat=2) if a+b not in C]
                D={(a+m*b)%M for a,b in missing}
                need(len(D)==4 and Counter(z%q for z in D)=={0:2,1:1,q-1:1},'bad duplicate construction')
                need(all((a+b)%M in {z%M for z in C} or (a+m*b)%M in D for a,b in product(range(-5,6),repeat=2)),'not cover')
                samples+=1
    return {'one_duplicate_certified':len(files),'one_duplicate_unresolved':none,'certificate_terms':sum(len(x['terms']) for x in files),'units':dict(Counter(abs(x['u']) for x in files)),'certificates':files,'extra_C_and_duplicate_D_examples':[-9,9],'construction_samples':samples}

def main():
    p=argparse.ArgumentParser();p.add_argument('--repo',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    b=a.repo/'erdos-203/astra63-frontier/waves48-63-audit-notes'
    out={'status':'PASS','original':audit(b),'q17':q17(b),'extension':extension()}
    a.out.write_text(json.dumps(out,separators=(',',':'))+'\n')
    print(json.dumps({**out,'extension':{k:v for k,v in out['extension'].items() if k!='certificates'}}))
if __name__=='__main__':main()
