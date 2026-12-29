"""Full-lift certificate checker for all prime q>=23, including delayed tilt."""
import argparse
from itertools import combinations, product
from pathlib import Path
import json
from collections import Counter

def check(v, desc):
    if not v:
        raise ValueError(desc)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--repo',type=Path,required=True)
    ap.add_argument('--out',type=Path,required=True)
    a=ap.parse_args()
    shards=a.repo/'erdos-203/astra63-frontier/waves48-63-audit-notes/wave83/review/m6_ap'
    I=tuple(range(-5,6))
    pairs=list(product(I,I))
    counts=Counter()
    families=[]
    rhs=Counter()
    for k in (1,2,3,4):
        C0=set(range(k-9,10-k)); D0=set(range(-k,k+1))
        additions=tuple((f,j) for f,S in [('C',C0),('D',D0)] for j in range(-10,11) if j not in S)
        universe=set()
        for d in range(3):
            universe.update(frozenset(x) for x in combinations(additions,d))
        data=json.loads((shards/f'ap_all_large_prime_k{k}.json').read_text())
        check(len(data)==len(universe)==254,'universe size')
        for row in data:
            E=frozenset(tuple(x) for x in row['extra'])
            check(E in universe and len(E)==len(row['extra']) and row['k']==k,'configuration')
            universe.remove(E)
            C=C0|{j for f,j in E if f=='C'};D=D0|{j for f,j in E if f=='D'}
            check(all(x+y in C or x-y in D for x,y in pairs),'base coverage')
            counts['configurations']+=1
            if row['status']=='contradiction':
                keys=[('A',j) for j in I]+[('B',j) for j in I]+[('C',j) for j in sorted(C)]+[('D',j) for j in sorted(D)]
                idx={v:i for i,v in enumerate(keys)}
                vec=[0]*len(keys)
                beta=[0]*len(I)
                eligible=set()
                for x,y in pairs:
                    cs=x+y in C;ds=x-y in D
                    if cs!=ds:
                        eligible.add((x,y,'C' if cs else 'D',x+y if cs else x-y))
                for x,y,f,z,c in row['terms']:
                    check((x,y,f,z) in eligible and type(c) is int and c!=0,'invalid or duplicate mandatory term')
                    eligible.remove((x,y,f,z))
                    vec[idx['A',x]]+=c
                    vec[idx['B',y]]+=c if f=='C' else -c
                    vec[idx[f,z]]-=c
                    if f=='D':beta[y+5]+=c
                    counts['certificate_terms']+=1
                check(vec==[0]*len(keys),'base m=-1 linear combination')
                u=sum(j*c for j,c in zip(I,beta))
                check(u==-row['rhs'] and 0<abs(u)<23,'unit')
                rhs[abs(u)]+=1
                counts['contradictions']+=1
                counts['excluded_size_'+str(len(E))]+=1
                # Additional direct stress with independent arbitrary lifted B values:
                # varying residues by q times a deterministic affine/quadratic function.
                for q,r in [(23,2),(29,3),(101,4),(23,6)]:
                    for va in range(2):
                        B=[(j+q*(7*j*j+13*va*j+2))%(q**r) for j in I]
                        U=sum(c*b for c,b in zip(beta,B))%(q**r)
                        check(U%q==u%q,'unit reduction')
                        for s in range(1,r):
                            check((q**s*(q-2)*U)%(q**r)!=0,'delayed tilt contradiction')
                            counts['supplementary_unit_checks']+=1
            elif row['status']=='cover_all_depth':
                check(k==1 and len(E)==2 and all(f=='C' for f,j in E),'construction family')
                missing=[(x,y) for x,y in pairs if x+y not in C]
                check(sorted(missing)==sorted(map(tuple,row['missing_pairs'])) and len(missing)==3 and {x-y for x,y in missing}==D,'witness pattern')
                families.append(sorted(z for f,z in E))
                for q,r in [(23,2),(29,3),(31,4),(23,6)]:
                    N=q**r
                    ts=range(1,q) if r==2 else [1,q,q**(r-2),q**(r-1)-1]
                    for t in ts:
                        slope=-1+q*t
                        liftsC={z%N for z in C}
                        liftsD={(x+slope*y)%N for x,y in missing}
                        check(len(liftsD)==len(D) and {z%q for z in liftsD}=={z%q for z in D},'distinct D residues')
                        check(all((x+y)%N in liftsC or (x+slope*y)%N in liftsD for x,y in pairs),'explicit witness')
                        counts['construction_checks']+=1
                counts['constructive_families']+=1
            else:raise ValueError('unknown status')
        check(not universe,'missing configurations')
    check(counts['configurations']==1016 and counts['contradictions']==1012 and counts['certificate_terms']==8009,'totals')
    check(sorted(families)==[[-10,-9],[-10,9],[-9,10],[9,10]],'families')
    check(set(rhs)=={1,2,7,8,9,10},'unit RHS support')
    result={'status':'PASS','counts':dict(counts),'unit_distribution':dict(sorted(rhs.items())),'families':sorted(families)}
    a.out.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
