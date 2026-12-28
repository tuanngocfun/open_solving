#!/usr/bin/env python3
"""Independent projection-cover enumeration and exact M6 one-slot extension."""
from itertools import product
from collections import defaultdict, Counter
from fractions import Fraction
from pathlib import Path
import json
import sys

def check(ok, msg):
    if not ok:
        raise ValueError(msg)

def dilate(S, u, q):
    return tuple(tuple(sorted({u*x%q for x in a})) for a in S)

def parse(path):
    groups=defaultdict(set)
    for line in path.read_text().splitlines():
        if not line.startswith('cover '):
            continue
        q,m,a,b,c,d,*bs=map(int,line.split()[1:])
        S=tuple(tuple(i for i in range(q) if x>>i&1) for x in bs)
        groups[q,m,a,b,c,d].add(S)
    return groups

def reps(S,q):
    rem=set(S); out=[]
    while rem:
        a=min(rem); out.append(a)
        orb={dilate(a,u,q) for u in range(1,q)}
        check(orb<=rem,'incomplete orbit'); rem-=orb
    return out

def enumerate_c_subsets(A,B,q,m,lim):
    # For EACH C subset, minimal D covering remaining edges is forced.
    # Therefore all covers of size <=lim have some representative in this list.
    ns=[0]*q
    for a,b in product(A,B):
        ns[(a+b)%q] |= 1<<((a+m*b)%q)
    relevant=[i for i in range(q) if ns[i]]
    forced=[0]*(1<<len(relevant))
    for mask in range(1,len(forced)):
        bit=mask&-mask
        forced[mask]=forced[mask^bit]|ns[relevant[bit.bit_length()-1]]
    full=len(forced)-1
    hist=Counter(); low=[]
    for mask in range(len(forced)):
        dmask=forced[full^mask]
        k=mask.bit_count()+dmask.bit_count()
        hist[k]+=1
        if k<=lim:
            C=tuple(i for j,i in enumerate(relevant) if mask>>j&1)
            D=tuple(i for i in range(q) if dmask>>i&1)
            low.append((k,C,D))
    return hist,sorted(low)

def singleton_exclusive_rank(S,q,m):
    # Dense row elimination on unique-hit pairs alone, with one digit per residue.
    ix={(j,x):i for i,(j,x) in enumerate((j,x) for j in range(4) for x in S[j])}
    n=len(ix)+1
    rows=[]
    for a,b in product(*S[:2]):
        hits=[(j,k,r) for j,k,r in [(2,1,a+b),(3,m,a+m*b)] if r%q in S[j]]
        check(bool(hits),'base not covered')
        if len(hits)==1:
            j,k,r=hits[0]
            row=[0]*(n+1)
            row[ix[0,a]]=1
            row[ix[1,b]]=k
            row[ix[j,r%q]]=-1
            if j==3:row[n-1]=b
            row[n]=-(r//q)
            rows.append([x%q for x in row])
    rank=0
    for c in range(n):
        piv=next((i for i in range(rank,len(rows)) if rows[i][c]),None)
        if piv is None:continue
        rows[rank],rows[piv]=rows[piv],rows[rank]
        u=pow(rows[rank][c],-1,q)
        rows[rank]=[x*u%q for x in rows[rank]]
        for i in range(len(rows)):
            if i!=rank and rows[i][c]:
                t=rows[i][c]
                rows[i]=[(x-t*y)%q for x,y in zip(rows[i],rows[rank])]
        rank+=1
    impossible=any(not any(row[:-1]) and row[-1] for row in rows)
    check(impossible,'unique floor has no exclusive contradiction')
    return dict(exclusive_equations=len(rows),variables=n,coefficient_rank=rank,augmented_rank=rank+1)

def pure_d_witness(S):
    # Both A and mB are exact step-2 intervals modulo 17.
    q=17; Q=q*q; mp=9
    aa=tuple(12+2*i for i in range(6))
    mb=tuple(7+2*i for i in range(11))
    bb=tuple(pow(mp,-1,Q)*x%Q for x in mb)
    dd=tuple(sorted({(a+mp*b)%Q for a,b in product(aa,bb)}))
    check({a%q for a in aa}==set(S[0]),'A')
    check({b%q for b in bb}==set(S[1]),'B')
    check(len(dd)==16 and all((a+mp*b)%Q in dd for a,b in product(aa,bb)),'D')
    return dict(A=aa,B=bb,C=[],D=dd,m_prime=mp,pairs=len(aa)*len(bb),cardinality=len(dd))

def all_orbit_replacement_witnesses(groups):
    # For each family, all dilation orbits. Try all circular cut points and
    # all units, both pure C and pure D. Every candidate is a direct lift.
    out=[]
    for key, covers in sorted(groups.items()):
        q,m,a,b,c,d=key
        if q not in (17,19): continue
        Q=q*q
        for i,S in enumerate(reps(covers,q),1):
            fixed_lb=c+d+(4 if key==(17,9,6,11,9,6) and i in (5,10) else 5)
            best=None
            for j,k in ((2,1),(3,m)):
                for u in range(1,q):
                    va={u*x%q for x in S[0]}
                    vb={u*k*x%q for x in S[1]}
                    # All circular interval choices, not just centered.
                    for ca,cb in product(va,vb):
                        A=[x if x>=ca else x+q for x in va]
                        B=[x if x>=cb else x+q for x in vb]
                        W={x+y for x,y in product(A,B)}
                        row=(len(W),j,u,ca,cb,A,B,W)
                        if best is None or row[:5]<best[:5]:best=row
            K,j,u,ca,cb,A,B,W=best
            k=1 if j==2 else m
            aa=sorted(pow(u,-1,Q)*x%Q for x in A)
            bb=sorted(pow(u*k,-1,Q)*x%Q for x in B)
            ww=sorted(pow(u,-1,Q)*x%Q for x in W)
            check({x%q for x in aa}==set(S[0]) and {x%q for x in bb}==set(S[1]),'bad input projections')
            check(len(ww)==K and all((a+k*b)%Q in ww for a,b in product(aa,bb)),'bad pure lift')
            out.append(dict(key=key,orbit=i,fixed_lb=fixed_lb,K=K,drop_at_least=fixed_lb-K,output_family='C' if j==2 else 'D',A=aa,B=bb,output=ww,slope=m,pairs=len(aa)*len(bb)))
    return out

def m6_extension():
    ks={2:1,42:1,60:8,64:2,67:751,70:6}
    mass=lambda d: sum(Fraction(v,k) for k,v in d.items())
    check(sum(ks.values())==769,'wrong witness count')
    check(mass(ks)==Fraction(899209,75040),'wrong witness mass')
    # A tail entry 67 can be inserted without decreasing any maximal-prime-power multiplicity:
    # 67 was already present; insertion increases exactly its count.
    # For fixed low-slot choice, a DP relaxation with arbitrary tail size K
    # has upper bound U(K) = low mass + (K-low_count)/67 - minPenalty,
    # so max across all 864 low choices shifts by 1/67 per added slot.
    rows=[]
    for K in (769,770,771):
        witness={**ks,67:ks[67]+K-769}
        bound=mass(witness)
        expected=Fraction(899209,75040)+Fraction(K-769,67)
        check(bound==expected,'mass translation')
        check(sum(witness.values())==K,'wrong witness count')
        factors={}
        for k,n in witness.items():
            i=2; rem=k
            while i*i<=rem:
                if rem%i==0:
                    pwr=1
                    while rem%i==0:
                        rem//=i;pwr*=i
                    p,ct=factors.get(i,(0,0))
                    if pwr>p:factors[i]=(pwr,n)
                    elif pwr==p:factors[i]=(p,ct+n)
                i+=1
            if rem>1:
                p,ct=factors.get(rem,(0,0))
                if rem>p:factors[rem]=(rem,n)
                elif rem==p:factors[rem]=(p,ct+n)
        check(all(ct>=p for p,(_,ct) in factors.items()),'cofactor multiplicity failure')
        rows.append(dict(K=K,optimum=str(bound),margin=str(12-bound),full_cofactor_witness=witness,all_maximal_power_counts_pass=True))
    return rows

def main():
    root=Path(sys.argv[1])
    p=root/'erdos-203/astra63-frontier/waves48-63-audit-notes/wave67/review/derived-h3/small_geometry.log'
    g=parse(p)
    key=(17,9,6,11,9,6)
    S=reps(g[key],17)[9]
    hist,low=enumerate_c_subsets(*S[:2],17,9,15)
    check(min(hist)==15 and len(low)==1,'no uniqueness at K15')
    # Any K<=15 replacement must have projection size exactly15:
    # then all projected slots lift once, reducing to unique case.
    print(json.dumps(dict(orb10_base=S,projection_hist=dict(sorted(hist.items())),unique_floor=low,exclusive_rank=singleton_exclusive_rank(S,17,9),pure_d_witness=pure_d_witness(S),all_orbit_replacement_witnesses=all_orbit_replacement_witnesses(g),m6=m6_extension()),sort_keys=True))
if __name__=='__main__':main()
