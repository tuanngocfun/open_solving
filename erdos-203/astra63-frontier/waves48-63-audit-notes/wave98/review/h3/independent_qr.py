#!/usr/bin/env python3
"""W98 local QR rank/determinant independent mathematical oracle.

Usage: python3 -B independent_qr.py /path/to/w98/incoming
"""
import sys, math, random, json
from fractions import Fraction
from pathlib import Path
sys.path.insert(0,sys.argv[1])
import w98_issue4_bareiss_q43_audit as w
P=1000003
if any(P%d==0 for d in range(2,math.isqrt(P)+1)): raise RuntimeError("modulus not prime")

def rational_det_rank(M):
    A=list(map(lambda r:list(map(Fraction,r)),M))
    if not A: return 1,0
    nr,nc=len(A),len(A[0])
    det=Fraction(1);rank=0
    for j in range(nc):
        i=next((i for i in range(rank,nr) if A[i][j]),None)
        if i is None: continue
        if i!=rank:
            A[i],A[rank]=A[rank],A[i];det=-det
        pivot=A[rank][j];det*=pivot
        for i in range(rank+1,nr):
            c=A[i][j]/pivot
            if c:
                for k in range(j,nc): A[i][k]-=c*A[rank][k]
        rank+=1
        if rank==nr: break
    return (int(det) if nr==nc==rank else 0),rank

def mod_rank(M):
    A=[list(row) for row in M]; nr,nc=len(A),len(A[0]); rank=0
    for j in range(nc):
        i=next((i for i in range(rank,nr) if A[i][j]%P),None)
        if i is None: continue
        A[rank],A[i]=A[i],A[rank]; inv=pow(A[rank][j],-1,P)
        for i in range(rank+1,nr):
            c=A[i][j]*inv%P
            if c:
                for k in range(j,nc): A[i][k]=(A[i][k]-c*A[rank][k])%P
        rank+=1
        if rank==nr: break
    return rank

def formula(q):
    chi_minus_one=(-1)**((q-1)//2)
    return ((q-1)//2)*(((1-chi_minus_one*q)//4)**((q-1)//2))

def qr(q):
    return [[int(i!=j and pow((i-j)%q,(q-1)//2,q)==1) for j in range(q)] for i in range(q)]

def check(c, msg):
    if not c: raise RuntimeError(msg)
primes=[q for q in range(3,128) if all(q%d for d in range(2,math.isqrt(q)+1))]
stock=[]; extended=[]; count=0
for q in primes:
    M=qr(q)
    check(M==w.build_h3_qr_matrix(q),('matrix',q))
    d=formula(q)
    if q<=43:
        ds,rs=rational_det_rank(M)
        check(ds==d and rs==q,('fraction',q,ds,rs,d))
        check(w.bareiss_det(M)==d and w.bareiss_rank(M)==q,('bareiss',q))
        dl=[]
        for drop in range(q):
            sub=M[:drop]+M[drop+1:]
            r=mod_rank(sub)
            check(r==q-1 and w.bareiss_rank(sub)==q-1,('deletion',q,drop))
            dl.append(r);count+=1
        stock.append({'q':q,'det':str(d),'rank':rs,'deletion_ranks':dl,'all_match':True})
    else:
        # Nonzero modular rank certifies full rank over Q, and all row subsets independent.
        check(mod_rank(M)==q,('upper full rank',q))
        check(w.bareiss_det(M)==d and w.bareiss_rank(M)==q,('upper bareiss',q))
        extended.append({'q':q,'det':str(d),'rank':q,'all_row_deletion_rank_by_independence':q-1})
rng=random.Random(20398)
random_cases=0
for _ in range(1800):
    m,n=rng.randint(1,9),rng.randint(1,9)
    M=[[rng.randrange(-3,4) if rng.randrange(3) else 0 for _ in range(n)] for _ in range(m)]
    if rng.randrange(3)==0 and m>1: M[-1]=M[0][:]
    if rng.randrange(3)==0:
        for row in M: row[0]=0
    d,r=rational_det_rank(M)
    check(w.bareiss_rank(M)==r,('random rank',M,r))
    if m==n: check(w.bareiss_det(M)==d,('random det',M,d))
    random_cases+=1
print(json.dumps({'status':'PASS','independent_oracles':'Fraction elimination, Euler residue construction, mod prime 1000003, QR spectral formula','low_prime_records':stock,'explicit_row_deletions':count,'high_prime_records':extended,'matrix_rank_random_cases':random_cases,'obligation':'local QR rank only; no actual-prime realization, mixed RHS5, original all-48 or all-k Step2 proof'},indent=2))
