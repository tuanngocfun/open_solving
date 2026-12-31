#!/usr/bin/env python3
"""Independent finite-field arithmetic and circulant rank audit of W97."""
from collections import Counter
import json
import math
import pathlib
import sys

if len(sys.argv) != 2:
    raise SystemExit("usage: q13_oracle.py PATH_TO_INCOMING")
sys.path.insert(0, str(pathlib.Path(sys.argv[1]).resolve()))
import w97_issue4_q13_reciprocity_audit as w

def require(condition, msg):
    if not condition:
        raise RuntimeError(msg)

def prime(n):
    return n >= 2 and all(n % k for k in range(2, math.isqrt(n)+1))

def modpoly(a,b):
    for _ in range(a.bit_length()+1):
        d=a.bit_length()-b.bit_length()
        if d<0:
            return a
        a ^= b << d
    raise RuntimeError("polynomial division failed")

def gcdpoly(a,b):
    while b:
        a,b=b,modpoly(a,b)
    return a

def determinant(a):
    """Bareiss elimination, exact integer quotient checks."""
    a=[row[:] for row in a]
    n=len(a)
    sign, prev=1,1
    for k in range(n-1):
        if a[k][k]==0:
            pivot=next((i for i in range(k+1,n) if a[i][k]),None)
            if pivot is None:
                return 0
            a[k],a[pivot]=a[pivot],a[k]
            sign=-sign
        pv=a[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                num=pv*a[i][j]-a[i][k]*a[k][j]
                q,r=divmod(num,prev)
                require(r==0,"Bareiss division")
                a[i][j]=q
            a[i][k]=0
        prev=pv
    return sign*a[n-1][n-1]

def gf2_rank(rows):
    # independent most-significant-bit echelon, rather than W97 least-bit basis
    basis={}
    for row in rows:
        m=sum((v&1)<<k for k,v in enumerate(row))
        while m:
            k=m.bit_length()-1
            if k not in basis:
                basis[k]=m
                break
            m ^= basis[k]
    return len(basis)

stock=w.run_selftest()
require(stock["status"]=="PASS" and all(stock["checks"].values()),"stock checks")
summary={"stock_checks":len(stock["checks"]),"prime_count":0,"reciprocity_count":0,
         "jacobi_count":0,"autocorrelation_count":0,"nonzero_convolution_triples":0,
         "zero_convolution_triples":0,"polynomial_rank_count":0,
         "independent_elimination_rank_count":0,"bareiss_det_count":0,
         "literal_incidence_checks":0,"row_deletion_q13":{},"stock_q_rank_skipped":[]}
for q in [n for n in range(3,128,2) if prime(n)]:
    summary["prime_count"]+=1
    R={i*i%q for i in range(1,q)}
    N=set(range(1,q))-R
    def chi(a):
        a%=q
        return (1 if a in R else -1) if a else 0
    e=chi(-1)
    if q!=13:
        R13={i*i%13 for i in range(1,13)}
        require((13%q in R)==(q%13 in R13),f"reciprocity {q}")
        summary["reciprocity_count"]+=1
    require(sum(chi(x)*chi(1-x) for x in range(q))==-e,f"Jacobi {q}")
    summary["jacobi_count"]+=1
    # Ordered-pair counts independently accumulated with addition tables.
    rr=Counter((a+b)%q for a in R for b in R)
    nn=Counter((a+b)%q for a in N for b in N)
    rn=Counter((a+b)%q for a in R for b in N)
    require((rr[0],nn[0],rn[0])==((q-1)//2 if e==1 else 0,(q-1)//2 if e==1 else 0,(q-1)//2 if e==-1 else 0),f"d=0 {q}")
    summary["zero_convolution_triples"]+=1
    for d in range(1,q):
        require(sum(chi(x)*chi(x+d) for x in range(q))==-1,f"autocorrelation {q},{d}")
        summary["autocorrelation_count"]+=1
        c=chi(d)
        require((4*rr[d],4*nn[d],4*rn[d])==(q-2-e-2*c,q-2-e+2*c,q-2+e),f"convolution {q},{d}")
        summary["nonzero_convolution_triples"]+=1
    A=[[int((x-y)%q in R) for y in range(q)] for x in range(q)]
    rp=q-(gcdpoly((1<<q)|1,sum(1<<i for i in R)).bit_length()-1)
    expected={1:(q-1)//2,3:q,5:q-1,7:(q+1)//2}[q%8]
    require(rp==expected and rp==w.rank_over_f2(A),f"poly F2 rank {q}")
    summary["polynomial_rank_count"]+=1
    require(gf2_rank(A)==rp,f"GF2 elimination {q}")
    summary["independent_elimination_rank_count"]+=1
    if q<=43:
        det=determinant(A)
        expected_det=((q-1)//2)*((1-e*q)//4)**((q-1)//2)
        require(det!=0 and det==expected_det,f"det {q}")
        summary["bareiss_det_count"]+=1
        # Explicit point incidence check not using pair-count formula.
        misses=[(x,y) for x in range(q) for y in range(q) if x in N and y in N and all((x-s*y-1)%q for s in R)]
        expected_misses=(q-1)*(q-e)//8
        require(len(misses)==expected_misses,f"literal QR core {q}")
        summary["literal_incidence_checks"]+=q*q
    if q in w.ODD_PRIMES_5_TO_43:
        sr=w.audit_prime_q(q)
        if sr["rank_q"] is None:
            summary["stock_q_rank_skipped"].append(q)
        else:
            require(sr["rank_q"]==q,f"stock rational rank {q}")
        require(sr["rank_f2"]==rp,f"stock rank {q}")
    if q==13:
        del_ranks=[gf2_rank(A[:i]+A[i+1:]) for i in range(q)]
        require(del_ranks==[12]*q,"q13 F2 deletion")
        summary["row_deletion_q13"]={"det":det,"all_13_F2_row_deletion_ranks":del_ranks,
            "Q_row_deletion_rank_by_nonsingularity":12,
            "actual_stock_deleted_row_index":0}
summary["status"]="SCOPED_PASS"
print(json.dumps(summary,indent=2,sort_keys=True))
