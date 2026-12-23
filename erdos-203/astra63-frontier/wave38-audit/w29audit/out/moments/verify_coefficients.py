#!/usr/bin/env python3
"""Exact independent coefficient verifier for W30S6, plus mixed-transverse frontier.
Run python3 -B -O verify_coefficients.py PATH/TO/w30_s6_unified_results.json.
No imports from producers, no assertions, no floats.
"""
import sys, json
from fractions import Fraction as F
from math import comb,isqrt

def need(x, msg):
    if not x: raise ValueError(msg)

def h(y, d):
    return max(F(0),(y-d)/(1-d))

def g(a):
    k=max(2,(2*a).__floor__())
    return max(F(0),k-a)/comb(k,2), k

def coefficients(q,d):
    A,sa=g(q*d)
    A/=q*(1-d)
    Ap,sp=g((q*q*d-1)/(q-1))
    Ap*=F(q-1,q*q)/(1-d)
    B0,nb=g(q*q*d)
    B0/=q*q*(1-d)
    return A,Ap,B0,sa,sp,nb

def coeff_verify(q,d,A,Ap,C0,B0,b):
    """For both geometrical modes, verify all integers s,n>=0."""
    need(0<Ap<=A and C0>0 and B0>0,"invalid coefficients")
    st=(b/C0).__ceil__()
    count=0
    for m in (0,1):
        a=A if m==0 else Ap
        for s in range(1+m,st):
            sub=F(s-1,q*q) if m else 0
            vertex=F(1,2)+(b-C0*s)/B0
            for n in {0,max(0,vertex.__floor__()),max(0,vertex.__ceil__())}:
                gap=a*comb(s,2)+C0*s*n+B0*comb(n,2)-(F(s,q)-sub-d)/(1-d)-b*n
                need(gap>=0, f"negative exact margin: {q,s,n,m,gap}")
                count+=1
    return st,count

def mix_opt(q,d,A,Ap,B0,sa,sp,b):
    # Required cross coefficient in the all-mixed-transverse endpoint.
    # For fixed s, pure-shallow margin a_s<=0, hence upper <=b/s.
    # At pure-shallow binding in each mode, n=1 gives b/s exactly.
    best=max(b/sa,b/sp)
    witness=(0,sa,1) if b/sa>=b/sp else (1,sp,1)
    sb=(b/best).__ceil__()
    for m in (0,1):
        a=A if m==0 else Ap
        for s in range(1+m,sb+1):
            sub=F(s-1,q*q) if m else 0
            residual=(F(s,q)-sub-d)/(1-d)-a*comb(s,2)
            need(residual<=0,"pure residual must be nonpositive")
            z=(-2*residual)/B0
            n0=isqrt(z.numerator//z.denominator)
            for n in {1,max(1,n0),max(1,n0+1)}:
                req=(residual/n+b-B0*F(n-1,2))/s
                if req>best:best,witness=req,(m,s,n)
    return best,witness

def main():
    j=json.load(open(sys.argv[1]))
    d=F(j['delta']); qs=[29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]
    need([x['q'] for x in j['results']]==qs,"inventory mismatch")
    results=[]
    for row in j['results']:
        q=row['q'];need(F(1,q)<=d<F(1),"delta condition")
        A,Ap,B0,sa,sp,nb=coefficients(q,d)
        D=A-Ap
        C0=F(row['C_mix_weighted'])/q
        need((A,D,B0)==(F(row['A']),F(row['D_uni']),F(row['B_weighted'])/q**2),"coefficient mismatch")
        need(D==F(row['D_geom']),"geometry mismatch")
        b=F(1,q*q)/(1-d)
        st,c=coeff_verify(q,d,A,Ap,C0,B0,b)
        b2=b*F(q-1,q)
        C02,w=mix_opt(q,d,A,Ap,B0,sa,sp,b2)
        need(0<C02<=C0,"mixed transverse coefficient not improved")
        st2,c2=coeff_verify(q,d,A,Ap,C02,B0,b2)
        E=q*(C0-C02)
        results.append(dict(q=q,A=str(A),D=str(D),C_mix=str(q*C0),B=str(q*q*B0),
                            C_mix_transverse=str(q*C02),E_mixed=str(E),
                            E_over_Cmix=str(E/(q*C0)),cutoff=st,cutoff_transverse=st2,
                            ordinary_checks=c,transverse_checks=c2,binding=list(w)))
    print(json.dumps(dict(delta=str(d),n=len(results),results=results),indent=2,sort_keys=True))

if __name__=='__main__':main()
