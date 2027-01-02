#!/usr/bin/env python3
"""Independent exact QR circulant check; no W100 imports."""
from fractions import Fraction as F
from itertools import combinations
from math import isqrt, comb
import json

def need(ok,msg):
    if not ok:
        raise ValueError(msg)

def primes(bound):
    return [n for n in range(3,bound+1,2) if all(n%d for d in range(2,isqrt(n)+1))]

def det_inverse(A):
    n=len(A)
    a=[[F(v) for v in row]+[F(i==j) for j in range(n)] for i,row in enumerate(A)]
    d=F(1)
    for k in range(n):
        piv=next((i for i in range(k,n) if a[i][k]),None)
        if piv is None:
            raise ValueError('singular')
        if piv!=k:
            a[k],a[piv]=a[piv],a[k]; d=-d
        x=a[k][k]; d*=x
        a[k]=[v/x for v in a[k]]
        for i in range(n):
            if i==k or not a[i][k]: continue
            y=a[i][k]
            a[i]=[v-y*w for v,w in zip(a[i],a[k])]
    return d,[row[n:] for row in a]

def bareiss(A):
    # Direct minor determinant with explicitly checked exact division.
    a=[row[:] for row in A]
    n=len(a); s=1; prev=1
    if not n:return 1
    for k in range(n-1):
        piv=next((i for i in range(k,n) if a[i][k]),None)
        if piv is None:return 0
        if piv!=k:
            a[k],a[piv]=a[piv],a[k];s=-s
        d=a[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                t=a[i][j]*d-a[i][k]*a[k][j]
                z,r=divmod(t,prev)
                need(r==0,'Bareiss nonexact pivot')
                a[i][j]=z
            a[i][k]=0
        prev=d
    return s*a[-1][-1]
def minor(A,rs,cs):
    return [[x for j,x in enumerate(row) if j not in cs] for i,row in enumerate(A) if i not in rs]
def modf(v,p):
    return int(v.numerator)*pow(v.denominator,-1,p)%p

def main():
    records=[]; totals={'primes':0,'codim1':0,'codim2':0,'direct1':0,'direct2':0,'principal2':0}
    for q in primes(61):
        # use Euler criterion rather than stock square generator.
        r=(q-1)//2
        chi=lambda x: 0 if x%q==0 else (1 if pow(x%q,r,q)==1 else -1)
        A=[[int(chi(j-i)==1) for j in range(q)] for i in range(q)]
        d,V=det_inverse(A)
        k=(q-1)//4 if q%4==1 else (q+1)//4
        need(d==r*k**r,'det')
        need(modf(d,q)==r,'mod det')
        pred=lambda i,j: F(2*(A[i][j]+(i==j))-1,r) if q%4==1 else (F(A[j][i],k)-F(k-1,k*r))
        need(all(V[i][j]==pred(i,j) for i in range(q) for j in range(q)),'inverse')
        nz1=sum(x!=0 for row in V for x in row)
        need(nz1==(3 if q==3 else q*q),'codim1 count')
        need(sum(modf(x,q)!=0 for row in V for x in row)==nz1,'codim1 reduction')
        direct1=0;direct2=0
        if q<=13:
            for i in range(q):
                for j in range(q):
                    need(bareiss(minor(A,(i,),(j,)))==(-1)**(i+j)*d*V[j][i],'cofactor')
                    direct1+=1
        # Compute all codim2 minors using inverse entries as scaled integers.
        # Product of a denominator clearing factor is nonzero mod q.
        W=[[int(x*(k*r)) for x in row] for row in V]
        pairs=list(combinations(range(q),2)); nz2=0; principal2=0
        for i,j in pairs:
            for s,t in pairs:
                z=W[i][s]*W[j][t]-W[i][t]*W[j][s]
                need(bool(z)==bool(z%q),'codim2 Q vs Fq')
                nz2+=bool(z)
                if (i,j)==(s,t):principal2+=bool(z)
                if q<=7:
                    # Jacobi complementary minor identity transposes deleted lists.
                    x=bareiss(minor(A,(s,t),(i,j)))
                    need(x==(-1)**(i+j+s+t)*d*F(z,(k*r)**2),'codim2 direct')
                    direct2+=1
        if q==3:
            expect2=3
        elif q%4==1:
            expect2=(q*r//2)*(r*(q-r)+(r+2)*(q-r-2))
        else:
            expect2=comb(q,2)*(2*r*k+k*k)
        need(nz2==expect2,'codim2 closed count')
        pexpect=comb(q,2) if q%4==3 and q>=7 else 0
        need(principal2==pexpect,'principal2')
        examined=len(pairs)**2
        row=dict(q=q,det=int(d),minor1_nonzero=nz1,minor1_total=q*q,minor2_nonzero=nz2,minor2_total=examined,principal2_nonzero=principal2,principal2_total=len(pairs),direct1=direct1,direct2=direct2)
        records.append(row)
        totals['primes']+=1;totals['codim1']+=q*q;totals['codim2']+=examined;totals['principal2']+=len(pairs); totals['direct1']+=direct1;totals['direct2']+=direct2
    print(json.dumps({'status':'PASS','records':records,'totals':totals},sort_keys=True,indent=2))

if __name__=='__main__':main()
