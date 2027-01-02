from math import comb,isqrt
import json

def ok(cond, msg):
    if not cond: raise RuntimeError(msg)

def primes(n):
    return [p for p in range(5,n+1,2) if not any(p%d==0 for d in range(2,isqrt(p)+1))]

counts=dict(coefficient_recurrence=0,adjacent_nonzero=0,cross_boundary=0,discriminant=0,collision=0)
for q in primes(89):
    for c in range(1,q):
        for e in range(2,q):
            C=[comb(c,j)%q for j in range(c+1)]
            ep=[pow(e,j,q) for j in range(c+1)]
            U=[sum(C[i-j]*C[j]*ep[j] for j in range(max(0,i-c),min(c,i)+1))%q for i in range(2*c+1)]
            for n in range(1,2*c):
                ok(((n+1)*U[n+1]-(c-n)*(1+e)*U[n]-e*(2*c-n+1)*U[n-1])%q==0, (q,c,e,n))
                counts['coefficient_recurrence']+=1
            if 2*c>q:
                s=2*c-q
                ok(U[s+1]==comb(c,s+1)*pow(e-1,s+1,q)%q!=0,(q,c,e,s))
                counts['cross_boundary']+=1
            for b in range(2,q):
                r=2*c-b
                if 1<=r<=q-3:
                    ok(U[r+1]!=0 or U[r+2]!=0, (q,c,e,b,r))
                    counts['adjacent_nonzero']+=1
    for h in range(2,q,2):
        c=(q-h+1)//2
        for e in range(2,q):
            u2=(comb(c,2)*(1+e*e)+c*c*e)%q
            f=((h+1)*(1+e*e)+2*(h-1)*e)%q
            ok((8*u2-(h-1)*f)%q==0,(q,h,e,u2,f))
            if pow((-h)%q,(q-1)//2,q)==q-1: ok(f!=0,(q,h,e))
            counts['discriminant']+=1
    for e in (3*pow(2,-1,q)%q,2*pow(3,-1,q)%q):
        ok(((3*e*e+2*e+3)%q==0)==(q==17),(q,e))
        counts['collision']+=1
print(json.dumps(counts,sort_keys=True))
