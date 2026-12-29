#!/usr/bin/env python3
"""Independent integer-polynomial verification of the centering theorem.
No imported source, oracle, resultants, symbolic algebra, or floating point.
"""
from math import comb
import json

def check(cond, msg):
    if not cond:
        raise ValueError(msg)
def trim(a):
    while a and a[-1] == 0:
        a.pop()
    return a

def add(a,b):
    out=[0]*max(len(a),len(b))
    for i,x in enumerate(a): out[i]+=x
    for i,x in enumerate(b): out[i]+=x
    return trim(out)
def scale(a,n):
    return trim([n*x for x in a])
def sub(a,b):
    return add(a,scale(b,-1))
def mul(a,b):
    if not a or not b: return []
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): out[i+j]+=x*y
    return trim(out)
def der(a):
    return trim([i*a[i] for i in range(1,len(a))])
def choose(n,k):
    return comb(n,k) if n>=0 and 0<=k<=n else 0
def coeff(c,d,v):
    return trim([choose(c,v-j)*choose(d,j) for j in range(d+1)])
def ev(a,m,q):
    ans=0
    for x in reversed(a): ans=(ans*m+x)%q
    return ans

def analyze(shape):
    a,b,c,d=shape
    check(a+b==c+d+2,("not balanced",shape))
    k=coeff(c,d,b-1)
    u=coeff(c-1,d,b-2)
    v=coeff(c-1,d,b-1)
    s=coeff(c,d-1,b-2)
    t=coeff(c,d-1,b-1)
    det=sub(mul(u,t),mul(s,v))
    check(k and len(k)-1<=d,("zero/degree",shape))
    check(k==add(u,v),("K=u+v",shape))
    check(k==add(mul([0,1],s),t),("K=ms+t",shape))
    check(scale(k,b-1)==add(scale(u,c),scale(mul([0,1],s),d)),("Y derivative",shape))
    check(der(k)==scale(s,d),("m derivative",shape))
    # cd det - m(m-1)(K')^2 = K * [cd(u-s)+d(b-1)(1-m)s]
    lhs=sub(scale(det,c*d),mul([0,-1,1],mul(der(k),der(k))))
    rhs=mul(k,add(scale(sub(u,s),c*d),scale(mul([1,-1],s),d*(b-1))))
    check(lhs==rhs,("det identity",shape))
    # Hypergeometric ODE, valid even when low coefficients vanish.
    ode=add(add(mul([0,1,-1],der(der(k))),mul([c-b+2,d+b-2],der(k))),scale(k,-d*(b-1)))
    check(not ode,("ODE",shape,ode))
    return k,det

def main():
    canon=[(a,11,a+9-d,d) for a in range(3,12) for d in range(2,(a+9)//2+1)]
    check(len(canon)==61 and len(set(canon))==61,"canonical")
    primes=(3,5,7,11,13,17,19,23,29,31,37,41,43,47)
    all_shapes=[(a,b,a+b-2-d,d) for a in range(2,17) for b in range(2,17) for d in range(1,a+b-2)]
    canonical_pairs=canonical_roots=0
    for sh in canon:
        k,det=analyze(sh)
        for q in primes:
            if q<=max(sh):continue
            canonical_pairs+=1
            for m in range(2,q):
                if ev(k,m,q)==0:
                    check(ev(det,m,q)!=0 and ev(der(k),m,q)!=0,("canonical root",sh,q,m))
                    canonical_roots+=1
    broad_pairs=broad_roots=0
    lower_bound_counterexample=None
    for sh in all_shapes:
        k,det=analyze(sh)
        for q in primes:
            if q>max(sh):
                broad_pairs+=1
                for m in range(2,q):
                    if ev(k,m,q)==0:
                        check(ev(det,m,q)!=0 and ev(der(k),m,q)!=0,("broad root",sh,q,m))
                        broad_roots+=1
            elif lower_bound_counterexample is None and q>=max(sh[:-2]) and q>=max(sh[2:]):
                # Equality to a maximum can make size non-invertible.
                for m in range(2,q):
                    if ev(k,m,q)==0 and ev(det,m,q)==0:
                        lower_bound_counterexample={"shape":sh,"q":q,"m":m,"K_coeffs_mod_q":[x%q for x in k],"det_coeffs_mod_q":[x%q for x in det]}
                        break
    print(json.dumps({"status":"PASS","canonical_shapes":len(canon),"canonical_shape_prime_pairs":canonical_pairs,"canonical_legal_roots_checked":canonical_roots,"broader_balanced_shapes":len(all_shapes),"broader_shape_prime_pairs":broad_pairs,"broader_legal_roots_checked":broad_roots,"exact_polynomial_identities_per_shape":6,"boundary_example_not_proper":lower_bound_counterexample},sort_keys=True))
if __name__=="__main__": main()
