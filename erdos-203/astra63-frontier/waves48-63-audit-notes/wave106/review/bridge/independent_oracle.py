import itertools
import json
from fractions import Fraction
from collections import Counter

def require(c, msg):
    if not c:
        raise RuntimeError(msg)

def moment(A, r,p):
    return sum(pow(x,r,p) for x in A)%p

def pair_test(p):
    # Fp* reciprocal map is a bijection, so iterate the power-sum
    # residue multisets rather than reconstructing original denominators.
    vals=list(range(1,p))
    pairs=list(itertools.combinations_with_replacement(vals,2))
    by1={}
    for pair in pairs:
        by1.setdefault(moment(pair,1,p),[]).append(pair)
    hits=0
    nontriv=0
    indiv=Counter({r:0 for r in range(2,6)})
    joined=Counter({r:0 for r in range(2,6)})
    for group in by1.values():
        for a,b in itertools.product(group,repeat=2):
            wt=(1 if a[0]==a[1] else 2)*(1 if b[0]==b[1] else 2)
            hits+=wt
            if a==b:
                continue
            nontriv+=wt
            valid=True
            for r in range(2,6):
                equal=moment(a,r,p)==moment(b,r,p)
                if equal:
                    indiv[r]+=wt
                valid=valid and equal
                if valid:
                    joined[r]+=wt
    require(joined[2]==0,"Newton pair bound failed")
    require(hits==(p-1)**2+(p-1)*(p-2)**2,"count identity mismatch")
    return {"hits":hits,"nontriv":nontriv,"individual":dict(indiv),"joint":dict(joined)}

def harmonic_test(p):
    # No inversion needed: direct power sum over all residues equals inverse sum.
    direct=[moment(range(1,p),r,p) for r in range(1,2*(p-1)+1)]
    expected=[p-1 if r%(p-1)==0 else 0 for r in range(1,2*(p-1)+1)]
    require(direct==expected,"full support geometric sum")
    return {"p":p,"zero_prefix":p-2,"first_nonzero":p-1,"residue":direct[p-2]}

def equal_count_coset_test(p):
    # Equal cardinality examples: two disjoint cosets of squares and nonsquares.
    chars={x*x%p for x in range(1,p)}
    other=set(range(1,p))-chars
    n=(p-1)//2
    a=tuple(sorted(chars))
    b=tuple(sorted(other))
    require(len(a)==len(b)==n and not set(a)&set(b),"partition")
    first_nonzero=next(r for r in range(1,p) if moment(a,r,p)!=moment(b,r,p))
    require(first_nonzero==n,"coset moment recurrence")
    # Denominator sets are inverse images; rational sums are unequal.
    A=sorted(pow(x,-1,p) for x in a)
    B=sorted(pow(x,-1,p) for x in b)
    real_a=sum((Fraction(1,x) for x in A),Fraction())
    real_b=sum((Fraction(1,x) for x in B),Fraction())
    require(real_a!=real_b,"rational equality")
    return {"p":p,"count_per_side":n,"zero_prefix":n-1,"first_nonzero":n,"denominators_A":A,"denominators_B":B,"rational_difference":str(real_a-real_b)}

def equal_count_subset_newton(p):
    vals=tuple(range(1,p))
    status=[]
    for k in range(1,len(vals)):
        mapping={}
        num=0
        for A in itertools.combinations(vals,k):
            sig=tuple(moment(A,r,p) for r in range(1,k+1))
            if sig in mapping:
                require(A==mapping[sig],"Newton equal sized subsets collision")
            mapping[sig]=A
            num+=1
        status.append({"k":k,"subsets":num,"distinct_signatures":len(mapping)})
    return status

if __name__=='__main__':
    primes=[3,5,7,11,13,17,19,23,29,31,37,41,43]
    pairs={p:pair_test(p) for p in primes}
    require(pairs[11]=={"hits":910,"nontriv":720,"individual":{2:0,3:80,4:40,5:200},"joint":{2:0,3:0,4:0,5:0}},"stock mismatch")
    print(json.dumps({"pair_oracle":pairs,"full_support": [harmonic_test(p) for p in primes],"cosets":[equal_count_coset_test(p) for p in primes],"finite_Newton":{p:equal_count_subset_newton(p) for p in [3,5,7,11,13]}},indent=2,sort_keys=True))
