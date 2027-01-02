#!/usr/bin/env python3
from itertools import combinations, combinations_with_replacement
from math import comb, prod
from collections import Counter
import json
q=11; N=10
def moments(A,r):
    return [sum(prod(cs) for cs in combinations_with_replacement(A,j))%q for j in range(r+1)]
def c(n,s):
    return comb(n,s)%q if 0<=s<=n else 0
def solve(A):
    a=moments(A,4); b=[1]+[0]*4; S=[0]*5
    for r in range(1,5):
        rhs=[-sum(a[j]*(b[r-j]*c(N,s+2*j)+S[r-j]*c(N-2,s+2*j)) for j in range(1,r+1))%q for s in range(9)]
        pairs=[(bb,ss) for bb in range(q) for ss in range(q) if all((bb*c(N,s)+ss*c(N-2,s))%q==rhs[s] for s in range(9))]
        if not pairs: return r,a,None,None
        if len(pairs)!=1: raise ValueError("nonunique")
        b[r],S[r]=pairs[0]
    return None,a,b,S
cnt=Counter(); by_a1_zero=Counter(); examples={}
for A in combinations(range(q),3):
    fail,a,b,S=solve(A)
    cnt[str(fail)]+=1
    if a[1]==0: by_a1_zero[str(fail)]+=1
    examples.setdefault(str(fail),{"A":A,"a":a,"b":b,"S":S})
# Demonstrate actual reciprocal can pass r2/r3 contrary to universal immediate-failure reading.
print(json.dumps({"failure_weight_counts":cnt,"a1_zero_failure_counts":by_a1_zero,"examples":examples},indent=2))
