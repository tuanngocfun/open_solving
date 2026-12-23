#!/usr/bin/env python3
from fractions import Fraction as F
from math import isqrt
import ast
from pathlib import Path
def require(b,msg):
    if not b: raise RuntimeError(msg)
def prime(p):
    return p>1 and all(p%d for d in range(2,isqrt(p)+1))
def joint_exact(p,e,factors):
    require(prime(p),f'p={p} not prime')
    require((p-1)%e==0 and pow(2,e,p)==pow(3,e,p)==1,'order upper')
    require(all(prime(r) and e%r==0 and (pow(2,e//r,p)!=1 or pow(3,e//r,p)!=1) for r in factors),'order lower')
    n=e
    for r in factors:
        while n%r==0:n//=r
    require(n==1,'factor coverage')
def fac(r,D):return 1+D*F(3*r-1,(r-1)**2)
for r,q,p1,e1,f1,p2,e2,f2,d in [
 (211,223,470531,470530,[2,5,211,223],2677,2676,[2,3,223],F(1,4)),
 (2003,2011,8056067,8056066,[2,2003,2011],24133,24132,[2,3,2011],F(3,10))
]:
    joint_exact(p1,e1,f1);joint_exact(p2,e2,f2)
    require(prime(q) and prime(r) and max(f1)==max(f2)==q,'stage identity')
    require(p1-1==e1 and p2-1==e2,'full index')
    D0=F(20,17); D=1/(1-d)
    ratio=D/D0
    Pi=F(1)
    for x in range(r,q):
        if prime(x):
            Pi*=fac(x,D)/fac(x,D0)
    require(ratio>Pi,'restriction counterexample')
    print(f'q={q}; genuine primes {p1} e={e1}, {p2} e={e2}; actual envelope ratio={ratio}, Euler Pi={Pi}; restricted singleton sum violates transfer')
# Original W32 script's tests cannot survive -O.
p=Path(__file__).resolve().parent/'inputs/verify_variable_delta_euler_original.py'
if not p.is_file(): p=Path(__file__).resolve().parents[2]/'src/variable_delta/verify_variable_delta_euler.py'
tree=ast.parse(p.read_text())
n_assert=sum(isinstance(n,ast.Assert) for n in ast.walk(tree))
n_float=sum(isinstance(n,ast.Constant) and isinstance(n.value,float) for n in ast.walk(tree))
require(n_assert>0 and n_float>0,'expected bare asserts and float literals')
print(f'W32 supplied verifier: {n_assert} bare assertions and {n_float} float literal(s); no global result reconstruction')
