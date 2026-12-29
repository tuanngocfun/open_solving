import sympy as S
from math import comb, prod
import json
from pathlib import Path
import os
m=S.Symbol('m')
def C(c,d,j):return S.Poly(sum(comb(c,j-i)*comb(d,i)*m**i for i in range(d+1) if 0<=j-i<=c),m)
def strip(k):
    for x in (0,1,-1):
        while k.degree()>0 and k.eval(x)==0:k=k.exquo(S.Poly(m-x,m))
    return k
keys=set()
largest=0
resbits=0
factors=set()
generic=[]
for a in range(3,12):
 for d in range(2,(a+9)//2+1):
    b=11;c=a+9-d
    k=C(c,d,b-1)
    p=S.Poly((a-c)*(a-c-2)*m**3+(-2*a*a-a*b+3*a*c+4*a-b*c-c*c-2*c)*m*m+(-a*b-a*c-2*b*b+3*b*c+4*b-c*c-2*c)*m+(b-c)*(b-c-2),m)
    if not k.eval(-1) and not p.eval(-1):generic.append((a,b,c,d))
    elif not p.eval(-1):
     vv=abs(int(k.eval(-1)));fac=S.factorint(vv)
     if prod(int(x)**e for x,e in fac.items())!=vv or any(int(q)>max(a,b,c,d) for q in fac): raise ValueError('unaccounted m=-1 root')
    elif any(int(q)>max(a,b,c,d) for q in S.factorint(abs(int(p.eval(-1))))): raise ValueError('unaccounted m=-1 candidate')
    kk=strip(k);pp=strip(p)
    R=abs(int(kk.resultant(pp)))
    if not (R): raise ValueError("independent audit mismatch")
    resbits=max(resbits,R.bit_length())
    fs=S.factorint(R)
    if not (prod(int(x)**e for x,e in fs.items())==R): raise ValueError("independent audit mismatch")
    for q in fs:
     q=int(q)
     if not S.isprime(q): raise ValueError("nonprime")
     largest=max(largest,q);factors.add(q)
     if q<=max(a,b,c,d):continue
     g=S.gcd(S.Poly(kk,m,modulus=q),S.Poly(pp,m,modulus=q))
     for f,e in S.factor_list(g)[1]:
      if f.degree()!=1:continue
      z=(-int(f.eval(0))*pow(int(f.LC()),-1,q))%q
      if z not in (0,1,q-1):
       if not (k.eval(z)%q==p.eval(z)%q==0): raise ValueError("independent audit mismatch")
       keys.add(((a,b,c,d),q,z))
old=json.loads((Path(os.environ['ERDOS_REPO_DIR'])/'erdos-203/astra63-frontier/waves48-63-audit-notes/wave76/review/rank/m2-support-ledger.json').read_text())
oldkeys={(tuple(x['shape']),int(x['q']),int(x['m'])) for x in old['keys']}
if keys!=oldkeys: raise ValueError('ledger mismatch')
print(json.dumps(dict(keys=len(keys),missing=sorted(oldkeys-keys),unexpected=sorted(keys-oldkeys),generic=generic,largest_prime=largest,distinct_factor_primes=len(factors),max_cubic_resultant_bits=resbits)))
