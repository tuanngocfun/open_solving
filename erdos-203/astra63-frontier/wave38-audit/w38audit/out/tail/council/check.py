#!/usr/bin/env python3
"""Independent integer/Fraction checks, no producer import."""
import json
from fractions import Fraction as F
from math import gcd,lcm,isqrt
from itertools import product
from pathlib import Path
from collections import defaultdict
HERE=Path(__file__).resolve().parent
W=json.loads((HERE.parent/'q23_witness.json').read_text())
R=json.loads((HERE.parent/'alpha_index2_5m.json').read_text())
def need(c,msg):
    if not c: raise ValueError(msg)
def factors(n):
    ret=[]
    for q in range(2,isqrt(n)+1):
        if n%q==0:
            ret.append(q)
            while n%q==0:n//=q
    if n>1:ret.append(n)
    return ret
A=[(5,4),(7,6),(13,12),(17,16),(19,18),(37,36),(73,36),(97,48)]
B=[tuple(x) for x in W['rows']]
T=[tuple(x) for x in W['target']]
q=23;k=W['k'];m=W['m'];L=W['L']
for p,e in A+B+T:
    need(all(p%d for d in range(2,isqrt(p)+1)),('prime',p))
    need(e <= p-1 and (p-1)%e==0 and (p-1)//e<=2,('index',p))
    need(pow(2,e,p)==pow(3,e,p)==1,('joint',p))
    need(all(pow(2,e//r,p)!=1 or pow(3,e//r,p)!=1 for r in factors(e)),('minimal',p))
need(L==lcm(*(e for p,e in A+B+T)), 'period')
need(k%23==1 and k%(L//23)==0,'lift')
need(m%6==1 and all(m%p==1 for p,e in A) and all(m%p==p-1 for p,e in B),'CRT')
need(all(max(factors(e))==29 for p,e in T),'future pair')
# Direct evaluation in true exponent fibre; never use discrete logs.
grid=list(product(range(q),repeat=2))
def hits(p):
    a=pow(2,k,p);b=pow(3,k,p)
    return {(i,j) for i,j in grid if (m*pow(a,i,p)*pow(b,j,p)+1)%p==0}
AH=[hits(p) for p,e in A]
BH=[hits(p) for p,e in B]
TH=[hits(p) for p,e in T]
need(all(not h for h in AH),'anchors')
need(all(len(h)==q and (0,0) in h for h in BH),'six lines')
need(all(len(x&y)==1 for i,x in enumerate(BH) for y in BH[i+1:]),'transverse')
U=set.union(*BH)
need(len(U)==133,'union')
need(TH[0]&TH[1]=={(1,0)} and (1,0) not in U,'rank2')
delta=F(3,20); alpha=F(len(U),q*q)
need(alpha>delta,'threshold')
D=1/(1-delta)
need(D==F(20,17),'max')
print('CRT witness independently checked over actual exponent lift:',dict(anchor_hit_counts=list(map(len,AH)),bad_hit_counts=list(map(len,BH)),union=len(U),target_counts=list(map(len,TH)),target_intersection=sorted(TH[0]&TH[1]),alpha=str(alpha),D=str(D)))
# Alternate residue convolution at finer scale with Fraction exact per local factor.
S=10**30; S0=R['S']; X=R['X']; M=385
def ceil(z):return -(-z.numerator//z.denominator)
def ceildiv(a,b):return -(-a//b)
def choices(a,b):return ((1,) if a>=1 and not(a>=3 and b>=1) else ())+((2,) if (a>=2 and b>=1) or (a==0 and b==0) else ())
def series(r,start,clip):
    seen={}; states=[]; z=pow(r,start,M); v=start
    while (z,min(v,clip)) not in seen:
        seen[z,min(v,clip)]=len(states)
        states.append((z,min(v,clip)))
        v+=1; z=z*r%M
    j=seen[z,min(v,clip)]; period=len(states)-j; out={}
    for h,key in enumerate(states):
        w=F(1,r**(h+start))
        if h>=j:w/=1-F(1,r**period)
        out[key]=ceil(S*w)
    return out
def conv(a,b):
    c=defaultdict(int)
    for u,w in a.items():
        for v,z in b.items(): c[u*v%M]+=w*z
    return {r:ceildiv(w,S) for r,w in c.items()}
def local(r,start): return {u:w for (u,_),w in series(r,start,0).items()}
pks=[p for p in range(2,200) if all(p%i for i in range(2,isqrt(p)+1))]
base=defaultdict(int)
for (u,a),w in series(2,0,3).items():
    for (v,b),z in series(3,0,1).items():
        for i in choices(a,b):base[(i*u*v)%M]+=w*z
base={r:ceildiv(w,S) for r,w in base.items()}
prior={1:S};full={}
for r in pks[2:]:
    if r>=23:
        c=conv(prior,local(r,1))
        full[r]=ceildiv(sum(x*y for a,x in base.items() for b,y in c.items() if gcd(a*b+1,M)==1),S)
    prior=conv(prior,local(r,0))
# Independently enumerate smooth numbers by prime-factor recursion.
# For primality use odd-only sieve, rather than producer full integer sieve.
prime=bytearray(b'\1')*(X//2+1);prime[0]=0
for p in range(3,isqrt(X)+1,2):
    if prime[p//2]:prime[p*p//2::p]=b'\0'*((len(prime)-1-p*p//2)//p+1)
def isprime(p): return p==2 or p>2 and p%2==1 and bool(prime[p//2])
head=defaultdict(int);ghead=defaultdict(int);nc=defaultdict(int);ng=defaultdict(int)
def visit(e,lo,fs,a,b):
    if fs and fs[-1]>=23:
        r=fs[-1]
        for i in choices(a,b):
            p=i*e+1
            if p>X or gcd(p,M)!=1:continue
            nc[r]+=1;head[r]+=S//e
            if not isprime(p) or pow(2,e,p)!=1 or pow(3,e,p)!=1:continue
            if any(pow(2,e//t,p)==1 and pow(3,e//t,p)==1 for t in set(fs)):continue
            ng[r]+=1;ghead[r]+=ceildiv(S,e)
    for j in range(lo,len(pks)):
        p=pks[j]; y=e*p
        if y>=X:break
        visit(y,j,fs+[p],a+(p==2),b+(p==3))
visit(1,0,[],0,0)
rows=[]
for row in R['rows']:
    r=row['r']; bound=ghead[r]+full[r]-head[r]
    need(nc[r]==row['generic_head_count'] and ng[r]==row['genuine_head_count'],('head count',r))
    need(full[r]*S0<=row['full_upper']*S,('full upper independent smaller',r))
    need(head[r]*S0>=row['head_lower']*S,('head floor',r))
    need(ghead[r]*S0<=row['genuine_head_upper']*S,('genuine',r))
    need(bound*S0<=row['total_upper']*S,('corrected upper',r))
    rows.append(dict(r=r,full_upper=full[r],head_lower=head[r],genuine_upper=ghead[r],total_upper=bound,scale=S))
need(F(rows[0]['total_upper'],S)<delta,'mean < delta')
print('All 38 independent higher precision bounds and exact head counts PASS. Aggregate',str(F(sum(r['total_upper'] for r in rows),S)))
print(json.dumps(dict(scale=S,rows=rows)))
