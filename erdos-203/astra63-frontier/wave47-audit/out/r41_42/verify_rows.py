from collections import Counter
from fractions import Fraction as F
from math import gcd,isqrt,lcm
from pathlib import Path
import json
base=Path(__file__).resolve().parent/'../../src'
def need(x,m):
    if not x: raise ValueError(m)
def divisors(L):
    a=[x for x in range(1,isqrt(L)+1) if L%x==0]
    return sorted(set(a+[L//x for x in a]))
def factors(n):
    out=[ ]
    for p in range(2,isqrt(n)+1):
        if p*p>n:break
        if n%p==0:
            out.append(p)
            while n%p==0:n//=p
    if n>1:out.append(n)
    return out
def strip(n,m):
    while (d:=gcd(n,m))>1: n//=d
    return n
def order(a,p):
    e=p-1
    for q in factors(e):
        while e%q==0 and pow(a,e//q,p)==1:e//=q
    return e
primes=[p for p in range(5,1001) if factors(p)==[p]]
pe={p:lcm(order(2,p),order(3,p)) for p in primes}
def cap(n,e):
    d=lcm(e,2)
    p=1+d*((1000-1)//d+1)
    k=0
    while n>=p:k+=1;n//=p;p+=d
    return k
nrows=0
for f in [*base.joinpath('w41').rglob('*.jsonl'),*base.joinpath('w42').rglob('*.jsonl')]:
    rows=[json.loads(l) for l in f.read_text().splitlines()]
    for r in rows:
        need(F(r['known_upper'])+sum(F(d['upper']) for d in r['residual'])==F(r['upper']),'total')
        need(r['residual_orders']==len(r['residual']),'res_cnt')
        for d in r['residual']:
            need(F(d['upper'])==sum(n*F(w) for a,n,w,p in d['weights']),'weights')
            need(F(d['raw'])==sum(F(n,d['e']) for a,n,w,p in d['weights']),'raw')
            need(F(d['upper'])<=F(d['raw']),'charge')
        L=r['L']
        need(sorted(tuple(t) for t in r['known_rows'])==[(p,e) for p,e in pe.items() if L%e==0],f'known rows {L}')
    nrows+=len(rows)
    print(f.name, len(rows), 'record arithmetic and known pool <=1000 PASS',flush=True)
print('total',nrows,'PASS',flush=True)
f=base/'w42/direction1_1M_to_2M/ff_1m_2m_ge95.jsonl'
gs={int(L):int(G,16) for L,G in (line.split() for line in (f.parent/'gcds_1m_2m_ge95.txt').read_text().splitlines())}
rows=[json.loads(l) for l in f.read_text().splitlines()]
need(set(gs)=={r['L'] for r in rows},'GCD key set')
for j,r in enumerate(rows,1):
    L=r['L']; G=gs[L]
    need(pow(2,L,G)==1%G and pow(3,L,G)==1%G,f'G divides {L}')
    Ds=divisors(L)
    g_by_e={e:gcd(gcd(G,pow(2,e,G)-1),pow(3,e,G)-1) for e in Ds}
    residual={}
    for e in Ds:
        n=g_by_e[e]
        for q in factors(e): n=strip(n,g_by_e[e//q])
        for p in pe:
            if pe[p]==e:n=strip(n,p)
        if cap(n,e)>0:residual[e]=n
    provided={d['e']:int(d['primitive_residue_hex'],16) for d in r['residual']}
    need(provided==residual,f'residue mismatch L={L}: provided {set(provided)} calculated {set(residual)}')
    for d in r['residual']:
        need(sum(n for a,n,w,p in d['weights'])==cap(residual[d['e']],d['e']), f'cap mismatch {L} {d["e"]}')
    if j%100==0:print('residual exact from supplied G',j,flush=True)
print('1163/1163 residual order completeness, primitive residues, cap counts PASS from supplied G')
