#!/usr/bin/env python3
"""Independent exact identity, finite debit and genuine-endpoint verifier.
Does not regenerate the infinite residue convolution.
"""
import json, math
from fractions import Fraction as F
from pathlib import Path
import sympy as sp
p=Path(__file__).resolve().parent
j=json.loads((p/'pilot_q29_ell13_batch10.json').read_text())
S=j['scale_S']; q=j['q']; ell=j['ell']; U=j['U']; rs=list(sp.primerange(2,q+1))
rho={(x['A'],x['B']):F(x['rho_exact']) for x in json.load(open(p.parent/'sieve/rho_table.json'))['buckets'].values()}; D=F(20,17)
def need(c,m):
    if not c: raise RuntimeError(m)
need((S,q,ell,U)==(10**24,29,13,400_000_000),'scope altered')
def walk(i,n,v):
    if i==len(rs):
        if v[-1]>0: yield n,v
        return
    r=rs[i]; k=0
    while n<=U:
        yield from walk(i+1,n,v+(k,)); n*=r;k+=1
selected=[]
for e,v in walk(0,1,()):
    a,b=v[:2]
    indices=([1] if a>=1 and not(a>=3 and b>=1) else [])+([2] if (a>=2 and b>=1) or a==b==0 else [])
    for i in indices:
        N=i*e+1
        if N%ell==0 and math.gcd(N,385)==1: selected.append((e,i,v))
need(len(selected)==1637,'finite selected count')
ps=set(); ss=0; mm=0; exact=F(); A=F(3*q,20)
n=max(A.numerator//A.denominator+1,2*A.numerator//A.denominator); C=(n-A)/(q*F(17,20)*math.comb(n,2))
for row in j['partners']:
    p,f=row['partner_prime'],row['partner_order']
    need((row['q'],row['ell'],row['U'],row['M'],row['cap_test'],row['n_finite_selected'])==(q,ell,U,5005,None,len(selected)), 'row scope altered')
    need(p not in ps and sp.isprime(p) and math.lcm(int(sp.n_order(2,p)),int(sp.n_order(3,p)))==f and (p-1)%f==0 and (p-1)//f in (1,2) and f<=100_000_000 and max(sp.factorint(f))==q,'bad genuine endpoint')
    ps.add(p); fac=sp.factorint(f); fv=[fac.get(r,0) for r in rs]; finite=F()
    for e,i,v in selected:
        mx=[max(a,b) for a,b in zip(v,fv)]
        den=math.lcm(e//q**v[-1],f//q**fv[-1])*q**(v[-1]+fv[-1])
        num=int(any(mx[2:4]))+sum(x>0 for x in mx[4:-1]); z=rho[min(mx[0],4),min(mx[1],2)]*D**num/den; finite+=z
    tail=F(row['mass_total'])-finite
    need(finite==F(row['finite_debit']) and tail==F(row['tail_mass']) and tail>=0,'mass accounting failure')
    ch=(C*q*q*S*tail).__floor__(); mo=(2*S*tail).__floor__()
    need(mo==row['ordered_mass_floor_S'] and ch==row['charge_floor_S'],'floor failure')
    ss+=ch; mm+=mo; exact+=C*q*q*S*tail
    print(p,f,'prime/order finite debit floor PASS',ch)
need(len(ps)==10 and ss==j['sum_charge_floor_S'] and mm==j['sum_ordered_mass_floor_S'] and exact.__floor__()==j['sum_exact_charge_floor_S'],'total failure')
print('TOTAL',ss,mm,exact.__floor__())
print('prefix',988480417249385016357569-ss,'global conservative',2328820096495315744163408-ss,'global tightened archive suffix',2323838714561052048430736-ss,'global fresh suffix',2323838714560818379117865-ss)
print('PASS, conditional inherited envelope; no global theorem')
