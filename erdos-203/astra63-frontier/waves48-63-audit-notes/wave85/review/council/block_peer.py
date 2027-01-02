"""Independent single period certificate: integer sieve and generator-orbit enumeration."""
import argparse, json, math
from fractions import Fraction as F
from pathlib import Path
from collections import deque

def verify(cond, description):
    if not cond: raise ValueError(description)

def prime_factors(n):
    q=2
    while q*q<=n:
        if n%q==0:
            yield q
            while n%q==0:n//=q
        q+=1
    if n>1:yield n

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--inventory',type=Path,required=True)
    ap.add_argument('--independent',type=Path,required=True)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--gcd',type=Path,required=True)
    a=ap.parse_args()
    d=json.loads(a.independent.read_text())
    rows=[tuple(map(int,ln.split())) for ln in a.inventory.read_text().splitlines()]
    orders=dict(rows)
    verify(len(orders)==len(rows),'duplicate inventory')
    L=10137600
    for p,e in rows:
        verify(5<=p<=22000000 and L%e==0 and (p-1)%e==0,'inventory support')
        verify(all(p%q for q in range(2,math.isqrt(p)+1)),'prime')
        verify(pow(2,e,p)==pow(3,e,p)==1,'order')
        verify(all(pow(2,e//q,p)!=1 or pow(3,e//q,p)!=1 for q in prime_factors(e)),'no proper order')
    source={r['L'] for r in d['source_flips_verified']}
    independent={r['L'] for r in d['exact_pack_flips']}
    verify(len(source)==101 and len(independent)==102 and independent-source=={L} and source<=independent,'flip set')
    row=next(r for r in d['exact_pack_flips'] if r['L']==L)
    top=set(p for p,e in sorted(rows,key=lambda r:(r[1],r[0]))[:16])
    seen=set();saving=F(0);details=[]
    for block in row['witness']:
        ps,es=block['primes'],block['orders']
        verify(len(ps)==len(es)==len(set(ps)) and 2<=len(ps)<=4,'shape')
        verify(set(ps)<=top and not (seen&set(ps)),'disjoint and top16')
        verify(es==[orders[p] for p in ps],'exact census orders')
        start=tuple(1 for p in ps)
        orbit={start}; todo=deque([start])
        while todo:
            x=todo.popleft()
            for g in (2,3):
                y=tuple(g*xx%p for xx,p in zip(x,ps))
                if y not in orbit: orbit.add(y);todo.append(y)
        verify(len(orbit)==math.prod(es),'surjectivity')
        this=sum((F(1,e) for e in es),F(0))-1+math.prod(F(e-1,e) for e in es)
        verify(this==F(block['saving']),'saving')
        seen.update(ps);saving+=this
        details.append({'primes':ps,'orders':es,'image':len(orbit),'saving':str(this)})
    mass=sum((F(1,e) for e in orders.values()),F(0))
    net=mass-saving
    verify(net==F(row['net']) and 1-net==F(row['margin']) and net<1,'strict exact net')
    l,g=a.gcd.read_text().split()
    verify(int(l)==L,'GCD period')
    G=int(g,16)
    R=G; valuations=[]
    for p,e in rows:
        v=0
        while R%p==0:R//=p;v+=1
        verify(v>0,'missing prime factor')
        valuations.append([p,v])
    verify(R==1,'nonunit residual')
    verify(math.prod(p**v for p,v in valuations)==G,'GCD product equality')
    out={'gcd_bits':G.bit_length(),'gcd_hex':g,'residual':R,'prime_valuations':valuations,'status':'PASS','L':L,'cutoff':22000000,'known_primes':len(orders),'mass':str(mass),'saving':str(saving),'net':str(net),'margin':str(1-net),'source_flips':len(source),'exact_pack_flips':len(independent),'new':L,'blocks':details,'scope':'full pure fixed finite-period exclusion, GCD replay required; not an unrestricted theorem'}
    a.out.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out))
if __name__=='__main__':main()
