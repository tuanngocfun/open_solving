"""Run: python -BO peer.py /path/to/census.tsv [direction.json]."""
import json, sys, math, hashlib
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
base=Path(__file__).resolve().parent
def ok(b,*why):
    if not b: raise ValueError(why)
@lru_cache(None)
def split(x):
    ok(x>0,x)
    d=2; fs={}
    while d*d<=x:
        while x%d==0:
            fs[d]=fs.get(d,0)+1
            x//=d
        d+=1
    if x!=1: fs[x]=1
    return fs
@lru_cache(None)
def divs(L):
    return sorted({b for i in range(1,1+math.isqrt(L)) if L%i==0 for b in (i,L//i)})
def inspect(p,L,v):
    ok(split(p)=={p:1} and v>=1,p,v)
    ok(all(pow(a,L,p**v)==1 for a in (2,3)) and any(pow(a,L,p**(v+1))!=1 for a in (2,3)),p,L,v)
    return next(d for d in divs(math.gcd(L,p-1)) if pow(2,d,p)==pow(3,d,p)==1)
def verify(data,obj,raw,verbose):

    sha=hashlib.sha256(data).hexdigest()
    ok(sha=='fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d',sha)

    ok(hashlib.sha256(raw).hexdigest()=='631291e7bee16b1e83bbb9297ab4260a3e113746772d7c0976737b32c0ed96f9','fold')
    ids=[10701600,10920000,10299960,10225800,10322400,10474200,10867500,10909800]
    gs={int(a):int(b,16) for a,b in map(bytes.split,raw.splitlines())}
    ok(len(gs)==len(raw.splitlines())==8 and sorted(gs)==sorted(ids) and ids==[r['L'] for r in obj['rows']],'IDs')
    ok(obj['census_sha256']==sha and obj['gcd_sha256']==hashlib.sha256(raw).hexdigest(),'input hashes')
    db={L:{} for L in ids}
    for L,p,e in (map(int,l.split()) for l in data.splitlines()):
        if L in db:
            ok(5<=p<=22000000 and p not in db[L],L,p)
            db[L][p]=e
    totals=[]; n=nr=nb=0
    for r in obj['rows']:
        L=r['L']; G=gs[L]; q=r['q']; k=r['k']; a,b=r['normal']; S=r['selected_primes']
        ok(all(type(z) is int for z in (q,k,a,b,*S)) and 0<=a<q and 0<=b<q,L)
        ok(G>0 and G==int(r['gcd_hex'],16) and q in split(L) and 0<k<q and (a%q or b%q),L)
        R=G; known=[]
        for p,e in sorted(db[L].items()):
            v=0
            while R%p==0:R//=p; v+=1
            ok(inspect(p,L,v)==e,p,e)
            known.append([p,e,v])
        ok(known==r['known'] and int(r['residual_hex'],16)==R,L)
        n+=len(known)
        bins={}; rest={}
        ok(math.prod(int(x["bin_hex"],16) for x in r["bins"])==R,L)
        factors={}
        for x in r["bins"]:
            for p,v in split(int(x["bin_hex"],16)).items():
                ok(p not in factors,p)
                factors[p]=v
        for p,v in factors.items():
            ok(p>22000000,p)
            e=inspect(p,L,v); rest[p]=e
            bins[e]=bins.get(e,1)*p**v
        nr+=len(rest); nb+=len(bins)
        ok(sorted(bins)==[x['d'] for x in r['bins']],L,bins)
        tail=F(0)
        for x in r['bins']:
            d=x['d']; c=x['c']; h=bins[d]; t=x['step']; f=x['first']
            ok(h==int(x['bin_hex'],16) and t==math.lcm(d,2) and f%t==1 and f-t<=22000000<f,L,d)
            ok(type(c) is int and 1<=c<=h.bit_length(),c)
            prod=math.prod(f+i*t for i in range(c))
            ok(prod<=h<prod*(f+c*t) and c>=sum(e==d for e in rest.values()),L,d)
            tail+=F(c,d)*(F(q,q-k) if d%q==0 else 1)
        ok(len(set(S))==len(S)==k and set(S)<=db[L].keys(),L,S)
        def contribution(p,e):
            # Is the tangent (b,-a) of a deleted stripe in this projected kernel?
            if e%q:parallel=False
            else:
                z=pow(2,b*e//q,p)*pow(3,-a*e//q,p)%p
                hits=sum(pow(z,i,p)==1 for i in range(q))
                ok(hits in (1,q),p,hits)
                parallel=hits==q
            if p in S:
                ok(parallel,L,p)
                return F(0)
            return F(L//e,L)*(F(q,q-k) if parallel else 1)
        m=sum(F(1,e) for e in db[L].values())
        u=sum(contribution(p,e) for p,e in db[L].items())
        w=sum((contribution(p,e) for p,e in rest.items()),F(0))
        B=u+tail
        ok(w<=tail and B<1 and r['passed'] is True and [str(x) for x in (m,u,tail,B,1-B)]==[r[t] for t in ('global_known_mass','directional_known','tail','bound','margin')],L,B)
        totals.append((B,L))
        if verbose: print(L,q,k,B,w,tail,rest)
    if verbose: print('PASS',len(ids),'known',n,'residual',nr,'bins',nb,'worst',str(max(totals)[0]),max(totals)[1])

def main():
    import copy
    data=Path(sys.argv[1]).read_bytes()
    obj=json.loads((Path(sys.argv[2]) if len(sys.argv)>2 else base/'direction.json').read_text())
    raw=(base/'fold.tsv').read_bytes()
    verify(data,obj,raw,True)
    for key,val in [('normal',[1,0]),('selected_primes',[5]),('bound','1'),('margin','0'),
                    ('tail','0'),('c',2),('first',22167602),('residual_hex','0x1'),
                    ('known',[]),('L',10920000),('passed',False)]:
        mod=copy.deepcopy(obj)
        row=mod['rows'][0]
        (row if key in row else row['bins'][0])[key]=val
        try: verify(data,mod,raw,False)
        except ValueError: print('REJECT',key)
        else: raise RuntimeError('mutation accepted: '+key)
if __name__=='__main__': main()
