import argparse, hashlib, json, math
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
P=22_000_000
QS=(2,3,5,7,11,13,17,19,23)
NEW12={10071600,10940160,10741500,10884720,10064340,10441200,10082160,10684080,10553400,10187100,10177200,10414800}
OLD4={10339560,10173240,10852380,10137600}
def need(x,m):
    if not x: raise ValueError(m)
def get_data(repo,census):
    base=repo/'erdos-203/astra63-frontier/waves48-63-audit-notes'
    a=json.loads((base/'wave84/review/ge100/independent.json').read_text())
    b=json.loads((base/'wave85/review/ge100/independent.json').read_text())
    c=json.loads((base/'wave85/review/blocks/independent.json').read_text())
    old39={r['L'] for r in a['certified_rows']+a['promoted']+b['rows']}|OLD4
    cart98={r['L'] for r in c['exact_pack_flips']}-OLD4
    need(len(old39)==39 and len(cart98)==98,'baseline')
    raw=census.read_bytes()
    need(hashlib.sha256(raw).hexdigest()=='fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d','census hash')
    rows=defaultdict(dict)
    for ln in raw.splitlines():
        L,p,e=map(int,ln.split());need(p not in rows[L] and L%e==0,'duplicate/incompatible');rows[L][p]=e
    need(len(rows)==557 and sum(map(len,rows.values()))==49240,'census totals')
    return rows,old39,cart98
def normal(p,e,q):
    # Derive the root-of-unity log pair through explicit cyclic enumeration,
    # then canonicalize using finite-field inverse.
    x,y=pow(2,e//q,p),pow(3,e//q,p)
    a=x if x!=1 else y
    vals={pow(a,i,p):i for i in range(q)}
    need(len(vals)==q and x in vals and y in vals,'q projection')
    u,v=vals[x],vals[y]
    if u: return 1,(v*pow(u,-1,q))%q
    return 0,1
def bound(L,rows,bins=()):
    # all known weights integer in units of 1/L (all e divide L)
    M=sum(L//e for e in rows.values())
    best=None
    for q in QS:
        if L%q:continue
        groups=defaultdict(list)
        for p,e in rows.items():
            if e%q==0:groups[normal(p,e,q)].append((e,p))
        for n,primes in groups.items():
            primes.sort()
            W=sum(L//e for e,p in primes)
            S=0
            for k,(e,p) in enumerate(primes[:q-1],1):
                S+=L//e
                B=F((M-W)*(q-k)+q*(W-S),L*(q-k))
                tail=sum((F(c,d) if d%q else F(c*q,d*(q-k)) for d,c in bins),F(0))
                row=(B+tail,B,q,k,n,tuple(p for _,p in primes[:k]),tail)
                if best is None or row<best:best=row
    return best
def all_divisors(L):
    ds=[]
    for d in range(1,math.isqrt(L)+1):
        if L%d==0:ds.extend((d,L//d) if d*d!=L else (d,))
    return sorted(ds)
def residual(G,L,rows):
    remaining=G; known=[]
    for p,e in sorted(rows.items()):
        v=0
        while remaining%p==0:
            remaining//=p;v+=1
        need(v>0,'missing p')
        need(pow(2,L,p**v)==pow(3,L,p**v)==1,'valuation')
        need(all(p%d for d in range(2,math.isqrt(p)+1)),'primality')
        need(pow(2,e,p)==pow(3,e,p)==1,'order')
        for f in all_divisors(e):
            if 1<f<e and all(f%d for d in range(2,math.isqrt(f)+1)):
                need(not pow(2,e//f,p)==pow(3,e//f,p)==1,'minimal order')
        known.append((p,e,v))
    R=remaining; bins=[]; details=[]
    for d in all_divisors(L):
        if remaining==1:break
        # A prime p of R appears first at its true joint order.
        g=math.gcd(remaining,pow(2,d,remaining)-1,pow(3,d,remaining)-1)
        if g==1:continue
        b=1
        while (gg:=math.gcd(remaining,g))>1:
            remaining//=gg;b*=gg
        step=math.lcm(d,2)
        first=(P-1)//step*step+step+1
        prod=1;c=0
        while prod*(first+step*c)<=b:
            prod*=first+step*c;c+=1
        bins.append((d,c));details.append(dict(d=d,cap=c,bin_hex=hex(b),first=first,step=step))
    need(remaining==1,'residual remaining')
    need(math.prod(p**v for p,e,v in known)*R==G,'reconstruct')
    need(math.prod(int(b['bin_hex'],16) for b in details)==R,'bins reconstruct')
    return R,bins,details,known
def ser(L,row):
    total,B,q,k,n,ps,tail=row
    return dict(L=L,bound=str(total),known=str(B),q=q,k=k,normal=n,selected_primes=ps,tail=str(tail))
def main():
    ap=argparse.ArgumentParser()
    for n in ('repo','census','gcd','t02','out'):ap.add_argument('--'+n,type=Path,required=True)
    a=ap.parse_args()
    rows,old39,cart98=get_data(a.repo,a.census)
    best={L:bound(L,r) for L,r in rows.items() if L not in old39}
    hits={L for L,b in best.items() if b is not None and b[0]<1}
    other=json.loads(a.t02.read_text())['checks']['enhanced_noncartesian_packing']
    noncart={r['L'] for r in other['new_noncartesian_flips']}
    enh=cart98|noncart
    counts=dict(open=len(best),directional_hits=len(hits),cart98_overlap=len(hits&cart98),directional_new=len(hits-cart98),T01_overlap=len(hits&NEW12),
                cart98_T01_overlap=len(cart98&NEW12),T02_T01_overlap=len(enh&NEW12),T02_T03_overlap=len(enh&hits),T02_T03_union=len(enh|hits),
                remaining_dir_after_T01=len(hits-NEW12),remaining_T02_after_T01=len(enh-NEW12),remaining_union_after_T01=len((enh|hits)-NEW12))
    L,ghex=a.gcd.read_text().split();L=int(L);G=int(ghex,16)
    R,bins,details,known=residual(G,L,rows[L])
    b=bound(L,rows[L],bins)
    out=dict(counts=counts,top15=[ser(L,best[L]) for L in sorted(hits,key=lambda x:(best[x][0],x))[:15]],
             directional_ids=sorted(hits),T02_ids=sorted(enh),promotion=dict(ser(L,b),gcd_hex=hex(G),residual_hex=hex(R),bins=details,known=known,passed=b[0]<1))
    a.out.write_text(json.dumps(out,indent=2)+'\n')
    print(counts);print(out['promotion']|{'known':len(known)})
if __name__=='__main__':main()
