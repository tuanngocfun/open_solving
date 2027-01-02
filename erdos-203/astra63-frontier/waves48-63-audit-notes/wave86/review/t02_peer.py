#!/usr/bin/env python3
"""Independent W86 screening cross-check. Exact finite known-prime scope only."""
import collections, functools, itertools, json, math, pathlib, subprocess, tempfile
from fractions import Fraction
from hashlib import sha256
def require(c,m):
    if not c: raise ValueError(m)
@functools.cache
def prime_factors(n):
    out=[]
    d=2
    while d*d<=n:
        if n%d==0:
            out.append(d)
            while n%d==0: n//=d
        d+=1
    if n>1:out.append(n)
    return out
@functools.cache
def ray(p,e,l):
    a,b=pow(2,e//l,p),pow(3,e//l,p)
    require((a,b)!=(1,1),'bad projected row')
    if a==1:return l
    x=1
    for d in range(l):
        if x==b:return d
        x=x*a%p
    raise ValueError('missing log')
@functools.cache
def compatible(pa,pb):
    p,e=pa;q,f=pb
    return all(ray(p,e,l)!=ray(q,f,l) for l in prime_factors(math.gcd(e,f)))
def test_small():
    ps=(5,7,11,13,17,19,23,29,31)
    def orbit(p):
        return {pow(2,a,p)*pow(3,b,p)%p for a in range(p-1) for b in range(p-1)}
    es={p:len(orbit(p)) for p in ps}
    tests=[]; nofull=0
    for pp in itertools.combinations(ps,3):
        v=tuple((p,es[p]) for p in pp); n=math.lcm(*(e for p,e in v))
        if n>600:continue
        a=tuple(pow(2,1,p) for p in pp);b=tuple(pow(3,1,p) for p in pp)
        def mul(x,y): return tuple(s*t%p for s,t,p in zip(x,y,pp))
        start=(1,1,1);seen={start};queue=[start]
        for x in queue:
            for d in (a,b):
                t=mul(x,d)
                if t not in seen:seen.add(t);queue.append(t)
        ss=tuple(es[p] for p in pp)
        full=all(len({(u[i],u[j]) for u in seen})==ss[i]*ss[j] for i,j in itertools.combinations(range(3),2))
        require(full==all(compatible(x,y) for x,y in itertools.combinations(v,2)),'pair rank')
        if not full:nofull+=1;continue
        size=math.prod(ss)//math.gcd(*ss)
        require(size==len(seen),'image cardinality')
        masks=[collections.defaultdict(int) for _ in pp]
        for j,x in enumerate(queue):
            for i,t in enumerate(x): masks[i][t]|=1<<j
        maximum=max((a|b|c).bit_count() for a,b,c in itertools.product(*(m.values() for m in masks)))
        mass=sum((Fraction(1,e) for e in ss),Fraction())
        sav=sum((Fraction(1,e*f) for e,f in itertools.combinations(ss,2)),Fraction())-Fraction(1,size)
        require(Fraction(maximum,size)==mass-sav,'all-offset union')
        tests.append(dict(primes=pp,image_size=size,maximum=str(Fraction(maximum,size)),saving=str(sav)))
    return dict(full_pair_triples=tests,nonfull_pair_rejections=nofull)
def packing(top, enhanced):
    n=len(top)
    # Use a common integer denominator based on lcm of all products of each block.
    # All exact IE terms (including the non-Cartesian triple intersection) divide that scale.
    edges=[]
    for k in (2,3,4):
        for idx in itertools.combinations(range(n),k):
            items=[top[i] for i in idx]
            if not all(compatible(x,y) for x,y in itertools.combinations(items,2)):continue
            es=[e for p,e in items]
            if k==4 and any(math.gcd(*a)>1 for a in itertools.combinations(es,3)):continue
            if k==3 and math.gcd(*es)>1:
                if not enhanced:continue
                saving=sum((Fraction(1,e*f) for e,f in itertools.combinations(es,2)),Fraction())-Fraction(math.gcd(*es),math.prod(es))
            else:
                # independent direct IE alternating terms, not product-complement expression
                saving=sum(((-1)**t*Fraction(1,math.prod(a)) for t in range(2,k+1) for a in itertools.combinations(es,t)),Fraction())
            if saving>0: edges.append((sum(1<<i for i in idx),saving))
    if not edges:return Fraction(),[0,0,0]
    scale=math.lcm(*(w.denominator for m,w in edges))
    buckets=[[] for _ in top]
    for m,w in edges:buckets[m.bit_length()-1].append((m,w.numerator*(scale//w.denominator)))
    @functools.cache
    def dp(m):
        if not m:return 0
        last=m.bit_length()-1
        optimum=dp(m^(1<<last))
        for b,w in buckets[last]:
            if m&b==b:optimum=max(optimum,dp(m^b)+w)
        return optimum
    out=Fraction(dp((1<<n)-1),scale)
    return out, [sum(m.bit_count()==k for m,w in edges) for k in (2,3,4)]
def main():
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--repo', type=pathlib.Path, required=True)
    parser.add_argument('--out', type=pathlib.Path, required=True)
    args=parser.parse_args()
    P=args.repo/'erdos-203/astra63-frontier/waves48-63-audit-notes'
    small=test_small();print('small',len(small['full_pair_triples']),small['nonfull_pair_rejections'],flush=True)
    s17=P/'wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs'
    pop={int(i):s for s in range(17,20) for i in (s17/f's{s}_ge100.txt').read_text().split()}
    p84=json.loads((P/'wave84/review/ge100/independent.json').read_text())
    p85=json.loads((P/'wave85/review/ge100/independent.json').read_text())
    base39={r['L'] for k in ('certified_rows','promoted') for r in p84[k]}|{r['L'] for r in p85['rows']}|{10339560,10173240,10852380,10137600}
    new12={10071600,10940160,10741500,10884720,10064340,10441200,10082160,10684080,10553400,10187100,10177200,10414800}
    with tempfile.TemporaryDirectory() as td:
        exe=pathlib.Path(td)/'census'
        subprocess.run(['g++','-O2','-std=c++17',str(P/'wave84/review/ge100/ge100_census.cpp'),'-o',str(exe)],check=True)
        raw=subprocess.check_output([str(exe),'22000000',*map(str,sorted(pop))])
    require(sha256(raw).hexdigest()=='fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d','census hash')
    data=collections.defaultdict(list)
    for line in raw.splitlines():
        L,p,e=map(int,line.split());data[L].append((p,e))
    result=[];greedy=0;counts=[0,0,0]
    for L in sorted(set(pop)-base39):
        top=sorted(data[L],key=lambda r:(r[1],r[0]))[:16]
        mass=sum((Fraction(1,e) for _,e in data[L]),Fraction())
        used=set();s=Fraction()
        for w,i,j in sorted(((-Fraction(1,top[i][1]*top[j][1]),i,j) for i,j in itertools.combinations(range(len(top)),2) if compatible(top[i],top[j]))):
            if i not in used and j not in used:used.update((i,j));s-=w
        if mass-s<1: greedy+=1;continue
        c,cn=packing(top,False);h,hn=packing(top,True)
        require(c<=h,'enhanced worsens')
        counts[0]+=cn[1];counts[1]+=hn[1]-cn[1];counts[2]+=cn[2]
        result.append(dict(L=L,cart_net=str(mass-c),enhanced_net=str(mass-h),gain=str(h-c)))
    cart={r['L'] for r in result if Fraction(r['cart_net'])<1}
    enh={r['L'] for r in result if Fraction(r['enhanced_net'])<1}
    summary=dict(legacy_open=len(set(pop)-base39),greedy_positive=greedy,hard=len(result),cart=len(cart),enhanced=len(enh),new_flips=len(enh-cart),new12_overlap_cart=sorted(cart&new12),new12_overlap_enhanced=sorted(enh&new12),post_t01_cart=len(cart-new12),post_t01_enhanced=len(enh-new12),post_t01_new_noncart=len((enh-cart)-new12),post_t01_greedy_plus_enhanced=greedy+len(enh-new12),block_counts=counts)
    args.out.write_text(json.dumps(dict(summary=summary,small=small,rows=result),separators=(',',':'))+'\n')
    print(summary,flush=True)
if __name__=='__main__':main()
