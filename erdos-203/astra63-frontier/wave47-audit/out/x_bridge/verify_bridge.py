import json, random, math
from pathlib import Path
from collections import Counter,defaultdict
from functools import lru_cache
ROOT=Path(__file__).resolve().parents[2]
SRC=ROOT/'src/w46/W46_S1_census_5m_6m/ff_5m_6m_all.jsonl'
rng=random.Random(2032931)
def req(c,cause):
    if not c:raise ValueError(cause)
def val(n,q):
    a=0
    while n%q==0:n//=q;a+=1
    return a
def factors(n):
    ret=[];d=2
    while d*d<=n:
        if n%d==0:
            ret.append(d)
            while n%d==0:n//=d
        d+=1
    if n>1:ret.append(n)
    return ret
@lru_cache(None)
def prime(p):
    return p>=2 and all(p%d for d in range(2,math.isqrt(p)+1))
@lru_cache(None)
def validate_order(p,e):
    req(prime(p) and p>3 and (p-1)%e==0, ('p,e', p,e))
    req(pow(2,e,p)==pow(3,e,p)==1, ('not exponent',p,e))
    req(all(pow(2,e//r,p)!=1 or pow(3,e//r,p)!=1 for r in factors(e)),('not exact order',p,e))
def order(p,b):
    n=p-1
    for r in factors(n):
        while n%r==0 and pow(b,n//r,p)==1:n//=r
    return n
def line(p,e,L,q,k,l,target):
    # x,y top lifts use step L/q. Lower truth and top direction are
    # computed without enumerating any fibre point.
    step=L//q
    base=pow(2,k,p)*pow(3,l,p)%p
    z=target*pow(base,-1,p)%p
    if e%q==0 and val(e,q)==val(L,q):
        w=e//q
        r=step//w%q
        req(step%w==0 and r!=0,('q-step',p,e,L,q))
        g,h=pow(2,w,p),pow(3,w,p)
        ref=g if g!=1 else h
        req(ref!=1 and pow(ref,q,p)==1,('subgroup ref',p,e))
        log={pow(ref,i,p):i for i in range(q)}
        req(len(log)==q and g in log and h in log,('bad subgroup',p,e))
        if z not in log:return 'top_inactive',None
        u,v=r*log[g]%q,r*log[h]%q
        req((u,v)!=(0,0),('zero normal',p,e))
        t=log[z]
        # Normalize affine equations for distinct-line counting.
        s=pow(u or v,-1,q)
        return 'top_active',(s*u%q,s*v%q,s*t%q)
    req(step%e==0,('lower step',p,e,L))
    return ('lower_hit' if z==1 else 'lower_inactive'),None
def direct(p,L,q,k,l,target):
    # Evaluate actual modular powers at each of the q lifts.
    # Cache the two univariate powers across q^2 Cartesian points.
    step=L//q
    U=[pow(2,k+x*step,p) for x in range(q)]
    V=[pow(3,l+y*step,p) for y in range(q)]
    return {q*x+y for x,u in enumerate(U) for y,v in enumerate(V) if u*v%p==target}
def run(q,L,rows,mode,counts):
    step=L//q;k=rng.randrange(step);l=rng.randrange(step)
    # Constant independent CRT residues correspond to some common nonzero m
    # mod the product of distinct known primes. Each mode is synthetic.
    top=set();lower_hit=False;direct_union=set();prediction_union=set()
    for p,e in rows:
        validate_order(p,e);req(L%e==0,('bad period',p,e,L))
        if mode=='unit':target=1
        elif mode=='arbitrary':target=rng.randrange(1,p)
        elif mode=='hit_top':
            target=(pow(2,k+rng.randrange(q)*step,p)*pow(3,l+rng.randrange(q)*step,p)%p
                    if val(e,q)==val(L,q) else rng.randrange(1,p))
        elif mode=='forced_lower_inactive':
            base=pow(2,k,p)*pow(3,l,p)%p
            if val(e,q)<val(L,q):target=base*(2 if 2%p!=1 else 3)%p
            else:target=base
        else:raise ValueError(mode)
        status,abc=line(p,e,L,q,k,l,target)
        D=direct(p,L,q,k,l,target)
        if abc:
            u,v,t=abc
            P={q*x+y for x in range(q) for y in range(q) if (u*x+v*y)%q==t}
            req(len(P)==q,('line size',q,p,e))
            top.add(abc);counts[f'normal_{q}_{u}_{v}']+=1
        elif status=='lower_hit':
            P=set(range(q*q));lower_hit=True
        else:P=set()
        req(P==D,('incidence mismatch',q,L,p,e,k,l,target,status,abc))
        counts[status]+=1;counts['row_fibres']+=1;counts['point_comparisons']+=q*q
        direct_union |=D;prediction_union |=P
    req(direct_union==prediction_union,'union mismatch')
    counts['fibres']+=1;counts['distinct_lines']+=len(top)
    counts['lower_clear_fibres']+=not lower_hit
    directions=len({abc[:2] for abc in top})
    counts[f'directions_{directions}']+=1
    return {'q':q,'L':L,'mode':mode,'base':[k,l],'top_lines':len(top),'top_directions':directions,
            'lower_hit':lower_hit,'known_covered_points':len(direct_union)}
def real_extended(q):
    # Sieve real primes and reconstruct joint orders independently; choose
    # a mixed high-depth pool and a diverse low-depth pool.
    M=200000
    sieve=bytearray(b'\x01')*(M+1);sieve[0:2]=b'\x00\x00'
    for k in range(2,math.isqrt(M)+1):
        if sieve[k]:sieve[k*k:M+1:k]=b'\x00'*((M-k*k)//k+1)
    high=[];low=[];seen=set()
    for p in range(q+1,M+1,q):
        if not sieve[p]:continue
        e=math.lcm(order(p,2),order(p,3))
        if val(e,q)==0:continue
        if val(e,q)>=2:
            if len(high)<6:high.append((p,e))
        else:
            g,h=pow(2,e//q,p),pow(3,e//q,p)
            direction=(0,1) if g==1 else (1,next(i for i in range(q) if pow(g,i,p)==h))
            if direction not in seen:
                low.append((p,e));seen.add(direction)
        if len(high)>=6 and len(low)==q+1:break
    req(len(high)>=1 and len(low)>=5,('insufficient generated',q,len(high),len(low)))
    return [low,high+low[:10]+[(5,4),(7,6)]]
def main():
    modes=['unit','arbitrary','hit_top','forced_lower_inactive']
    counts=Counter();evidence=[]
    census=list(map(json.loads,SRC.open()))
    for q in [29,31]:
        cc=Counter();periods=0
        for r in census:
            L=r['L']
            if L%q:continue
            periods+=1
            for mode in modes:evidence.append(run(q,L,r['known_rows'],mode,cc))
        print(q,'W46 periods',periods,'known-row counters',dict(cc))
        counts.update(cc)
        cc=Counter()
        for rows in real_extended(q):
            L=math.lcm(*(e for p,e in rows))
            for mode in modes:evidence.append(run(q,L,rows,mode,cc))
            print('generated pool',q,'v_q(L)=',val(L,q),'rows',len(rows),rows)
        counts.update(cc)
        print(q,'generated counters',dict(cc))
    req(counts['fibres']>=100,'not enough fibres')
    req(all(counts[x]>0 for x in ['lower_hit','lower_inactive','top_active','top_inactive','lower_clear_fibres','directions_5']) or any(k.startswith('directions_') and int(k.split('_')[-1])>4 and v>0 for k,v in counts.items()),'missing categories')
    req(all(counts[x]>0 for x in ['lower_hit','lower_inactive','top_active','top_inactive','lower_clear_fibres']),'missing status')
    req(all(counts[f'normal_{q}_0_1']>0 and counts[f'normal_{q}_1_0']>0 for q in [29,31]),'missing axis normal')
    print('PASS',dict(counts))
    (Path(__file__).parent/'evidence.json').write_text(json.dumps({'counts':dict(counts),'fibres':evidence},indent=2)+'\n')
if __name__=='__main__':main()
