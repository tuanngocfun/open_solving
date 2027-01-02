#!/usr/bin/env python3
"""Exact affine reduction + min-cover implication graph (no C/D powerset).
Normalize B holes to {0,1} and translate A to include zero.
For each graph with deficit one, derive every minimum cover via matching
edge implication constraints, and count feasible left-side cardinalities.
"""
from itertools import combinations
from collections import Counter
import argparse,json,time

def matching(adj,q):
    mate=[-1]*q
    def add(u,seen):
        for v in adj[u]:
            if seen[v]:continue
            seen[v]=1
            if mate[v]<0 or add(mate[v],seen):
                mate[v]=u;return True
        return False
    for u in range(q):add(u,[0]*q)
    inv=[-1]*q
    for v,u in enumerate(mate):
        if u>=0:inv[u]=v
    return inv,mate,sum(u>=0 for u in mate)

def cardsets(adj,inv,mate,q,cap=2000000):
    """Minimum cover iff each match pair chooses precisely one endpoint, no unmatched chosen.
    Boolean l[u] means left chosen. Edge u->v imposes l[mate[v]] => l[u].
    Unmatched left enforces l[mate[v]]=False; unmatched right enforces l[u]=True.
    """
    yes=0;no=0;U=[u for u in range(q) if inv[u]>=0]; full=sum(1<<u for u in U)
    fw=[0]*q; bw=[0]*q
    for u in range(q):
        for v in adj[u]:
            x=mate[v]
            if inv[u]<0:
                if x<0:raise ValueError("augmentable matching")
                no|=1<<x
            elif x<0:yes|=1<<u
            else:
                fw[x]|=1<<u;bw[u]|=1<<x
    def closure(mask,edges):
        seen=mask
        while mask:
            bit=mask&-mask;mask^=bit
            new=edges[bit.bit_length()-1]&~seen
            mask|=new;seen|=new
        return seen
    yes=closure(yes,fw);no=closure(no,bw)
    if yes&no:raise ValueError("inconsistent min vertex cover")
    # Propagate only on free choices; exact count of branches capped and explicit.
    counts=Counter();calls=0
    def go(y,n):
        nonlocal calls
        calls+=1
        if calls>cap:raise TimeoutError("choice cap")
        free=full&~(y|n)
        if not free:
            counts[y.bit_count()]+=1;return
        bit=free&-free
        cy=closure(bit,fw);cn=closure(bit,bw)
        if not (cy&n):go(y|cy,n)
        if not (cn&y):go(y,n|cn)
    go(yes,no)
    return counts,calls,yes.bit_count(),no.bit_count()

def run(q):
    if q<5 or any(q%d==0 for d in range(2,int(q**.5)+1)):raise ValueError("q must be prime >=5")
    hist=Counter();dims=Counter();summary={};examples={};calls=0;count=0;min_bal=q;max_free=0
    for m in range(2,q):
      mh=Counter();mc=Counter()
      for a,b in combinations(range(1,q),2):
        A=(0,a,b);B=range(2,q)
        adj=[[] for _ in range(q)]
        for x in A:
          for y in B:adj[(x+y)%q].append((x+m*y)%q)
        inv,mate,k=matching(adj,q);count+=1;mh[k]+=1;hist[k]+=1
        if k==q:continue
        ds,steps,yes,no=cardsets(adj,inv,mate,q);calls+=steps;max_free=max(max_free,k-yes-no)
        for c,n in ds.items():mc[(c,k-c)]+=n;dims[(c,k-c)]+=n
        if k<q-1:examples.setdefault("deficit_gt1",dict(A=A,m=m,k=k,cardsets=dict(ds)))
        if (q-1)//2 in ds and k-(q-1)//2<=(q-1)//2:
            examples.setdefault("balanced_minimum",dict(A=A,m=m,k=k,cardsets=dict(ds)))
      if mc:summary[str(m)]={"matchings":dict(mh),"min_cover_dimensions":{str(k):v for k,v in sorted(mc.items())}}
    return {"q":q,"graphs":count,"matching_hist":dict(hist),"min_cover_dimensions":{str(k):v for k,v in sorted(dims.items())},"slopes_with_deficit":summary,"examples":examples,"branch_calls":calls,"max_free_matches":max_free}

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('primes',nargs='+',type=int);a=p.parse_args()
 for q in a.primes:
    t=time.monotonic();r=run(q);r['seconds']=round(time.monotonic()-t,3);print(json.dumps(r),flush=True)
