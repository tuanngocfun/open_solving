"""Proof replay: pure/noncube hybrid finite covers need 1,595 primes."""
from collections import Counter
from itertools import product
from fractions import Fraction
from math import lcm
from hashlib import sha256
import json
from tail144 import exact_tail
from verify144 import caps, max_splits, S
from frontier_base import DATA, K, anchors2, hit, orbit_reps, safe_cells, tails_for, fl

points=list(product(range(36),repeat=2))
orders=tuple(t[0] for t in anchors2.values())
shifts=[tuple(hit(t,*xy) for t in anchors2.values()) for xy in points]
def prior():
    raw=(DATA/'smooth53_mod36.json').read_bytes()
    assert sha256(raw).hexdigest()=='25f2a836e002365121146ba2ebfc7fa738afd14e1e5384784345f53fd2d62824'
    ws=json.loads(raw)['weights']
    H={s[2:] for s in shifts if s[:2]==(0,0)}
    todo=set(product(range(12),range(18)))
    reps=[]
    while todo:
        a,b=min(todo)
        todo-={((a+c)%12,(b+d)%18) for c,d in H}
        reps.append((0,0,a,b))
    assert len(reps)==len(ws)==12
    return dict(zip(reps,ws))
def lifted(bank,rep):
    safe=safe_cells(False,rep)
    for (x,y),sh in zip(points,shifts):
        src=tuple((a-b)%m for a,b,m in zip(rep,sh,orders))
        if src in bank:break
    else:raise AssertionError(rep)
    lift_counts=Counter(((k+a-x)%36,(l+b-y)%36) for k,l in safe for a,b in K)
    scale=lcm(*lift_counts.values())
    old=bank[src]
    assert len(old)==1296 and all(type(v) is int and v>=0 for v in old)
    missing=sum(v for (k,l),v in zip(points,old) if (k,l) not in lift_counts)
    assert not missing
    weights=[sum(old[((k+a-x)%36)*36+((l+b-y)%36)]*(scale//lift_counts[((k+a-x)%36,(l+b-y)%36)]) for a,b in K) for k,l in safe]
    assert sum(weights)==scale*sum(old)
    return weights
def main():
    bank=prior()
    far=tails_for(exact_tail(fl,40000)[0])
    results={1594:[],1595:[]}
    for rep in orbit_reps(False):
        weights=lifted(bank,rep)
        W=caps(False,rep,weights,1595,far)
        for N in results:
            charge,split=max_splits(W,N)
            results[N].append((charge,rep,split))
        print("orbit",rep,"charge at 1594",results[1594][-1][0])
    assert len(results[1594])==48
    best=max(results[1594]); next_=max(results[1595])
    assert best==(999940957395480776,(0,0,0,0,0),(24,57,1513)) and best[0]<S*S
    assert next_==(1000058620395480776,(0,0,0,0,0),(24,57,1514))
    print("MAX 1594",best)
    print("NEXT 1595",next_,"(majorant only)")
if __name__=='__main__':
    main()
