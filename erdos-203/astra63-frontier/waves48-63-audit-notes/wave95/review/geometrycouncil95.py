"""Independent incidence check. No incoming verifier imported. Python 3.11+."""
from collections import Counter
from math import isqrt
from itertools import product


def require(p, msg):
    if not p:
        raise ValueError(msg)


def cover(q, corrected, extended):
    sq = {x*x % q for x in range(1,q)}
    ns = set(range(1,q))-sq
    omitted = q-1 if q-1 in ns else min(ns)
    lines = [('x',c,0) for c in sorted(sq|{0})] + [('y',c,0) for c in sorted(sq|{0})]
    lines += [('d',s,0 if corrected else 1) for s in sorted(sq)]
    if extended:
        lines += [('d',s,1) for s in sorted(ns-{omitted})]
    hits = Counter()
    # Independently generate q distinct points on each actual line.
    for kind,c,b in lines:
        for t in range(q):
            pt = (c,t) if kind=='x' else (t,c) if kind=='y' else ((c*t+b)%q,t)
            hits[pt] += 1
    misses=sorted(set(product(range(q),repeat=2))-set(hits))
    hist=Counter(hits.values())
    hist[0]=len(misses)
    return len(lines), len(misses), misses, dict(sorted(hist.items()))


def main():
    checks=0
    for q in range(3,102,2):
        if any(q%d==0 for d in range(2,isqrt(q)+1)): continue
        chi = 1 if q%4==1 else -1
        missing_x=(q-chi)//4
        core,lit,ext,lite=(cover(q,True,False),cover(q,False,False),cover(q,True,True),cover(q,False,True))
        require(core[0]==(3*q+1)//2 and core[1]==0,('core',q))
        require(ext[0]==2*q-1 and ext[1]==0,('ext',q))
        require(lit[1]==missing_x*(q-1)//2 and lite[1]==missing_x,('formula',q))
        if q>=5: require(max(core[3])<q and max(ext[3])<q,('pencil',q))
        checks+=1
        if q==43: print('q43 core',core[:2],core[3]); print('q43 extension',ext[:2],ext[3]); print('q43 literal misses',lit[1],lite[2])
    print('PASS',checks,'odd primes through 101, four line families each; literal-miss formula and pencil bounds')
if __name__=='__main__': main()
