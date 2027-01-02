import os, sys, random, re
from fractions import Fraction as F
from pathlib import Path
os.environ["W107_TOOLS_DIR"]="/tmp/w107v2/repo/erdos-203/combined-screen/tools"
os.environ["W107_DATA_DIR"]="/tmp/w107v2/input/track7_cardinality1506/data"
sys.path.insert(0,"/tmp/w107v2/review/card")
import replay as r
rows=r.load_verified_pool(); anchors=r.pick(rows,small_pct=26,large_count=25)
assert len(anchors)==1650 and sum(map(len, anchors.values()))==5800
pure=r.inflation_factors(anchors); hybrid,_=r.odd_caps_cap(rows,anchors)
rng=random.Random(107)
def upper(fl,g):
    small=sorted(((q,f) for q,f in fl.items() if q<=100),reverse=True)
    c=max([F(1)]+[f for q,f in fl.items() if q>100])
    assert all(1<=f<q for q,f in fl.items())
    todo=[(0,g,F(1))]; best=F(0)
    while todo:
        i,d,w=todo.pop()
        for n in range(4):
            best=max(best,w*c**n/max(60001,d*101**n))
        if d<60001:
            for j in range(i,len(small)):
                q,v=small[j]; todo.append((j+1,d*q,w*v))
    return best
for label,fl in [('pure',pure),('hybrid',hybrid)]:
    fs={g:upper(fl,g) for g in r.DIVS}
    for g,u in fs.items():
        assert u==r.tail_by_g_cap(fl,g)
    ks=list(fl)
    for i in range(10000):
        g=rng.choice(r.DIVS); d=g; w=F(1)
        for q in rng.sample(ks,rng.randrange(21)):
            d*=q**rng.choice((1,1,2)); w*=fl[q]
        assert w/max(60001,d)<=fs[g]
    print(label,'9/9 reverse-order exact envelopes, 10000/10000 support probes PASS',max(fs.values()))
a=Path('/tmp/w107v2/review/card/assisted-B.log').read_text()
b=Path('/tmp/w107v2/review/card/oracle.log').read_text()
pattern=r'^(pure|hybrid_noncube|hybrid_cube) (\([^)]+\)).*? (\d+/\d+) max_tail='
stock={(s.replace('hybrid_',''),o):F(v) for s,o,v in re.findall(pattern,a,re.M)}
oracle={(s,o):F(v) for s,o,v in re.findall(r'^(pure|noncube|cube) (\([^)]+\)).*? (\d+/\d+)$',b,re.M)}
assert len(stock)==len(oracle)==28 and stock==oracle and all(x<1 for x in stock.values())
print('All 28 oracle/stock fractions identical; all strict.')
