"""Exact minimax for generic single profiles, NOT for cardinality or pairs."""
from check_lp_single_profiles import dirs
from itertools import product
from pathlib import Path
import json

def key(k,l):
    a,b,c,d=(14*k+l)%16,(k+3*l)%4,(k+13*l)%9,(2*k+l)%3
    return min(u*a%16 for u in (1,5,9,13)), b, min(x*c%9 for x in (1,2,4,5,7,8)), min(d,(-d)%3)

pts=sorted({min(((k+12*j)%144,(l+24*j)%144) for j in range(12))
            for k,l in product(range(144),repeat=2)})
items=json.loads(Path('cube_profile_weights.json').read_text())
assert [tuple(r[0]) for r in items]==list(product((0,3),(0,3,6,9),(0,9)))
ds=list(dirs())
sizes=[]
for (t7,t13,t19),w in items:
    S=[(k,l) for k,l in pts if (k%3 or l%3) and (k+3*l)%4!=0 and (2*k+l)%6!=t7 and
       (k+4*l)%12!=t13 and (14*k+l)%16!=0 and (k+13*l)%18!=t19]
    sizes.append(len(S))
    keys=sorted({key(*s) for s in S})
    assert len(w)==len(keys) and all(type(x)==int and x>=0 for x in w)
    lut=dict(zip(keys,w))
    W=sum(lut[key(*s)] for s in S)
    assert W>0
    weights=[lut[key(*s)] for s in S]
    for h,a,b in ds:
        vals=[0]*h
        for (k,l),v in zip(S,weights): vals[(a*k+b*l)%h]+=v
        for t in range(h):
            if h%3 or t%3==0: assert 3*h*vals[t]<=4*W
    # The three undeleted p5 phases partition S: lower bound 4/3.
    assert all((k+3*l)%4 in (1,2,3) for k,l in S)
    print(t7,t13,t19,len(S),len(w),W,'4/3')
assert (min(sizes),max(sizes))==(820,866)
