"""Independent exact check of all supplied generic noncube profile weights."""
from pathlib import Path
from itertools import product
from fractions import Fraction as F
from check_lp_single_profiles import dirs
import json

def key(k,l):
    a,b,c,d=(14*k+l)%16,(k+3*l)%4,(k+13*l)%9,(2*k+l)%3
    return min(u*a%16 for u in (1,5,9,13)),b,min(x*c%9 for x in (1,4,7)),min(d,(-d)%3)

G=sorted({min(((k+12*j)%144,(l+24*j)%144) for j in range(12))
          for k,l in product(range(144),repeat=2)})
items=json.loads(Path('noncube_profile_weights.json').read_text())
assert [tuple(r[0]) for r in items]==list(product((0,3),range(12),(0,9)))
ds=list(dirs())
for (t7,t13,t19),w in items:
    S=[(k,l) for k,l in G if (k+3*l)%4!=0 and (2*k+l)%6!=t7 and
       (k+4*l)%12!=t13 and (14*k+l)%16!=0 and (k+13*l)%18!=t19]
    keys=sorted({key(*s) for s in S})
    assert len(w)==len(keys) and all(type(x)==int and x>=0 for x in w)
    lut=dict(zip(keys,w))
    weights=[lut[key(*s)] for s in S]
    W=sum(weights)
    assert W>0
    z=0
    for h,a,b in ds:
        vals=[0]*h
        for (k,l),v in zip(S,weights): vals[(a*k+b*l)%h]+=v
        z=max(z,h*max(vals))
    assert F(z,W)==(F(48,31) if t7 else F(3,2))
    print(t7,t13,t19,len(S),len(w),F(z,W))
