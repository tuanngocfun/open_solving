"""Validate explicit sparse obstruction certificates without using either solver."""
from collections import Counter
import json
from pathlib import Path
data=json.loads(Path(__file__).with_name('independent_q17.json').read_text())
q=17
def need(ok,msg):
    if not ok:raise ValueError(msg)
tot=0
for pt in data:
    m=pt['m']
    seen=set()
    for e in pt['entries']:
        s=tuple(tuple(v) for v in e['cover'])
        need(s not in seen,'duplicate cover')
        seen.add(s)
        A,B,C,D=map(set,s)
        need(all((x+y)%q in C or (x+m*y)%q in D for x in A for y in B),'not a cover')
        need(tuple(map(len,s))==tuple(pt['shape']),'shape')
        need(all(sum(v)%q==0 for v in s),'not centered')
        co=Counter()
        rhs=0
        for x,y,c,v in e['certificate']['rows']:
            need(x in A and y in B and c in C and (x+y)%q==c and (x+m*y)%q not in D,'not strict-C')
            need(0<v<q,'bad coefficient')
            co['A',x]+=v
            co['B',y]+=v
            co['C',c]-=v
            rhs-=v*((x+y)//q)
        need(not any(x%q for x in co.values()),'not a relation')
        need(rhs%q==e['certificate']['rhs_mod17']!=0,'not a contradiction')
        tot+=1
    need(len(seen)==pt['full'],'wrong count')
print('Valid explicit strict-C modular contradictions:',tot)
need(tot==224,'not 224')
