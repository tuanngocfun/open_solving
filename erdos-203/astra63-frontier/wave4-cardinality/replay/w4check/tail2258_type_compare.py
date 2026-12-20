"""Prove numerical compatibility of the producer's tail cap with the full odd law."""
from pathlib import Path
from fractions import Fraction
import json,runpy
R=Path(__file__).resolve().parent.parent
a=runpy.run_path(str(R/'w3audit/noncube_fast_replay.py'));f=a['f']
from tail144 import exact_tail
c=R/'w3input/erdos203_wave3_release/census'
tab={(b,g):Fraction(*x[0]) for b,g,x in json.loads((c/'odd_tails_mixed100k_M50_Q97_H600000.json').read_text())}
r40=exact_tail(f.fl,40000)[0]
r125=exact_tail(f.fl,125000)[0]
bound={k:min(Fraction(9,10)*v,r125[k]) for k,v in r40.items()}
assert set(tab)==set(bound) and len(bound)==22
for k in sorted(bound):
    x,y=bound[k],tab[k]
    assert x<=y,(k,x,y)
    print(k, x, '<' if x<y else '=', y,flush=True)
print('PASS 22/22, strict',sum(bound[k]<tab[k] for k in bound),flush=True)
