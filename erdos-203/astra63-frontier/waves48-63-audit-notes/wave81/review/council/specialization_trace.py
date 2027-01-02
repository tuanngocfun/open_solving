"""Replay the generic elimination with exact localization trace.
No finite-prime closure claimed. Usage: ERDOS_REPO_DIR=... python -B
specialization_trace.py /path/to/w81/review/w56/char0_extend.py /path/to/source/T02.py
"""
import json,os,sys,math
from pathlib import Path
import importlib.util
from sympy import Poly,QQ,sympify,Symbol,factorint
src,origsrc=sys.argv[1:]
sys.argv=[src,origsrc]
spec=importlib.util.spec_from_file_location('ct',src)
ct=importlib.util.module_from_spec(spec);spec.loader.exec_module(ct)
R=Path(os.environ['ERDOS_REPO_DIR'])/'erdos-203/astra63-frontier/waves48-63-audit-notes/wave80/review/council/resultant_next.json'
orig=Poly.invert
trace=[]
def inv(self,other,*args,**kw):
    p=orig(self,other,*args,**kw)
    if (self*p-Poly(1,self.gens[0],domain=QQ)).rem(other).is_zero is not True:
        raise ValueError("inverse identity")
    trace.append((self,p))
    return p
Poly.invert=inv
out=[]
for e in json.loads(R.read_text()):
    if e['r2']!=3 or e['r']!=e['s'] or e['shape']==[8,11,13,4]:continue
    m=Symbol('m');f=Poly(sympify(e['f']),m,domain=QQ)
    trace.clear()
    r=ct.extend(tuple(e['shape']),f)
    D=abs(int(f.LC()))
    for pair in trace:
        for poly in pair:
            for c in poly.all_coeffs():
                D=math.lcm(D,int(c.q))
    fac=factorint(D)
    assert math.prod(int(p)**int(n) for p,n in fac.items())==D
    out.append(dict(shape=e['shape'],f=e['f'],eliminated_at=r.get('eliminated_at'),inverse_identities=len(trace),localization_integer=str(D),factorization={str(p):n for p,n in fac.items()},candidate_proper_primes=[str(p) for p in fac if p>max(e['shape'])]))
print(json.dumps(out,indent=2))
