import sys, math, json, importlib.util
from pathlib import Path
path=Path(__file__).parent/'reciprocal_recheck.py'
spec=importlib.util.spec_from_file_location('m3r',path)
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
old=m.factor_certified
evidence={}
def factor(n):
    factors=old(n)
    v=n; e={}
    for p in factors:
        k=0
        while v%p==0:
            v//=p;k+=1
        if not k:raise ValueError('not divisor')
        e[str(p)]=k
    if v!=1:raise ValueError('not complete')
    evidence[str(n)]=e
    return factors
m.factor_certified=factor
m.main()
path.with_name('factor_products.json').write_text(json.dumps(evidence,indent=2,sort_keys=True)+'\n')
