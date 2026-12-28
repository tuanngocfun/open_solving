"""Discharge the q=35837,m=27245 exceptional rectangular M3 case
using pinned Wave67 ordinary-polynomial remainder proof."""
import hashlib, math, runpy, sys
from pathlib import Path
p=Path(sys.argv[1])
if hashlib.sha256(p.read_bytes()).hexdigest()!='1c8b65f90a4d9e4d245b70511b5634ba49aa803dd0ee01db0a8b6217536be9c7':
    raise ValueError('pin')
q=35837
if any(q%d==0 for d in range(2,math.isqrt(q)+1)):raise ValueError('not prime')
f=runpy.run_path(str(p))
t=(3,11,10,2);m=27245
f['main'](t,q,m)
