import importlib.util,sys,hashlib,runpy
from pathlib import Path
import sympy as sp
p=Path(sys.argv[1]);g=Path(sys.argv[2]);w=Path(sys.argv[3]);l=Path(sys.argv[4]);
spec=importlib.util.spec_from_file_location('t02',p);mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
spec=importlib.util.spec_from_file_location('w65',g);w65=importlib.util.module_from_spec(spec);spec.loader.exec_module(w65)
import json
old={int(k) for ln in l.read_text().splitlines() for k in json.loads(ln)['roots']}
t=(3,11,10,2);q=35837;m=27245
for mode in (False,True):
 res=mod.analyze_matrix(w65,t,3,old,w67_mode=mode)
 print('mode',mode,'dims',res['dims'],'gcd',res['poly_gcd'],'content',res['content'],'primes',res['outside170'],'findings',res['findings'])
 M,_=mod.build_mk_exact(w65,*t,3,w67_mode=mode)
 minors,dims=mod.maximal_minors_z(w65,M)
 print('evaluated minors',[int(f.eval(m))%q for f in minors])
f=runpy.run_path(str(w));f['main'](t,q,m)
