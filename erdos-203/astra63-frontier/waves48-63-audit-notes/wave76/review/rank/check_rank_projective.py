#!/usr/bin/env python3
"""W76 T02 explicit finite exhaustive root-solver check and pinned-key/result consistency."""
import sys,re,ast,itertools,runpy
from pathlib import Path
def need(c,msg):
    if not c: raise ValueError(msg)
m=runpy.run_path(sys.argv[1])
solve=m['solve_homogeneous_quadratic_projective']
cnt=0
for q in (3,5,7,11,13,17,19):
    for a,b,c in itertools.product(range(q),repeat=3):
        if not (a or b or c): continue
        roots=set(solve(a,b,c,q))
        expected={(z,1) for z in range(q) if (a*z*z+b*z+c)%q==0}
        if a==0:expected.add((1,0))
        need(roots==expected,(q,a,b,c,roots,expected));cnt+=1
print("Exhaustive projective solver triples across 7 small prime fields:",cnt,"PASS")
for bad in ((0,0,0,7),(7,14,21,7)):
    try: solve(*bad)
    except ValueError:pass
    else:raise ValueError("degenerate zero constraint accepted")
print("degenerate zero cases rejected")
base=m['load_m2_candidates'](Path(sys.argv[2]))[0]
keys=set(); n4=0;n6=0; nr=0
for line in Path(sys.argv[3]).read_text().splitlines():
    mo=re.match(r'M2_OK (\([^)]*\)) q=(\d+) m=(\d+) rk1=2 null2=2 constraints=(\[.*?\]) projective=(\[.*?\]) fail=(\[.*?\]) ELIMINATED',line)
    if not mo:continue
    k=ast.literal_eval(mo[1]),int(mo[2]),int(mo[3]);need(k not in keys,'duplicate key');keys.add(k)
    q=k[1];constraints=ast.literal_eval(mo[4]);rr=ast.literal_eval(mo[5]);fw=ast.literal_eval(mo[6])
    want=set(solve(*constraints[0],q)); want={(z,y) for z,y in want if all((a*z*z+b*z*y+c*y*y)%q==0 for a,b,c in constraints)}
    need(set(rr)==want and len(rr)==len(want),('root mismatch',k)); need(all(w==6 for w in fw) and len(fw)==len(rr),('fail weights',k))
    if rr:n6+=1;nr+=len(rr)
    else:n4+=1
need(keys==set(base) and len(keys)==42,'candidate coverage')
need((n4,n6,nr)==(17,25,50),'partition')
print('Pinned candidate keys and residues:',len(keys),n4,n6,nr,'PASS')
