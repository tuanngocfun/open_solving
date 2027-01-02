"""Reproduce the omitted-depth-two claim with a minimal, explicit source adaptation."""
from pathlib import Path
import subprocess,sys,tempfile
src=Path(sys.argv[1]).read_text()
def replace(a,b):
    global src
    if src.count(a)!=1: raise RuntimeError('source not matched: '+a)
    src=src.replace(a,b)
replace('bool hit = (d == 2 && g12(row.p, row.e, q));',
        'bool hit = (d == 2);')
replace('int init_sz = (int)active.size();',
        'int init_sz = (int)active.size(); int actual_g12 = 0; for (auto row : active) if (g12(row.p,row.e,q)) ++actual_g12; std::cout<<"D2 q="<<q<<" all="<<init_sz<<" g12="<<actual_g12<<"\\n";')
replace('for (int pool : {0, 1, 2}) {\n            for (int mode : {0, 1, 2}) {',
        'for (int pool : {0}) {\n            for (int mode : {1}) {')
with tempfile.TemporaryDirectory() as d:
    p=Path(d)/'adapted.cpp'; b=Path(d)/'adapted'
    p.write_text(src)
    subprocess.run(['g++','-O3','-std=c++17',str(p),'-o',str(b)],check=True)
    subprocess.run([str(b)],check=True)
