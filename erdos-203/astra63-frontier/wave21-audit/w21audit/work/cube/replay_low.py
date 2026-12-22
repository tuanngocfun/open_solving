from pathlib import Path
import hashlib, subprocess, sys, collections, math
root=Path(__file__).resolve().parents[3]
deps=root.parent/'wave12-audit/inputs/dependencies/mod144'
sys.path.insert(0,str(deps))
import frontier_base as fb
groups=collections.defaultdict(list)
ps = {**fb.rows,**fb.known_extra}
if len(ps)!=6443 or len(fb.known_extra)!=730: raise SystemExit('bad census')
for p,e in ps.items():
    if p<5 or any(p%k==0 for k in range(2,math.isqrt(p)+1)): raise SystemExit(f'bad prime {p}')
    if (p-1)%e or pow(2,e,p)!=1 or pow(3,e,p)!=1 or any(pow(2,e//q,p)==pow(3,e//q,p)==1 for q in fb.fac(e)): raise SystemExit(f'bad order {p} {e}')
    groups[e].append(p)
print('PASS exact trial division + minimal order',len(ps),flush=True)
here=Path(__file__).resolve().parent
src=root/'w21audit/w19/W19A-06/cube_cofactor_le40k.cpp'
exe=here/'cof'
subprocess.run(['g++','-O3','-std=c++17','-fopenmp',str(src),'-lgmpxx','-lgmp','-o',str(exe)],check=True)
for start,end in [(35001,40000),(1,35000)]:
    path=here/f'orders_{start}_{end}.txt'
    path.write_text(''.join(' '.join(map(str,[e,len(groups[e]),*sorted(groups[e])]))+'\n' for e in range(start,end+1)))
    print('input',start,end,hashlib.sha256(path.read_bytes()).hexdigest(),flush=True)
    subprocess.run([str(exe),str(path),'2'],check=True)
