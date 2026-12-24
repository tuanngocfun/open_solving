import json, math
from fractions import Fraction as F
from pathlib import Path
from itertools import product, combinations
root=Path(__file__).resolve().parents[2]/'src/w46'
def check(x,msg):
    if not x: raise ValueError(msg)
mat=json.loads(next(root.glob('W46_S6*/*.json')).read_text()); rows=mat['results']; m=mat['metadata']
keys={(r['label'],r['L'],r['cut']) for r in rows}
check(len(rows)==len(keys)==50 and keys==set(product(m['cores'],m['benchmarks'],m['cuts'])),'incomplete matrix')
for r in rows:
    check(r['timed_out']==0,'timeout')
    u,d,known,res,w38,core=(F(r[k]) for k in ['tot_joint_full_str','margin_str','known_exact_str','res_min_str','res_w38_str','res_core_str'])
    check(0<=u<1 and d>0 and u+d==1 and known+res==u and min(w38,core)==res,'fraction mismatch')
    base=next(x for x in rows if x['label']=='C9_41_73_17' and x['L']==r['L'] and x['cut']==r['cut'])
    delta=F(base['tot_joint_full_str'])-u
    check(delta==F(r['delta_vs_w45_C9_41_73_17_str']),'delta mismatch')
print('50/50 unique Cartesian cells and 50/50 rational identities, all strict <1; not source-to-bound replay')
d=root/'W46_S7_factors_feasibility'
def read(name,idx):
    return [line.split('#')[0].split() for line in (d/name).read_text().splitlines() if line.strip() and not line.lstrip().startswith('#')]
a=sum((read(n,4) for n in ['p_12972_f2_w46.txt','p_12972_f2_d286.txt','p_12972_f3_w46.txt']),[])
b=sum((read(n,6) for n in ['f1_8821_21m_28m.txt','f23_8821_31m_42m.txt']),[])
for L,rs,idx,count in [(12972960000,a,4,17),(8821612800,b,6,9)]:
    check(len(rs)==count,'factor count')
    gs=[int(r[idx],16) for r in rs]
    for g in gs:
        check(math.gcd(g,210)==1 and (g==1 or pow(2,L,g)==pow(3,L,g)==1),'divisibility')
    check(all(math.gcd(g,h)==1 for g,h in combinations(gs,2)),'pairwise gcd')
    print(f'L={L}: {len(gs)} common-divisor rows, {sum(g>1 for g in gs)} nontrivial; {math.prod(gs).bit_length()}-bit product; pairwise coprime')
