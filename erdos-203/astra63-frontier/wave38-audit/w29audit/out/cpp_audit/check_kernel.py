"""Arithmetic differential test of W30S4 kernel with canonical synthetic rows."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
import subprocess, random, math, json
root=Path(__file__).resolve().parents[2]
src=root/'Wave30/track2_prefix/w30_s4_kernel.cpp'
binname=Path(__file__).with_name('kernel.bin')
subprocess.run(['g++','-O2','-std=c++17',str(src),'-o',str(binname)],check=True)
rng=random.Random(930)
S=10**24
ceil=lambda f: -(-f.numerator//f.denominator)
def row(q):
    while True:
        a,b,v=rng.randrange(0,6),rng.randrange(0,4),rng.randrange(1,4)
        fac=[]
        for r in [5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89]:
            if r<q and rng.randrange(5)==0:
                rv=rng.randrange(1,3); rp=r**rv
                fac.append((r,rv,rp,1,rng.randrange(rp),rp))
        dodd=math.prod(z[2] for z in fac)
        if (2**a*3**b*q**v*dodd)<=10**8: break
    return (a,b,v,fac,dodd,rng.randrange(q),1)
def calculate(q,rows,group_list,alphas,rhotab):
    total=cross=count=0
    paired=[]
    for g1,g2 in combinations(range(len(group_list)),2): paired.extend((i,j,g1,g2) for i in group_list[g1] for j in group_list[g2])
    for g in range(len(group_list)): paired.extend((i,j,g,g) for i,j in combinations(group_list[g],2))
    for i,j,g1,g2 in paired:
        a,b,v,fac,dodd,u,w=rows[i]
        c,d,z,f2,dodd2,u2,w2=rows[j]
        fa={r:(rv,rp,x,y,m) for r,rv,rp,x,y,m in fac}
        fb={r:(rv,rp,x,y,m) for r,rv,rp,x,y,m in f2}
        common=fa.keys()&fb.keys(); ratio=F(1)
        den=q**(v+z)*dodd*dodd2
        for r in common:
            rv,rp,x,y,m=fa[r]; sv,sp,s,t,n=fb[r]
            den//=min(rp,sp); mm=min(m,n); ratio*=F(math.gcd((x*t-s*y)%mm,mm),mm)
        nmb=int(bool((fa.keys()|fb.keys())&{5,7}))+len((fa.keys()|fb.keys())-{5,7})
        raw=F(S,den)*F(20,17)**nmb
        if nmb: lo=(2*raw).numerator//(2*raw).denominator; hi=ceil(2*raw)
        else: lo=2*(raw.numerator//raw.denominator); hi=2*ceil(raw)
        rho,td=rhotab[max(a,c),max(b,d)]
        gl=int(lo*rho); gh=ceil(hi*rho)
        ah=ceil(hi*alphas[g1,g2]/td)
        val=ceil((ah if ah<gl else gh)*ratio); total+=val
        if v==z==1 and (u*w2-u2*w)%q: cross+=val; count+=2
    return total,cross,count,len(paired)
def case(q):
    n=rng.randrange(2,26); rows=[row(q) for _ in range(n)]
    maxa=max(x[0] for x in rows); maxb=max(x[1] for x in rows)
    cuts=sorted(rng.sample(range(1,n),rng.randrange(0,min(n,5))), reverse=False)
    g=[list(range(a,b)) for a,b in zip([0]+cuts,cuts+[n])]
    gps=[(i,j) for i in range(len(g)) for j in range(i,len(g))]
    rhotab={(a,b):(F(rng.randrange(1,80),rng.randrange(80,130)*2**a*3**b),2**max(a-4,0)*3**max(b-2,0)) for a in range(maxa+1) for b in range(maxb+1)}
    alphas={(i,j):F(rng.randrange(1,100),rng.randrange(100,150)) for i,j in gps}
    lines=[f'{q} {n} {len(g)} {len(gps)} {maxa} {maxb} {S}']
    for a,b in rhotab:
        r,td=rhotab[a,b]; lines.append(f'{r.numerator} {r.denominator} {td}')
    for a,b,v,fac,dd,u,w in rows:
        support={r for r,*_ in fac}; mask=sum(1<<r for r in support)
        lines.append(f'{a} {b} {int(bool(support&{5,7}))} {len(support-{5,7})} {v} {dd} {u} {w} {mask} {len(fac)}')
        lines.extend(' '.join(map(str,z)) for z in fac)
    lines.extend(f'{x[0]} {len(x)}' for x in g)
    for i,j in gps:
        al=alphas[i,j]; lines.append(f'{i} {j} {al.numerator} {al.denominator}')
    payload='\n'.join(lines)+'\n'
    cpp=tuple(map(int,subprocess.check_output([str(binname)],input=payload,text=True).split()))
    x,y,z,n_pairs=calculate(q,rows,g,alphas,rhotab)
    if cpp!=(x,y,z) or n_pairs!=n*(n-1)//2: raise RuntimeError((cpp,(x,y,z),payload))
    # Deliberate gpair omission or duplication demonstrates noncertifying input boundary.
    if len(g)>1:
        bad_lines=lines[:-1]; bad_lines[0]=f'{q} {n} {len(g)} {len(gps)-1} {maxa} {maxb} {S}'
        mutant=tuple(map(int,subprocess.check_output([str(binname)],input='\n'.join(bad_lines)+'\n',text=True).split()))
        return n_pairs,int(mutant!=cpp)
    return n_pairs,0
pairs=mut=0
for k in range(300):
    p,m=case([47,53,59,61,67,71,73,79,83,89,97][k%11]); pairs+=p;mut+=m
print(json.dumps({'cases':300,'unordered_pairs':pairs,'cpp_python_exact_match':True,'accepted_value_changing_absent_gpair_mutants':mut},indent=2))
