#!/usr/bin/env python3
"""Independent synthetic differential and malformed-domain checks, W32."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
import subprocess, random, math, json, sys, tempfile
P=Path(__file__).resolve().parent
STOCK=P.parents[1]/"src/kernel/kernel_hardened_u256.cpp"
S=10**24
rng=random.Random(3233)
ceil=lambda f: -(-f.numerator//f.denominator)
Q=[131,137,139,149,157,167,173,199,223,251,257]
def row(q, i):
    a,b,v=rng.randrange(3),rng.randrange(2),rng.randrange(1,3)
    fac=[]
    if i%3==0:
        r=max(p for p in [5,7,11,127,131,137,149,167,199,223,251] if p<q)
        fac=[(r,1,r,1,rng.randrange(r),r)]
    elif i%3==1:
        r=rng.choice([5,7,11,127])
        fac=[(r,1,r,rng.randrange(r),1,r)]
    d=math.prod(z[2] for z in fac)
    return a,b,v,fac,d,rng.randrange(q),1
def calculate(q,rows,groups,alphas,rhot):
    t=x=c=m=mt=d=0
    for g1,g2 in combinations(range(len(groups)),2):
        pass
    gp=[(i,j) for i in range(len(groups)) for j in range(i,len(groups))]
    pairs=0
    for i,j in gp:
        for ii,jj in (combinations(groups[i],2) if i==j else ((ii,jj) for ii in groups[i] for jj in groups[j])):
            pairs+=1
            a,b,v,fac,dd,u,w=rows[ii]; aa,bb,z,f2,dd2,u2,w2=rows[jj]
            fa={r:(rv,rp,x,y,mx) for r,rv,rp,x,y,mx in fac}
            fb={r:(rv,rp,x,y,mx) for r,rv,rp,x,y,mx in f2}
            den=q**(v+z)*dd*dd2; ratio=F(1)
            for r in fa.keys()&fb.keys():
                rv,rp,x1,y1,mx=fa[r]; sv,sp,x2,y2,my=fb[r]; mm=min(mx,my)
                den//=min(rp,sp); ratio*=F(math.gcd((x1*y2-x2*y1)%mm,mm),mm)
            nmb=int(bool((fa.keys()|fb.keys())&{5,7}))+len((fa.keys()|fb.keys())-{5,7})
            raw=F(S,den)*F(20,17)**nmb
            if nmb: lo=int(2*raw); hi=ceil(2*raw)
            else: lo=2*int(raw); hi=2*ceil(raw)
            rh,td=rhot[max(a,aa),max(b,bb)]
            gl=int(lo*rh); gh=ceil(hi*rh); ah=ceil(hi*alphas[i,j]/td)
            val=ceil((ah if ah<gl else gh)*ratio); t+=val
            det=(u*w2-u2*w)%q
            if v==z==1 and det: x+=val; c+=2
            if (v==1)!=(z==1): m+=val; mt+=val if det else 0
            if v>1 and z>1: d+=val
    if pairs!=len(rows)*(len(rows)-1)//2: raise RuntimeError('bad fixture')
    return t,x,c,m,mt,d,pairs
def fixture(q,n=None):
    n=n or rng.randrange(2,21); rows=[row(q,i) for i in range(n)]
    ma=max(z[0] for z in rows); mb=max(z[1] for z in rows)
    cuts=sorted(rng.sample(range(1,n),rng.randrange(0,min(5,n))))
    groups=[list(range(a,b)) for a,b in zip([0]+cuts,cuts+[n])]
    gps=[(i,j) for i in range(len(groups)) for j in range(i,len(groups))]
    # Exercise u256 / u128 division where denominator and products exceed 64 bits.
    rhot={(a,b):(F(rng.randrange(1,2**63),rng.randrange(2**63,2**100)),2**max(a-4,0)*3**max(b-2,0)) for a in range(ma+1) for b in range(mb+1)}
    alphas={(i,j):F(rng.randrange(2**68,2**110),rng.randrange(2**110,2**120)) for i,j in gps}
    lines=[f'{q} {n} {len(groups)} {len(gps)} {ma} {mb} {S}']
    for rh,td in rhot.values(): lines.append(f'{rh.numerator} {rh.denominator} {td}')
    items_start=len(lines)
    for a,b,v,fac,dd,u,w in rows:
        support={r for r,*_ in fac}; mask=sum(1<<r for r in support)
        lines.append(f'{a} {b} {int(bool(support&{5,7}))} {len(support-{5,7})} {v} {dd} {u} {w} {mask} {len(fac)}')
        lines.extend(' '.join(map(str,f)) for f in fac)
    groups_start=len(lines)
    lines.extend(f'{g[0]} {len(g)}' for g in groups)
    for i,j in gps:
        al=alphas[i,j]; lines.append(f'{i} {j} {al.numerator} {al.denominator}')
    return lines,(items_start,groups_start),calculate(q,rows,groups,alphas,rhot)
def run(bin, lines):
    cmd=[sys.executable,str(P/'validate_payload.py'),str(bin)] if '--patched' in sys.argv else [str(bin)]
    return subprocess.run(cmd,input='\n'.join(lines)+'\n',text=True,capture_output=True,timeout=4)
def main():
    src=Path(sys.argv[1]) if len(sys.argv)>1 else STOCK
    patched='--patched' in sys.argv
    with tempfile.TemporaryDirectory() as tmp:
        b=Path(tmp)/'kernel'
        subprocess.run(['g++','-O3','-std=c++17','-Wall','-Wextra','-Werror',str(src),'-o',str(b)],check=True)
        pairs=0
        for k in range(220):
            q=Q[k%len(Q)]; lines,_,expected=fixture(q)
            p=run(b,lines)
            if p.returncode or tuple(map(int,p.stdout.split()))!=expected[:-1]: raise RuntimeError((q,k,p,expected,lines))
            pairs+=expected[-1]
        accepted={}
        # deterministic 2-item fixture with one group, no tiny values
        r=251; mask=1<<r
        lines=[f"257 2 1 1 0 0 {S}","1 1 1",f"0 0 0 1 1 251 1 1 {mask} 1","251 1 251 1 2 251",f"0 0 0 1 2 251 1 2 {mask} 1","251 1 251 1 3 251","0 2","0 0 1 1"]
        expected=run(b,lines)
        if expected.returncode: raise RuntimeError(expected.stderr)
        muts={}
        def mod(name,i,j,s):
            z=lines.copy(); h=z[i].split(); h[j]=str(s); z[i]=" ".join(h); muts[name]=z
        mod('omitted_group_item',6,1,1)
        mod('zero_group_length',6,1,0)
        mod('mask_missing_list',2,8,0)
        mod('phantom_mask_bit',2,8,mask+(1<<17))
        mod('odd_count_mismatch',2,3,2)
        mod('dodd_mismatch',2,5,1)
        mod('rp_mismatch',3,2,250)
        mod('m_a_mismatch',3,5,250)
        mod('composite_r',3,0,250)
        muts['nonprimitive_gradient']=lines.copy(); muts['nonprimitive_gradient'][3]='251 1 251 0 0 251'
        mod('zero_vq',2,4,0)
        mod('q_nonprime',0,0,255)
        mod('q_unsupported',0,0,263)
        mod('scale_changed',0,6,1)
        mod('scale_token_junk',0,6,str(S)+'x')
        mod('mask_token_junk',2,8,str(mask)+'x')
        mod('mask_overflow',2,8,mask+(1<<256))
        mod('gp_ratio_too_large',7,2,10**80)
        mod('gp_den_zero',7,3,0)
        mod('ab_den_zero',1,1,0)
        mod('ab_den_overflow',1,1,(1<<128)+1)
        mod('ab_tail_zero',1,2,0)
        mod('gp_trailing_junk',7,3,'1x')
        muts['trailing_token']=lines+['junk']
        muts['missing_gp_den']=lines[:-1]+['0 0 1']
        # Both groups cover item 0, omit item 1; complete triangular gpair set.
        muts['overlap_partition']=[f"257 2 2 3 0 0 {S}"]+lines[1:6]+['0 1','0 1','0 0 1 1','0 1 1 1','1 1 1 1']
        for name,z in muts.items():
            p=run(b,z)
            if p.returncode==0: accepted[name]={'stdout':p.stdout.strip(),'value_changed':p.stdout.strip()!=expected.stdout.strip()}
        report={'source':src.name,'high_q_cases':220,'unordered_pairs':pairs,'parity':'exact','valid_baseline':expected.stdout.strip(),'mutations':len(muts),'accepted':accepted}
        print(json.dumps(report,indent=2))
        if patched and accepted: raise RuntimeError('patch accepted mutants')
if __name__=='__main__': main()
