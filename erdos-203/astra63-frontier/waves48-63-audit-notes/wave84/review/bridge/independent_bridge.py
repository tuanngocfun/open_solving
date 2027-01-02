#!/usr/bin/env python3
"""Alternative direct common-GCD-first primitive stripping; exact rational outputs."""
import argparse,json,math,itertools
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

def need(x,msg):
    if not x:raise ValueError(msg)
def factors(n):
    out=[]
    for d in range(2,math.isqrt(n)+1):
        if n%d==0:
            out.append(d)
            while n%d==0:n//=d
        if n==1:break
    if n>1:out.append(n)
    return out

def residue_support(q,k):
    e=q*k
    base=math.gcd((1<<e)-1,3**e-1)
    for d in factors(e):
        if base==1:break
        remove=math.gcd(base,(1<<(e//d))-1,3**(e//d)-1)
        while remove>1:
            base//=remove
            remove=math.gcd(base,remove)
    return base

def cap(z,e):
    step=math.lcm(e,2)
    n=0
    while z>=1+step*(n+1):
        # Independent floor-product recursion: floor(floor(z/a)/b)=floor(z/(ab)).
        n+=1
        z//=1+step*n
    return n

def geometry(q):
    A=set(range(-4,5))-{0}
    B=set(range(-5,6))
    C={0,1,-1,2,-2,3,-3,4,-4,6,-6,8,-8}
    D={-3,-1,1,3}
    offsets={'0':set(range(q))-{a%q for a in A},'inf':set(range(q))-{a%q for a in B},'1':{a%q for a in C},'-1':{a%q for a in D}}
    exclusive=Counter()
    for x,y in itertools.product(range(q),repeat=2):
        vals={'0':x,'inf':y,'1':(x+y)%q,'-1':(x-y)%q}
        matches=[(m,v) for m,v in vals.items() if v in offsets[m]]
        need(matches,(q,x,y))
        if len(matches)==1:exclusive[matches[0]]+=1
    need(all(exclusive[m,v]>0 for m in offsets for v in offsets[m]),'nonessential line')
    return {m:len(v) for m,v in offsets.items()},sum(exclusive.values())

def direction_cap(q,k):
    g=residue_support(q,k)
    if g==1:return {m:0 for m in ('0','inf','1','-1')}
    mods={'0':3**k-1,'inf':2**k-1,'1':3**k-2**k,'-1':6**k-1}
    return {m:cap(math.gcd(g,v),q*k) for m,v in mods.items()}

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--live',required=True,type=Path)
    p.add_argument('--out',required=True,type=Path)
    a=p.parse_args()
    live=json.loads(a.live.read_text())
    out={'status':'PASS','checks':{},'by_q':{}}
    for q in [17,19,23,29]:
        ds=('0','inf','1','-1')
        lines,excl=geometry(q)
        caps={m:[] for m in ds}
        for k in range(1,1001):
            for m,c in direction_cap(q,k).items():
                if c:caps[m].append((k,c))
        need(lines==live['template_geometry'][str(q)]['lines_by_dir'],'geometry')
        need(excl==live['template_geometry'][str(q)]['exclusive_cells'],'exclusive')
        row={'lines':lines,'exclusive':excl,'caps_nonzero':caps,'cutoffs':{},'mixed_examples':{}}
        for K in [500,1000]:
            result={}; total=0
            for m in ds:
                cs=[(k,c) for k,c in caps[m] if k<=K]
                delta=sum((c*(F(1,k)-F(1,K+1)) for k,c in cs),F(0))
                n=max(math.ceil((lines[m]-delta)*(K+1)),lines[m]*cs[0][0])
                ref=live[f'cutoff_k{K}'][str(q)]['directions'][m]
                need((len(cs),sum(c for k,c in cs),str(delta),n)==(ref['cap_nonzero_count'],ref['total_capped_slots'],ref['delta_fraction'],ref['minimum_prime_count']),(q,K,m))
                result[m]={'delta':str(delta),'bound':n,'k_min':cs[0][0]}
                total+=n
            need(total==live[f'cutoff_k{K}'][str(q)]['minimum_prime_count'],(q,K))
            row['cutoffs'][str(K)]={'directions':result,'total':total}
        for U in [F(1,4),F(1,2),F(3,4),F(99,100)]:
            result={}
            for m,d in row['cutoffs']['1000']['directions'].items():
                result[m]=max(0,math.ceil((lines[m]*(1-U)-F(d['delta']))*1001),math.ceil(lines[m]*(1-U)*d['k_min']))
            row['mixed_examples'][str(U)]={'directions':result,'q_div_count':sum(result.values())}
        for sample in live['nondiv_uniform_fiber_law']['by_q'][str(q)]['first_5_nondiv_verified']:
            p0,e=sample['p'],sample['e_p']
            H={pow(2,x,p0)*pow(3,y,p0)%p0 for x,y in itertools.product(range(e),repeat=2)}
            need(len(H)==e and math.gcd(q,e)==1,(q,p0,e))
            # Different traversal: CRT residues x mod e, y mod e in every q-fiber.
            crt=[[(r+q*t)%e for t in range(e)] for r in range(q)]
            need(all(set(v)==set(range(e)) and len(v)==e for v in crt),'CRT permutation')
            cnt=Counter(pow(2,x,p0)*pow(3,y,p0)%p0 for x,y in itertools.product(range(e),repeat=2))
            need(len(cnt)==e and set(cnt.values())=={e},'fiber distribution')
        out['by_q'][str(q)]=row
    out['checks']={'exact_direction_caps':16000,'cutoff_direction_results':32,'nondiv_sample_primes':20,'geometry':4}
    a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':main()
