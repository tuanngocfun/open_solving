"""Reproduce hybrid summaries on explicitly inferred/pinned pools; include empty fibres."""
from pathlib import Path
from itertools import product, combinations
from functools import reduce
from collections import defaultdict
from math import isqrt
import argparse,json
from concurrent.futures import ProcessPoolExecutor
def masks(S,p):
    d={}
    for i,(a,b) in enumerate(S):
        r=pow(2,a,p)*pow(3,b,p)%p
        d[r]=d.get(r,0)|(1<<i)
    return list(d.values())

def tables(S,P):
    return {p:masks(S,p) for p in P}
def upper(t,C,P,allow_empty=True):
    center=[[0]+t[q] if allow_empty else t[q] for q in C]
    leaves=[sorted([(x.bit_count(),x) for x in t[q]],reverse=True) for q in P if q not in C]
    singleton=sum(all(s==1 for s,x in f) for f in leaves)
    leaves=[f for f in leaves if f[0][0]>1]
    best=-1; arg=None; states=0
    for c in product(*center):
        U=reduce(int.__or__,c,0)
        z=U.bit_count()+singleton*(U.bit_count()!=N)
        for leaf in leaves:
            b=0
            for card,m in leaf:
                if card<=b: break
                b=max(b,(m&~U).bit_count())
            z+=b
        if z>best: best=z; arg=[a==0 for a in c]
        states+=1
    return {'B':best,'states':states,'empty_arg':arg}

# S is globally fixed during large-row replay
S=[(a,b) for a in range(40) for b in range(50)]
N=len(S)
def large(task):
    r, p=task
    L=r['L']; c=r['core_primes']
    P=p if r['exact_completely_factored'] else [x for x in p if x<=200000 or x==r['pool_primes_max']]
    t=tables(S,P)
    b=upper(t,c,P,False); be=upper(t,c,P,True)
    pm=[x for x in P if x!=5]; cm=[x for x in c if x!=5]
    me=upper(t,cm,pm,True); m=upper(t,cm,pm,False)
    return {'L':L,'pool':P,'pool_size_claim':r['pool_size'],'pool_size':len(P),'base_claim':r['fan_result']['B_C'],'base_noempty':b,'base_empty':be,'m5_claim':r['hybrid_mod5']['case_5_divides_m']['B_C'],'m5_noempty':m,'m5_empty':me}
def toy():
    cnt=0; violations=0; empty_counter=None
    for n in range(1,5):
      U=set(range(n))
      # All subsets as possible fibre families; simple valid prime-orientation-like partitions
      partitions=[[U],[{i} for i in range(n)]]+[[set(range(i)),set(range(i,n))] for i in range(1,n)]
      for f,g,h in product(partitions,repeat=3):
        # fixed core f, tail g, external h
        w=lambda F,R:max(len(x&R) for x in F)
        bfix=max(map(len,f))+w(g,U); bfixext=max(map(len,f))+w(g,U)+w(h,U)
        base=max(len(x)+w(g,U-x) for x in f+[set()]); ext=max(len(x)+w(g,U-x)+w(h,U-x) for x in f+[set()])
        true_cover=max(len(x|y|z) for x,y,z in product(f+[set()],g+[set()],h+[set()]))
        cnt+=1
        if not (bfixext==bfix+w(h,U) and true_cover<=ext<=base+w(h,U)):violations+=1
        noempty=max(len(x)+w(g,U-x)+w(h,U-x) for x in f)
        if noempty<ext and empty_counter is None:empty_counter={'n':n,'f':[sorted(x) for x in f],'g':[sorted(x) for x in g],'h':[sorted(x) for x in h],'B_noempty':noempty,'B_empty':ext,'true_cover':true_cover}
    return {'cases':cnt,'violations':violations,'empty_countermodel':empty_counter}
def main():
    p=argparse.ArgumentParser(); p.add_argument('w102',type=Path); p.add_argument('w100',type=Path); p.add_argument('w101',type=Path); p.add_argument('output',type=Path); a=p.parse_args()
    r=json.loads(a.w102.read_text())['periods']
    d100=json.loads(a.w100.read_text())['factors']
    d101=json.loads(a.w101.read_text())['certificates']
    pool={int(L):[x[0] for x in row['factors']] for L,row in d100.items()}
    pool.update({row['L']:[x['p'] if isinstance(x,dict) else x[0] for x in row['factors']] for row in d101})
    print(toy(),flush=True)
    rows=[]
    with ProcessPoolExecutor(max_workers=2) as ex:
      for row in ex.map(large,[(z,pool[z['L']]) for z in r]):
        rows.append(row); print({k:v for k,v in row.items() if k!='pool'},flush=True)
        a.output.write_text(json.dumps({'toy':toy(),'rows':rows},indent=2))
if __name__=='__main__':main()
