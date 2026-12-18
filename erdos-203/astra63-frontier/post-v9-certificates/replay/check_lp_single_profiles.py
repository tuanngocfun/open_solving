from fractions import Fraction as F
from itertools import product
from math import gcd

def dirs():
    for h in range(1,145):
        if 144%h: continue
        units=[u for u in range(h) if gcd(u,h)==1]; seen=set()
        for a,b in product(range(h),repeat=2):
            if (a,b) in seen or gcd(gcd(a,b),h)!=1 or 12*(a+2*b)%h: continue
            seen.update((u*a%h,u*b%h) for u in units)
            yield h,a,b

def groups(points,ds):
    for h,a,b in ds:
        bins=[[] for _ in range(h)]
        for i,(k,l) in enumerate(points): bins[(a*k+b*l)%h].append(i)
        for g in bins: yield h,g

def find_primal(points,ds):
    masks=list(groups(points,ds)); unif=[h*len(g) for h,g in masks]
    M=max(unif); n=len(points); d=[0]*n
    for u,(_,g) in zip(unif,masks):
        if u>=94*M//100:
            for i in g: d[i]+=1
    penalty=[h*sum(d[i] for i in g) for h,g in masks]; L=max(d); D=sum(d)
    best=(M,n); best_z=None
    for z in range(L+1,L+201):
        val=max(z*u-c for u,c in zip(unif,penalty)); den=z*n-D
        if val*best[1]<best[0]*den: best=val,den; best_z=z
    w=[1]*n if best_z is None else [best_z-x for x in d]
    assert all(x>0 for x in w)
    attained=F(max(h*sum(w[i] for i in g) for h,g in groups(points,ds)),sum(w))
    assert attained==F(*best)
    return F(M,n),attained

DUAL={
    0:[(1,5,1),(1,5,5),(1,5,7),(1,5,11),(1,11,2),(1,11,10),(2,1,3),(2,1,9)],
    3:[(1,5,1),(1,5,7),(1,11,2),(1,11,5),(1,11,10),(1,11,11),(4,5,0),(4,5,6)],
}
def main():
    pts=sorted({min(((k+12*j)%144,(l+24*j)%144) for j in range(12))
                for k,l in product(range(144),repeat=2)})
    ds=list(dirs()); assert len(pts)==1728 and len(ds)==144 and sum(h for h,_,_ in ds)==5080
    partition=[(12,1,5,t) for t in (1,5,7,11)]+[(12,1,11,t) for t in (2,10)]+[
        (48,2,7,t) for t in (6,18,24,30,42)]+[(48,2,19,t) for t in (12,36)]
    assert sum(48//h for h,a,b,t in partition)==31
    assert all(gcd(gcd(a,b),h)==1 and 12*(a+2*b)%h==0 for h,a,b,t in partition)
    sizes=[]; uniform=[]; reweighted=[]
    for t7,t13,t19 in product((0,3),range(12),(0,9)):
        S=[(k,l) for k,l in pts if (k+3*l)%4!=0 and (2*k+l)%6!=t7 and
           (k+4*l)%12!=t13 and (14*k+l)%16!=0 and (k+13*l)%18!=t19]
        assert all(gcd(gcd(a,b),12)==1 and 12*(a+2*b)%12==0 for a,b,t in DUAL[t7])
        assert all(sum((a*k+b*l)%12==t for a,b,t in DUAL[t7])==1 for k,l in S)
        if t7==3: assert all(sum((a*k+b*l)%h==t for h,a,b,t in partition)==1 for k,l in S)
        sizes.append(len(S)); u,w=find_primal(S,ds); assert w<=u
        uniform.append(u); reweighted.append(w)
    assert (min(sizes),max(sizes))==(838,922)
    assert max(uniform)==F(756,425) and max(reweighted)==F(3420,2087)
    print('48 orbits; survivors 838..922; 144 directions; 5080 profiles')
    print(f'uniform worst {max(uniform)}; integer primal worst {max(reweighted)}; all-orbit dual floor 48/31')
    print('Single-hit cap only; ranks, tails and joint moments not certified.')

if __name__=='__main__': main()
