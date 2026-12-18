"""Optional candidate generator. Run independent stdlib verifier afterward."""
from collections import Counter
from functools import reduce
from fractions import Fraction as F
from math import gcd
from itertools import product
import json
import numpy as np
from scipy.linalg import qr
from scipy.optimize import linprog
from sympy import ZZ
from sympy.polys.matrices import DomainMatrix
from check_lp_single_profiles import dirs

def nc_key(k,l):
    a,b,c,d=(14*k+l)%16,(k+3*l)%4,(k+13*l)%9,(2*k+l)%3
    return min(u*a%16 for u in (1,5,9,13)),b,min(x*c%9 for x in (1,4,7)),min(d,(-d)%3)

def exact_noncube(S,t7):
    K=sorted({nc_key(k,l) for k,l in S})
    ids={key:i for i,key in enumerate(K)}
    pts=[(k,l,ids[nc_key(k,l)]) for k,l in S]
    cnt=Counter(i for k,l,i in pts); N=len(K)
    sizes=[cnt[j] for j in range(N)]; rr=set()
    for h,a,b in dirs():
        A=[[0]*N for _ in range(h)]
        for k,l,i in pts:A[(a*k+b*l)%h][i]+=h
        rr.update(tuple(r) for r in A)
    rows=sorted(rr)
    o=linprog([0]*N+[1],A_ub=[list(r)+[-1] for r in rows],b_ub=[0]*len(rows),
              A_eq=[sizes+[0]],b_eq=[1],bounds=(0,None),method='highs')
    assert o.success
    w=o.x[:-1]; I=np.where(w>1e-10)[0]
    R=np.array([sizes]+rows,dtype=np.int64)
    T=np.where(np.abs(np.r_[1.,np.full(len(rows),o.fun)]-R@w)<1e-8)[0]
    M=R[np.ix_(T,I)]; _,Q,P=qr(M.T.astype(float),pivoting=True,mode='economic')
    assert int(np.sum(np.abs(np.diag(Q))>1e-7))==len(I)
    chosen=T[P[:len(I)]]; target=F(3,2) if t7==0 else F(48,31)
    mat=[[int(x) for x in r] for r in R[np.ix_(chosen,I)]]
    rhs=[[target.denominator if j==0 else target.numerator] for j in chosen]
    num,den=DomainMatrix.from_list(mat,ZZ).solve_den(DomainMatrix.from_list(rhs,ZZ),method='rref')
    W=[0]*N
    for z,j in enumerate(I):W[int(j)]=int(num[z,0].element)*(1 if den>0 else -1)
    total=sum(x*y for x,y in zip(sizes,W)); assert min(W)>=0 and total>0
    assert F(max(sum(x*y for x,y in zip(r,W)) for r in rows),total)==target
    g=reduce(gcd,W); return [v//g for v in W]

G=sorted({min(((k+12*j)%144,(l+24*j)%144) for j in range(12))
          for k,l in product(range(144),repeat=2)})
def main():
    out=[]
    for lab in product((0,3),range(12),(0,9)):
        t7,t13,t19=lab
        S=[(k,l) for k,l in G if (k+3*l)%4!=0 and (2*k+l)%6!=t7 and
           (k+4*l)%12!=t13 and (14*k+l)%16!=0 and (k+13*l)%18!=t19]
        out.append((lab,exact_noncube(S,t7)))
        print(lab, len(out[-1][1]),flush=True)
    with open('noncube_profile_weights.json','w',encoding='utf8') as f: json.dump(out,f,separators=(',',':'))
if __name__=='__main__':main()
