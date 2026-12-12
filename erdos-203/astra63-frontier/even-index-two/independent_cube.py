"""Independent finite cube-anchor check by bitset expansion."""
from itertools import product
from collections import defaultdict
from fractions import Fraction as F
from math import prod
def check(ok, issue):
    if not ok:
        raise ValueError(issue)
def verify_anchors():
    ps=(5,7,13,17,19,37)
    N=144
    d=[defaultdict(int) for p in ps]
    k=0
    for x,y in product(range(N),repeat=2):
        if x%3==y%3==0:continue
        for p,m in zip(ps,d):
            m[pow(2,x,p)*pow(3,y,p)%p]|=1<<k
        k+=1
    check(k==18432,"punctured base count")
    masks=[tuple(m[t] for t in sorted({pow(a,3,p) for a in range(1,p)})) for p,m in zip(ps,d)]
    box=tuple(map(len,masks))
    check(box==(4,2,4,16,6,12),"target census")
    mx=max( (a|b|c|d|e|f).bit_count() for a,b,c,d,e,f in product(*masks))
    old=sum(F(3,4*(p-1)) if (p-1)%3==0 else F(1,p-1) for p in ps)-F(1,32)-F(1,64)*2-F(1,192)
    check(prod(box)==36864 and mx==8760 and old-F(mx,k)==F(5,256),"cube-anchor union")
    print("cubes checked",prod(box),"maximum",mx,"saving",old-F(mx,k))
    return old-F(mx,k)

if __name__=="__main__":
    verify_anchors()
