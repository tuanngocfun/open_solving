"""Exact pilot for off-base accounting of selected known full-order pairs."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from verify_three_exception_reduction import factors, schedule
from verify_three_nonfull import prime, direction, masks, ANCHORS
from verify_three_exception_reduction import require

def offbase():
    sched=schedule()
    census=defaultdict(list)
    for e in range(4,50001,2):
        fs=tuple(factors(e))
        q=fs[-1]
        if not 5<=q<=499 or not prime(e+1):
            continue
        if any(pow(2,e//r,e+1)==pow(3,e//r,e+1)==1 for r in fs):
            continue
        v={}
        u=e
        for r in fs:
            v[r]=1
            while u%r==0:
                v[r]*=r
                u//=r
        census[q].append((v,{r:direction(e+1,r) for r in fs if r<=53}))
    J=U=H=F()
    for q,rows in census.items():
        delta=F(sched[q],100)
        Z=1/(4*delta*(1-delta))
        for (v,d),(w,f) in product(rows,repeat=2):
            if d[2]!=f[2]:
                continue
            j=(v[2]==w[2]==2 and 3 not in v and 3 not in w)
            u=(d[2]!=1 and not j)
            sl={d.get(3),f.get(3)}-{None}
            h=(d[2]==1 and 2 not in sl and len(sl)<=1)
            if not (j or u or h):
                continue
            z=Z/(v[q]*w[q])
            for r in (v.keys()|w.keys())-{q}:
                a,b=v.get(r,1),w.get(r,1)
                den=a*b if r in d and r in f and d[r]!=f[r] else max(a,b)
                z/=den
                if r>=5:
                    z*=F(100,100-sched[r])
            if j:J+=z
            elif u:U+=z/4
            elif h:H+=z/6
    a,b,c,d,e,f=[masks(p,144) for p in ANCHORS]
    lhs=[a[1]|b[1]|x|y for x,y in product(c.values(),d.values())]
    rhs=[x|y for x,y in product(e.values(),f.values())]
    ev=sum(1<<(144*x+y) for x in range(0,144,2) for y in range(144))
    xy=set()
    for u,v in product(lhs,rhs):
        m=u|v
        x=m.bit_count()
        a=(m&ev).bit_count()
        xy.add((x,min(a,x-a)))
    # Use downward-rounded positive contributions and a downward grid.
    js,us,hs=(F((10**12*x).__floor__(),10**12) for x in (J,U,H))
    gain,at=min((F(953,1728)-F(x,20736)+F(2*y,20736)*js+us+hs,(x,y)) for x,y in xy)
    require((sum(map(len,census.values())),sum(len(r)**2 for r in census.values()))==(2201,82135),"known subset census")
    require([(10**12*x).__floor__() for x in (J,U,H)]==[32517165945,23660176241,6597330669],"downward component floors")
    require(at==(11080,5428) and gain>F(64449557,10**9),"joint saving minimum")
    print("Guaranteed replacement saving >=",F(64449557,10**9))
    return F(64449557,10**9)

if __name__=="__main__":
    offbase()
