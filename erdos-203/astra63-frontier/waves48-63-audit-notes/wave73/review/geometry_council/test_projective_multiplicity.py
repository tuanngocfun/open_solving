"""Independent finite affine-plane checks of the stronger peeling criterion."""
from collections import Counter
from itertools import combinations
import random

def lines(r):
    result=[]
    for slope in [*range(r),None]:
        for c in range(r):
            pts=frozenset((x,y) for x in range(r) for y in range(r)
                          if (x if slope is None else y-slope*x)%r==c)
            result.append((slope,c,pts))
    return result

def ruled_out(r,ls):
    if not ls:
        return True
    t=max(Counter(x[0] for x in ls).values())
    return len(ls)<r or (t<r and len(ls)<r+t)

def is_cover(r,ls):
    return len(set().union(*(x[2] for x in ls)))==r*r

def test():
    for r in (2,3):
        all_l=lines(r); cases=0
        for n in range(len(all_l)+1):
            for ls in combinations(all_l,n):
                if ruled_out(r,ls):
                    if is_cover(r,ls):
                        raise RuntimeError("false exclusion")
                    cases+=1
        print("EXHAUSTIVE",r,"ruled-out subsets verified",cases)
    rng=random.Random(73)
    for r in (5,7,11):
        all_l=lines(r); cases=0
        for _ in range(3000):
            ls=rng.sample(all_l,rng.randrange(2*r-1))
            if ruled_out(r,ls):
                if is_cover(r,ls):
                    raise RuntimeError("false exclusion")
                cases+=1
        print("RANDOM",r,"ruled-out subsets verified",cases)
    for r in (3,5,7,11):
        all_l=lines(r)
        pencil=[a for a in all_l if a[1]==0]
        if ruled_out(r,pencil) or not is_cover(r,pencil):
            raise RuntimeError("incorrect pencil classification")
        if not len(pencil)<2*r-1 or max(Counter(x[0] for x in pencil).values())!=1:
            raise RuntimeError("counterexample classification")
        print("PENCIL",r,"covers with",len(pencil),"lines, defeats naive diagnostic")
    print("PASS")
if __name__=="__main__":
    test()
