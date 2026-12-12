"""Exact smooth extra-row families, using the checked 5-stage and cube charges."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "even-index-two"))
from verify_small_even import even_index2, off_anchor, factors

CAP = 4_000_000
C = {7:F(7,6), 11:F(11,10), 23:F(23,22)}

def check(ok, msg):
    if not ok:
        raise ValueError(msg)

def powers(q, lo):
    out = []
    x = q**lo
    while x <= CAP:
        out.append(x)
        x *= q
    return out

def cover(qs, cube, omit, sch):
    e_set = []
    raw = F(1,4)
    worst = F(1)
    extras = [powers(q, 0) for q in qs]
    for q in qs:
        raw *= F(q,q-1)
        worst *= F(100,100-sch[q])*C.get(q,F(1))
    for parts in product(powers(2,2), powers(3,1), *extras):
        e=1
        for x in parts: e *= x
        if e <= CAP:
            e_set.append(e)
    check(len(e_set)==len(set(e_set)), "duplicate orders")
    known = [(2*e+1,e) for e in e_set if even_index2(e)]
    rho = F(3,4) if cube else F(1)
    cost = F(0)
    for p,e in known:
        if p in omit:
            continue
        w = F(1,e)*off_anchor(p,e)
        for q in factors(e):
            if q in qs:
                w *= F(100,100-sch[q])*C.get(q,F(1))
        cost += rho*w
    tail = raw-sum(F(1,e) for e in e_set)
    check(tail>0, "tail")
    budget = cost+rho*worst*tail
    print("case",qs,cube,"raw/actual",len(e_set),len(known),"tail",tail,"added",budget)
    return budget

def main():
    sch = dict(tuple(map(int,x.split())) for x in
               (here.parent/"odd-index-two"/"schedule.tsv").read_text().splitlines())
    base=cover((),False,{73,97},sch)
    old_replaced=F(4633414898695690195567,4723920000000000000000)
    check(base==F(9210578477,557256278016) and old_replaced+base<1, "noncube gate")
    print("noncube total",old_replaced+base)

    smooth=cover((5,7,11,13,17),True,set(),sch)
    cube_budget=F(439249602288969640313,4723920000000000000000)
    check(smooth==F(12807645791224731597550978316198255413,138339353880592204344832186181222400000)
          <F(929,10000)<cube_budget, "cube gate")
    print("cube residual",cube_budget-smooth)

if __name__=="__main__":
    main()
