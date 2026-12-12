"""Exact extra layer on top of 13c5121's ban-three replay; not a fresh wheel."""
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import isqrt, prod
from pathlib import Path
import sys

B = F(10773512734602971, 10**16)
OLD_BASE = F(569444984779096, 10**15)
STAR = F(15870684463, 30958682112)
ANCHORS = (5, 7, 13, 17, 19, 37)
QUARTER_LEFT = F(3, 4)
GAIN = F(94, 1000)  # intentionally rounded down


def check(ok, what):
    if not ok:
        raise ValueError(what)


def prime(n):
    return n > 1 and all(n % i for i in range(2, isqrt(n)+1))


def powers(n):
    v = {}
    for r in range(2, isqrt(n)+1):
        if n % r == 0:
            v[r] = 1
            while n % r == 0:
                n //= r
                v[r] *= r
    if n > 1:
        v[n] = n
    return v


def exact(p, e, v):
    return (prime(p) and all(pow(g,e,p) == 1 for g in (2,3))
            and all(any(pow(g,e//r,p) != 1 for g in (2,3)) for r in v))


def slope(p, e, r):
    a, b = (pow(g,e//r,p) for g in (2,3))
    check(a != 1 or b != 1, "imprimitive character")
    return r if a == 1 else next(i for i in range(r) if pow(a,i,p) == b)


def cube_anchors():
    # No coordinate translation: the puncture at 3 is fixed.
    pts = [(i,j) for i,j in product(range(144), repeat=2) if i%3 or j%3]
    masks = []
    for p in ANCHORS:
        check(exact(p,p-1,powers(p-1)), "anchor is not full-order")
        tags = {pow(a,3,p):0 for a in range(1,p)}
        for bit,(i,j) in enumerate(pts):
            t = pow(2,i,p)*pow(3,j,p)%p
            if t in tags:
                tags[t] |= 1 << bit
        masks.append(tags)
    check(len(pts)==18432 and tuple(map(len,masks))==(4,2,4,16,6,12), "anchor inputs")
    check(slope(5,4,2)==1 and slope(17,16,2)==2, "anchor slopes")
    largest, target = max(((a|b|c|d|e|f).bit_count(), ts)
                          for ts in product(*masks)
                          for a,b,c,d,e,f in [tuple(m[t] for m,t in zip(masks,ts))])
    # Independent direct point-by-point check of the maximizing witness.
    hit = sum(any(pow(2,i,p)*pow(3,j,p)%p==t for p,t in zip(ANCHORS,target))
              for i,j in pts)
    check(hit==largest==8760, "punctured anchor maximum")
    before = sum(F(3,4*(p-1)) if (p-1)%3==0 else F(1,p-1) for p in ANCHORS)
    before -= F(1,32)+2*F(1,64)+F(1,192)
    gain = before-F(largest,len(pts))
    check(before==F(95,192) and gain==F(5,256), "star replacement")
    print("anchor maximum", largest, "targets", target, "gain", gain)
    return gain


def known(sch):
    # This re-enumerates only a positive subset of the old known-known term.
    groups = defaultdict(list)
    for e in range(4,50001):
        p = (1+e%2)*e+1
        if p in (23,47,71) or not prime(p):
            continue
        v = powers(e)
        q = max(v)
        if 5<=q<=499 and exact(p,e,v):
            groups[q].append((v,{r:slope(p,e,r) for r in v if r<=53}))
    check((sum(map(len,groups.values())),sum(len(a)**2 for a in groups.values()))
          == (2658,112036), "known subset count")
    buckets = defaultdict(F)
    for q,rows in groups.items():
        delta = F(sch[q],100)
        z0 = 1/(4*delta*(1-delta))
        if q in (11,23):
            z0 *= F(q,q-1)**2
        for (v,d),(w,f) in product(rows,repeat=2):
            support = v.keys() | w.keys()
            z = z0/(v[q]*w[q])
            for r in support-{q}:
                a,b = v.get(r,1), w.get(r,1)
                z /= a*b if r in d and r in f and d[r]!=f[r] else max(a,b)
                if r>=5:
                    z *= F(100,100-sch[r])
                    if r in (11,23):
                        z *= F(r,r-1)
            trigger = 1 if 5 in support else F(1,4)
            if q==7:
                z *= 1+F(13,36)*trigger
            if q>7 and 7 in support:
                z *= 1+F(1,6)*trigger
            # k3=0 for two transverse 3-hits: z above already used the
            # product denominator, not max. Never take two deductions.
            t3 = {d.get(3),f.get(3)}-{None}
            t2 = {d.get(2),f.get(2)}-{None}
            k3 = (F(1),QUARTER_LEFT,F(0))[len(t3)]
            k2 = F(1) if len(t2)==2 else F(15,16) if 1 in t2 else QUARTER_LEFT
            buckets[k2*k3] += z
    check(sum(buckets.values()) < F(3141286139875369,10**16), "known majorant")
    floors = {t:int(z*10**12) for t,z in buckets.items()}
    check(floors=={F(0):17497319933,F(9,16):75593433978,F(45,64):33156547849,
                   F(3,4):129568160678,F(15,16):23705558242,F(1):21655767969},
          "retained fraction buckets")
    lower = sum((1-t)*n for t,n in floors.items())/10**12
    check(lower>GAIN, "restricted known-pair gain")
    print("known gain at least", lower, "using", GAIN)
    return GAIN


def outsiders(sch):
    cap = {q:F(100,100-d) for q,d in sch.items()}
    for q in (7,11,23):
        cap[q] *= F(q,q-1)
    check(all(x**4<=q for q,x in cap.items()) and F(10,7)**4<5, "growth caps")
    rows = []
    for n in range(1,1025):
        e,p = 12*n,24*n+1
        v = powers(e)
        if not exact(p,e,v):
            continue
        t2 = F(15,16) if slope(p,e,2)==1 else QUARTER_LEFT
        w = F(1,16*n)*prod(cap.get(r,F(10,7)) for r in v if r>=5)
        rows.append((w*t2,p))
    rows.sort(reverse=True)
    check(len(rows)==222 and rows[38][0]==F(25,41472), "outsider ranking")
    check(16**4*1025**3*rows[38][0]**4 > 1, "unseen order could enter top 39")
    cost = sum(z for z,p in rows[:39])
    check(cost < F(927,10000), "top 39 ceiling")
    print("top 39 cost", cost, "last weight", rows[38][0])
    return cost


def main(schedule):
    check(sha256(schedule.read_bytes()).hexdigest()==
          "e0636ee069cdf00b524070c428704df273aa3ef32dd6ae46d7c56a6212e8bd3f",
          "wrong schedule")
    sch = dict(tuple(map(int,line.split())) for line in schedule.read_text().splitlines())
    check(sch[5]==20, "trigger")
    anchor = cube_anchors()
    saving = known(sch)
    budget = 1-B+OLD_BASE-STAR+anchor+saving
    cost = outsiders(sch)
    check(budget>F(929,10000)>F(927,10000)>cost, "39-row comparison")
    check(budget-anchor<cost and budget-saving<cost, "disabled-gain controls")
    print("budget", budget, "strict reserve", budget-cost)


if __name__=="__main__":
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent.parent / "odd-index-two" / "schedule.tsv")
