"""Exact closing layer for full order + odd index-2 orders, not all index 2.

Usage: python3 -B -S check_odd.py ASTRA63_FRONTIER RUN_DIRECTORY
Run the pinned ban-three C++ recipe first. 23/47/71 are covered by the
reference deletions, not excluded as possible primes of a proposed cover.
"""
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
import sys

def check(ok,msg):
    if not ok:
        raise ValueError(msg)

if len(sys.argv)!=3:
    raise SystemExit(__doc__)
front, run = map(Path, sys.argv[1:])
wheel = Path(__file__).resolve().parent
log = run / "ban-three.log"
sys.path[:0]=[str(front.resolve()), str(wheel.resolve())]
from verify_three_nonfull import prime, masks, ANCHORS, verify_forest
from verify_three_exception_reduction import factors
from verify_hybrid_saturation import check_local, cube_base
from odd_suffix import bound, S

def digest(path):
    return sha256(path.read_bytes()).hexdigest()

check(digest(wheel/'schedule.tsv')=='e0636ee069cdf00b524070c428704df273aa3ef32dd6ae46d7c56a6212e8bd3f','wrong schedule')
check(digest(wheel/'wheel_index2odd.cpp')=='a852ee036b4645017e176075197aa75bf3d7b5b09655f96b864b1182938564c1','wrong wheel')
check(digest(log)=='42c1d3c248499d2a0bdfa3084eecf67edcaffb713c42910c64a8dece85b88146','wrong ban-three log')
text=log.read_text()
check('raw 260020 live 76039 ' in text and 'exact odd-index2 finite rows 10704' in text,'census')
check('unit shift envelope 2320848530164370775 / 10000000000000000 at 191 191' in text,'envelope')
check('total upper through 997 10116350885559759/10000000000000000' in text,'head')
fin,inf=bound(2320848530164370775)
check((fin,inf)==(654161960222045,2999888821167),'suffix mismatch')
B=F(10116350885559759+fin+inf,S)
check(B==F(10773512734602971,10**16),'old bound')
verify_forest()
check_local()
C=cube_base()
sch=dict(tuple(map(int,s.split())) for s in (wheel/'schedule.tsv').read_text().splitlines())
check(sch[5]==20,'conditional trigger')
# Prime-order table independent of the wheel. Projective directions for
# index 2 must use e/r rather than defaulting to an index-1 routine.

def read_census(name, index, count, expected):
    path = run / name
    check(digest(path) == expected, "wrong " + name)
    pairs = [tuple(map(int, s.split())) for s in path.read_text().splitlines()]
    check(len(pairs) == len(set(pairs)) == count, "duplicate or missing census row")
    check(all(p == index*e + 1 and e % 2 == index-1 for p, e in pairs), "type mismatch")
    return set(pairs)

full = read_census("full.tsv", 1, 65338, "09829f4d6542e730af8418dcd6d23edb8d2775982c5ac8840ab1972b4641d506")
odd = read_census("odd.tsv", 2, 10704, "c5d3737099fd2fdf03d547f8a826e2e32375f45f7ecbdd486952154f7bcfd4b4")
removed = {(23,11),(47,23),(71,35)}
check(removed <= odd, "deleted rows missing from raw census")
comparable = {(p,e) for p,e in (full | odd) - removed if e <= 50000}
rows = defaultdict(list)
seen = set()
for e in range(4, 50001):
    p = (1+e%2)*e+1
    if p in (23,47,71) or not prime(p) or pow(2,e,p)!=1 or pow(3,e,p)!=1:
        continue
    fs = tuple(factors(e))
    q = fs[-1]
    if q<5 or q>499 or any(pow(2,e//r,p)==pow(3,e//r,p)==1 for r in fs):
        continue
    v, d, u = {}, {}, e
    for r in fs:
        v[r] = 1
        while u % r == 0:
            u //= r
            v[r] *= r
        if r <= 53:
            a, b = pow(2,e//r,p), pow(3,e//r,p)
            d[r] = r if a == 1 else next(i for i in range(r) if pow(a,i,p)==b)
    if e%2:
        check(e%12==11 and 3 not in v, 'odd row unexpectedly constrains base')
    rows[q].append((v,d))
    seen.add((p,e))
check(seen == comparable, "prime-first and order-first head disagree")

# Exact ordered known-pair terms from the modified 840 wheel.
J = U = H = V = F()
raw_weight = F()
for q, rs in rows.items():
    delta = F(sch[q],100)
    Z = 1/(4*delta*(1-delta))
    if q in (11,23):
        Z *= F(q,q-1)**2
    for (v,d),(w,f) in product(rs,repeat=2):
        k = set(v) | set(w)
        z = Z/(v[q]*w[q])
        for r in k-{q}:
            a, b = v.get(r,1), w.get(r,1)
            den = a*b if r in d and r in f and d[r]!=f[r] else max(a,b)
            z /= den
            if r>=5:
                z *= F(100,100-sch[r])
                if r in (11,23):
                    z *= F(r,r-1)
        t = 1 if 5 in k else F(1,4)
        if q==7:
            z *= 1+F(13,36)*t
        if q>7 and 7 in k:
            z *= 1+F(1,6)*t
        raw_weight += z
        dirs = {d.get(2),f.get(2)}-{None}
        sl = {d.get(3),f.get(3)}-{None}
        if len(dirs)>1:
            continue
        if not dirs:
            V += z
        elif max(v.get(2,1),w.get(2,1))==2 and 3 not in k:
            check(dirs=={0}, 'not k-parity')
            J += z
        elif 1 not in dirs:
            U += z/4
        elif 2 not in sl and len(sl)<=1:
            H += z/6

check((sum(map(len,rows.values())),sum(len(r)**2 for r in rows.values()))==(2658,112036),'known subset')
check(raw_weight<F(3141286139875369,10**16),'subset exceeds known term')
# Jointly minimize the old base saving and the restricted pair savings.
a,b,c,d,e,f=[masks(p,144) for p in ANCHORS]
lhs=[a[1]|b[1]|x|y for x,y in product(c.values(),d.values())]
rhs=[x|y for x,y in product(e.values(),f.values())]
ev=sum(1<<(144*x+y) for x in range(0,144,2) for y in range(144))
xy=set()
for u,v in product(lhs,rhs):
 m=u|v;x=m.bit_count();a=(m&ev).bit_count();xy.add((x,min(a,x-a)))
js,us,hs,vs=(F((10**12*x).__floor__(),10**12) for x in (J,U,H,V))
print('floors',*[int(z*10**12)for z in (js,us,hs,vs)])
gain,at=min((F(953,1728)-F(x,20736)+F(2*y,20736)*js+us+hs+F(x,20736)*vs,(x,y))for x,y in xy)
print('gain',gain,float(gain),at)

check((js,us,hs,vs)==tuple(F(i,10**12) for i in (41690668624,29718507224,8650797807,7400988846)),'pair floors')
check(at==(11080,5428) and gain==F(21077784551483,259200000000000),'joint gain')
noncube=B-gain
# For cubes retain only p5 cuts. J,U have a single retained 2-direction
# transverse to p5, V is unconstrained. Drop H and all other improvements.
cube=B-F(569444984779096,10**15)+C-us-(js+vs)/4
check(noncube==F(201696613694864069,202500000000000000)<1,'noncube gate')
check(cube==F(4622618823926511679687,4723920000000000000000)<1,'cube gate')
check(noncube+hs>1 and cube+us>1,'negative controls')
print('noncube',noncube,'cube',cube)
