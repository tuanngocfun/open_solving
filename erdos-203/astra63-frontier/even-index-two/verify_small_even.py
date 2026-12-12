"""Exact weighted screen for one even-order index-two row (and a cube pair filter)."""
from fractions import Fraction as F
from independent_cube import verify_anchors
from math import isqrt
from pathlib import Path
import sys

NONCUBE = F(201696613694864069, 202500000000000000)
CUBE = F(4622618823926511679687, 4723920000000000000000)
C = {7:F(7,6), 11:F(11,10), 23:F(23,22)}

def check(ok, text):
    if not ok:
        raise ValueError(text)

def factors(n):
    out = []
    for p in range(2, isqrt(n)+1):
        if n % p == 0:
            out.append(p)
            while n % p == 0:
                n //= p
    if n > 1:
        out.append(n)
    return out

def isprime(p):
    return p >= 2 and not any(p % t == 0 for t in range(2, isqrt(p)+1))

def even_index2(e):
    p = 2*e+1
    if not isprime(p) or any(pow(a,e,p) != 1 for a in (2,3)):
        return False
    return all(any(pow(a,e//q,p) != 1 for a in (2,3)) for q in factors(e))

def mass(e, sched):
    w = F(1,e)
    for q in factors(e):
        if q >= 5:
            c = F(25,24) if q == 7 and e%5 else C.get(q,1)
            w *= F(100,100-sched.get(q,30))*c
    return w

def off_anchor(p,e):
    # p=5 has the diagonal mod-2 direction. p=17 has a different one.
    # For an even e the new row's primitive mod-2 form is diagonal
    # iff both generators remain nontrivial after reducing to order two.
    diagonal = all(pow(a,e//2,p) != 1 for a in (2,3))
    return F(15,16) if diagonal else F(3,4)

def main():
    sched = dict(tuple(map(int,x.split())) for x in Path(sys.argv[1]).read_text().splitlines())
    check(max(sched.values()) <= 30, "tail lambda envelope")
    # For q>=11, (10/7)*(11/10)=11/7, and (11/7)^4 < 11.
    # The remaining actual small factors obey the same exponent bound.
    check(F(11,7)**4 < 11, "universal large-q cap")
    check(all((F(100,100-sched[q])*C.get(q,1))**4 <= q for q in (5,7)), "small-q cap")
    check(max(C[q] for q in (11,23)) <= F(11,10), "large-q projection cap")

    gap = 1-NONCUBE
    n=1
    while (12*gap)**4*n**3 <= 1:
        n+=1
    census=[(2*e+1,e,mass(e,sched)) for e in range(12,12*n,12) if even_index2(e)]
    candidates=[(p,e,w*off_anchor(p,e)) for p,e,w in census if w*off_anchor(p,e)>=gap]
    check(tuple(p for p,_,_ in candidates)==(73,97,193,241,313,337,409,457), "noncube survivor list")
    print("noncube outer order cutoff:",12*(n-1),"and survivors:",[(p,e) for p,e,_ in candidates])
    print("survivor weights:",[(p,str(w)) for p,_,w in candidates])
    # C17 is a horizontal or vertical mod-2 line, unlike C5.
    check(pow(2,2,5)==pow(3,2,5)==4 and
          {pow(2,8,17),pow(3,8,17)}=={1,16}, "base directions mutation")
    gain = verify_anchors()
    cg = 1-CUBE+gain
    check(cg == F(193565238573488320313,4723920000000000000000),
          "strengthened cube gap")
    # The unsharpened envelope applies at all n=e/12 beyond this range.
    # It is below the third-largest candidate, so cannot affect the sum.
    check(F(16)**4*18**3*F(15,2048)**4 > 1, "cube triple tail")
    other = sorted(((F(3,4)*mass(e,sched)*off_anchor(2*e+1,e),2*e+1)
                    for e in range(12,216,12) if even_index2(e)), reverse=True)
    check(other[:3]==[(F(1,64),73),(F(15,1024),97),(F(15,2048),241)],
          "three largest cube mass caps")
    top3=sum(w for w,_ in other[:3])
    residual=cg-top3
    check(top3==F(77,2048) and residual==F(15956918260988320313,4723920000000000000000)>0,
          "cube three-row exclusion")
    print("cube largest three masses:",other[:3])
    print("cube three-row residual:",residual)

if __name__=="__main__":
    main()
