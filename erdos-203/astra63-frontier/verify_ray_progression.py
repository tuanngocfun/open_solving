"""Exact CRT certificates for both coordinate axes and any finite set of mixed rays."""
from math import gcd, isqrt, lcm, prod
import argparse

RESERVED = {257: -1, 241: -pow(2, -8, 241), 673: -pow(2, -40, 673)}
MODS = (5,7,13,19,37,181)
POWER = 256

def check_mixed_cofactor_theorem():
    # Any supported value 2**A * 3**B + 1 (A,B>=1) would have the
    # exponent of 257 even, by reduction modulo 3. Test mod the wheel.
    mod = prod(MODS)
    assert 257 % 3 == 2 and 241 % 3 == 673 % 3 == 1
    assert gcd(mod, 2*3*prod(RESERVED)) == 1 and len(set(MODS)) == len(MODS)
    assert all(pow(v,180,mod) == 1 for v in (2,3,241,257,673))
    left = {(x*y+1)%mod for x in (pow(2,a,mod) for a in range(180))
                      for y in (pow(3,b,mod) for b in range(180))}
    c = [pow(241,j,mod) for j in range(180)]
    rhs1 = {(pow(257,2*j,mod)*v)%mod for j in range(90) for v in c}
    rhs2 = [pow(673,j,mod) for j in range(180)]
    right = {(a*b)%mod for a in rhs1 for b in rhs2}
    assert left.isdisjoint(right)
    assert (len(left), len(right)) == (6480,116640)
    return mod, len(left), len(right)

def cofactor(base, x):
    d = base**x + 1
    for p in RESERVED:
        while d % p == 0:
            d //= p
    return d

def crt(a, m, b, n):
    assert gcd(m,n) == 1
    return a + m*(((b-a)*pow(m,-1,n))%n), m*n

def certify(directions):
    for p in (*RESERVED,97):
        assert all(p%d for d in range(2,isqrt(p)+1))
    axis = [(2,1<<j, 2**(1<<j)+1) for j in range(3)]
    assert all(gcd(d,prod(RESERVED)) == 1 for _,_,d in axis)
    rows = [(2**a*3**b, 1<<j, cofactor(2**a*3**b, 1<<j))
            for a,b in directions for j in range(8)]
    assert all(a>0 and b>0 for a,b in directions)
    assert all(d > 1 and (base**x + 1) % d == 0 for base,x,d in rows)
    L = lcm(6,97,*(d for _,_,d in rows+axis))
    u,period = 1,L
    for p,b in RESERVED.items():
        u,period = crt(u,period,b,p)
    m = u + period
    assert m>L and m>max(RESERVED) and gcd(m,6) == 1
    assert all(m%p==b%p for p,b in RESERVED.items())
    for p,b in RESERVED.items():
        assert (3*b+1)%p != 0
    for (p,b),t in zip(RESERVED.items(),(2,22,16)):
        assert pow(t,8,p)==b%p and pow(b,6,p)==1
    for base,x,d in rows+axis:
        # base^x = -1 (mod d) proves all n=x mod 2x at once.
        assert m % d == 1 and pow(base,x,d) == d-1
    assert all(pow(base,POWER,257)==1 for base in [2]+[2**a*3**b for a,b in directions])
    for r,p in ((8,241),(24,97),(40,673)):
        assert pow(2,48,p)==1 and (m*pow(2,r,p)+1)%p==0
    # Independently replay the whole exponent period on the 2-axis
    # and one full period on every selected mixed ray.
    assert pow(2,16,257)==1
    for n in range(48):
        assert any((m*pow(2,n,d)+1)%d == 0 for d in [97,*RESERVED]+[d for _,_,d in axis])
    for i,(a,b) in enumerate(directions):
        ds=[257]+[d for _,_,d in rows[8*i:8*i+8]]
        assert all(any((m*pow(2**a*3**b,n,d)+1)%d == 0 for d in ds) for n in range(256))
    return m, period, len(rows)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ray", nargs="*", help="positive pairs a,b")
    args = parser.parse_args()
    directions = [tuple(map(int, arg.split(","))) for arg in args.ray] if args.ray else [
        (a,b) for a in range(1,6) for b in range(1,6) if gcd(a,b)==1]
    mod,left,right = check_mixed_cofactor_theorem()
    m,period,n = certify(directions)
    print(f"Wheel {mod}: {left} distinct left residues vs {right} distinct right residues, disjoint.")
    print(f"Verified both axes plus {len(directions)} entire mixed rays in one progression; {n} mixed cofactor rows.")
    print(f"One representative: {m.bit_length()} bits; period: {period.bit_length()} bits.")
    print("Not a witness for the full quadrant.")
