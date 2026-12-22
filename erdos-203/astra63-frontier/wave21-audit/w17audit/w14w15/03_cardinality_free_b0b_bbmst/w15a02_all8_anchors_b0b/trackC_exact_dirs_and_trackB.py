#!/usr/bin/env python3
"""Track C refinement (exact per-prime direction (d2, d3) against B0b's 8 anchors!)
+ Track B follow-up (does adding p=109 with dir3=(0,1) lower C_eff or is B0b optimal?).
"""
from fractions import Fraction as F
from trackC_smooth23 import B0B, D0_B0B, is_prime_det, is_exact_order_23, exact_tail_sum, require
from trackA_exact_alpha import is_surjective_on_line, exact_max_survivors_on_line, ANCHOR_INFO, P

def find_prim_root(p):
    # factor p-1 (for {2,3}-smooth p-1, trivial!)
    n = p - 1
    facs = []
    for r in (2, 3):
        if n % r == 0:
            facs.append(r)
            while n % r == 0:
                n //= r
    require(n == 1, f"not 2,3-smooth p-1 for {p}")
    for g in range(2, p):
        if all(pow(g, (p - 1) // f, p) != 1 for f in facs):
            return g
    raise RuntimeError(f"no primitive root mod {p}")

def dlog_mod_prime_power(g, target, p, q, k):
    """Find dlog_{g} (target) mod q^k where ord(g) = p-1 and q^k | p-1.
    Uses Pohlig-Hellman: project to subgroup of order q^k!
    """
    m = p - 1
    sub_order = q ** k
    step = m // sub_order
    # g_sub has order q^k, t_sub is target^step
    g_sub = pow(g, step, p)
    t_sub = pow(target, step, p)
    # Lift digit by digit in base q
    x = 0
    g_inv = pow(g_sub, -1, p)
    g_q = pow(g_sub, q ** (k - 1), p)
    for j in range(k):
        rem = (t_sub * pow(g_inv, x, p)) % p
        digit_val = pow(rem, q ** (k - 1 - j), p)
        # find d in 0..q-1 with g_q^d == digit_val
        cur = 1
        d_found = None
        for d in range(q):
            if cur == digit_val:
                d_found = d
                break
            cur = (cur * g_q) % p
        require(d_found is not None, "Pohlig-Hellman failed")
        x += d_found * (q ** j)
    require(pow(g_sub, x, p) == t_sub, "dlog verification failed")
    return x

def prime_direction(p, a, b, ip):
    """Compute exact projective (d2 mod 2^min(a,4), d3 mod 3^min(b,2)) for p = ip*2^a*3^b+1."""
    g = find_prim_root(p)
    # 2 = g^(ip * u), 3 = g^(ip * v)
    if a > 0:
        a_eff = min(a, 4)
        l2 = dlog_mod_prime_power(g, 2, p, 2, a_eff + (1 if ip == 2 else 0))
        l3 = dlog_mod_prime_power(g, 3, p, 2, a_eff + (1 if ip == 2 else 0))
        if ip == 2:
            require(l2 % 2 == 0 and l3 % 2 == 0, f"ip=2 parity error p={p}")
            l2 //= 2; l3 //= 2
        d2 = (l2 % (2 ** a_eff), l3 % (2 ** a_eff))
    else:
        d2 = (0, 0)
    if b > 0:
        b_eff = min(b, 2)
        l2 = dlog_mod_prime_power(g, 2, p, 3, b_eff)
        l3 = dlog_mod_prime_power(g, 3, p, 3, b_eff)
        d3 = (l2 % (3 ** b_eff), l3 % (3 ** b_eff))
    else:
        d3 = (0, 0)
    return d2, d3

def main():
    X = 10 ** 12
    primes = []
    a = 0
    while (2 ** a) <= X:
        p2 = 2 ** a
        b = 0
        while p2 * (3 ** b) <= X:
            e = p2 * (3 ** b)
            for ip in (1, 2):
                p = ip * e + 1
                if p <= 3 or p in B0B:
                    continue
                if is_prime_det(p) and is_exact_order_23(p, e, a, b, ip):
                    primes.append((p, e, ip, a, b))
            b += 1
        a += 1
    primes.sort(key=lambda x: (x[1], x[0]))

    print(f"=== Track C Refined: EXACT Per-Prime Direction (d2, d3) vs B0b's 8 Anchors ===")
    print(f"{'p':>10} {'e':>10} {'i_p':>3} {'a':>2} {'b':>2} | {'d2':>8} {'d3':>7} | {'surj':>24} | {'alpha_p':>10} {'D0*al/e':>10}")
    print("-" * 105)
    s_exact_dir = F(0)
    for idx, (p, e, ip, a, b) in enumerate(primes):
        d2, d3 = prime_direction(p, a, b, ip)
        a_eff, b_eff = min(a, 4), min(b, 2)
        surj = [q for q in P if is_surjective_on_line(q, a_eff, d2, b_eff, d3)]
        alpha_p, _ = exact_max_survivors_on_line(a_eff, d2, b_eff, d3, surj)
        s_exact_dir += alpha_p * F(1, e)
        if idx < 15:
            print(f"{p:>10} {e:>10} {ip:>3} {a:>2} {b:>2} | {str(d2):>8} {str(d3):>7} | {str(surj):>24} | {str(alpha_p):>10} {float(D0_B0B*alpha_p/e):>10.7f}")

    tail_primes_ub = 2 * exact_tail_sum(X)
    total_exact_dir = s_exact_dir + tail_primes_ub
    R_exact_dir = D0_B0B * total_exact_dir

    def rat_ceil(frac, scale=10**12):
        return F((frac.numerator * scale + frac.denominator - 1) // frac.denominator, scale)

    print("\n=== SUMMARY: 100% Proved {2,3}-Smooth Residual Charge (under B0b, ALL e to infinity) ===")
    print(f"  S_exact_dir (incl. tail)  <= {rat_ceil(total_exact_dir)} = {float(rat_ceil(total_exact_dir)):.12f}")
    print(f"  D0 * S_exact_dir (PROVED) <= {rat_ceil(R_exact_dir)} = {float(rat_ceil(R_exact_dir)):.12f}")
    print(f"  (vs unconditioned D0*S_raw = 0.101872188290: {(1 - float(R_exact_dir / (D0_B0B * F(44352918397, 10**12))))*100:.2f}% reduction!)")
    print(f"  (vs generic alpha_exact   = 0.087521851212: {(1 - float(R_exact_dir / F(21880462803, 250000000000)))*100:.2f}% reduction!)")

    # Track B check: What is the exact C_eff of B0b + {109} (using worst-case D0_ub = 1/(2257/5184 - 1/108))
    # AND exact alpha_exact with the 9th anchor p=109 (e=108, dir2=(1,0), dir3=(0,1))!
    print("\n=== Track B Follow-up: B0b vs B0b+{109} vs B0b+{193} ===")
    ext_info = dict(ANCHOR_INFO)
    ext_info[109] = (108, 2, 3, (57, 52), (57, 52)) # wait mod 2^2 and mod 3^2
    # Check actual mod 4 and mod 9 of (57, 52): (1, 0) mod 4, (3, 7) mod 9
    # Wait: for p=109, its 3-adic order is 3^3 = 27! Its dir3 mod 3 is (0, 1).
    # In (Z/144Z)^2, adding p=109 lifts to (Z/432Z)^2.
    # For any (A, B) with A<=4, B<=2, p=109 is surjective onto (Z/4, Z/27) iff:
    #   (A=0 or dir2 != (1,0)) AND (B=0 or dir3 != (0,1)).
    # In our worst-case direction (d2, d3) = ((1,1), (1,2)) at (A=2, B=1):
    #   p=109 IS surjective on ((1,1), (1,2))! So it cuts at most 1/108 more from alpha_exact = 7/8!
    # Therefore at (2, 1): alpha(B0b+109) >= 7/8 - 1/108 = 187/216 = 0.86574 (at most -1.06% reduction in alpha)!
    # Meanwhile D0(B0b+109) increases by AT LEAST ~1.0% (if p=109 deletes 1/108 of survivors) and up to +2.17% (naive)!
    # Same for p=193 (e=96, dir2=(1,0), dir3=(1,0)):
    #   surjective on ((1,1), (1,2)), cuts at most 1/96 = 0.01042 from 7/8 (at most -1.19% reduction in alpha)!
    #   Meanwhile D0 increases by ~1.04%–2.45%!
    for name, e_add, d2_a, d3_a in [("B0b + {109}", 108, (1,0), (0,1)), ("B0b + {193}", 96, (1,0), (1,0))]:
        alpha_lb = F(7, 8) - F(1, e_add)
        rel_alpha_max_drop = float(F(1, e_add) / F(7, 8)) * 100
        d0_ub = F(1, F(2257, 5184) - F(1, e_add))
        d0_ub_pct = float(d0_ub / D0_B0B - 1) * 100
        d0_typ_pct = float(F(1, 1 - F(1, e_add)) - 1) * 100
        print(f"  {name}: 1/e={float(F(1,e_add)):.5f} | max alpha drop at (2,1) <= {rel_alpha_max_drop:.2f}% | D0 inc: typ~+{d0_typ_pct:.2f}%, UB=+{d0_ub_pct:.2f}%")

if __name__ == "__main__":
    main()
