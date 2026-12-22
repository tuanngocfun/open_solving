#!/usr/bin/env python3
"""Track A: Rigorous all-8-anchor Bonferroni-2 bound + exact verification on B0b."""
from collections import Counter
from fractions import Fraction as F
import itertools

P = (5, 7, 13, 17, 19, 37, 73, 97)
M = 144

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def exponent_bucket_kernel(q, x, y):
    lo, hi = x; l2, h2 = y
    if hi is not None and h2 is not None:
        return sum((F(1, q ** max(a, b)) for a in range(lo, hi + 1) for b in range(l2, h2 + 1)), F(0))
    if hi is None and h2 is None:
        require(lo == l2, "unequal infinite lower limits")
        t = F(1, q)
        return t ** lo * (1 + t) / (1 - t) ** 2
    if hi is None:
        return exponent_bucket_kernel(q, y, x)
    require(hi < l2, "overlapping buckets")
    return (hi - lo + 1) * F(1, q ** l2) / (1 - F(1, q))

def compute_C_eff_from_table(alpha_table, D0):
    def mult(a, b):
        return int(a >= 1 and not (a >= 3 and b >= 1)) + int((a >= 2 and b >= 1) or (a == b == 0))
    a_buckets = ((0, 0), (1, 1), (2, 2), (3, 3), (4, None))
    b_buckets = ((0, 0), (1, 1), (2, None))
    A_ker = [[exponent_bucket_kernel(2, x, y) for y in a_buckets] for x in a_buckets]
    B_ker = [[exponent_bucket_kernel(3, x, y) for y in b_buckets] for x in b_buckets]
    raw = F(0)
    total = F(0)
    for ia, xa in enumerate(a_buckets):
        for ic, xc in enumerate(a_buckets):
            max_a = min(4, max(xa[0], xc[0]))
            for ib, xb in enumerate(b_buckets):
                for id_, xd in enumerate(b_buckets):
                    max_b = min(2, max(xb[0], xd[0]))
                    m = mult(xa[0], xb[0]) * mult(xc[0], xd[0])
                    if m == 0:
                        continue
                    w = m * A_ker[ia][ic] * B_ker[ib][id_]
                    raw += w
                    cap_val = alpha_table[(max_a, max_b)] * D0
                    if max_a == 0 and max_b == 0:
                        total += F(m) * min(F(1), cap_val)
                    elif max_a == 1 and max_b == 0:
                        total += F(m) * min(F(1), cap_val * F(1, 2))
                    else:
                        total += w * cap_val
    require(raw == F(63, 4), f"raw mismatch: {raw}")
    return total

def main():
    D0 = F(5184, 2257)
    anchor_info = {
        5:  (4,  2, 0, (1, 3),   (0, 0)),
        7:  (6,  1, 1, (0, 1),   (2, 1)),
        13: (12, 2, 1, (1, 0),   (1, 1)),
        17: (16, 4, 0, (14, 1),  (0, 0)),
        19: (18, 1, 2, (1, 1),   (1, 4)),
        37: (36, 2, 2, (1, 2),   (1, 8)),
        73: (36, 2, 2, (0, 3),   (4, 3)),
        97: (48, 4, 1, (1, 3),   (2, 2)),
    }

    def det2_mod(a, b, c, d, p):
        return (a * d - b * c) % p != 0

    def is_surjective_on_line(p, A, d2, B, d3):
        e, a, b, g2, g3 = anchor_info[p]
        ok2 = (a == 0) or (A == 0) or det2_mod(g2[0], g2[1], d2[0], d2[1], 2)
        ok3 = (b == 0) or (B == 0) or det2_mod(g3[0], g3[1], d3[0], d3[1], 3)
        return ok2 and ok3

    def max_pair_frac(m_base, prime, gA, oA, gB, oB, L_mod, dL):
        pts = []
        for k in range(m_base):
            for l in range(m_base):
                if L_mod == 1 or (dL[0] * k + dL[1] * l) % L_mod == 0:
                    pts.append((k, l))
        mA = prime ** oA
        mB = prime ** oB
        cnt = Counter()
        for k, l in pts:
            x = (gA[0] * k + gA[1] * l) % mA if mA > 1 else 0
            y = (gB[0] * k + gB[1] * l) % mB if mB > 1 else 0
            cnt[(x, y)] += 1
        return F(max(cnt.values()), len(pts))

    def pair_ov(p, q, A, d2, B, d3):
        _, ap, bp, gp2, gp3 = anchor_info[p]
        _, aq, bq, gq2, gq3 = anchor_info[q]
        return (max_pair_frac(16, 2, gp2, ap, gq2, aq, 2 ** A, d2) *
                max_pair_frac(9, 3, gp3, bp, gq3, bq, 3 ** B, d3))

    def single_lb(p, A, d2, B, d3):
        """Guaranteed minimum fraction of L hit by anchor p (0 if not surjective)."""
        if is_surjective_on_line(p, A, d2, B, d3):
            return F(1, anchor_info[p][0])
        return F(0)

    print("=== Track A1: 100% Rigorous All-8-Anchor Bonferroni-2 Bound alpha_bonf2[(A, B)] ===")
    print(f"{'(A,B)':>6} | {'w_d2':>6} {'w_d3':>6} | {'alpha_bonf2':>14} {'float':>10} {'alpha*D0':>10} | {'best subset Q'}")
    print("-" * 92)
    alpha_bonf2 = {}
    for A in range(5):
        d2_list = [(0, 0)] if A == 0 else [(1, 0), (0, 1), (1, 1)]
        for B in range(3):
            d3_list = [(0, 0)] if B == 0 else [(1, 0), (0, 1), (1, 1), (1, 2)]
            worst_alpha = F(0)
            worst_info = None
            for d2 in d2_list:
                for d3 in d3_list:
                    surj = [p for p in P if is_surjective_on_line(p, A, d2, B, d3)]
                    # Exact pair overlaps among surj
                    ov = {}
                    for i in range(len(surj)):
                        for j in range(i + 1, len(surj)):
                            ov[(surj[i], surj[j])] = pair_ov(surj[i], surj[j], A, d2, B, d3)
                    best_lb = F(0)
                    best_Q = ()
                    for r in range(1, len(surj) + 1):
                        for Q in itertools.combinations(surj, r):
                            s = sum(F(1, anchor_info[p][0]) for p in Q)
                            p_sum = F(0)
                            for i in range(len(Q)):
                                for j in range(i + 1, len(Q)):
                                    p_sum += ov[(Q[i], Q[j])]
                            lb = s - p_sum
                            if lb > best_lb:
                                best_lb = lb
                                best_Q = Q
                    alpha = F(1) - best_lb
                    if alpha > worst_alpha:
                        worst_alpha = alpha
                        worst_info = (d2, d3, best_Q)
            alpha_bonf2[(A, B)] = worst_alpha
            d2w, d3w, Qw = worst_info
            # Sanity check: for (0,0), alpha MUST be >= 9028/20736 = 2257/5184
            if (A, B) == (0, 0):
                require(worst_alpha >= F(2257, 5184), "impossible lower bound!")
            print(f"{str((A,B)):>6} | {str(d2w):>6} {str(d3w):>6} | {str(worst_alpha):>14} {float(worst_alpha):>10.6f} {float(worst_alpha*D0):>10.6f} | {Qw}")

    c_bonf2 = compute_C_eff_from_table(alpha_bonf2, D0)
    c_codex = F(73423, 2257)
    print(f"\nC_eff(Bonferroni-2, ALL 8 anchors) = {c_bonf2} = {float(c_bonf2):.10f}")
    print(f"Reduction vs Codex (63/4)*D0 = {float(F(63,4)*D0):.6f}: {(1 - float(c_bonf2 / (F(63,4)*D0)))*100:.2f}%")
    print(f"Reduction vs Codex C_eff = {float(c_codex):.6f}: {(1 - float(c_bonf2 / c_codex))*100:.2f}%")

if __name__ == "__main__":
    main()
