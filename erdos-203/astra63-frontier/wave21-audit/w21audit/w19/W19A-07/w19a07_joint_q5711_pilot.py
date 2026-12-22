#!/usr/bin/env python3
"""Wave 19A-07: Joint q=5,7,11 Triple-Block Feasibility Pilot (Exact Rational / Integer).

Tests Codex's recommended question from Section F.2:
Does merging q=11 into a Joint q=5,7,11 block
  B = (Z/5^a Z)^2 x (Z/7^b Z)^2 x (Z/11^c Z)^2
(single cap D = 1/(1-delta) and downstream factor F_5711(D) = 1 + D*(L5*L7*L11 - 1))
strictly beat Joint(5,7) + Separate(11)
  (0.193780 + 0.120470 = 0.314250 pilot / 0.463935 + 0.125104 = 0.589039 cert)?

Zero bare asserts. All certified upper bounds use exact fractions.Fraction or
directed integer ceiling rounding at scale S = 10^24. Floats are display-only.
"""
import json
import random
import sys
from fractions import Fraction as F
from pathlib import Path
from time import perf_counter

W15B03_DIR = "/working_dir/c_f1747e554a7d588a/wave16_workspace/w15_master/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
RHO_PATH = Path("/working_dir/c_f1747e554a7d588a/wave18_council/rho_table.json")
W17A04_PATH = Path("/working_dir/c_f1747e554a7d588a/wave17_pkg/03_cardinality_free_wave17/w17a04_head_results.json")
W18A05_PATH = Path("/working_dir/c_f1747e554a7d588a/wave18_pkg/02_division2_explorations/w18a05_joint_q57_results.json")
OUT_JSON = Path("/working_dir/c_2d17bd051256a9f5/w19a07_joint_q5711_results.json")

sys.path.insert(0, W15B03_DIR)
import w15b03_affine_intersections as aff

S_INT = 10 ** 24
S_TAIL = 10 ** 18
N_CUT = 10 ** 6
D0 = F(5184, 2257)
MIN_SB = 9028  # 2257 * 4 out of 144^2 = 20736

# Exact {2,3}-part geometric sum over valid (a,b,i) branches:
#   i=1: (a>=1, b=0) -> (1/2)/(1-1/2) * 1 = 1
#        (a in {1,2}, b>=1) -> (1/2+1/4) * (1/3)/(1-1/3) = 3/8
#   i=2: (a>=2, b>=1) -> (1/4)/(1-1/2) * (1/3)/(1-1/3) = 1/4
#        (a=0, b=0) -> 1
SUM_23_I1 = F(1) + (F(1, 2) + F(1, 4)) * F(1, 2)
SUM_23_I2 = F(1, 2) * F(1, 2) + F(1)
SUM_23 = SUM_23_I1 + SUM_23_I2  # 21/8
RAW_SHAPE_57 = SUM_23 * (F(5, 4) * F(7, 6) - 1)                # 77/64
RAW_SHAPE_5711 = SUM_23 * (F(5, 4) * F(7, 6) * F(11, 10) - 1)  # 203/128

L5 = 1 + F(3 * 5 - 1, 4 ** 2)     # 15/8
L7 = 1 + F(3 * 7 - 1, 6 ** 2)     # 14/9
L11 = 1 + F(3 * 11 - 1, 10 ** 2)  # 33/25
L5L7 = L5 * L7                    # 35/12
L5L7L11 = L5 * L7 * L11           # 77/20


def need(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def cdiv(a, b):
    return (a + b - 1) // b


def f_to_ceil_scaled(x, scale=S_INT):
    return cdiv(x.numerator * scale, x.denominator)


def is_prime(n):
    if n < 2:
        return False
    if n < 4:
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    i = 5
    while i * i <= n:
        if n % i == 0 or n % (i + 2) == 0:
            return False
        i += 6
    return True


def fac_235711(e):
    v = {}
    n = e
    for r in (2, 3, 5, 7, 11):
        while n % r == 0:
            v[r] = v.get(r, 0) + 1
            n //= r
    return v, n


def order_ok(p, e, v):
    if not is_prime(p):
        return False
    if pow(2, e, p) != 1 or pow(3, e, p) != 1:
        return False
    for r in v:
        if pow(2, e // r, p) == 1 and pow(3, e // r, p) == 1:
            return False
    return True


def grad_r(p, e, r, k_max):
    k = 0
    t = e
    while t % r == 0 and k < k_max:
        t //= r
        k += 1
    if k == 0:
        return (1, 0, 0)
    m = r ** k
    a = pow(2, e // m, p)
    b = pow(3, e // m, p)
    if pow(a, r ** (k - 1), p) != 1:
        cur = 1
        for j in range(m):
            if cur == b:
                return (m, 1, j)
            cur = (cur * a) % p
        raise RuntimeError(f"discrete log failed for p={p}, r={r}")
    cur = 1
    for j in range(m):
        if cur == a:
            return (m, j, 1)
        cur = (cur * b) % p
    raise RuntimeError(f"discrete log failed for p={p}, r={r}")


def scarf(mu, s, delta, U=F(1)):
    """Exact rational nonnegative Scarf bound (matches Wave 18 new_math_checks.py)."""
    if not (0 < delta < 1 and mu >= 0 and s >= 0):
        raise ValueError("invalid scarf parameters")
    if not mu or not s:
        return F(0)
    v = s / (4 * delta) if mu >= s / (2 * delta) else mu - delta * mu * mu / s
    if U is not None:
        if U <= delta:
            return F(0)
        v = min(v, (1 - delta / U) * mu, U - delta)
        if delta >= U / 2:
            v = min(v, s * (U - delta) / (U * U))
    return v / (1 - delta)


def min_inter_1p_frac(g1, g2, r):
    """Exact minimum possible uniform intersection fraction in (Z/r^max)^2 over all offsets."""
    m1, u1, v1 = g1
    m2, u2, v2 = g2
    if m1 == 1:
        return F(1, m2)
    if m2 == 1:
        return F(1, m1)
    if (u1 * v2 - u2 * v1) % r != 0:
        return F(1, m1 * m2)
    return F(0)


def hunter_mst_exact(items, min_inter_fn):
    """Exact rational Hunter-Worsley bound: min(1, sum P(A_i) - weight(MST))."""
    if not items:
        return F(0)
    m = len(items)
    total = sum((it[0] for it in items), F(0))
    if m == 1:
        return min(F(1), total)
    in_tree = [False] * m
    best = [F(0)] * m
    in_tree[0] = True
    for j in range(1, m):
        best[j] = min_inter_fn(items[0], items[j])
    mst_w = F(0)
    for _ in range(m - 1):
        u = -1
        bw = F(-1)
        for j in range(m):
            if not in_tree[j] and best[j] > bw:
                bw = best[j]
                u = j
        in_tree[u] = True
        mst_w += bw
        for j in range(m):
            if not in_tree[j]:
                w = min_inter_fn(items[u], items[j])
                if w > best[j]:
                    best[j] = w
    return min(F(1), total - mst_w)


def enumerate_q5711(cutoff=N_CUT):
    """Enumerate all genuine q in {5, 7, 11} stage rows with e <= cutoff."""
    # Generate all 2^a * 3^b * 5^c * 7^d * 11^f <= cutoff directly (much faster than scanning 1..10^6)
    es = []
    p2 = 1
    while p2 <= cutoff:
        p3 = p2
        while p3 <= cutoff:
            p5 = p3
            while p5 <= cutoff:
                p7 = p5
                while p7 <= cutoff:
                    p11 = p7
                    while p11 <= cutoff:
                        if (p11 % 5 == 0) or (p11 % 7 == 0) or (p11 % 11 == 0):
                            es.append(p11)
                        p11 *= 11
                    p7 *= 7
                p5 *= 5
            p3 *= 3
        p2 *= 2
    es.sort()

    rows = []
    good = []
    for e in es:
        v, rem = fac_235711(e)
        if rem != 1:
            continue
        a, b = v.get(2, 0), v.get(3, 0)
        for i in (1, 2):
            if (i == 1 and a >= 1 and not (a >= 3 and b >= 1)) or (
                i == 2 and ((a >= 2 and b >= 1) or (a == 0 and b == 0))
            ):
                rows.append((e, i, v))
                p = i * e + 1
                if order_ok(p, e, v):
                    g2 = aff.normalize_grad(aff.get_gradient(p, e, 2, 4))
                    g3 = aff.normalize_grad(aff.get_gradient(p, e, 3, 2))
                    g5 = grad_r(p, e, 5, 8)    # 5^8 = 390,625 <= 10^6 < 5^9
                    g7 = grad_r(p, e, 7, 7)    # 7^7 = 823,543 <= 10^6 < 7^8
                    g11 = grad_r(p, e, 11, 5)  # 11^5 = 161,051 <= 10^6 < 11^6
                    good.append((
                        p, e, i, a, b,
                        v.get(5, 0), v.get(7, 0), v.get(11, 0),
                        g2, g3, g5, g7, g11,
                    ))
    good_set = {(g[1], g[2]) for g in good}
    tail = RAW_SHAPE_5711 - F(sum(S_TAIL // e for e, i, _ in rows), S_TAIL)
    repaired = RAW_SHAPE_5711 - F(sum(S_TAIL // e for e, i, _ in rows if (e, i) not in good_set), S_TAIL)
    return rows, good, tail, repaired


def compute_exact_fibrewise_moments(good, tail, rho_map):
    """Exact rational M1 and S=10^24 ceiling-rounded M2 valid for ALL (t_B, t_23, t_5711)."""
    h2c, h3c, ac = {}, {}, {}

    def get_h2(k2, g2a, g2b):
        if k2 not in h2c:
            h2c[k2] = aff.kernel_points(16, g2a, g2b)
        return h2c[k2]

    def get_h3(k3, g3a, g3b):
        if k3 not in h3c:
            h3c[k3] = aff.kernel_points(9, g3a, g3b)
        return h3c[k3]

    def get_ah(k2, k3, p2, p3):
        hk = (k2, k3)
        if hk not in ac:
            ac[hk] = aff.compute_exact_alpha_for_H(p2, p3)
        return ac[hk]

    m1_raw = F(0)
    m1_rho = F(0)
    m1_aff = F(0)
    m1_rest_aff = F(0)
    m2_diag_hi = 0
    m2_off_hi = 0
    m2_raw_diag = F(0)
    m2_raw_off_hi = 0

    n = len(good)
    for i in range(n):
        pi, ei, ii, ai, bi, ci, di, fi, g2i, g3i, _, _, _ = good[i]
        w_den_i = (5 ** ci) * (7 ** di) * (11 ** fi)
        wi = F(1, w_den_i)
        den23_i = (2 ** ai) * (3 ** bi)
        m1_raw += F(1, ei)
        m1_rho += rho_map[(min(ai, 4), min(bi, 2))] / ei
        m2_raw_diag += (wi * wi) / den23_i

        k2d = (g2i, (1, 0, 0)) if g2i <= (1, 0, 0) else ((1, 0, 0), g2i)
        k3d = (g3i, (1, 0, 0)) if g3i <= (1, 0, 0) else ((1, 0, 0), g3i)
        p2d = get_h2(k2d, g2i, (1, 0, 0))
        p3d = get_h3(k3d, g3i, (1, 0, 0))
        ahd = get_ah(k2d, k3d, p2d, p3d)
        fac_d = min(ahd * D0, rho_map[(min(ai, 4), min(bi, 2))])
        e_i = fac_d / den23_i
        m1_aff += wi * e_i
        if ai > 4 or bi > 2:
            m1_rest_aff += wi * e_i
        m2_diag_hi += f_to_ceil_scaled((wi * wi) * e_i)

        for j in range(i + 1, n):
            pj, ej, ij, aj, bj, cj, dj, fj, g2j, g3j, _, _, _ = good[j]
            ma = ai if ai >= aj else aj
            mb = bi if bi >= bj else bj
            k2 = (g2i, g2j) if g2i <= g2j else (g2j, g2i)
            k3 = (g3i, g3j) if g3i <= g3j else (g3j, g3i)
            p2 = get_h2(k2, g2i, g2j)
            p3 = get_h3(k3, g3i, g3j)
            ah = get_ah(k2, k3, p2, p3)
            res23 = (2 ** (ma - 4 if ma > 4 else 0)) * (3 ** (mb - 2 if mb > 2 else 0))
            den_t = 256 * 81 * res23
            w_pair_den = (5 ** (ci + cj)) * (7 ** (di + dj)) * (11 ** (fi + fj))

            raw_pair_num = 2 * len(p2) * len(p3)
            raw_pair_den = den_t * w_pair_den
            m2_raw_off_hi += cdiv(raw_pair_num * S_INT, raw_pair_den)

            a_fac = ah * D0
            num_pair = 2 * a_fac.numerator * len(p2) * len(p3)
            den_pair = a_fac.denominator * den_t * w_pair_den
            m2_off_hi += cdiv(num_pair * S_INT, den_pair)

    m1_raw_tot = m1_raw + tail
    m1_rho_tot = m1_rho + tail * D0
    m1_aff_tot = m1_aff + tail * D0
    m1_rest_aff_tot = m1_rest_aff + tail * D0

    t_d0 = tail * D0
    m2_tot_hi = F(m2_diag_hi + m2_off_hi, S_INT) + 2 * t_d0
    m2_raw_tot_hi = m2_raw_diag + F(m2_raw_off_hi, S_INT) + 2 * tail

    return {
        "m1_raw_tot": m1_raw_tot,
        "m1_rho_tot": m1_rho_tot,
        "m1_aff_tot": m1_aff_tot,
        "m1_rest_aff_tot": m1_rest_aff_tot,
        "m2_diag_hi": F(m2_diag_hi, S_INT),
        "m2_off_hi": F(m2_off_hi, S_INT),
        "m2_tot_hi": m2_tot_hi,
        "m2_raw_tot_hi": m2_raw_tot_hi,
        "unique_H2_H3_solved": len(ac),
    }


def eval_hunter_fibre_exact(head_ab, t2s, t3s, memo=None):
    """Exact rational Hunter-MST + CRT product alpha_head(x) for all 20,736 x in (Z/144Z)^2."""
    if memo is None:
        memo = {}
    by2 = [[] for _ in range(256)]
    for idx, g in enumerate(head_ab):
        m2, u2, v2 = g[8]
        t2 = t2s[idx]
        if m2 == 1:
            for z in range(256):
                by2[z].append(idx)
        else:
            for k in range(16):
                for l in range(16):
                    if (u2 * k + v2 * l) % m2 == t2:
                        by2[k * 16 + l].append(idx)
    by3 = [[] for _ in range(81)]
    for idx, g in enumerate(head_ab):
        m3, u3, v3 = g[9]
        t3 = t3s[idx]
        if m3 == 1:
            for z in range(81):
                by3[z].append(idx)
        else:
            for k in range(9):
                for l in range(9):
                    if (u3 * k + v3 * l) % m3 == t3:
                        by3[k * 9 + l].append(idx)

    # Pre-split indices by pure-5, pure-7, pure-11, and mixed (>=2 primes in {5,7,11})
    is_p5 = [g[5] > 0 and g[6] == 0 and g[7] == 0 for g in head_ab]
    is_p7 = [g[5] == 0 and g[6] > 0 and g[7] == 0 for g in head_ab]
    is_p11 = [g[5] == 0 and g[6] == 0 and g[7] > 0 for g in head_ab]

    w5_only = [F(1, g[10][0]) for g in head_ab]
    w7_only = [F(1, g[11][0]) for g in head_ab]
    w11_only = [F(1, g[12][0]) for g in head_ab]
    wm_only = [F(1, g[10][0] * g[11][0] * g[12][0]) for g in head_ab]

    vals = []
    for z2 in range(256):
        s2 = set(by2[z2])
        for z3 in range(81):
            key = tuple(idx for idx in by3[z3] if idx in s2)
            v = memo.get(key)
            if v is None:
                i5 = [(w5_only[i], head_ab[i][10]) for i in key if is_p5[i]]
                i7 = [(w7_only[i], head_ab[i][11]) for i in key if is_p7[i]]
                i11 = [(w11_only[i], head_ab[i][12]) for i in key if is_p11[i]]
                im = [
                    (wm_only[i], head_ab[i][10], head_ab[i][11], head_ab[i][12])
                    for i in key if not is_p5[i] and not is_p7[i] and not is_p11[i]
                ]
                a5 = hunter_mst_exact(i5, lambda x, y: min_inter_1p_frac(x[1], y[1], 5))
                a7 = hunter_mst_exact(i7, lambda x, y: min_inter_1p_frac(x[1], y[1], 7))
                a11 = hunter_mst_exact(i11, lambda x, y: min_inter_1p_frac(x[1], y[1], 11))
                a5711 = 1 - (1 - a5) * (1 - a7) * (1 - a11)
                am = hunter_mst_exact(
                    im,
                    lambda x, y: (
                        min_inter_1p_frac(x[1], y[1], 5)
                        * min_inter_1p_frac(x[2], y[2], 7)
                        * min_inter_1p_frac(x[3], y[3], 11)
                    ),
                )
                v = min(F(1), a5711 + am)
                memo[key] = v
            vals.append(v)
    return vals


def charge_from_vals(vals, D):
    total_all = F(0)
    fvals = []
    for a in vals:
        c = 1 - D * (1 - a)
        if c < 0:
            c = F(0)
        total_all += c
        fvals.append(c)
    fvals.sort(reverse=True)
    mean_all = total_all / len(vals)
    top_mean = sum(fvals[:MIN_SB], F(0)) / MIN_SB
    return mean_all, top_mean


def main():
    t0 = perf_counter()
    # Algebraic sanity checks on shape masses
    need(SUM_23 == F(21, 8), f"expected SUM_23=21/8, got {SUM_23}")
    need(RAW_SHAPE_57 == F(77, 64), f"expected RAW_SHAPE_57=77/64, got {RAW_SHAPE_57}")
    need(RAW_SHAPE_5711 == F(203, 128), f"expected RAW_SHAPE_5711=203/128, got {RAW_SHAPE_5711}")
    need(L11 == F(33, 25), f"expected L11=33/25, got {L11}")
    need(L5L7L11 == F(77, 20), f"expected L5L7L11=77/20, got {L5L7L11}")

    rho_j = json.loads(RHO_PATH.read_text())
    rho_map = {(v["A"], v["B"]): F(v["rho_exact"]) for v in rho_j["buckets"].values()}
    w17_j = json.loads(W17A04_PATH.read_text())
    w18_j = json.loads(W18A05_PATH.read_text())

    # 1. Enumeration for q in {5, 7, 11}
    rows, good, tail, repaired = enumerate_q5711(N_CUT)
    rows_57 = [r for r in rows if r[0] % 11 != 0]
    good_57 = [g for g in good if g[7] == 0]
    need(len(rows_57) == 1089, f"q57 cross-check failed: expected 1089 candidates, got {len(rows_57)}")
    need(len(good_57) == 228, f"q57 cross-check failed: expected 228 genuine, got {len(good_57)}")

    head_ab = [g for g in good if g[3] <= 4 and g[4] <= 2]
    rest_ab = [g for g in good if g[3] > 4 or g[4] > 2]
    rest_unw = sum((F(1, g[1]) for g in rest_ab), F(0)) + tail
    pure5_cnt = sum(1 for g in good if g[5] > 0 and g[6] == 0 and g[7] == 0)
    pure7_cnt = sum(1 for g in good if g[5] == 0 and g[6] > 0 and g[7] == 0)
    pure11_cnt = sum(1 for g in good if g[5] == 0 and g[6] == 0 and g[7] > 0)
    mixed_cnt = len(good) - pure5_cnt - pure7_cnt - pure11_cnt
    mixed_head_cnt = sum(1 for g in head_ab if (g[5] > 0) + (g[6] > 0) + (g[7] > 0) >= 2)

    print(f"=== PART 1: EXACT ENUMERATION q in {{5,7,11}} (e <= {N_CUT:,}) [{perf_counter()-t0:.2f}s] ===")
    print(f"  SUM_23 = {SUM_23} | RAW_SHAPE_5711 = {RAW_SHAPE_5711} = {float(RAW_SHAPE_5711):.15f}")
    print(f"  q57 cross-check    : {len(rows_57)} candidates, {len(good_57)} genuine (matches w18a05)")
    print(f"  Candidate branches : {len(rows)}")
    print(f"  Genuine rows       : {len(good)} (pure5={pure5_cnt}, pure7={pure7_cnt}, pure11={pure11_cnt}, mixed={mixed_cnt})")
    print(f"  head_ab (a<=4,b<=2): {len(head_ab)} rows (mixed_head={mixed_head_cnt}) | rest_ab: {len(rest_ab)} rows")
    print(f"  Omitted shape tail : {tail} = {float(tail):.15f}")
    print(f"  Base-weighted tail : {float(tail * D0):.15f}")
    print(f"  Repaired gen. mass : {repaired} = {float(repaired):.15f}")
    print(f"  rest_unw (+tail)   : {float(rest_unw):.10f}")

    # 2. Baselines: Joint(5,7) + Separate(11)
    unif_entry = next(x for x in w17_j["schedule_sweep_dmax5000"] if "Uniform" in x["name"])
    aggr_entry = next(x for x in w17_j["schedule_sweep_dmax5000"] if "Aggressive" in x["name"])
    maxh_entry = next(x for x in w17_j["schedule_sweep_dmax5000"] if "Max-head" in x["name"])
    sep11_unif = unif_entry["per_q"]["11"]      # delta=0.15, D=20/17
    sep11_aggr = aggr_entry["per_q"]["11"]      # delta=0.22, D=50/39
    sep11_maxh = maxh_entry["per_q"]["11"]      # delta=0.30, D=10/7

    j57_cert_d50 = next(r for r in w18_j["certified_all_offset_scarf_table"] if r["delta"] == "1/2")
    j57_pilot_d50 = next(r for r in w18_j["hunter_crt_pilot_t2_t3_zero"]["table"] if r["delta"] == "1/2")
    j57_cert = j57_cert_d50["scarf_certified_all_offsets_f"]
    j57_pilot = j57_pilot_d50["top9028_plus_D_rest_aff_f"]
    j57_F57 = F(j57_cert_d50["F57_downstream"])  # 29/6 at delta=0.50 (D=2)

    D11_unif = F(20, 17)
    D11_aggr = F(50, 39)
    D11_maxh = F(10, 7)
    F11_unif = 1 + D11_unif * (L11 - 1)
    F11_aggr = 1 + D11_aggr * (L11 - 1)
    F11_maxh = 1 + D11_maxh * (L11 - 1)

    baseline_pilot_aggr = j57_pilot + sep11_aggr  # 0.193780 + 0.120470 = 0.314250
    baseline_cert_unif = j57_cert + sep11_unif    # 0.463935 + 0.125104 = 0.589039
    baseline_cert_aggr = j57_cert + sep11_aggr    # 0.463935 + 0.120470 = 0.584405
    F_split_unif = j57_F57 * F11_unif
    F_split_aggr = j57_F57 * F11_aggr
    F_split_maxh = j57_F57 * F11_maxh

    print("\n=== BASELINES: Joint(5,7) [delta=0.50, D=2] + Separate(11) ===")
    print(f"  Joint(5,7) cert + Sep11(0.15) : {baseline_cert_unif:.6f} | F57*F11 = {float(F_split_unif):.6f}")
    print(f"  Joint(5,7) cert + Sep11(0.22) : {baseline_cert_aggr:.6f} | F57*F11 = {float(F_split_aggr):.6f}")
    print(f"  Joint(5,7) pilot+ Sep11(0.22) : {baseline_pilot_aggr:.6f} | F57*F11 = {float(F_split_aggr):.6f}")
    print(f"  Joint(5,7) pilot+ Sep11(0.30) : {j57_pilot + sep11_maxh:.6f} | F57*F11 = {float(F_split_maxh):.6f}")

    # 3. Exact all-offset fibrewise moments + Scarf bound
    t1 = perf_counter()
    mom = compute_exact_fibrewise_moments(good, tail, rho_map)
    print(f"\n=== PART 2: ALL-OFFSET FIBREWISE MOMENTS [{perf_counter()-t1:.2f}s] ===")
    print(f"  Unique (H2, H3) solved : {mom['unique_H2_H3_solved']}")
    print(f"  M1_raw (+tail)         : {float(mom['m1_raw_tot']):.10f}")
    print(f"  M1_rho (+D0*tail)      : {float(mom['m1_rho_tot']):.10f}")
    print(f"  M1_aff (+D0*tail)      : {float(mom['m1_aff_tot']):.10f}")
    print(f"  M1_rest_aff (+D0*tail) : {float(mom['m1_rest_aff_tot']):.10f}")
    print(f"  M2_diag_hi             : {float(mom['m2_diag_hi']):.10f}")
    print(f"  M2_off_hi              : {float(mom['m2_off_hi']):.10f}")
    print(f"  M2_tot_hi (+2*D0*tail) : {float(mom['m2_tot_hi']):.10f}")
    print(f"  M2_raw_tot_hi (no B0b) : {float(mom['m2_raw_tot_hi']):.10f}")

    deltas = [F(d, 100) for d in (15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70)]
    print(f"\n  {'delta':>5s} | {'D':>7s} | {'Scarf_cert':>10s} | {'F_5711(D)':>9s} | {'vs 0.5890':>9s} | {'vs F_split_a':>12s}")
    print("  " + "-" * 66)
    scarf_table = []
    for d in deltas:
        D = F(1, 1 - d)
        c_cert = scarf(mom["m1_aff_tot"], mom["m2_tot_hi"], d, F(1))
        c_raw = scarf(mom["m1_raw_tot"], mom["m2_raw_tot_hi"], d, F(1))
        f5711 = 1 + D * (L5L7L11 - 1)
        print(
            f"  {float(d):5.2f} | {float(D):7.4f} | {float(c_cert):10.6f} | {float(f5711):9.4f} | "
            f"{(float(c_cert)/baseline_cert_unif - 1)*100:+8.2f}% | {(float(f5711)/float(F_split_aggr) - 1)*100:+11.2f}%"
        )
        scarf_table.append({
            "delta": str(d),
            "D": str(D),
            "D_f": float(D),
            "scarf_certified_all_offsets": str(c_cert),
            "scarf_certified_all_offsets_f": float(c_cert),
            "scarf_raw_no_b0b_f": float(c_raw),
            "F5711_downstream": str(f5711),
            "F5711_downstream_f": float(f5711),
            "beats_cert_unif_0589039": bool(float(c_cert) < baseline_cert_unif),
            "beats_cert_aggr_0584405": bool(float(c_cert) < baseline_cert_aggr),
            "beats_F_split_aggr": bool(f5711 < F_split_aggr),
        })

    # 4. Exact Hunter-MST + CRT pilot at concurrent t2=t3=0
    t2 = perf_counter()
    memo = {}
    vals_zero = eval_hunter_fibre_exact(head_ab, [0] * len(head_ab), [0] * len(head_ab), memo=memo)
    mean_a_head = sum(vals_zero, F(0)) / len(vals_zero)
    vals_zero_sorted = sorted(vals_zero, reverse=True)
    top_a_head = sum(vals_zero_sorted[:MIN_SB], F(0)) / MIN_SB
    print(f"\n=== PART 3: EXACT HUNTER-MST + CRT PILOT AT t2=t3=0 [{perf_counter()-t2:.2f}s] ===")
    print(f"  mean(alpha_head) on (Z/144Z)^2     : {float(mean_a_head):.6f}")
    print(f"  top-9028 mean(alpha_head)          : {float(top_a_head):.6f}")
    print(f"  Unique active-set patterns solved  : {len(memo)}")
    print(f"  rigorous rest E_SB[alpha_rest]     : {float(mom['m1_rest_aff_tot']):.6f}")
    print(f"  pointwise rest_unw (a>4|b>2 + tail): {float(rest_unw):.6f}")
    print(f"\n  {'delta':>5s} | {'D':>7s} | {'mean_all':>8s} | {'top9028':>8s} | {'+D*rest':>8s} | {'+ptw_rest':>9s} | {'F_5711':>7s} | {'vs 0.3143':>9s}")
    print("  " + "-" * 80)
    hunter_table = []
    vals_ptw = [min(F(1), a + rest_unw) for a in vals_zero]
    for d in deltas:
        D = F(1, 1 - d)
        m_all, t_head = charge_from_vals(vals_zero, D)
        t_rig_rest = min(F(1), t_head + D * mom["m1_rest_aff_tot"])
        _, t_ptw = charge_from_vals(vals_ptw, D)
        f5711 = 1 + D * (L5L7L11 - 1)
        print(
            f"  {float(d):5.2f} | {float(D):7.4f} | {float(m_all):8.6f} | {float(t_head):8.6f} | "
            f"{float(t_rig_rest):8.6f} | {float(t_ptw):9.6f} | {float(f5711):7.4f} | "
            f"{(float(t_rig_rest)/baseline_pilot_aggr - 1)*100:+8.2f}%"
        )
        hunter_table.append({
            "delta": str(d),
            "D": str(D),
            "D_f": float(D),
            "mean_all_head_f": float(m_all),
            "top9028_head_exact": str(t_head),
            "top9028_head_f": float(t_head),
            "top9028_plus_D_rest_aff_exact": str(t_rig_rest),
            "top9028_plus_D_rest_aff_f": float(t_rig_rest),
            "top9028_plus_ptw_rest_unw_f": float(t_ptw),
            "F5711_downstream_f": float(f5711),
            "rig_rest_beats_pilot_0314250": bool(float(t_rig_rest) < baseline_pilot_aggr),
            "rig_rest_beats_F_split_aggr": bool(f5711 < F_split_aggr),
        })

    # 5. Concurrence sensitivity check: 10 deterministic random (t2, t3) trials at delta = 0.50 (D=2)
    rng = random.Random(20261222)
    D_check = F(2)
    rand_trials = []
    for trial in range(10):
        t2s = [rng.randrange(g[8][0]) for g in head_ab]
        t3s = [rng.randrange(g[9][0]) for g in head_ab]
        vs = eval_hunter_fibre_exact(head_ab, t2s, t3s, memo=memo)
        ma, ta = charge_from_vals(vs, D_check)
        rand_trials.append({"trial": trial, "mean_all_f": float(ma), "top9028_f": float(ta)})
    max_rand_top = max(r["top9028_f"] for r in rand_trials)
    min_rand_top = min(r["top9028_f"] for r in rand_trials)
    d50_hunter = next(r for r in hunter_table if r["delta"] == "1/2")
    print(f"\n=== PART 4: CONCURRENCE SENSITIVITY CHECK (10 random (t2,t3) at delta=0.50) ===")
    print(f"  Concurrent t2=t3=0 top9028 : {d50_hunter['top9028_head_f']:.6f}")
    print(f"  Random trials top9028 range: [{min_rand_top:.6f}, {max_rand_top:.6f}]")

    best_scarf_row = min(scarf_table, key=lambda r: F(r["scarf_certified_all_offsets"]))
    best_pilot_row = min(hunter_table, key=lambda r: F(r["top9028_plus_D_rest_aff_exact"]))
    any_cert_strict_win = any(
        r["beats_cert_unif_0589039"] and r["beats_F_split_aggr"] for r in scarf_table
    )
    any_pilot_strict_win = any(
        r["rig_rest_beats_pilot_0314250"] and r["rig_rest_beats_F_split_aggr"] for r in hunter_table
    )

    out = {
        "task": "Wave 19A-07 Joint q=5,7,11 Triple-Block Feasibility Pilot",
        "cutoff_e": N_CUT,
        "scale_S_int": str(S_INT),
        "scale_S_tail": str(S_TAIL),
        "D0": str(D0),
        "L5": str(L5),
        "L7": str(L7),
        "L11": str(L11),
        "L5L7": str(L5L7),
        "L5L7L11": str(L5L7L11),
        "enumeration": {
            "sum_23": str(SUM_23),
            "raw_shape_mass": str(RAW_SHAPE_5711),
            "raw_shape_mass_f": float(RAW_SHAPE_5711),
            "q57_crosscheck_candidates": len(rows_57),
            "q57_crosscheck_genuine": len(good_57),
            "candidate_rows": len(rows),
            "genuine_rows": len(good),
            "pure5_rows": pure5_cnt,
            "pure7_rows": pure7_cnt,
            "pure11_rows": pure11_cnt,
            "mixed_rows": mixed_cnt,
            "mixed_head_rows": mixed_head_cnt,
            "head_ab_rows": len(head_ab),
            "rest_ab_rows": len(rest_ab),
            "omitted_tail": str(tail),
            "omitted_tail_f": float(tail),
            "base_weighted_tail_f": float(tail * D0),
            "repaired_generic_mass": str(repaired),
            "repaired_generic_mass_f": float(repaired),
            "rest_unw_plus_tail_f": float(rest_unw),
        },
        "baselines_joint57_plus_sep11": {
            "joint57_cert_d50": j57_cert,
            "joint57_pilot_d50": j57_pilot,
            "sep11_unif_015": sep11_unif,
            "sep11_aggr_022": sep11_aggr,
            "sep11_maxh_030": sep11_maxh,
            "cert_unif_total": baseline_cert_unif,
            "cert_aggr_total": baseline_cert_aggr,
            "pilot_aggr_total": baseline_pilot_aggr,
            "pilot_maxh_total": j57_pilot + sep11_maxh,
            "F57_d50": str(j57_F57),
            "F57_times_F11_unif": str(F_split_unif),
            "F57_times_F11_unif_f": float(F_split_unif),
            "F57_times_F11_aggr": str(F_split_aggr),
            "F57_times_F11_aggr_f": float(F_split_aggr),
            "F57_times_F11_maxh": str(F_split_maxh),
            "F57_times_F11_maxh_f": float(F_split_maxh),
        },
        "certified_all_offset_moments": {k: str(v) if isinstance(v, F) else v for k, v in mom.items()},
        "certified_all_offset_scarf_table": scarf_table,
        "hunter_crt_pilot_t2_t3_zero": {
            "mean_alpha_head_f": float(mean_a_head),
            "top9028_alpha_head_f": float(top_a_head),
            "unique_active_patterns": len(memo),
            "table": hunter_table,
            "note": "Exact over all t_5, t_7, t_11 and all |S_B|>=9028 base states at concurrent t_2=t_3=0; not yet a proof over all arbitrary (t_2, t_3).",
        },
        "concurrence_sensitivity_delta_050": {
            "random_trials": rand_trials,
            "min_top9028_f": min_rand_top,
            "max_top9028_f": max_rand_top,
        },
        "verdict_summary": {
            "best_cert_scarf_delta": best_scarf_row["delta"],
            "best_cert_scarf_value": best_scarf_row["scarf_certified_all_offsets_f"],
            "best_cert_scarf_F5711": best_scarf_row["F5711_downstream_f"],
            "best_pilot_delta": best_pilot_row["delta"],
            "best_pilot_value": best_pilot_row["top9028_plus_D_rest_aff_f"],
            "best_pilot_F5711": best_pilot_row["F5711_downstream_f"],
            "any_cert_strict_win_both_charge_and_F": any_cert_strict_win,
            "any_pilot_strict_win_both_charge_and_F": any_pilot_strict_win,
            "pilot_delta050_beats_0314250": bool(d50_hunter["top9028_plus_D_rest_aff_f"] < baseline_pilot_aggr),
            "cert_delta050_beats_0589039": bool(next(r for r in scarf_table if r["delta"] == "1/2")["scarf_certified_all_offsets_f"] < baseline_cert_unif),
        },
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nWrote {OUT_JSON} in {perf_counter()-t0:.2f}s total.")


if __name__ == "__main__":
    main()
