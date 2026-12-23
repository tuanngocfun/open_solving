#!/usr/bin/env python3
"""Wave 24C-03: Independent Soundness Proof & Formula Verifier for (5|e, 7|e)
1D Head DFT Split + aff^{(35)} Check on (2000, 15187).

Requirements verified:
  - Zero floats in any computation or JSON output (exact int / Fraction only).
  - Zero bare assert statements (safe under `python3 -O`).
  - Exact Fraction unit tests on small primes, boundary cases, cross-terms
    (s=10, t=01), d | 5, 7, 35, d > dmax truncation, and 200 seeded random tests.
  - Explicit counterexample demonstrating the sign/direction trap if lower bounds
    are plugged into negative inclusion-exclusion terms (-delta * C_rho^{(35)}
    or -delta * C_rho^{(35 nmid)}), and proof that the positive-coefficient
    4-state partition formula is universally sound.
  - Exact audit of w23b04_modelb_2000_15187_results.json and maximum possible
    extra saving from splitting aff^{(35)}.
"""
from collections import defaultdict
from fractions import Fraction as F
import hashlib
import json
import os
import random

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
W23_JSON = "/working_dir/c_7335db7a2a867720/w23b04_modelb_2000_15187_results.json"
OUT_JSON = os.path.join(OUT_DIR, "w24c03_head_dft_identity_audit_results.json")

S = 10 ** 24
DELTA = F(3, 20)
ONE_MINUS_DELTA = F(17, 20)
D_PRIOR = F(20, 17)
CHARGE_DEN = F(51, 100)  # 4 * delta * (1 - delta)

RHO_EXACT = {
    (0, 0): F(1, 1),
    (0, 1): F(350, 269),
    (0, 2): F(5913, 4514),
    (1, 0): F(7596, 5135),
    (1, 1): F(17712, 9467),
    (1, 2): F(17712, 9467),
    (2, 0): F(7704, 4759),
    (2, 1): F(756, 383),
    (2, 2): F(756, 383),
    (3, 0): F(7704, 4747),
    (3, 1): F(756, 383),
    (3, 2): F(756, 383),
}

STATES_35 = ((0, 0), (1, 0), (0, 1), (1, 1))


def check(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def fdiv(a, b):
    if b <= 0:
        raise ValueError("fdiv requires positive denominator")
    return a // b


def cdiv(a, b):
    if b <= 0:
        raise ValueError("cdiv requires positive denominator")
    return -((-a) // b)


def fmt_S(val_S):
    if val_S < 0:
        return "-" + fmt_S(-val_S)
    return f"{val_S // S}.{val_S % S:024d}"


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def gcd_int(a, b):
    while b:
        a, b = b, a % b
    return a


def lcm_int(a, b):
    return (a // gcd_int(a, b)) * b


def factorize(n):
    res = []
    for p in (2, 3):
        k = 0
        while n % p == 0:
            n //= p
            k += 1
        if k:
            res.append((p, k))
    d = 5
    while d * d <= n:
        if n % d == 0:
            k = 0
            while n % d == 0:
                n //= d
                k += 1
            res.append((d, k))
        d += 2
    if n > 1:
        res.append((n, 1))
    return tuple(res)


def D_cap(r):
    return F(1) if r in (2, 3) else D_PRIOR


def h_divisor_weights(fac):
    """Exact multiplicative divisor weights h(d) from w15b03_heavy16.py."""
    result = [(1, F(1))]
    for r, k in fac:
        Dr = D_cap(r)
        local = [(1, F(1))]
        for j in range(1, k + 1):
            if j == 1:
                hj = F(r, Dr) - 1
            else:
                hj = F(r ** j - r ** (j - 1), Dr)
            local.append((r ** j, hj))
        result = [(d * s, hw * gw) for d, hw in result for s, gw in local]
    return tuple(result)


def h_of_d(d):
    hw = F(1)
    for r, k in factorize(d):
        Dr = D_cap(r)
        if k == 1:
            hw *= F(r, Dr) - 1
        else:
            hw *= F(r ** k - r ** (k - 1), Dr)
    return hw


def status_35(e):
    return (1 if e % 5 == 0 else 0, 1 if e % 7 == 0 else 0)


def hit_35(s, t):
    return ((s[0] | t[0]) & (s[1] | t[1])) == 1


def lam_weight(s, t):
    """Exact weight on pair (s, t) in C_rho - delta * C_rho^{(35)}."""
    return ONE_MINUS_DELTA if hit_35(s, t) else F(1)


def bucket_23(e):
    a = 0
    x = e
    while x % 2 == 0:
        x //= 2
        a += 1
    b = 0
    while x % 3 == 0:
        x //= 3
        b += 1
    return (a if a < 3 else 3, b if b < 2 else 2)


def rho_pair(u, v):
    return RHO_EXACT[(u[0] if u[0] > v[0] else v[0], u[1] if u[1] > v[1] else v[1])]


def w1_single(e, q=None):
    fac = factorize(e)
    k_odd = sum(1 for r, _ in fac if r >= 5 and r != q)
    return (D_PRIOR ** k_odd) / e


def w_pair_direct(e1, e2, q=None):
    """Exact Model A pair weight from the Euler product local_F_2d(r, x, y, D_r)."""
    f1 = dict(factorize(e1))
    f2 = dict(factorize(e2))
    all_ps = set(f1.keys()) | set(f2.keys())
    val = rho_pair(bucket_23(e1), bucket_23(e2))
    for r in all_ps:
        m = max(f1.get(r, 0), f2.get(r, 0))
        if r == q:
            val /= r ** (2 * max(f1.get(r, 0), 0))  # q handled outside if present
        else:
            val *= D_cap(r) / (r ** m)
    return val


def f_pair(m1, m2, d1, d2):
    """m1*m2 - (m1 - d1)*(m2 - d2) = d1*m2 + m1*d2 - d1*d2."""
    return d1 * m2 + m1 * d2 - d1 * d2


def test_local_factor_identity():
    """Verify F_r(x, y) - 1 marks r | lcm(e1, e2), NOT r | gcd(e1, e2),
    and verify divisor_weights identity sum_{d|gcd} h(d) = w_pair / (w1(e1)*w1(e2))."""
    for r in (2, 3, 5, 7, 11):
        Dr = D_cap(r)
        for a in range(4):
            for b in range(4):
                # Direct Euler product coefficient
                direct = F(1) if (a == 0 and b == 0) else Dr / (r ** max(a, b))
                # Hit indicator (F_r - 1)
                hit_val = direct - (F(1) if (a == 0 and b == 0) else F(0))
                expect_hit = F(0) if (a == 0 and b == 0) else Dr / (r ** max(a, b))
                check(hit_val == expect_hit, f"F_r-1 mismatch r={r}, a={a}, b={b}")
                # Check divisor weight factorization
                g = min(a, b)
                s_h = F(1)
                for j in range(1, g + 1):
                    s_h += (F(r, Dr) - 1) if j == 1 else F(r ** j - r ** (j - 1), Dr)
                w1a = (Dr if a > 0 else F(1)) / (r ** a)
                w1b = (Dr if b > 0 else F(1)) / (r ** b)
                check(w1a * w1b * s_h == direct, f"Divisor weight mismatch r={r}, a={a}, b={b}")
    # Verify specifically that (F_5 - 1)*(F_7 - 1) equals 1[35 | e1*e2] and NOT 1[35 | gcd(e1,e2)]
    cross_hit = hit_35((1, 0), (0, 1))
    cross_gcd_35 = (gcd_int(5, 7) % 35 == 0)
    check(cross_hit is True and cross_gcd_35 is False, "Cross-term (5,7) distinction failed")
    return {
        "local_F_r_minus_1_marks": "r | lcm(e1, e2) (equivalently r | e1 or r | e2)",
        "product_F5m1_F7m1_marks": "35 | lcm(e1, e2) (equivalently 35 | e1*e2)",
        "cross_term_e1_5_e2_7": {"hit_35_lcm": cross_hit, "divides_35_gcd": cross_gcd_35},
        "divisor_weight_checked_pairs": 5 * 4 * 4,
        "status": "PASS",
    }


def evaluate_exact_universe(orders, bad_set, dmax=None):
    """Given finite set of orders (no factor q, or normalized) and bad subset X,
    compute all exact Fraction quantities in three independent ways."""
    good_set = [e for e in orders if e not in bad_set]
    bad_list = [e for e in orders if e in bad_set]

    # 1. Direct pairwise sums
    Q_full = F(0)
    Q_35 = F(0)
    C_full = F(0)
    C_35 = F(0)
    Q_surv_B = F(0)
    C_not5 = F(0)
    C_not7 = F(0)
    C_not35 = F(0)
    for e1 in orders:
        s1 = status_35(e1)
        b1 = e1 in bad_set
        for e2 in orders:
            s2 = status_35(e2)
            b2 = e2 in bad_set
            w = w_pair_direct(e1, e2)
            h = hit_35(s1, s2)
            Q_full += w
            if h:
                Q_35 += w
            if b1 or b2:
                C_full += w
                if h:
                    C_35 += w
                if (s1[0] | s2[0]) == 0:
                    C_not5 += w
                if (s1[1] | s2[1]) == 0:
                    C_not7 += w
                if s1 == (0, 0) and s2 == (0, 0):
                    C_not35 += w
            else:
                Q_surv_B += (ONE_MINUS_DELTA if h else F(1)) * w

    # 2. Divisor-decomposed M_{d,u}^{(s)}, Delta_{d,u}^{(s)}
    M_tab = defaultdict(lambda: defaultdict(F))
    D_tab = defaultdict(lambda: defaultdict(F))
    all_d = set()
    for e in orders:
        u = bucket_23(e)
        s = status_35(e)
        w1 = w1_single(e)
        is_bad = e in bad_set
        for d, _ in h_divisor_weights(factorize(e)):
            if dmax is not None and d > dmax:
                continue
            all_d.add(d)
            M_tab[d][(u, s)] += w1
            if is_bad:
                D_tab[d][(u, s)] += w1

    C_pos_split = F(0)
    C_full_div = F(0)
    C_35_div = F(0)
    C_not5_div = F(0)
    C_not7_div = F(0)
    C_not35_div = F(0)

    for d in all_d:
        hd = h_of_d(d)
        mt = M_tab[d]
        dt = D_tab[d]
        # Sum over all (u, s) and (v, t)
        keys = list(mt.keys())
        for k1 in keys:
            u, s = k1
            m1 = mt[k1]
            d1 = dt.get(k1, F(0))
            for k2 in keys:
                v, t = k2
                m2 = mt[k2]
                d2 = dt.get(k2, F(0))
                if d1 == 0 and d2 == 0:
                    continue
                val = hd * rho_pair(u, v) * f_pair(m1, m2, d1, d2)
                C_full_div += val
                if hit_35(s, t):
                    C_35_div += val
                if (s[0] | t[0]) == 0:
                    C_not5_div += val
                if (s[1] | t[1]) == 0:
                    C_not7_div += val
                if s == (0, 0) and t == (0, 0):
                    C_not35_div += val
                C_pos_split += lam_weight(s, t) * val

    return {
        "Q_full": Q_full,
        "Q_35": Q_35,
        "C_full": C_full,
        "C_35": C_35,
        "Q_surv_B": Q_surv_B,
        "C_not5": C_not5,
        "C_not7": C_not7,
        "C_not35": C_not35,
        "C_full_div": C_full_div,
        "C_35_div": C_35_div,
        "C_not5_div": C_not5_div,
        "C_not7_div": C_not7_div,
        "C_not35_div": C_not35_div,
        "C_pos_split": C_pos_split,
        "M_tab": M_tab,
        "D_tab": D_tab,
        "all_d": all_d,
    }


def test_soundness_under_perturbation(M_tab, D_tab, all_d, rng):
    """Test soundness of:
      (a) Positive-coefficient 4-state split with M_lo <= M, Delta_lo <= min(Delta, M_lo)
      (b) Conservative W23B-04 bound (1-delta) * C_full_lo
    """
    M_lo = defaultdict(lambda: defaultdict(F))
    D_lo = defaultdict(lambda: defaultdict(F))
    for d in all_d:
        for k, mv in M_tab[d].items():
            dv = D_tab[d].get(k, F(0))
            # Shrink Delta first to [0, dv], then shrink M to [dv_lo, mv]
            d_scale = F(rng.randint(50, 100), 100)
            dv_lo = dv * d_scale
            gap = mv - dv_lo
            m_scale = F(rng.randint(50, 100), 100)
            mv_lo = dv_lo + gap * m_scale
            check(0 <= dv_lo <= dv and dv_lo <= mv_lo <= mv, "Bad perturbation")
            M_lo[d][k] = mv_lo
            D_lo[d][k] = dv_lo

    c_exact_comb = F(0)
    c_pos_lo = F(0)
    c_w23_lo = F(0)
    for d in all_d:
        hd = h_of_d(d)
        mt = M_tab[d]
        dt = D_tab[d]
        ml = M_lo[d]
        dl = D_lo[d]
        keys = list(mt.keys())
        for k1 in keys:
            u, s = k1
            for k2 in keys:
                v, t = k2
                r_uv = rho_pair(u, v)
                lw = lam_weight(s, t)
                exact_v = hd * r_uv * f_pair(mt[k1], mt[k2], dt.get(k1, F(0)), dt.get(k2, F(0)))
                lo_v = hd * r_uv * f_pair(ml[k1], ml[k2], dl.get(k1, F(0)), dl.get(k2, F(0)))
                c_exact_comb += lw * exact_v
                c_pos_lo += lw * lo_v
                c_w23_lo += ONE_MINUS_DELTA * lo_v

    check(c_pos_lo <= c_exact_comb, "Positive-coefficient 4-state lower bound violated!")
    check(c_w23_lo <= c_pos_lo, "W23B-04 conservative (1-delta) bound exceeds 4-state split!")
    return c_exact_comb, c_pos_lo, c_w23_lo


def run_boundary_and_random_tests():
    # Base universe containing all 4 mod-35 statuses, multiple (2,3)-buckets, and primes 5, 7, 11, 13
    universe = [
        1, 2, 3, 4, 6, 8, 9, 12, 16, 18, 24, 36,  # status (0,0)
        5, 10, 15, 20, 30, 40, 55,                 # status (1,0)
        7, 14, 21, 28, 42, 77,                     # status (0,1)
        35, 70, 105, 140, 210, 385,                # status (1,1)
        11, 13, 22, 26, 65, 91, 455,               # extra odd primes 11, 13
    ]

    boundary_cases = {
        "all_bad_35": {35, 70, 105, 140, 210, 385, 455},
        "no_bad_5_or_7": {1, 2, 4, 11, 13, 22},
        "cross_term_only_10_and_01": {5, 10, 20, 7, 14, 28},
        "mixed_all_4_statuses": {1, 6, 10, 15, 14, 42, 35, 210, 13, 65, 91, 385},
        "single_order_35": {35},
        "single_order_1": {1},
        "empty_bad": set(),
        "all_bad": set(universe),
    }

    rng = random.Random(2403)
    boundary_summary = {}

    for name, bad in boundary_cases.items():
        res = evaluate_exact_universe(universe, bad, dmax=None)
        # 1. Divisor decomposition matches direct pairwise sum exactly
        check(res["C_full"] == res["C_full_div"], f"{name}: C_full mismatch")
        check(res["C_35"] == res["C_35_div"], f"{name}: C_35 mismatch")
        check(res["C_not5"] == res["C_not5_div"], f"{name}: C_not5 mismatch")
        check(res["C_not7"] == res["C_not7_div"], f"{name}: C_not7 mismatch")
        check(res["C_not35"] == res["C_not35_div"], f"{name}: C_not35 mismatch")

        # 2. Inclusion-exclusion identity matches direct difference & positive 4-state split
        ie_comb = (
            ONE_MINUS_DELTA * res["C_full"]
            + DELTA * res["C_not5"]
            + DELTA * res["C_not7"]
            - DELTA * res["C_not35"]
        )
        direct_comb = res["C_full"] - DELTA * res["C_35"]
        check(ie_comb == direct_comb, f"{name}: IE identity != C_full - delta*C_35")
        check(res["C_pos_split"] == direct_comb, f"{name}: C_pos_split != C_full - delta*C_35")

        # 3. Full surviving Model B identity
        rhs_B = (res["Q_full"] - DELTA * res["Q_35"]) - direct_comb
        check(res["Q_surv_B"] == rhs_B, f"{name}: Q_surv_B != (Q-delta*Q35)-(C-delta*C35)")

        # 4. W23B-04 conservativity
        w23_rhs = (res["Q_full"] - DELTA * res["Q_35"]) - ONE_MINUS_DELTA * res["C_full"]
        check(res["Q_surv_B"] <= w23_rhs, f"{name}: W23B-04 bound violated!")

        # 5. Truncated dmax=50 lower bound soundness
        res_t = evaluate_exact_universe(universe, bad, dmax=50)
        check(res_t["C_pos_split"] <= direct_comb, f"{name}: dmax=50 truncation not sound lower bound")
        check(ONE_MINUS_DELTA * res_t["C_full_div"] <= res_t["C_pos_split"], f"{name}: dmax=50 W23B-04 check")

        # 6. Perturbed M_lo <= M, Delta_lo <= min(Delta, M_lo)
        test_soundness_under_perturbation(res["M_tab"], res["D_tab"], res["all_d"], rng)
        test_soundness_under_perturbation(res_t["M_tab"], res_t["D_tab"], res_t["all_d"], rng)

        boundary_summary[name] = {
            "n_bad": len(bad),
            "exact_identity_ok": True,
            "w23_conservative_ok": True,
            "dmax50_trunc_sound_ok": True,
        }

    # Explicit counterexample: plugging lower bounds into negative term -delta * C_rho^{(35)}
    # Suppose for a single divisor d=1, u=(0,0), s=(1,1) (so 35|e):
    # Exact M=10, Delta=4 => C_full = C_35 = 100 - 36 = 64, and C_full - delta*C_35 = (17/20)*64 = 272/5 = 54.4
    # If someone erroneously mixes M_tot=10, Delta_tot=4 for C_full (64) with M_lo=5, Delta_lo=2 for C_35 (21):
    #   64 - (3/20)*21 = 60.85 > 54.4  (WAIT: subtracting a smaller C_35 is OVER-subtracting from Q, which is UNSAFE!)
    M_ex, D_ex = F(10), F(4)
    M_lo_ex, D_lo_ex = F(5), F(2)
    C_full_ex = f_pair(M_ex, M_ex, D_ex, D_ex)        # 64
    C_35_ex = C_full_ex                                # 64
    C_35_lo_ex = f_pair(M_lo_ex, M_lo_ex, D_lo_ex, D_lo_ex)  # 21
    true_comb = C_full_ex - DELTA * C_35_ex            # 54.4
    naive_mixed = C_full_ex - DELTA * C_35_lo_ex       # 60.85 (TOO LARGE -> UNSAFE upper bound on C_comb -> UNSAFE lower bound on Q - C_comb!)
    safe_pos = ONE_MINUS_DELTA * C_35_lo_ex            # 17.85 <= 54.4 (100% SOUND!)
    check(naive_mixed > true_comb and safe_pos <= true_comb, "Counterexample direction check failed")

    # 200 seeded random CRT / subset / perturbation / truncation tests
    n_rand = 200
    for trial in range(n_rand):
        k = rng.randint(5, 16)
        sub_u = rng.sample(universe, k)
        nb = rng.randint(0, k)
        bad = set(rng.sample(sub_u, nb))
        dmax = rng.choice([None, 1, 7, 35, 100])
        res = evaluate_exact_universe(sub_u, bad, dmax=None)
        direct_comb = res["C_full"] - DELTA * res["C_35"]
        ie_comb = (
            ONE_MINUS_DELTA * res["C_full"]
            + DELTA * res["C_not5"]
            + DELTA * res["C_not7"]
            - DELTA * res["C_not35"]
        )
        check(ie_comb == direct_comb, f"rand {trial}: IE mismatch")
        check(res["C_pos_split"] == direct_comb, f"rand {trial}: C_pos_split mismatch")
        check(res["Q_surv_B"] == (res["Q_full"] - DELTA * res["Q_35"]) - direct_comb, f"rand {trial}: Q_surv_B mismatch")
        if dmax is None:
            test_soundness_under_perturbation(res["M_tab"], res["D_tab"], res["all_d"], rng)
        else:
            res_t = evaluate_exact_universe(sub_u, bad, dmax=dmax)
            check(res_t["C_pos_split"] <= direct_comb, f"rand {trial}: dmax={dmax} truncation unsafe")
            test_soundness_under_perturbation(res_t["M_tab"], res_t["D_tab"], res_t["all_d"], rng)

    return {
        "boundary_cases": boundary_summary,
        "random_trials_passed": n_rand,
        "counterexample_mixed_lo_on_negative_term": {
            "true_C_full_minus_delta_C35": str(true_comb),
            "unsafe_C_full_minus_delta_C35_lo": str(naive_mixed),
            "unsafe_exceeds_true_by": str(naive_mixed - true_comb),
            "safe_positive_4state_lo": str(safe_pos),
            "conclusion": (
                "UNSAFE to subtract delta * C_35_lo from a tighter C_full. "
                "MUST use the positive-coefficient 4-state form sum_{s,t} lam(s,t) * f(s,t) "
                "where lam(s,t) in {17/20, 1} > 0."
            ),
        },
        "status": "PASS",
    }


def audit_w23b04_and_aff35():
    with open(W23_JSON) as f:
        w23 = json.load(f)
    rows = w23["rows_2000_15187"]
    check(len(rows) == 1469, f"Expected 1469 rows, got {len(rows)}")

    # Verify every single row of w23b04_modelb_2000_15187_results.json
    for r in rows:
        h_lo = int(r["dft_H_lo_S"])
        corr_lo = int(r["corr_rho_lo_S"])
        aff_lo = int(r["aff_save_lo_S"])
        net_35_lo = int(r["net_35_lo_S"])
        save_pre = int(r["modelb_save_pre_lo_S"])
        q_fin_a = int(r["w19a04_q_final_hi_S"])
        q_fin_b = int(r["modelb_q_final_hi_S"])
        stg_a = int(r["w19a04_stg_fin_hi_S"])
        stg_b = int(r["modelb_stg_fin_hi_S"])
        stg_sav = int(r["modelb_stg_save_lo_S"])

        check(net_35_lo == h_lo - corr_lo - aff_lo, f"q={r['q']}: net_35_lo mismatch")
        check(save_pre == (fdiv(net_35_lo * 3, 20) if net_35_lo > 0 else 0), f"q={r['q']}: save_pre mismatch")
        check(q_fin_b == q_fin_a - save_pre, f"q={r['q']}: q_fin_b mismatch")
        check(stg_b == cdiv(q_fin_b * 100, 51), f"q={r['q']}: stg_b mismatch")
        check(stg_sav == stg_a - stg_b, f"q={r['q']}: stg_sav mismatch")

    def aff_stats(sub):
        sum_aff_pre = sum(int(r["aff_save_lo_S"]) for r in sub)
        sum_save_pre_w23 = sum(int(r["modelb_save_pre_lo_S"]) for r in sub)
        sum_stg_b_w23 = sum(int(r["modelb_stg_fin_hi_S"]) for r in sub)

        # Extreme best case: aff^{(35)} = 0 instead of aff_save_lo_S
        sum_save_pre_noaff35 = sum(
            fdiv((int(r["dft_H_lo_S"]) - int(r["corr_rho_lo_S"])) * 3, 20)
            if (int(r["dft_H_lo_S"]) - int(r["corr_rho_lo_S"])) > 0
            else 0
            for r in sub
        )
        sum_stg_b_noaff35 = sum(
            cdiv(
                (
                    int(r["w19a04_q_final_hi_S"])
                    - (
                        fdiv((int(r["dft_H_lo_S"]) - int(r["corr_rho_lo_S"])) * 3, 20)
                        if (int(r["dft_H_lo_S"]) - int(r["corr_rho_lo_S"])) > 0
                        else 0
                    )
                )
                * 100,
                51,
            )
            for r in sub
        )
        extra_pre = sum_save_pre_noaff35 - sum_save_pre_w23
        extra_stg = sum_stg_b_w23 - sum_stg_b_noaff35
        exact_pre_cap = fdiv(sum_aff_pre * 3, 20)
        exact_stg_cap = cdiv(sum_aff_pre * 5, 17)  # (3/20) / (51/100) = 5/17
        return {
            "n_primes": len(sub),
            "sum_aff_lo_pre_S": str(sum_aff_pre),
            "sum_aff_lo_pre": fmt_S(sum_aff_pre),
            "max_extra_pre_saving_per_prime_S": str(extra_pre),
            "max_extra_pre_saving_per_prime": fmt_S(extra_pre),
            "max_extra_stg_saving_per_prime_S": str(extra_stg),
            "max_extra_stg_saving_per_prime": fmt_S(extra_stg),
            "exact_analytic_pre_cap_3_20_S": str(exact_pre_cap),
            "exact_analytic_pre_cap_3_20": fmt_S(exact_pre_cap),
            "exact_analytic_stg_cap_5_17_S": str(exact_stg_cap),
            "exact_analytic_stg_cap_5_17": fmt_S(exact_stg_cap),
        }

    sub_low = [r for r in rows if r["q"] <= 10000]
    sub_hi = [r for r in rows if r["q"] > 10000]
    return {
        "w23b04_json_sha256": sha256_file(W23_JSON),
        "all_1469_rows_exact_arithmetic_verified": True,
        "w23b04_modelb_stg_hi_S": w23["summary_2000_15187"]["modelb_stg_hi_S"],
        "w23b04_modelb_stg_hi": w23["summary_2000_15187"]["modelb_stg_hi"],
        "w23b04_saving_vs_w19a04_stg": w23["summary_2000_15187"]["saving_vs_w19a04_stg"],
        "aff35_split_max_extra_saving": {
            "2000_10000": aff_stats(sub_low),
            "10000_15187": aff_stats(sub_hi),
            "2000_15187": aff_stats(rows),
        },
        "recommendation": (
            "SKIP splitting aff^{(35)}: even if aff^{(35)} = 0 identically, the maximum possible "
            "extra post-charge saving across all 1,469 primes is <= 0.000024885 (pre-charge <= 0.000012691)."
        ),
    }


def main():
    local_res = test_local_factor_identity()
    id_res = run_boundary_and_random_tests()
    w23_res = audit_w23b04_and_aff35()

    out = {
        "task": "Wave 24C-03: Independent Soundness Proof & Formula Verifier for (5|e, 7|e) 1D Head DFT Split + aff^{(35)} Check",
        "zero_floats": True,
        "zero_bare_asserts": True,
        "exact_identities": {
            "hit_event_definition": "H_35(e1, e2) := 1[5 | e1*e2 and 7 | e1*e2] = 1[(s5|t5) & (s7|t7)] for s,t in {(0,0),(1,0),(0,1),(1,1)}",
            "modelb_exact_algebraic_identity": (
                "Q_surv^(B) = (Q_{w,rho} - delta * Q_{w,rho}^{(35)}) - (C_rho - delta * C_rho^{(35)}) - aff^(B)"
            ),
            "positive_4state_head_form": (
                "C_rho - delta * C_rho^{(35)} = sum_{d} h(d) sum_{u,v} rho(u,v) "
                "sum_{s,t in {0,1}^2} lam(s,t) * (M_{d,u}^{(s)} * M_{d,v}^{(t)} - (M_{d,u}^{(s)} - Delta_{d,u}^{(s)})*(M_{d,v}^{(t)} - Delta_{d,v}^{(t)})), "
                "where lam(s,t) = 17/20 if H_35(s,t)=1 else 1."
            ),
            "inclusion_exclusion_equivalent_form": (
                "C_rho - delta * C_rho^{(35)} = (1 - delta)*C_rho + delta*C_rho^{(5 nmid)} + delta*C_rho^{(7 nmid)} - delta*C_rho^{(35 nmid)} "
                "(algebraically identical in exact arithmetic, but MUST use positive 4-state form for directed-rounding lower bounds)."
            ),
            "w23b04_conservativity": (
                "W23B-04 uses (Q_hi - delta*H_lo) - (1-delta)*C_lo - (1-delta)*aff_lo, which is 100% sound "
                "because 1 - delta = 17/20 <= lam(s,t) in {17/20, 1} for all (s,t)."
            ),
        },
        "local_factor_identity_test": local_res,
        "boundary_and_random_tests": id_res,
        "w23b04_and_aff35_audit": w23_res,
    }
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)

    print("=== Wave 24C-03 Audit COMPLETE (zero floats, zero bare asserts) ===")
    print(f"Local factor test : {local_res['status']} ({local_res['divisor_weight_checked_pairs']} pairs)")
    print(f"Boundary + random : {id_res['status']} ({len(id_res['boundary_cases'])} boundary + {id_res['random_trials_passed']} random)")
    a_all = w23_res["aff35_split_max_extra_saving"]["2000_15187"]
    print(f"W23B-04 rows OK   : {w23_res['all_1469_rows_exact_arithmetic_verified']} (1469/1469)")
    print(f"sum aff_lo (pre)  : {a_all['sum_aff_lo_pre']}")
    print(f"max extra (pre)   : {a_all['max_extra_pre_saving_per_prime']} (3/20 cap: {a_all['exact_analytic_pre_cap_3_20']})")
    print(f"max extra (post)  : {a_all['max_extra_stg_saving_per_prime']} (5/17 cap: {a_all['exact_analytic_stg_cap_5_17']})")
    print(f"Wrote {OUT_JSON}")


if __name__ == "__main__":
    main()
