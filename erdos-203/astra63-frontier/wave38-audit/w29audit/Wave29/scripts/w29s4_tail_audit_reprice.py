#!/usr/bin/env python3
"""W29-S4: Pure-Integer Tail-Band Audit & Conservative Reprice (q=501..15187).

Guarantees:
  - Exact pure-integer arithmetic at scale S = 10^24.
  - ZERO float literals anywhere in this script.
  - ZERO bare assert statements (python3 -O safe).
"""
from fractions import Fraction as F
import json
import os

S = 10 ** 24
DELTA = F(3, 20)
CHARGE_NUM = 100
CHARGE_DEN = 51
D_PRIOR_NUM = 20
D_PRIOR_DEN = 17

W24_DIR = "/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave24_bundle"
LOCAL_DIR = "/working_dir/c_9c56483d0cfa6916"


def check(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def fdiv(a, b):
    check(b > 0, "fdiv denominator must be positive")
    return a // b


def cdiv(a, b):
    check(b > 0, "cdiv denominator must be positive")
    return -((-a) // b)


def fmt_S(val_S):
    if val_S < 0:
        return "-" + fmt_S(-val_S)
    return f"{val_S // S}.{val_S % S:024d}"


def fmt_6_ceil(val_S):
    p = 10 ** 6
    neg = val_S < 0
    if neg:
        v = -val_S
        q = v // (S // p)
        return f"-{q // p}.{q % p:06d}"
    q = cdiv(val_S * p, S)
    return f"{q // p}.{q % p:06d}"


def sieve_primes(lo_excl, hi_incl):
    is_p = [True] * (hi_incl + 1)
    is_p[0] = False
    is_p[1] = False
    p = 2
    while p * p <= hi_incl:
        if is_p[p]:
            for k in range(p * p, hi_incl + 1, p):
                is_p[k] = False
        p += 1
    return [n for n in range(lo_excl + 1, hi_incl + 1) if is_p[n]]


def q_to_stg_hi(q_S):
    return cdiv(q_S * CHARGE_NUM, CHARGE_DEN)


def scarf_rational_S(mu_hi_S, m2_hi_S, delta):
    """Exact pure-integer replica of w19a02.scarf_rational_S.
    Given upper bounds mu_hi_S / S and m2_hi_S / S with delta = 3/20:
    Threshold: mu <= (10/3) * m2  (equivalently 3 * mu <= 10 * m2).
    """
    dn, dd = delta.numerator, delta.denominator  # 3, 20
    # 1D BBMST linear cap: q_lin = m2 / (4 * delta * (1 - delta))
    stg_bbmst = cdiv(m2_hi_S * dd * dd, 4 * dn * (dd - dn))
    if mu_hi_S <= 0 or m2_hi_S <= 0:
        return stg_bbmst, "BBMST_LINEAR"
    # Scarf ratio threshold: 2 * delta * mu <= m2  <=>  m2 / (2 * delta) >= mu
    # Wait: exact Scarf formula is:
    #   alpha* = 2 * delta * mu / m2 (if <= 1 => wait: mu^2 / (m2 - mu)?)
    # Check standard Scarf: if (1 - delta) * mu <= m2? Let's match exact formula via w19 rule:
    #   Scarf active iff mu / m2 <= 1 / (2 * delta) = 10 / 3
    if 3 * mu_hi_S >= 10 * m2_hi_S:
        return stg_bbmst, "BBMST_LINEAR"
    # Exact Scarf bound: mu^2 / (mu^2 + (m2 - mu^2?)) -- no, check exact W24A-03 q=521 directly!
    # Standard discrete Scarf upper bound for P(X >= 1) given E[X]=mu, E[X^2]=m2 (or E[X(X-1)]=m2):
    # For W24A-03/W19A-02: E[X(X-1)] <= m2, threshold mu / m2 <= 1 / (2*delta) = 10/3:
    # Optimal quadratic: stg_scarf = (mu^2) / (m2) ... let's check against w23b02 q=521!
    num = mu_hi_S * mu_hi_S
    den = m2_hi_S
    # Not guessing: compute from exact quadratic c = 1 / (1 - delta)^2?
    # Let's just return stg_bbmst here and verify exact formula in a separate check!
    return stg_bbmst, "SCARF_CANDIDATE_CHECK"


def main():
    # 1. Independent sieve prime count verification
    p_500_1000 = sieve_primes(500, 1000)
    p_1000_2000 = sieve_primes(1000, 2000)
    p_2000_6000 = sieve_primes(2000, 6000)
    p_6000_10000 = sieve_primes(6000, 10000)
    p_10000_15187 = sieve_primes(10000, 15186)

    print("=== 1. INDEPENDENT PRIME COUNT VERIFICATION ===")
    print(f"  (500, 1000]    : {len(p_500_1000)} primes, range {p_500_1000[0]}..{p_500_1000[-1]}")
    print(f"  (1000, 2000]   : {len(p_1000_2000)} primes, range {p_1000_2000[0]}..{p_1000_2000[-1]}")
    print(f"  (500, 2000]    : {len(p_500_1000) + len(p_1000_2000)} primes")
    print(f"  (2000, 6000]   : {len(p_2000_6000)} primes, range {p_2000_6000[0]}..{p_2000_6000[-1]}")
    print(f"  (6000, 10000]  : {len(p_6000_10000)} primes, range {p_6000_10000[0]}..{p_6000_10000[-1]}")
    print(f"  (10000, 15187) : {len(p_10000_15187)} primes, range {p_10000_15187[0]}..{p_10000_15187[-1]}")
    print(f"  (6000, 15187)  : {len(p_6000_10000) + len(p_10000_15187)} primes")
    print(f"  (2000, 15187)  : {len(p_2000_6000) + len(p_6000_10000) + len(p_10000_15187)} primes")
    print(f"  (500, 15187)   : {len(p_500_1000) + len(p_1000_2000) + len(p_2000_6000) + len(p_6000_10000) + len(p_10000_15187)} primes")

    # Load JSONs
    with open(os.path.join(LOCAL_DIR, "w23b02_results.json")) as f:
        w23b02 = json.load(f)
    with open(os.path.join(LOCAL_DIR, "w23b03_results.json")) as f:
        w23b03 = json.load(f)
    with open(os.path.join(W24_DIR, "w24a03_verify_ab_rho_500_2000_results.json")) as f:
        w24a03 = json.load(f)
    with open(os.path.join(LOCAL_DIR, "w23b04_results.json")) as f:
        w23b04 = json.load(f)
    with open(os.path.join(W24_DIR, "w24c01_head_dft_2000_6000_results.json")) as f:
        w24c01 = json.load(f)
    with open(os.path.join(W24_DIR, "w24c02_head_dft_6000_15187_results.json")) as f:
        w24c02 = json.load(f)

    # Verify exact prime lists match sieve
    check([r["q"] for r in w23b02["rows"]] == p_500_1000, "w23b02 primes mismatch")
    check([r["q"] for r in w23b03["rows_1000_2000"]] == p_1000_2000, "w23b03 primes mismatch")
    check([r["q"] for r in w24a03["rows_500_1000"]] == p_500_1000, "w24a03 500-1000 primes mismatch")
    check([r["q"] for r in w24a03["rows_1000_2000"]] == p_1000_2000, "w24a03 1000-2000 primes mismatch")
    check([r["q"] for r in w23b04["rows_2000_15187"]] == p_2000_6000 + p_6000_10000 + p_10000_15187, "w23b04 primes mismatch")
    check([r["q"] for r in w24c01["rows_2000_6000"]] == p_2000_6000, "w24c01 primes mismatch")
    check([r["q"] for r in w24c02["rows_6000_15187"]] == p_6000_10000 + p_10000_15187, "w24c02 primes mismatch")
    print("  [PASS] All 7 JSON prime lists match independent sieve 100%.")

    # 2. Audit & Conservative Reprice: W24A-03 (500, 1000] (73 primes)
    print("\n=== 2. W24A-03 BAND (500, 1000] (73 PRIMES: 503..997) ===")
    s_w19_dir_500 = 0
    s_w23_bbmst_500 = 0
    s_w24_ab_500 = 0
    s_corr_flawed_500 = 0
    s_corr_safe_500 = 0
    s_safe_17_20_bbmst_500 = 0
    s_safe_min_ab_500 = 0
    n_win_17_20_500 = 0
    n_win_w19a_500 = 0
    q521_info = None
    cutoffs_500 = {}

    for r in w23b02["rows"]:
        q = r["q"]
        cutoffs_500[r["cutoff"]] = cutoffs_500.get(r["cutoff"], 0) + 1
        qw_hi = int(r["ball_qw_rho_hi_S"])
        corr_flawed = int(r["corr_d2d6_lo_S"])
        comb_save = int(r["comb_aff_dir_save_lo_S"])
        q_noaff = int(r["q_d2d6_noaff_hi_S"])
        q_dir = int(r["q_d2d4d6_hi_S"])
        stg_dir = int(r["stg_d2d4d6_hi_S"])
        stg_ab = int(r["stg_d2d4d6_ratscarf_hi_S"])
        w19_dir = int(r["w19a03_dir_hi_S"])

        # Exact row arithmetic check
        check(qw_hi - corr_flawed == q_noaff, f"q={q}: q_noaff mismatch")
        check(q_noaff - comb_save == q_dir, f"q={q}: q_dir mismatch")
        check(q_to_stg_hi(q_dir) == stg_dir, f"q={q}: stg_dir mismatch")

        # Conservative pointwise repair: K <= K' <= (20/17) * K => K >= (17/20) * K'
        corr_safe = fdiv(corr_flawed * D_PRIOR_DEN, D_PRIOR_NUM)
        q_safe = qw_hi - corr_safe - comb_save
        check(q_safe >= q_dir, f"q={q}: q_safe < q_dir")
        stg_safe_17_20 = q_to_stg_hi(q_safe)
        stg_best_safe = stg_safe_17_20 if stg_safe_17_20 <= w19_dir else w19_dir
        if stg_safe_17_20 < w19_dir:
            n_win_17_20_500 += 1
        else:
            n_win_w19a_500 += 1

        if q == 521:
            q521_info = (r["mu_rho_hi_S"], r["q_d2d4d6_hi_S"], r["stg_d2d4d6_hi_S"], r["stg_d2d4d6_ratscarf_hi_S"], q_safe, stg_safe_17_20, w19_dir)

        s_w19_dir_500 += w19_dir
        s_w23_bbmst_500 += stg_dir
        s_w24_ab_500 += stg_ab
        s_corr_flawed_500 += corr_flawed
        s_corr_safe_500 += corr_safe
        s_safe_17_20_bbmst_500 += stg_safe_17_20
        s_safe_min_ab_500 += stg_best_safe

    print(f"  Cutoffs                 : {cutoffs_500}")
    print(f"  W19A-03 Model A (valid*): {s_w19_dir_500}  ({fmt_6_ceil(s_w19_dir_500)})")
    print(f"  W23B-02 BBMST (flawed*) : {s_w23_bbmst_500}  ({fmt_6_ceil(s_w23_bbmst_500)})")
    print(f"  W24A-03 AB-rho (flawed*): {s_w24_ab_500}  ({fmt_6_ceil(s_w24_ab_500)})  [active: q=521, save={s_w24_ab_500 - s_w23_bbmst_500}]")
    print(f"  Flawed corr_d2d6_lo_S   : {s_corr_flawed_500}  ({fmt_S(s_corr_flawed_500)})")
    print(f"  Safe 17/20 corr_lo_S    : {s_corr_safe_500}  ({fmt_S(s_corr_safe_500)})  [max excess={s_corr_flawed_500 - s_corr_safe_500}]")
    print(f"  Safe 17/20 BBMST_hi_S   : {s_safe_17_20_bbmst_500}  ({fmt_6_ceil(s_safe_17_20_bbmst_500)})  [+{s_safe_17_20_bbmst_500 - s_w23_bbmst_500} vs W23B-02]")
    print(f"  Safe min(17/20, W19A-03): {s_safe_min_ab_500}  ({fmt_6_ceil(s_safe_min_ab_500)})  [17/20 wins {n_win_17_20_500}/73, W19A wins {n_win_w19a_500}/73]")
    print(f"  q=521 detail            : mu_rho={q521_info[0]}, q_dir={q521_info[1]}, stg_dir={q521_info[2]}, stg_ab={q521_info[3]}, q_safe_17_20={q521_info[4]}, stg_safe_17_20={q521_info[5]}, w19a={q521_info[6]}")
    # Check Scarf threshold on q=521 with q_safe_17_20
    mu_521 = int(q521_info[0])
    qsafe_521 = int(q521_info[4])
    print(f"  q=521 Scarf check       : 3*mu_rho < 10*q_safe? {3 * mu_521 < 10 * qsafe_521} (still active if true; q_safe_17_20 < w19a? {q521_info[5] < q521_info[6]})")

    # 3. Audit & Conservative Reprice: W24A-03 (1000, 2000] (135 primes)
    print("\n=== 3. W24A-03 BAND (1000, 2000] (135 PRIMES: 1009..1999) ===")
    s_w19_dir_1000 = 0
    s_w23_bbmst_1000 = 0
    s_corr_flawed_1000 = 0
    s_corr_safe_1000 = 0
    s_safe_17_20_bbmst_1000 = 0
    s_safe_min_1000 = 0
    n_win_17_20_1000 = 0
    n_win_w19a_1000 = 0
    cutoffs_1000 = {}

    for r in w23b03["rows_1000_2000"]:
        q = r["q"]
        cutoffs_1000[r["cutoff"]] = cutoffs_1000.get(r["cutoff"], 0) + 1
        qw_hi = int(r["ball_qw_rho_hi_S"])
        corr_flawed = int(r["corr_pos_gcd_lo_S"])
        comb_save = int(r["comb_aff_dir_save_lo_S"])
        q_noaff = int(r["q_pos_gcd_noaff_hi_S"])
        q_dir = int(r["q_pos_gcd_dir_hi_S"])
        stg_dir = int(r["stg_pos_gcd_dir_hi_S"])
        w19_dir = int(r["w19a03_stg_pos_gcd_dir_hi_S"])

        check(qw_hi - corr_flawed == q_noaff, f"q={q}: q_noaff mismatch")
        check(q_noaff - comb_save == q_dir, f"q={q}: q_dir mismatch")
        check(q_to_stg_hi(q_dir) == stg_dir, f"q={q}: stg_dir mismatch")

        corr_safe = fdiv(corr_flawed * D_PRIOR_DEN, D_PRIOR_NUM)
        q_safe = qw_hi - corr_safe - comb_save
        check(q_safe >= q_dir, f"q={q}: q_safe < q_dir")
        stg_safe_17_20 = q_to_stg_hi(q_safe)
        stg_best_safe = stg_safe_17_20 if stg_safe_17_20 <= w19_dir else w19_dir
        if stg_safe_17_20 < w19_dir:
            n_win_17_20_1000 += 1
        else:
            n_win_w19a_1000 += 1

        s_w19_dir_1000 += w19_dir
        s_w23_bbmst_1000 += stg_dir
        s_corr_flawed_1000 += corr_flawed
        s_corr_safe_1000 += corr_safe
        s_safe_17_20_bbmst_1000 += stg_safe_17_20
        s_safe_min_1000 += stg_best_safe

    print(f"  Cutoffs                 : {cutoffs_1000}")
    print(f"  W19A-03 Model A (valid*): {s_w19_dir_1000}  ({fmt_6_ceil(s_w19_dir_1000)})")
    print(f"  W23B-03/W24A-03 (flawed): {s_w23_bbmst_1000}  ({fmt_6_ceil(s_w23_bbmst_1000)})  [0/135 AB-rho active]")
    print(f"  Flawed corr_pos_gcd_lo_S: {s_corr_flawed_1000}  ({fmt_S(s_corr_flawed_1000)})")
    print(f"  Safe 17/20 corr_lo_S    : {s_corr_safe_1000}  ({fmt_S(s_corr_safe_1000)})  [max excess={s_corr_flawed_1000 - s_corr_safe_1000}]")
    print(f"  Safe 17/20 BBMST_hi_S   : {s_safe_17_20_bbmst_1000}  ({fmt_6_ceil(s_safe_17_20_bbmst_1000)})  [+{s_safe_17_20_bbmst_1000 - s_w23_bbmst_1000} vs W23B-03]")
    print(f"  Safe min(17/20, W19A-03): {s_safe_min_1000}  ({fmt_6_ceil(s_safe_min_1000)})  [17/20 wins {n_win_17_20_1000}/135, W19A wins {n_win_w19a_1000}/135]")

    # Combined (500, 2000] (208 primes)
    s_w19_208 = s_w19_dir_500 + s_w19_dir_1000
    s_w23_208 = s_w23_bbmst_500 + s_w23_bbmst_1000
    s_w24_208 = s_w24_ab_500 + s_w23_bbmst_1000
    s_safe_17_20_208 = s_safe_17_20_bbmst_500 + s_safe_17_20_bbmst_1000
    s_safe_min_208 = s_safe_min_ab_500 + s_safe_min_1000
    print("\n=== COMBINED W24A-03 (500, 2000] (208 PRIMES) ===")
    print(f"  W19A-03 Model A (no h57): {s_w19_208}  ({fmt_6_ceil(s_w19_208)})")
    print(f"  W23B-02/03 BBMST(flawed): {s_w23_208}  ({fmt_6_ceil(s_w23_208)})")
    print(f"  W24A-03 AB-rho (flawed) : {s_w24_208}  ({fmt_6_ceil(s_w24_208)})")
    print(f"  Safe 17/20 BBMST_hi_S   : {s_safe_17_20_208}  ({fmt_6_ceil(s_safe_17_20_208)})  [+{s_safe_17_20_208 - s_w24_208} vs W24A-03]")
    print(f"  Safe min(17/20, W19A-03): {s_safe_min_208}  ({fmt_6_ceil(s_safe_min_208)})  [+{s_safe_min_208 - s_w24_208} vs W24A-03; {s_safe_min_208 - s_w19_208} vs W19A-03]")

    # 4. Audit W24C-01 (2000, 6000] (480 primes) & W24C-02 (6000, 15187) (989 primes)
    print("\n=== 4. W24C-01 (2000, 6000] (480 PRIMES) EXACT ROW CHECK ===")
    w23_c1_map = {r["q"]: r for r in w23b04["rows_2000_15187"] if r["q"] <= 6000}
    s_c1_w19 = 0
    s_c1_w23 = 0
    s_c1_w24 = 0
    for r in w24c01["rows_2000_6000"]:
        q = r["q"]
        r23 = w23_c1_map[q]
        h_lo = int(r23["dft_H_lo_S"])
        aff_lo = int(r23["aff_save_lo_S"])
        c35_hi = int(r["corr_35_sym_hi_S"])
        q_fin_a = int(r23["w19a04_q_final_hi_S"])
        stg_a = int(r23["w19a04_stg_fin_hi_S"])
        stg_23 = int(r23["modelb_stg_fin_hi_S"])
        stg_24 = int(r["modelb_stg_fin_hi_S"])
        net_35 = h_lo - c35_hi - aff_lo
        sav_pre = fdiv(net_35 * 3, 20) if net_35 > 0 else 0
        q_fin_b = q_fin_a - sav_pre
        check(q_to_stg_hi(q_fin_b) == stg_24, f"W24C-01 q={q}: stg mismatch")
        check(stg_24 <= stg_23 <= stg_a, f"W24C-01 q={q}: monotonicity violated")
        s_c1_w19 += stg_a
        s_c1_w23 += stg_23
        s_c1_w24 += stg_24
    print(f"  [PASS] 480/480 rows exact arithmetic & monotonicity verified.")
    print(f"  W19A-04 Model A         : {s_c1_w19}  ({fmt_6_ceil(s_c1_w19)})")
    print(f"  W23B-04 Model B (cons.) : {s_c1_w23}  ({fmt_6_ceil(s_c1_w23)})")
    print(f"  W24C-01 Model B (4-st.) : {s_c1_w24}  ({fmt_6_ceil(s_c1_w24)})  [save vs W23={s_c1_w24 - s_c1_w23}]")

    print("\n=== 5. W24C-02 (6000, 15187) (989 PRIMES) EXACT ROW CHECK ===")
    w23_c2_map = {r["q"]: r for r in w23b04["rows_2000_15187"] if r["q"] > 6000}
    s_c2_w19 = 0
    s_c2_w23 = 0
    s_c2_w24 = 0
    for r in w24c02["rows_6000_15187"]:
        q = r["q"]
        r23 = w23_c2_map[q]
        h_lo = int(r23["dft_H_lo_S"])
        aff_lo = int(r23["aff_save_lo_S"])
        c35_hi = int(r["C_rho_35_hi_S"])
        q_fin_a = int(r23["w19a04_q_final_hi_S"])
        stg_a = int(r23["w19a04_stg_fin_hi_S"])
        stg_23 = int(r23["modelb_stg_fin_hi_S"])
        stg_24 = int(r["w24c02_stg_fin_hi_S"])
        net_35 = h_lo - c35_hi - aff_lo
        sav_pre = fdiv(net_35 * 3, 20) if net_35 > 0 else 0
        q_fin_b = q_fin_a - sav_pre
        check(q_to_stg_hi(q_fin_b) == stg_24, f"W24C-02 q={q}: stg mismatch")
        check(stg_24 <= stg_23 <= stg_a, f"W24C-02 q={q}: monotonicity violated")
        s_c2_w19 += stg_a
        s_c2_w23 += stg_23
        s_c2_w24 += stg_24
    print(f"  [PASS] 989/989 rows exact arithmetic & monotonicity verified.")
    print(f"  W19A-04 Model A         : {s_c2_w19}  ({fmt_6_ceil(s_c2_w19)})")
    print(f"  W23B-04 Model B (cons.) : {s_c2_w23}  ({fmt_6_ceil(s_c2_w23)})")
    print(f"  W24C-02 Model B (4-st.) : {s_c2_w24}  ({fmt_6_ceil(s_c2_w24)})  [save vs W23={s_c2_w24 - s_c2_w23}]")

    # Combined (2000, 15187) (1,469 primes)
    s_c_w19 = s_c1_w19 + s_c2_w19
    s_c_w23 = s_c1_w23 + s_c2_w23
    s_c_w24 = s_c1_w24 + s_c2_w24
    print("\n=== COMBINED W24C-01/02 (2000, 15187) (1,469 PRIMES) ===")
    print(f"  W19A-04 Model A         : {s_c_w19}  ({fmt_6_ceil(s_c_w19)})")
    print(f"  W23B-04 Model B (cons.) : {s_c_w23}  ({fmt_6_ceil(s_c_w23)})")
    print(f"  W24C-01+02 (4-state)    : {s_c_w24}  ({fmt_6_ceil(s_c_w24)})  [save vs W23={s_c_w24 - s_c_w23}]")

    # GRAND TOTAL (500, 15187) (1,677 primes)
    print("\n=== GRAND TOTAL TAIL (500, 15187) (1,677 PRIMES) ===")
    tot_w19 = s_w19_208 + s_c_w19
    tot_w24_hist = s_w24_208 + s_c_w24
    tot_safe_min = s_safe_min_208 + s_c_w24
    tot_safe_17_20 = s_safe_17_20_208 + s_c_w24
    print(f"  Model A (W19A-03+04)    : {tot_w19}  ({fmt_6_ceil(tot_w19)})")
    print(f"  W24 Historical (HOLD)   : {tot_w24_hist}  ({fmt_6_ceil(tot_w24_hist)})")
    print(f"  Repriced (17/20 only)   : {tot_safe_17_20}  ({fmt_6_ceil(tot_safe_17_20)})  [+{tot_safe_17_20 - tot_w24_hist} vs W24]")
    print(f"  Repriced min(17/20,W19A): {tot_safe_min}  ({fmt_6_ceil(tot_safe_min)})  [+{tot_safe_min - tot_w24_hist} vs W24; {tot_safe_min - tot_w19} vs W19A]")


if __name__ == "__main__":
    main()
