#!/usr/bin/env python3
"""Wave 24A-02: Exact (A, B)-rho Audit & Verification on (250, 500].

Independently audits and verifies:
  /working_dir/c_602e86d6c48ff48b/w23b01_modelb_exact_250_500.py
  /working_dir/c_602e86d6c48ff48b/w23b01_modelb_exact_250_500_results.json

Checks performed (0 floats, 0 bare asserts, python3 -O clean):
  1. Constants, SHA-256 digests, and exact 42-prime set in (250, 500].
  2. rho_table.json pointwise soundness: 15/15 buckets satisfy 1 <= rho(A,B) <= MAX_RHO = 756/383,
     plus 15/15 base lambda(s,t) >= 0 and 45/45 telescoping reconstructions.
  3. Exact Model B joint (5, 7) local factor identities and 30/30 Mobius inversions (h > 0).
  4. Independent re-computation for ALL 42 primes of:
       - Model B 1D wheel-filtered means m1_wheel_hi_S and m1_rho_wheel_hi_S (exact directed ceiling).
       - Smooth-order enumeration up to CUT_D2 = 20,000,000: n_gen, n_adm, n_bad, n_surv,
         tail_d_odd_orders, max_a_bad, max_b_bad, exact s_max=16, t_max=9 grid coverage (0 overflows).
       - Exact head_bad_1d_lo_S and head_bad_1d_rho_lo_S (d_odd == 1), verifying exact match
         and pointwise rho-weighted soundness.
  5. Per-prime exact arithmetic verification:
       - Ball interval, D2+D6 correction, affine/D4 savings, tail, charge conversion (51/100).
       - Rational Scarf recomputation for both MAX_RHO and exact (A,B)-rho.
       - Monotonicity chain:
           0 <= exact (A,B)-rho <= MAX_RHO <= BBMST <= D2+D6_aff <= D2+D6_noaff
         and Model B <= W20A-04 Model A for both MAX_RHO and BBMST.
       - Pointwise mu soundness: 0 <= mu_rho_hi_S <= mu_maxrho_hi_S.
  6. Exact S = 10^24 aggregate sum verification across all 42 primes and saving vs MAX_RHO / BBMST.
  7. Static AST audit of this script for 0 float literals/calls and 0 bare assert statements.
"""
from collections import defaultdict
from fractions import Fraction as F
from math import gcd
from time import perf_counter
import ast
import hashlib
import json
import os
import sys

REF_SCRIPT = "/working_dir/c_602e86d6c48ff48b/w23b01_modelb_exact_250_500.py"
REF_JSON = "/working_dir/c_602e86d6c48ff48b/w23b01_modelb_exact_250_500_results.json"

W15B03_DIR = "/working_dir/c_57752a0240576781/master/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
W18_DIR = "/working_dir/c_f1747e554a7d588a/wave18_pkg/02_division2_explorations"
RHO_JSON = "/working_dir/c_f1747e554a7d588a/wave18_council/rho_table.json"

sys.path.insert(0, W15B03_DIR)
sys.path.insert(0, W18_DIR)

import w15b03_heavy16 as h16
import w18a06_pos_gcd_dir_buckets as w18

# ---------- Pinned Exact Constants ----------
S = 10 ** 24
B = 10 ** 40
DELTA = F(3, 20)
D_PRIOR = F(20, 17)
CHARGE_DEN = F(51, 100)  # 4 * DELTA * (1 - DELTA)
D0 = F(5184, 2257)
MAX_RHO = F(756, 383)
M_WHEEL = 385
S_MAX = 16
T_MAX = 9
DMAX = 2000
CUT_D2 = 20_000_000
CUT_SURV = 5_000_000
DIR_PRIMES = [5, 7, 11]


def check(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def cdiv(a, b):
    check(b > 0, "cdiv requires positive denominator")
    return -((-a) // b)


def q_to_stg_hi(q_S):
    return cdiv(q_S * CHARGE_DEN.denominator, CHARGE_DEN.numerator)


def q_to_stg_lo(q_S):
    return (q_S * CHARGE_DEN.denominator) // CHARGE_DEN.numerator


def scarf_rational_S(mu_hi_S, m2_hi_S, delta):
    """Exact rational nonnegative Scarf bound at integer scale S (zero floats)."""
    if mu_hi_S <= 0 or m2_hi_S <= 0:
        return 0, "ZERO"
    d_num, d_den = delta.numerator, delta.denominator
    one_minus_num = d_den - d_num
    if 2 * d_num * mu_hi_S <= d_den * m2_hi_S:
        num = d_den * mu_hi_S * m2_hi_S - d_num * mu_hi_S * mu_hi_S
        den = one_minus_num * m2_hi_S
        return cdiv(num, den), "SCARF_RATIONAL_ACTIVE"
    num = m2_hi_S * d_den * d_den
    den = 4 * d_num * one_minus_num
    return cdiv(num, den), "BBMST_CLAMP_MU_GE_STAR"


def fmt_dec_floor(scaled_int, scale=S, places=6):
    neg = scaled_int < 0
    v = -scaled_int if neg else scaled_int
    q, r = divmod(v, scale)
    frac_scaled = (r * (10 ** places)) // scale
    return f"{'-' if neg else ''}{q}.{frac_scaled:0{places}d}"


def fmt_dec_ceil(scaled_int, scale=S, places=6):
    if scaled_int < 0:
        return "-" + fmt_dec_floor(-scaled_int, scale, places)
    p10 = 10 ** places
    n = cdiv(scaled_int * p10, scale)
    q, r = divmod(n, p10)
    return f"{q}.{r:0{places}d}"


def fmt_pct_num(num, den, places=4):
    if den == 0:
        return "0." + "0" * places + "%"
    neg = (num < 0) ^ (den < 0)
    an = -num if num < 0 else num
    ad = -den if den < 0 else den
    p10 = 10 ** places
    scaled = (2 * an * 100 * p10 + ad) // (2 * ad)
    q, r = divmod(scaled, p10)
    sign = "-" if neg and scaled != 0 else "+"
    return f"{sign}{q}.{r:0{places}d}%"


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def ast_audit_no_floats_no_asserts(path):
    with open(path, "r", encoding="utf-8") as fh:
        src = fh.read()
    tree = ast.parse(src, filename=path)
    n_asserts = 0
    n_float_consts = 0
    n_float_calls = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            n_asserts += 1
        elif isinstance(node, ast.Constant) and isinstance(node.value, float):
            n_float_consts += 1
        elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "float":
            n_float_calls += 1
    return {
        "bare_asserts": n_asserts,
        "float_constants": n_float_consts,
        "float_calls": n_float_calls,
    }


def h_57_joint(u5, u7, D):
    if u5 == 0 and u7 == 0:
        return F(1)
    inv_D = F(1) / D
    if u5 == 1 and u7 == 0:
        return inv_D * 5 - 1
    if u5 == 0 and u7 == 1:
        return inv_D * 7 - 1
    if u5 == 1 and u7 == 1:
        return inv_D * 23 + 1
    if u5 >= 2 and u7 == 0:
        return inv_D * (5 ** u5 - 5 ** (u5 - 1))
    if u5 == 0 and u7 >= 2:
        return inv_D * (7 ** u7 - 7 ** (u7 - 1))
    if u5 >= 2 and u7 == 1:
        return inv_D * 6 * (5 ** u5 - 5 ** (u5 - 1))
    if u5 == 1 and u7 >= 2:
        return inv_D * 4 * (7 ** u7 - 7 ** (u7 - 1))
    return inv_D * (5 ** u5 - 5 ** (u5 - 1)) * (7 ** u7 - 7 ** (u7 - 1))


def audit_model_b_identities():
    def F_r(r, D):
        return 1 + D * F(3 * r - 1, (r - 1) ** 2)

    F5_1 = F_r(5, F(1))
    F7_1 = F_r(7, F(1))
    F5_D = F_r(5, D_PRIOR)
    F7_D = F_r(7, D_PRIOR)
    F5_F7_sep = F5_D * F7_D
    F57_joint = 1 + D_PRIOR * (F5_1 * F7_1 - 1)
    check(F5_1 == F(15, 8), f"F5(1)={F5_1}")
    check(F7_1 == F(14, 9), f"F7(1)={F7_1}")
    check(F5_F7_sep == F(5819, 1734), f"F5*F7={F5_F7_sep}")
    check(F57_joint == F(166, 51), f"F57_joint={F57_joint}")
    check(F57_joint / F5_F7_sep == F(5644, 5819), "ratio mismatch")

    n_mobius = 0
    for u5 in range(6):
        for u7 in range(5):
            s = F(0)
            for a in range(u5 + 1):
                for b in range(u7 + 1):
                    hv = h_57_joint(a, b, D_PRIOR)
                    check(hv > 0, f"Nonpositive h_57_joint({a},{b})={hv}")
                    s += hv
            exp = F(1) if (u5 == 0 and u7 == 0) else F((5 ** u5) * (7 ** u7)) / D_PRIOR
            check(s == exp, f"Mobius mismatch at ({u5},{u7}): {s} != {exp}")
            n_mobius += 1
    return {
        "F5_1": str(F5_1),
        "F7_1": str(F7_1),
        "F5_F7_sep": str(F5_F7_sep),
        "F57_joint": str(F57_joint),
        "ratio_joint_over_sep": str(F57_joint / F5_F7_sep),
        "mobius_cases_verified": n_mobius,
        "all_h_positive": True,
    }


def m1_rho_wheel_exact_modelb_S(q, all_ps, rho_map, M=M_WHEEL):
    """Independent exact directed-ceiling S=10^24 1D wheel-filtered Model B means."""
    prior_ps_ge11 = [r for r in all_ps if 11 <= r < q]

    def loc_1d_raw(r, D, vmin):
        raw = {}
        if vmin == 0:
            raw[1] = F(1)
            for n, w in h16.progressions(r, M, 1):
                k = pow(r, n, M)
                raw[k] = raw.get(k, F(0)) + D * w
        else:
            for n, w in h16.progressions(r, M, vmin):
                k = pow(r, n, M)
                raw[k] = raw.get(k, F(0)) + D * w
        return raw

    def conv_raw(a, b):
        o = {}
        for u, w in a.items():
            for s, z in b.items():
                k = (u * s) % M
                o[k] = o.get(k, F(0)) + w * z
        return o

    def loc_1d_S(r, D, vmin):
        return {k: cdiv(v.numerator * S, v.denominator) for k, v in loc_1d_raw(r, D, vmin).items()}

    def conv_S(a, b):
        o = {}
        for u, w in a.items():
            for s, z in b.items():
                k = (u * s) % M
                o[k] = o.get(k, 0) + w * z
        return {k: cdiv(w, S) for k, w in o.items()}

    def base_1d_by_AB_S(i):
        l2, l3 = {}, {}
        for n, w in h16.progressions(2, M, 0):
            k = (pow(2, n, M), min(n, 4))
            l2[k] = l2.get(k, F(0)) + w
        for n, w in h16.progressions(3, M, 0):
            k = (pow(3, n, M), min(n, 2))
            l3[k] = l3.get(k, F(0)) + w
        out = {}
        for (u, a), w in l2.items():
            for (s, c), z in l3.items():
                if h16.allowed(i, min(a, 3), min(c, 1)):
                    d = out.setdefault((a, c), {})
                    k = (u * s) % M
                    d[k] = d.get(k, F(0)) + w * z
        return {
            ab: {k: cdiv(v.numerator * S, v.denominator) for k, v in d.items()}
            for ab, d in out.items()
        }

    f57_1 = conv_raw(loc_1d_raw(5, F(1), 0), loc_1d_raw(7, F(1), 0))
    f57_joint = {k: D_PRIOR * v for k, v in f57_1.items()}
    f57_joint[1] = f57_joint.get(1, F(0)) + (1 - D_PRIOR)
    tab = {k: cdiv(v.numerator * S, v.denominator) for k, v in f57_joint.items()}

    for r in prior_ps_ge11:
        tab = conv_S(tab, loc_1d_S(r, D_PRIOR, 0))
    tab = conv_S(tab, loc_1d_S(q, F(1), 1))

    flat_tot_S = 0
    rho_tot_S = 0
    for i in (1, 2):
        by_ab = base_1d_by_AB_S(i)
        for (A, B_e), d_ab in by_ab.items():
            pi = conv_S(d_ab, tab)
            s_val = sum(w for x, w in pi.items() if gcd(i * x + 1, M) == 1)
            flat_tot_S += s_val
            rn, rd = rho_map[(A, B_e)].numerator, rho_map[(A, B_e)].denominator
            rho_tot_S += cdiv(s_val * rn, rd)
    return flat_tot_S, rho_tot_S


def audit_head_bad_orders_modelb(q, M, cutoff, d_max, ps_set, rho_map):
    """Independent enumeration of smooth orders e <= cutoff to audit bad orders & grid coverage."""
    head_bad_1d = F(0)
    head_bad_1d_rho = F(0)
    n_gen = 0
    n_adm = 0
    n_bad = 0
    n_surv = 0
    tail_d_odd_orders = 0
    max_a_bad = 0
    max_b_bad = 0
    overflow_a_count = 0
    overflow_b_count = 0
    a_bad_hist = defaultdict(int)
    b_bad_hist = defaultdict(int)

    for e, fac in h16.smooth_orders(q, cutoff):
        v = dict(fac)
        a, b = v.get(2, 0), v.get(3, 0)
        bs = h16.branches(a, b)
        n_gen += len(bs)
        k_bad = 0
        odd_w = F(1)
        if 5 in v or 7 in v:
            odd_w *= D_PRIOR
        for r, _ in fac:
            if r >= 11:
                odd_w *= D_PRIOR
        for i in bs:
            p = i * e + 1
            if gcd(p, M) != 1:
                continue
            n_adm += 1
            bad = False
            if p not in ps_set:
                bad = True
            elif pow(2, e, p) != 1 or pow(3, e, p) != 1:
                bad = True
            elif any(pow(2, e // r, p) == pow(3, e // r, p) == 1 for r, _ in (fac + ((q, 1),))):
                bad = True
            if bad:
                k_bad += 1
            else:
                n_surv += 1
        n_bad += k_bad
        if not k_bad:
            continue
        if a > max_a_bad:
            max_a_bad = a
        if b > max_b_bad:
            max_b_bad = b
        if a > S_MAX:
            overflow_a_count += k_bad
        if b > T_MAX:
            overflow_b_count += k_bad
        a_bad_hist[a] += k_bad
        b_bad_hist[b] += k_bad
        u_odd = e // ((1 << a) * (3 ** b))
        if u_odd > d_max:
            tail_d_odd_orders += 1
        base_w = (F(k_bad, u_odd) * odd_w) / (F(2) ** a) / (F(3) ** b)
        head_bad_1d += base_w
        head_bad_1d_rho += rho_map[(min(a, 4), min(b, 2))] * base_w

    head_bad_1d_lo_S = (head_bad_1d.numerator * S) // head_bad_1d.denominator
    head_bad_1d_rho_lo_S = (head_bad_1d_rho.numerator * S) // head_bad_1d_rho.denominator
    # Exact pointwise check: head_bad_1d_rho <= MAX_RHO * head_bad_1d
    check(head_bad_1d_rho <= MAX_RHO * head_bad_1d, f"q={q}: head_bad_1d_rho > MAX_RHO * head_bad_1d")
    return {
        "head_bad_1d_lo_S": head_bad_1d_lo_S,
        "head_bad_1d_rho_lo_S": head_bad_1d_rho_lo_S,
        "n_gen": n_gen,
        "n_adm": n_adm,
        "n_bad": n_bad,
        "n_surv": n_surv,
        "tail_d_odd_orders": tail_d_odd_orders,
        "max_a_bad": max_a_bad,
        "max_b_bad": max_b_bad,
        "overflow_a_count": overflow_a_count,
        "overflow_b_count": overflow_b_count,
    }


def main():
    t0 = perf_counter()
    out_dir = os.path.dirname(os.path.abspath(__file__))
    out_json = os.path.join(out_dir, "w24a02_verify_ab_rho_250_500_results.json")

    print("=" * 112)
    print("WAVE 24A-02: EXACT (A,B)-rho AUDIT & VERIFICATION ON (250, 500]")
    print("Guarantees: 0 floats | 0 bare asserts | python3 -O clean")
    print("=" * 112, flush=True)

    # 1. Load reference JSON and verify constants & hashes
    ref_script_sha = sha256_file(REF_SCRIPT)
    ref_json_sha = sha256_file(REF_JSON)
    rho_sha = sha256_file(RHO_JSON)

    with open(REF_JSON, "r", encoding="utf-8") as fh:
        ref = json.load(fh)

    c = ref["constants"]
    check(int(c["S"]) == S, "S mismatch")
    check(int(c["B"]) == B, "B mismatch")
    check(F(c["DELTA"]) == DELTA, "DELTA mismatch")
    check(F(c["D_PRIOR"]) == D_PRIOR, "D_PRIOR mismatch")
    check(F(c["CHARGE_DEN"]) == CHARGE_DEN, "CHARGE_DEN mismatch")
    check(F(c["CHARGE_DEN"]) == 4 * DELTA * (1 - DELTA), "CHARGE_DEN != 4*DELTA*(1-DELTA)")
    check(F(c["D0"]) == D0, "D0 mismatch")
    check(F(c["MAX_RHO"]) == MAX_RHO, "MAX_RHO mismatch")
    check(int(c["M_WHEEL"]) == M_WHEEL, "M_WHEEL mismatch")
    check(int(c["S_MAX"]) == S_MAX, "S_MAX mismatch")
    check(int(c["T_MAX"]) == T_MAX, "T_MAX mismatch")
    check(int(c["DMAX"]) == DMAX, "DMAX mismatch")
    check(int(c["CUT_D2"]) == CUT_D2, "CUT_D2 mismatch")
    check(int(c["CUT_SURV"]) == CUT_SURV, "CUT_SURV mismatch")
    check(c["DIR_PRIMES"] == DIR_PRIMES, "DIR_PRIMES mismatch")
    check(ref["references"]["rho_table_sha256"] == rho_sha, "rho_table.json SHA-256 mismatch")

    # 2. Verify exact 42-prime set in (250, 500]
    all_ps_500 = h16.primes_upto(500)
    expected_qs = [p for p in all_ps_500 if 250 < p <= 500]
    rows = ref["rows"]
    actual_qs = [int(r["q"]) for r in rows]
    check(len(expected_qs) == 42, f"Expected 42 primes in (250,500], got {len(expected_qs)}")
    check(actual_qs == expected_qs, "Prime list in JSON does not match exact sorted primes in (250,500]")
    print(f"[1/6] Constants & prime set verified: {len(actual_qs)} primes ({actual_qs[0]}..{actual_qs[-1]}).", flush=True)

    # 3. Verify rho_table.json pointwise bounds and lambda telescoping
    rho_map, _, lam_fn, n_tele = w18.verify_and_build_lambda(RHO_JSON)
    check(len(rho_map) == 15, f"Expected 15 (A,B) buckets, got {len(rho_map)}")
    max_rho_seen = F(0)
    for A in range(5):
        for B_e in range(3):
            rv = rho_map[(A, B_e)]
            check(F(1) <= rv <= MAX_RHO, f"rho({A},{B_e})={rv} out of [1, {MAX_RHO}]")
            if rv > max_rho_seen:
                max_rho_seen = rv
    check(max_rho_seen == MAX_RHO, f"max rho seen {max_rho_seen} != {MAX_RHO}")
    for s in range(S_MAX + 1):
        for t in range(T_MAX + 1):
            check(lam_fn(s, t) >= 0, f"lambda({s},{t}) < 0")
    print(f"[2/6] rho_table.json 15/15 in [1, 756/383], lambda >= 0 on {S_MAX+1}x{T_MAX+1}, {n_tele}/45 telescoping PASS.", flush=True)

    # 4. Verify Model B joint (5, 7) identities & Mobius inversion
    mb_audit = audit_model_b_identities()
    print(f"[3/6] Model B identities PASS: F57_joint={mb_audit['F57_joint']}, ratio={mb_audit['ratio_joint_over_sep']}, Mobius {mb_audit['mobius_cases_verified']}/30.", flush=True)

    # 5. Independent prime-by-prime audit across all 42 primes
    t_sieve = perf_counter()
    ps_set = set(h16.primes_upto(2 * CUT_D2 + 1))
    sieve_ms = int((perf_counter() - t_sieve) * 1000)
    print(f"[4/6] Sieved primes up to {2*CUT_D2+1:,} ({len(ps_set):,} primes) in {sieve_ms} ms. Auditing all 42 primes...", flush=True)

    global_max_a_bad = 0
    global_max_b_bad = 0
    total_overflow_a = 0
    total_overflow_b = 0
    n_grid_tight_a = 0
    n_grid_tight_b = 0
    scarf_active_mr_qs = []
    scarf_active_ex_qs = []

    sum_w20_bbmst = 0
    sum_w20_mr = 0
    sum_w21_mr = 0
    sum_noaff = 0
    sum_d2d6 = 0
    sum_bbmst = 0
    sum_mr = 0
    sum_ex = 0
    sum_tail = 0
    sum_dir = 0
    sum_surv_used = 0
    sum_surv_all = 0
    sum_mu_mr = 0
    sum_mu_ex = 0
    max_ball_width = 0

    prime_verdicts = []
    for r in rows:
        q = int(r["q"])
        check(int(r["cut_d2"]) == CUT_D2, f"q={q}: cut_d2 mismatch")
        check(int(r["cut_surv"]) == CUT_SURV, f"q={q}: cut_surv mismatch")
        check(int(r["dmax"]) == DMAX, f"q={q}: dmax mismatch")
        check(int(r["s_max"]) == S_MAX and int(r["t_max"]) == T_MAX, f"q={q}: grid mismatch")

        # Independent 1D wheel means
        m1_w_hi, m1_rho_hi = m1_rho_wheel_exact_modelb_S(q, all_ps_500, rho_map, M_WHEEL)
        check(m1_w_hi == int(r["m1_wheel_hi_S"]), f"q={q}: m1_wheel_hi_S mismatch")
        check(m1_rho_hi == int(r["m1_rho_wheel_hi_S"]), f"q={q}: m1_rho_wheel_hi_S mismatch")

        # Independent bad-order enumeration & grid coverage
        ho = audit_head_bad_orders_modelb(q, M_WHEEL, CUT_D2, DMAX, ps_set, rho_map)
        st = r["stats"]
        check(ho["n_gen"] == int(st["n_gen"]), f"q={q}: n_gen mismatch")
        check(ho["n_adm"] == int(st["n_adm"]), f"q={q}: n_adm mismatch")
        check(ho["n_bad"] == int(st["n_bad"]), f"q={q}: n_bad mismatch")
        check(ho["n_surv"] == int(st["n_surv"]), f"q={q}: n_surv mismatch")
        check(ho["tail_d_odd_orders"] == int(st["tail_d_odd_orders"]), f"q={q}: tail_d_odd_orders mismatch")
        check(ho["max_a_bad"] == int(st["max_a_bad"]), f"q={q}: max_a_bad mismatch")
        check(ho["max_b_bad"] == int(st["max_b_bad"]), f"q={q}: max_b_bad mismatch")
        check(ho["overflow_a_count"] == 0 and ho["overflow_b_count"] == 0, f"q={q}: grid overflow")
        check(ho["max_a_bad"] <= S_MAX and ho["max_b_bad"] <= T_MAX, f"q={q}: max_a/b > grid")
        check(ho["head_bad_1d_lo_S"] == int(r["head_bad_1d_lo_S"]), f"q={q}: head_bad_1d_lo_S mismatch")
        check(ho["head_bad_1d_rho_lo_S"] == int(r["head_bad_1d_rho_lo_S"]), f"q={q}: head_bad_1d_rho_lo_S mismatch")

        if ho["max_a_bad"] > global_max_a_bad:
            global_max_a_bad = ho["max_a_bad"]
        if ho["max_b_bad"] > global_max_b_bad:
            global_max_b_bad = ho["max_b_bad"]
        if ho["max_a_bad"] == S_MAX:
            n_grid_tight_a += 1
        if ho["max_b_bad"] == T_MAX:
            n_grid_tight_b += 1
        total_overflow_a += ho["overflow_a_count"]
        total_overflow_b += ho["overflow_b_count"]

        # Exact ball & D2+D6+D4 arithmetic
        qw_lo = int(r["ball_qw_rho_lo_S"])
        qw_hi = int(r["ball_qw_rho_hi_S"])
        bw = int(r["ball_qw_rho_width_S"])
        check(0 <= qw_lo <= qw_hi and qw_hi - qw_lo == bw, f"q={q}: ball interval mismatch")
        if bw > max_ball_width:
            max_ball_width = bw

        corr_lo = int(r["corr_d2d6_lo_S"])
        lin_M_lo = int(r["corr_d2d6_linear_M_lo_S"])
        d2_hi = int(r["corr_d2d6_delta2_hi_S"])
        check(corr_lo == 2 * lin_M_lo - d2_hi and corr_lo >= 0, f"q={q}: corr_d2d6_lo_S mismatch")

        q_noaff = int(r["q_d2d6_noaff_hi_S"])
        aff_save = int(r["aff_save_lo_S"])
        comb_save = int(r["comb_aff_dir_save_lo_S"])
        dir_incr = int(r["dir_incr_over_aff_lo_S"])
        q_d2d6 = int(r["q_d2d6_hi_S"])
        q_d2d4d6 = int(r["q_d2d4d6_hi_S"])
        gen_head = int(r["gen_head_lo_S"])
        tail_d2d6 = int(r["tail_d2d6_hi_S"])

        check(q_noaff == qw_hi - corr_lo and q_noaff >= 0, f"q={q}: q_noaff mismatch")
        check(q_d2d6 == q_noaff - aff_save and q_d2d6 >= 0, f"q={q}: q_d2d6 mismatch")
        check(q_d2d4d6 == q_noaff - comb_save and q_d2d4d6 >= 0, f"q={q}: q_d2d4d6 mismatch")
        check(comb_save >= aff_save and dir_incr >= 0, f"q={q}: affine/dir save ordering violated")
        check(tail_d2d6 == q_noaff - gen_head and tail_d2d6 >= 0, f"q={q}: tail_d2d6 mismatch")

        # Charge conversion (51/100)
        stg_noaff = int(r["stg_d2d6_noaff_hi_S"])
        stg_d2d6 = int(r["stg_d2d6_hi_S"])
        stg_bbmst = int(r["stg_d2d4d6_hi_S"])
        stg_tail = int(r["stg_tail_d2d6_hi_S"])
        stg_dir = int(r["stg_dir_incr_lo_S"])
        check(stg_noaff == q_to_stg_hi(q_noaff), f"q={q}: stg_noaff mismatch")
        check(stg_d2d6 == q_to_stg_hi(q_d2d6), f"q={q}: stg_d2d6 mismatch")
        check(stg_bbmst == q_to_stg_hi(q_d2d4d6), f"q={q}: stg_bbmst mismatch")
        check(stg_tail == q_to_stg_hi(tail_d2d6), f"q={q}: stg_tail mismatch")
        check(stg_dir == q_to_stg_lo(dir_incr), f"q={q}: stg_dir mismatch")

        # Exact mu soundness
        m1_net = max(0, m1_w_hi - ho["head_bad_1d_lo_S"])
        mu_mr_check = cdiv(m1_net * MAX_RHO.numerator, MAX_RHO.denominator)
        mu_ex_check = max(0, m1_rho_hi - ho["head_bad_1d_rho_lo_S"])
        check(mu_mr_check == int(r["mu_maxrho_hi_S"]), f"q={q}: mu_maxrho_hi_S mismatch")
        check(mu_ex_check == int(r["mu_rho_hi_S"]), f"q={q}: mu_rho_hi_S mismatch")
        check(0 <= mu_ex_check <= mu_mr_check, f"q={q}: mu_rho_hi_S > mu_maxrho_hi_S")

        # Independent rational Scarf check
        stg_mr_check, mode_mr_check = scarf_rational_S(mu_mr_check, q_d2d4d6, DELTA)
        stg_ex_check, mode_ex_check = scarf_rational_S(mu_ex_check, q_d2d4d6, DELTA)
        check(stg_mr_check == int(r["stg_d2d4d6_ratscarf_maxrho_hi_S"]), f"q={q}: MAX_RHO Scarf mismatch")
        check(mode_mr_check == r["scarf_mode_maxrho"], f"q={q}: MAX_RHO Scarf mode mismatch")
        check(stg_ex_check == int(r["stg_d2d4d6_ratscarf_hi_S"]), f"q={q}: exact (A,B)-rho Scarf mismatch")
        check(mode_ex_check == r["scarf_mode"], f"q={q}: exact (A,B)-rho Scarf mode mismatch")

        # Full monotonicity chain
        check(
            0 <= stg_ex_check <= stg_mr_check <= stg_bbmst <= stg_d2d6 <= stg_noaff,
            f"q={q}: monotonicity violated: ex={stg_ex_check}, mr={stg_mr_check}, bbmst={stg_bbmst}, d2d6={stg_d2d6}, noaff={stg_noaff}",
        )
        # Model B vs W20A-04 / W21A-03 deltas
        w20_bbmst = int(r["w20a04_bbmst_hi_S"])
        w20_mr = int(r["w20a04_maxrho_hi_S"])
        w21_mr = int(r["w21a03_maxrho_hi_S"])
        check(stg_bbmst <= w20_bbmst, f"q={q}: BBMST > W20A-04")
        check(stg_mr_check <= w20_mr, f"q={q}: MAX_RHO > W20A-04")
        check(int(r["delta_vs_w20_maxrho_S"]) == stg_mr_check - w20_mr, f"q={q}: delta_vs_w20 mismatch")
        check(int(r["delta_vs_w21_maxrho_S"]) == stg_mr_check - w21_mr, f"q={q}: delta_vs_w21 mismatch")

        if mode_mr_check == "SCARF_RATIONAL_ACTIVE":
            scarf_active_mr_qs.append(q)
        if mode_ex_check == "SCARF_RATIONAL_ACTIVE":
            scarf_active_ex_qs.append(q)

        sum_w20_bbmst += w20_bbmst
        sum_w20_mr += w20_mr
        sum_w21_mr += w21_mr
        sum_noaff += stg_noaff
        sum_d2d6 += stg_d2d6
        sum_bbmst += stg_bbmst
        sum_mr += stg_mr_check
        sum_ex += stg_ex_check
        sum_tail += stg_tail
        sum_dir += stg_dir
        sum_surv_used += int(r["n_surv_used"])
        sum_surv_all += ho["n_surv"]
        sum_mu_mr += mu_mr_check
        sum_mu_ex += mu_ex_check

        prime_verdicts.append({
            "q": q,
            "max_a_bad": ho["max_a_bad"],
            "max_b_bad": ho["max_b_bad"],
            "mu_rho_hi_S": str(mu_ex_check),
            "mu_maxrho_hi_S": str(mu_mr_check),
            "stg_exact_ab_hi_S": str(stg_ex_check),
            "stg_maxrho_hi_S": str(stg_mr_check),
            "stg_bbmst_hi_S": str(stg_bbmst),
            "saving_ab_vs_maxrho_S": str(stg_ex_check - stg_mr_check),
            "scarf_mode_ab": mode_ex_check,
            "scarf_mode_maxrho": mode_mr_check,
            "status": "PASS",
        })

    # 6. Verify exact S=10^24 aggregate sums against JSON summary
    sm = ref["summary"]
    check(int(sm["n_primes"]) == 42, "summary n_primes mismatch")
    check(int(sm["w20a04_bbmst_hi_S"]) == sum_w20_bbmst, "sum w20a04_bbmst mismatch")
    check(int(sm["w20a04_maxrho_hi_S"]) == sum_w20_mr, "sum w20a04_maxrho mismatch")
    check(int(sm["w21a03_naive_maxrho_hi_S"]) == sum_w21_mr, "sum w21a03_naive_maxrho mismatch")
    check(int(sm["exact_modelb_noaff_hi_S"]) == sum_noaff, "sum noaff mismatch")
    check(int(sm["exact_modelb_d2d6_hi_S"]) == sum_d2d6, "sum d2d6 mismatch")
    check(int(sm["exact_modelb_bbmst_hi_S"]) == sum_bbmst, "sum bbmst mismatch")
    check(int(sm["exact_modelb_maxrho_hi_S"]) == sum_mr, "sum maxrho mismatch")
    check(int(sm["exact_modelb_exact_ab_hi_S"]) == sum_ex, "sum exact_ab mismatch")
    check(int(sm["exact_modelb_tail_hi_S"]) == sum_tail, "sum tail mismatch")
    check(int(sm["exact_modelb_dir_incr_lo_S"]) == sum_dir, "sum dir_incr mismatch")
    check(int(sm["scarf_active_maxrho"]) == len(scarf_active_mr_qs), "scarf_active_maxrho mismatch")
    check(int(sm["scarf_active_exact_ab"]) == len(scarf_active_ex_qs), "scarf_active_exact_ab mismatch")
    check(int(sm["total_survivors_used_aff_d4"]) == sum_surv_used, "total_survivors_used mismatch")
    check(int(sm["total_survivors_up_to_cut_d2"]) == sum_surv_all, "total_survivors_all mismatch")
    check(int(sm["max_ball_interval_width_S"]) == max_ball_width, "max_ball_width mismatch")

    diff_ex_vs_mr = sum_ex - sum_mr
    diff_ex_vs_bbmst = sum_ex - sum_bbmst
    diff_ex_vs_w20 = sum_ex - sum_w20_mr
    diff_ex_vs_w21 = sum_ex - sum_w21_mr

    # 7. AST audit on reference script and this verification script
    self_ast = ast_audit_no_floats_no_asserts(os.path.abspath(__file__))
    ref_ast = ast_audit_no_floats_no_asserts(REF_SCRIPT)
    check(self_ast["bare_asserts"] == 0 and self_ast["float_constants"] == 0 and self_ast["float_calls"] == 0,
          f"Self AST audit failed: {self_ast}")
    check(ref_ast["bare_asserts"] == 0 and ref_ast["float_constants"] == 0 and ref_ast["float_calls"] == 0,
          f"Ref AST audit failed: {ref_ast}")

    # Monotonicity at aggregate sum level
    check(0 <= sum_ex <= sum_mr <= sum_bbmst <= sum_d2d6 <= sum_noaff, "Aggregate monotonicity violated")
    total_ms = int((perf_counter() - t0) * 1000)

    print(f"[5/6] All 42/42 primes PASS pointwise soundness, grid coverage (max a={global_max_a_bad}/{S_MAX}, b={global_max_b_bad}/{T_MAX}, overflows={total_overflow_a}/{total_overflow_b}), and monotonicity.")
    print(f"[6/6] Exact S=10^24 sums & AST audits PASS (self={self_ast}, ref={ref_ast}).")
    print("\n" + "=" * 112)
    print("=== WAVE 24A-02 AUDIT VERDICT: PASS (42/42 PRIMES) ===")
    print(f"Exact Model B (BBMST D2+D4+D6):       {fmt_dec_ceil(sum_bbmst)}  (exact_S={sum_bbmst})")
    print(f"Exact Model B (MAX_RHO RatScarf):     {fmt_dec_ceil(sum_mr)}  (exact_S={sum_mr}, active={len(scarf_active_mr_qs)}/42)")
    print(f"Exact Model B (exact (A,B)-rho):      {fmt_dec_ceil(sum_ex)}  (exact_S={sum_ex}, active={len(scarf_active_ex_qs)}/42)")
    print(f"Saving exact (A,B)-rho vs MAX_RHO:    {fmt_dec_floor(diff_ex_vs_mr)}  (exact_S={diff_ex_vs_mr}, {fmt_pct_num(diff_ex_vs_mr, sum_mr, 4)})")
    print(f"Saving exact (A,B)-rho vs BBMST:      {fmt_dec_floor(diff_ex_vs_bbmst)}  (exact_S={diff_ex_vs_bbmst}, {fmt_pct_num(diff_ex_vs_bbmst, sum_bbmst, 4)})")
    print(f"Saving exact (A,B)-rho vs W20A-04:    {fmt_dec_floor(diff_ex_vs_w20)}  (exact_S={diff_ex_vs_w20}, {fmt_pct_num(diff_ex_vs_w20, sum_w20_mr, 4)})")
    print(f"Saving exact (A,B)-rho vs W21A-03:    {fmt_dec_floor(diff_ex_vs_w21)}  (exact_S={diff_ex_vs_w21}, {fmt_pct_num(diff_ex_vs_w21, sum_w21_mr, 4)})")
    print(f"Grid tightness: max_a_bad=={S_MAX} on {n_grid_tight_a}/42 primes | max_b_bad=={T_MAX} on {n_grid_tight_b}/42 primes | overflows=0/0")
    print(f"Runtime: {total_ms} ms (sieve={sieve_ms} ms)")

    payload = {
        "wave": "24A-02",
        "band": "(250, 500]",
        "goal": "Exact (A,B)-rho Audit & Verification on (250, 500]",
        "verdict": "PASS",
        "python_optimize_flag": sys.flags.optimize,
        "references": {
            "ref_script": REF_SCRIPT,
            "ref_script_sha256": ref_script_sha,
            "ref_json": REF_JSON,
            "ref_json_sha256": ref_json_sha,
            "rho_table_sha256": rho_sha,
        },
        "ast_audit": {
            "verifier_script": self_ast,
            "reference_script": ref_ast,
        },
        "grid_coverage": {
            "s_max": S_MAX,
            "t_max": T_MAX,
            "global_max_a_bad": global_max_a_bad,
            "global_max_b_bad": global_max_b_bad,
            "n_primes_at_s_max": n_grid_tight_a,
            "n_primes_at_t_max": n_grid_tight_b,
            "overflow_a_count": total_overflow_a,
            "overflow_b_count": total_overflow_b,
            "coverage_pct": "100%",
        },
        "lambda_and_rho_audit": {
            "n_rho_buckets": len(rho_map),
            "all_rho_in_1_to_max_rho": True,
            "max_rho_exact": str(MAX_RHO),
            "all_lambda_nonnegative_on_grid": True,
            "telescoping_cases_passed": n_tele,
        },
        "model_b_identity_audit": mb_audit,
        "summary": {
            "n_primes": len(prime_verdicts),
            "exact_modelb_noaff_hi_S": str(sum_noaff),
            "exact_modelb_d2d6_hi_S": str(sum_d2d6),
            "exact_modelb_bbmst_hi_S": str(sum_bbmst),
            "exact_modelb_bbmst_dec6_ceil": fmt_dec_ceil(sum_bbmst),
            "exact_modelb_maxrho_hi_S": str(sum_mr),
            "exact_modelb_maxrho_dec6_floor": fmt_dec_floor(sum_mr),
            "exact_modelb_maxrho_dec6_ceil": fmt_dec_ceil(sum_mr),
            "exact_modelb_exact_ab_hi_S": str(sum_ex),
            "exact_modelb_exact_ab_dec6_floor": fmt_dec_floor(sum_ex),
            "exact_modelb_exact_ab_dec6_ceil": fmt_dec_ceil(sum_ex),
            "diff_exact_ab_vs_maxrho_S": str(diff_ex_vs_mr),
            "diff_exact_ab_vs_maxrho_dec6_floor": fmt_dec_floor(diff_ex_vs_mr),
            "pct_exact_ab_vs_maxrho": fmt_pct_num(diff_ex_vs_mr, sum_mr, 4),
            "diff_exact_ab_vs_bbmst_S": str(diff_ex_vs_bbmst),
            "pct_exact_ab_vs_bbmst": fmt_pct_num(diff_ex_vs_bbmst, sum_bbmst, 4),
            "diff_exact_ab_vs_w20a04_S": str(diff_ex_vs_w20),
            "pct_exact_ab_vs_w20a04": fmt_pct_num(diff_ex_vs_w20, sum_w20_mr, 4),
            "diff_exact_ab_vs_w21a03_S": str(diff_ex_vs_w21),
            "pct_exact_ab_vs_w21a03": fmt_pct_num(diff_ex_vs_w21, sum_w21_mr, 4),
            "sum_mu_maxrho_hi_S": str(sum_mu_mr),
            "sum_mu_exact_ab_hi_S": str(sum_mu_ex),
            "scarf_active_maxrho": len(scarf_active_mr_qs),
            "scarf_active_maxrho_qs": scarf_active_mr_qs,
            "scarf_active_exact_ab": len(scarf_active_ex_qs),
            "scarf_active_exact_ab_qs": scarf_active_ex_qs,
            "max_ball_interval_width_S": max_ball_width,
            "total_survivors_used_aff_d4": sum_surv_used,
            "total_survivors_up_to_cut_d2": sum_surv_all,
            "monotonicity_chain_pass": True,
            "zero_floats": True,
            "zero_bare_asserts": True,
        },
        "runtime_ms": {
            "sieve_ms": sieve_ms,
            "total_ms": total_ms,
        },
        "rows": prime_verdicts,
    }

    with open(out_json, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)
    print(f"\nSaved: {out_json}")
    print(f"SHA-256 verifier: {sha256_file(os.path.abspath(__file__))}")
    print(f"SHA-256 results:  {sha256_file(out_json)}")


if __name__ == "__main__":
    main()
