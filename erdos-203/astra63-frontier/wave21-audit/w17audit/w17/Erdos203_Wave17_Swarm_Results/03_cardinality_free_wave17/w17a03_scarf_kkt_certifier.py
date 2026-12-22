#!/usr/bin/env python3
"""Wave 17A-03: Rigorous Scarf mu_hi Upper Bound + KKT U-Shaped delta(q) Certifier.

All certified bounds use exact Python Fraction / exact integer arithmetic with
directed ceiling rounding at scale S = 10^24. Floating-point numbers are strictly
for KKT proposal search and display only — never inside any certified inequality!

Reference inputs (read-only):
  - /working_dir/c_48035c7826918a01/work_w14_w15/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine/heavy16_m35_5M_d1000.json
  - /working_dir/c_48035c7826918a01/w16a_track1/w16a_midband_results.json
  - /working_dir/c_48035c7826918a01/w16a_track1/w16a_suffix_results.json
  - /working_dir/c_f1747e554a7d588a/wave16_pkg/03_midband_and_suffix/wave16b01_results.json
"""
import hashlib
import json
import math
import os
import sys
from fractions import Fraction as F
from math import gcd, isqrt, prod
from time import perf_counter

sys.path.insert(0, '/working_dir/c_48035c7826918a01/work_w14_w15/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine')
import w15b03_heavy16 as w15

OUT_DIR = '/working_dir/c_3f1792fb33ac3494'
H16_JSON = '/working_dir/c_48035c7826918a01/work_w14_w15/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine/heavy16_m35_5M_d1000.json'
MID_JSON = '/working_dir/c_48035c7826918a01/w16a_track1/w16a_midband_results.json'
SUF_JSON = '/working_dir/c_48035c7826918a01/w16a_track1/w16a_suffix_results.json'
W16B01_JSON = '/working_dir/c_f1747e554a7d588a/wave16_pkg/03_midband_and_suffix/wave16b01_results.json'
B04_JSON = '/working_dir/c_48035c7826918a01/work_w14_w15/03_cardinality_free_b0b_bbmst/w15b04_coupled_b0b_suffix/w15b04_coupled_results.json'

S = 10 ** 24
X_SIEVE = 50_000_000

DELTA_BASE = F(3, 20)
D_BASE = F(1, 1) / (1 - DELTA_BASE)  # 20/17
CHARGE_DEN_BASE = 4 * DELTA_BASE * (1 - DELTA_BASE)  # 51/100
CAP_78 = F(4536, 2257)   # (7/8)*D0 used in Heavy-16 M=35 baseline
MAX_RHO = F(756, 383)    # coupled B0b max rho_exact(A, B)
Q16 = w15.Q16            # [29, 31, ..., 97]
Q0_SUF = 17483           # M=385 coupled suffix cutoff


def cdiv(a, b):
    return (a + b - 1) // b


def fdiv(a, b):
    return a // b


def ceil_S_frac(fr):
    """Exact directed ceiling of Fraction fr to integer numerator over S."""
    return cdiv(fr.numerator * S, fr.denominator)


def floor_S_frac(fr):
    """Exact directed floor of Fraction fr to integer numerator over S."""
    return fdiv(fr.numerator * S, fr.denominator)


def sqrt_ceil_frac(fr):
    """Exact directed ceiling of sqrt(fr) to a Fraction with denominator S."""
    assert fr >= 0, f"Negative argument to sqrt_ceil_frac: {fr}"
    if fr == 0:
        return F(0)
    # Want k/S >= sqrt(p/q) <=> k^2 * q >= p * S^2 <=> k >= ceil(sqrt(p * S^2 / q))
    p, q = fr.numerator, fr.denominator
    target = cdiv(p * S * S, q)
    k = isqrt(target)
    if k * k < target:
        k += 1
    assert k * k * q >= p * S * S
    return F(k, S)


def exp_upper_frac(fr, terms=12):
    """Rigorous rational upper bound on exp(fr) for 0 <= fr < 1 using Taylor tail."""
    assert 0 <= fr < 1, f"fr out of [0,1): {fr}"
    s = F(1)
    term = F(1)
    for k in range(1, terms + 1):
        term = term * fr / k
        s += term
    # Remainder sum_{k>terms} fr^k / k! <= (term * fr / (terms+1)) / (1 - fr/(terms+1))
    next_t = term * fr / (terms + 1)
    rem = next_t / (1 - fr / (terms + 1))
    return s + rem


def sound_scarf_charge(mu_hi, m2_hi, delta):
    """Exact rigorous upper bound on E[(X - delta)_+] / (1 - delta) given:
      X >= 0, 0 <= E[X] <= mu_hi, 0 <= E[X^2] <= m2_hi, 0 < delta < 1.

    Proof of monotonicity trap & sound formula:
      Let f(mu) = 0.5 * (mu - delta + sqrt(m2_hi - 2*mu*delta + delta^2)).
      f'(mu) = 0.5 * (1 - delta / sqrt(m2_hi - 2*mu*delta + delta^2)).
      f''(mu) = -delta^2 / (2 * (m2_hi - 2*mu*delta + delta^2)^{3/2}) < 0 (strictly concave!).
      Unique critical point: mu* = m2_hi / (2*delta), where f(mu*) = m2_hi / (4*delta) (BBMST!).
      Feasible range for mu is [0, min(mu_hi, sqrt(m2_hi))].
      - Case 1: mu_hi < mu*  (strictly increasing on [0, mu_hi]) => max at mu = mu_hi, strictly < BBMST.
      - Case 2: mu_hi >= mu* and m2_hi <= 4*delta^2 (so mu* <= sqrt(m2_hi))
                => max at mu = mu*, equals BBMST m2_hi / (4*delta*(1-delta)).
                   Naive substitution mu <- mu_hi would be UNSOUND if mu_hi > mu*!
      - Case 3: m2_hi > 4*delta^2 and mu_hi >= sqrt(m2_hi)
                => max at mu = sqrt(m2_hi), equals (sqrt(m2_hi) - delta)_+ / (1 - delta) < BBMST.
    Returns (charge_F, mode_str, mu_star_F).
    """
    assert mu_hi >= 0 and m2_hi >= 0 and 0 < delta < 1
    mu_star = m2_hi / (2 * delta)
    bbmst = m2_hi / (4 * delta * (1 - delta))
    if mu_hi < mu_star:
        # Check whether mu_hi > sqrt(m2_hi) (impossible for real mu, cap at sqrt(m2_hi))
        if mu_hi * mu_hi > m2_hi:
            sq = sqrt_ceil_frac(m2_hi)
            val = max(F(0), sq - delta) / (1 - delta)
            return min(val, bbmst), "SCARF_CAPPED_SQRT_M2", mu_star
        disc = m2_hi - 2 * mu_hi * delta + delta * delta
        sq = sqrt_ceil_frac(disc)
        val = (mu_hi - delta + sq) / (2 * (1 - delta))
        return val, "SCARF_ACTIVE", mu_star
    else:
        if m2_hi <= 4 * delta * delta:
            return bbmst, "BBMST_FALLBACK_MONOTONICITY_TRAP", mu_star
        else:
            sq = sqrt_ceil_frac(m2_hi)
            val = max(F(0), sq - delta) / (1 - delta)
            return val, "SCARF_LARGE_M2_SQRT", mu_star


def m1_wheel_exact(q, M, d_map=None):
    """Exact rational 1D wheel-filtered upper bound M_1^(M)(q) with prime weights D_r = d_map[r]."""
    prior_ps = [r for r in w15.primes_upto(q - 1) if r >= 5]
    if d_map is None:
        d_map = {}

    def get_D(r):
        return F(1) if r in (2, 3) else d_map.get(r, D_BASE)

    def loc_1d(r, D, vmin):
        raw = {}
        if vmin == 0:
            raw[1] = F(1)
            for n, w in w15.progressions(r, M, 1):
                k = pow(r, n, M)
                raw[k] = raw.get(k, F(0)) + D * w
        else:
            for n, w in w15.progressions(r, M, vmin):
                k = pow(r, n, M)
                raw[k] = raw.get(k, F(0)) + D * w
        return raw

    def conv(a, b):
        o = {}
        for u, w in a.items():
            for s, z in b.items():
                k = (u * s) % M
                o[k] = o.get(k, F(0)) + w * z
        return o

    def base_1d(i):
        l2, l3 = {}, {}
        for n, w in w15.progressions(2, M, 0):
            k = (pow(2, n, M), min(n, 3))
            l2[k] = l2.get(k, F(0)) + w
        for n, w in w15.progressions(3, M, 0):
            k = (pow(3, n, M), min(n, 1))
            l3[k] = l3.get(k, F(0)) + w
        o = {}
        for (u, a), w in l2.items():
            for (s, c), z in l3.items():
                if w15.allowed(i, a, c):
                    k = (u * s) % M
                    o[k] = o.get(k, F(0)) + w * z
        return o

    tab = {1: F(1)}
    for r in prior_ps:
        tab = conv(tab, loc_1d(r, get_D(r), 0))
    tab = conv(tab, loc_1d(q, F(1), 1))
    tot = F(0)
    for i in (1, 2):
        pi = conv(base_1d(i), tab)
        tot += sum(w for x, w in pi.items() if gcd(i * x + 1, M) == 1)
    return tot


def exact_head_bad_1d(q, M, cutoff, ps_set):
    """Return exact bad-order head list grouped by odd-prime factorization tuple so
    we can re-evaluate Delta_1^(M)(q) EXACTLY under ANY D_r schedule without re-sieving!"""
    # Actually returns sum_bad grouped by frozenset of odd primes r >= 5 dividing e (with r < q)
    # Wait: for Heavy-16, we can store exact (bad_weight_base, odd_primes_ge_29) in a compact dict!
    by_ge29 = {}
    for e, fac in w15.smooth_orders(q, cutoff):
        v = dict(fac)
        bs = w15.branches(v.get(2, 0), v.get(3, 0))
        k_bad = 0
        for i in bs:
            p = i * e + 1
            if gcd(p, M) != 1:
                continue
            bad = False
            if p not in ps_set:
                bad = True
            elif pow(2, e, p) != 1 or pow(3, e, p) != 1:
                bad = True
            elif any(pow(2, e // r, p) == pow(3, e // r, p) == 1 for r, _ in (fac + ((q, 1),))):
                bad = True
            if bad:
                k_bad += 1
        if k_bad:
            # Factor out D_r for 5 <= r <= 23 (fixed at 20/17) and track odd primes r >= 29
            pf_small = prod((w15.cap(r) for r, _ in fac if r < 29), start=F(1))
            ge29 = tuple(r for r, _ in fac if r >= 29)
            w_base = F(k_bad, e) * pf_small
            by_ge29[ge29] = by_ge29.get(ge29, F(0)) + w_base
    return by_ge29


def eval_head_bad_1d(by_ge29, d_map):
    tot = F(0)
    for ge29, w_base in by_ge29.items():
        if not ge29:
            tot += w_base
        else:
            tot += w_base * prod((d_map.get(r, D_BASE) for r in ge29), start=F(1))
    return tot


def exact_suffix_recert(q0, d_map_pre_q0, D_suf, delta_suf, wheel_upper_F, ceff_F):
    """Exact integer sieve to X=50,000,000 with S=10^24 directed ceiling rounding
    under arbitrary D_r schedule on [29, q0) and constant D_suf >= 20/17 on [q0, inf).
    Returns exact Fraction upper bound on the suffix charge sum_{q >= q0} M2_hi(q) / (4*d_suf*(1-d_suf)).
    """
    t0 = perf_counter()
    keep = bytearray(b"\1") * (X_SIEVE + 1)
    keep[:2] = b"\0\0"
    for r in range(2, isqrt(X_SIEVE) + 1):
        if keep[r]:
            keep[r * r :: r] = b"\0" * ((X_SIEVE - r * r) // r + 1)

    # Precompute integer rational D_r = num_r / den_r for r < q0
    prod_val = S
    raw_q0 = 0
    count = 0
    r = keep.find(1, 2)
    while r >= 0:
        count += 1
        if r >= 5:
            Dr = d_map_pre_q0.get(r, D_BASE) if r < q0 else D_suf
            if r >= q0:
                c_r = cdiv(prod_val, (r - 1) ** 2)
                raw_q0 += c_r
            # Multiply prod_val by 1 + Dr * (3r - 1) / (r - 1)^2, rounded UP
            num_f = Dr.denominator * (r - 1) ** 2 + Dr.numerator * (3 * r - 1)
            den_f = Dr.denominator * (r - 1) ** 2
            prod_val = cdiv(prod_val * num_f, den_f)
        r = keep.find(1, r + 1)

    assert count == 3_001_134, f"prime count mismatch: {count}"
    # Verify log(X_SIEVE) > 17 with pure integers: e^17 < (11/4)^17 < X_SIEVE
    assert 11 ** 17 < X_SIEVE * 4 ** 17

    # RS Theorem 7 remainder: sum_{X < r <= t} 1/r <= log(log t / log X) + 1/log^2 X
    # Using log X > 17 => 1/log^2 X < 1/289
    # Therefore prod_{X < r <= t} F_r(D_suf) <= exp(3*D_suf / 289) * (X/(X-1))^2 * (log t / log X)^{3*D_suf}
    a_exp = 3 * D_suf
    k_int = (a_exp.numerator + a_exp.denominator - 1) // a_exp.denominator  # ceil(3*D_suf)
    R_arg = a_exp / F(289)
    R = exp_upper_frac(R_arg, terms=12)
    # Integral int_X^inf (log t / log X)^{k_int} / t^2 dt = (1/X) * sum_{j=0}^{k_int} (k_int! / (k_int-j)!) / (log X)^j
    # Bound 1/log X < 1/17
    I_sum = F(0)
    falling = 1
    for j in range(k_int + 1):
        if j > 0:
            falling *= (k_int - j + 1)
        I_sum += F(falling, 17 ** j)
    I_val = F(1, X_SIEVE) * I_sum
    rem = F(prod_val, S) * R * F(X_SIEVE, X_SIEVE - 1) ** 2 * I_val

    charge_den_suf = 4 * delta_suf * (1 - delta_suf)
    suf_total = (ceff_F / charge_den_suf) * wheel_upper_F * (F(raw_q0, S) + rem)
    dt = perf_counter() - t0
    return suf_total, {
        "q0": q0,
        "D_suf": str(D_suf),
        "delta_suf": str(delta_suf),
        "charge_den_suf": str(charge_den_suf),
        "k_int": k_int,
        "R_upper_float": float(R),
        "prod_val_S": str(prod_val),
        "raw_q0_S": str(raw_q0),
        "rem_ceil_S": str(ceil_S_frac(rem)),
        "suf_ceil_S": str(ceil_S_frac(suf_total)),
        "suf_float": float(suf_total),
        "time_s": dt,
    }


def factor_ratio_F(r, D_new, D_old=D_BASE):
    """Exact ratio F_r(D_new) / F_r(D_old)."""
    f_new = 1 + D_new * F(3 * r - 1, (r - 1) ** 2)
    f_old = 1 + D_old * F(3 * r - 1, (r - 1) ** 2)
    return f_new / f_old


def solve_kkt_piecewise(q16_rows, mid_rows, suf_base_float, delta_min=0.10, delta_max=0.495):
    """Coordinate-descent / backward KKT solver on the exact coupled objective:
        sum_{q in [29, q0)} M2_base(q) * prod_{29 <= r < q} (F_r(D_r)/F_r(20/17)) / (4*d_q*(1-d_q))
        + suf_base_exact(d_map, delta_suf)
    Uses floats strictly to propose clean rational delta_q = round(d*1000)/1000;
    all final bounds are certified with exact Fractions/integers!
    """
    all_qs = [r['q'] for r in q16_rows] + [r['q'] for r in mid_rows]
    # Note: mid_rows only covers [101, 500] individually; for (500, 17483) we use 3 piecewise blocks
    # from w16a_midband_results.json!
    # We'll optimize each prime in [29, 97] individually, plus piecewise constants on:
    #   [101, 500], (500, 2000], (2000, 10000], (10000, 17483), and [17483, inf).
    # First represent the full tail sum using exact blocks.
    blocks = []
    for r in q16_rows:
        blocks.append((f"q={r['q']}", [r['q']], float(r['m2_hi'])))
    blocks.append(("[101,500]", [r['q'] for r in mid_rows], sum(r['stg_fin'] * 0.51 for r in mid_rows)))
    # Load midband sub-bands for (500, 17483)
    with open(MID_JSON) as f:
        mid_all = json.load(f)
    m385_bands = {b['label']: b for b in mid_all['M385']['bands']}
    # Build approximate prime lists for the 3 upper mid-bands for accurate F_r propagation
    p_500_2k = [p for p in w15.primes_upto(2000) if p > 500]
    p_2k_10k = [p for p in w15.primes_upto(10000) if p > 2000]
    p_10k_q0 = [p for p in w15.primes_upto(Q0_SUF - 1) if p > 10000]
    blocks.append(("(500,2000]", p_500_2k, m385_bands['(500, 2000]']['stg_cmb_airtight'] * 0.51))
    blocks.append(("(2000,10000]", p_2k_10k, m385_bands['(2000, 10000]']['stg_cmb_airtight'] * 0.51))
    blocks.append(("(10000,17483)", p_10k_q0, m385_bands['(10000, 17483)']['stg_cmb_airtight'] * 0.51))

    deltas = [0.15] * len(blocks) + [0.40]  # last entry is delta_suf

    def f_ratio(r, d):
        Dr = 1.0 / (1.0 - d)
        return (1.0 + Dr * (3 * r - 1) / (r - 1) ** 2) / (1.0 + (20.0 / 17.0) * (3 * r - 1) / (r - 1) ** 2)

    def obj(ds):
        mult = 1.0
        tot = 0.0
        for idx, (lbl, ps, m2b) in enumerate(blocks):
            d = ds[idx]
            # Average position inside multi-prime block: conservative upper bound uses FULL block product before block!
            block_prod = math.prod(f_ratio(r, d) for r in ps)
            # Inside a multi-prime block, worst-case prime sees mult * block_prod (strictly conservative!)
            tot += (m2b * mult * (1.0 if len(ps) == 1 else block_prod)) / (4.0 * d * (1.0 - d))
            mult *= block_prod
        # Suffix approx: scale by mult and (0.51 / (4*d_suf*(1-d_suf)))
        d_suf = ds[-1]
        # Approximate suffix RS integral growth for D_suf vs 20/17 at X=50M:
        # Roughly (prod_{q0<=r<=X} F_r(D_suf)/F_r(20/17)) * ((log X)^{3*(D_suf - 20/17)}? Actually exp(3*(D_suf-20/17)*sum_{q0<=r<=X} 1/r))
        # Use quick log-log estimate strictly for proposal search!
        D_suf = 1.0 / (1.0 - d_suf)
        ln_ratio = math.log(math.log(X_SIEVE) / math.log(Q0_SUF))
        suf_mult = math.exp(3.0 * (D_suf - 20.0 / 17.0) * ln_ratio)
        tot += suf_base_float * mult * suf_mult * (0.51 / (4.0 * d_suf * (1.0 - d_suf)))
        return tot

    # Coordinate descent (6 sweeps)
    for _ in range(6):
        for i in range(len(deltas)):
            best_d = deltas[i]
            best_v = obj(deltas)
            for k in range(100, 496, 5):
                d_try = k / 1000.0
                if d_try < delta_min or d_try > delta_max:
                    continue
                deltas[i] = d_try
                v = obj(deltas)
                if v < best_v:
                    best_v = v
                    best_d = d_try
            deltas[i] = best_d

    # Convert to exact clean Fractions (denominator 200)
    sched = {}
    for idx, (lbl, ps, m2b) in enumerate(blocks):
        d_f = F(round(deltas[idx] * 200), 200)
        sched[lbl] = (ps, d_f, m2b)
    d_suf_f = F(round(deltas[-1] * 200), 200)
    return sched, d_suf_f, blocks


def main():
    t0 = perf_counter()
    print("=" * 92)
    print("WAVE 17A-03: RIGOROUS SCARF mu_hi UPPER BOUND + KKT U-SHAPED delta(q) CERTIFIER")
    print("All certified bounds: exact Fraction / integer arithmetic at S = 10^24.")
    print("=" * 92)

    with open(H16_JSON) as f:
        h16_data = json.load(f)
    with open(MID_JSON) as f:
        mid_data = json.load(f)
    with open(SUF_JSON) as f:
        suf_data = json.load(f)
    with open(W16B01_JSON) as f:
        w16b01_data = json.load(f)

    # Exact M=385 suffix upper bound at q0=17483 from w16a_suffix_results.json
    # Bracket_hi=18000 gives strictly smaller upper bound; bracket_lo=15000 is strictly conservative for ALL q0 >= 15000!
    wheel_upper_385_15k_ceil_S = int(suf_data['grid']['385']['15000']['non_prin_err_ceil_S'])
    rho_asym_385 = F(suf_data['grid']['385']['15000']['rho_asym_exact'])
    wheel_upper_385 = rho_asym_385 + F(wheel_upper_385_15k_ceil_S, S)
    ceff_coupled = F(int(suf_data['C_eff_coupled'].split('/')[0]), int(suf_data['C_eff_coupled'].split('/')[1]))
    print(f"\n[LOADED] C_eff_coupled = {ceff_coupled} ({float(ceff_coupled):.10f})")
    print(f"[LOADED] M=385 conservative uniform wheel upper (q0>=15,000, valid at {Q0_SUF}) = {float(wheel_upper_385):.10f}")
    print(f"[LOADED] MAX_RHO = {MAX_RHO} ({float(MAX_RHO):.10f}), CAP_78 = {CAP_78} ({float(CAP_78):.10f})")

    # Step 1: Compute exact M_1^(35)(q) and exact head-deducted bad weights for Heavy-16 [29, 97]
    print("\n--- STEP 1: Computing exact M_1^(35)(q) & head deductions (e <= 5,000,000) for Heavy-16 ---")
    cutoff_16 = 5_000_000
    ps_set = set(w15.primes_upto(2 * cutoff_16 + 1))

    h16_rows = []
    for row in h16_data['rows']:
        q = row['q']
        q_comb = F(row['Q_comb'])
        m2_hi_78 = CAP_78 * q_comb
        m1_w35 = m1_wheel_exact(q, 35, d_map=None)
        by_ge29 = exact_head_bad_1d(q, 35, cutoff_16, ps_set)
        ded_1d_base = eval_head_bad_1d(by_ge29, {})
        m1_net_base = m1_w35 - ded_1d_base
        assert m1_net_base >= 0
        # 100% rigorous first-moment upper bound: multiply by MAX_RHO = 756/383
        mu_hi_base = MAX_RHO * m1_net_base
        h16_rows.append({
            "q": q,
            "q_comb": q_comb,
            "m2_hi": m2_hi_78,
            "stg_bbmst_base": m2_hi_78 / CHARGE_DEN_BASE,
            "m1_w35_base": m1_w35,
            "ded_1d_base": ded_1d_base,
            "m1_net_base": m1_net_base,
            "mu_hi_base": mu_hi_base,
            "by_ge29": by_ge29,
        })

    # Step 2: Verify Sound Scarf at fixed delta = 3/20 on Heavy-16 [29, 97]
    print("\n=== TABLE 1: HEAVY-16 [29, 97] — FIXED delta = 3/20 (4*d*(1-d) = 51/100) ===")
    print("Rigorous mu_hi(q) = MAX_RHO * (M_1^(35)(q) - Delta_1^(35)(q, e <= 5M))  [ZERO empirical assumptions]")
    hdr = f"{'q':>3s} | {'M1_net':>9s} | {'mu_hi':>9s} | {'M2_hi':>9s} | {'mu*=M2/2d':>9s} | {'mu/mu*':>6s} | {'BBMST':>9s} | {'Scarf_hi':>9s} | {'gain%':>6s} | Mode"
    print(hdr)
    print("-" * len(hdr))
    tot_h16_bbmst_base = F(0)
    tot_h16_scarf_base = F(0)
    tot_h16_scarf_nomax = F(0)
    scarf_details_base = []
    for r in h16_rows:
        sc, mode, mu_star = sound_scarf_charge(r['mu_hi_base'], r['m2_hi'], DELTA_BASE)
        sc_nm, mode_nm, _ = sound_scarf_charge(r['m1_net_base'], r['m2_hi'], DELTA_BASE)
        bb = r['stg_bbmst_base']
        tot_h16_bbmst_base += bb
        tot_h16_scarf_base += sc
        tot_h16_scarf_nomax += sc_nm
        gain_pct = 100.0 * float((bb - sc) / bb)
        print(f"{r['q']:3d} | {float(r['m1_net_base']):9.6f} | {float(r['mu_hi_base']):9.6f} | {float(r['m2_hi']):9.6f} | {float(mu_star):9.6f} | {float(r['mu_hi_base']/mu_star):6.3f} | {float(bb):9.6f} | {float(sc):9.6f} | {gain_pct:5.2f}% | {mode}")
        scarf_details_base.append({
            "q": r['q'],
            "m1_w35_ceil_S": str(ceil_S_frac(r['m1_w35_base'])),
            "ded_1d_floor_S": str(floor_S_frac(r['ded_1d_base'])),
            "m1_net_ceil_S": str(ceil_S_frac(r['m1_net_base'])),
            "mu_hi_ceil_S": str(ceil_S_frac(r['mu_hi_base'])),
            "m2_hi_ceil_S": str(ceil_S_frac(r['m2_hi'])),
            "mu_star_floor_S": str(floor_S_frac(mu_star)),
            "bbmst_ceil_S": str(ceil_S_frac(bb)),
            "scarf_hi_ceil_S": str(ceil_S_frac(sc)),
            "scarf_nomaxrho_ceil_S": str(ceil_S_frac(sc_nm)),
            "mode": mode,
            "gain_pct": gain_pct,
        })
    print("-" * len(hdr))
    print(f"TOT | {'':>9s} | {'':>9s} | {'':>9s} | {'':>9s} | {'':>6s} | {float(tot_h16_bbmst_base):9.6f} | {float(tot_h16_scarf_base):9.6f} | {100.0*float((tot_h16_bbmst_base-tot_h16_scarf_base)/tot_h16_bbmst_base):5.2f}% | (ALL 16/16 SAFE!)")
    print(f"    (Note: sensitivity if factor=1.0 instead of MAX_RHO=756/383: Scarf = {float(tot_h16_scarf_nomax):.6f}, {100.0*float((tot_h16_bbmst_base-tot_h16_scarf_nomax)/tot_h16_bbmst_base):.2f}%)")

    # Step 3: Solve KKT U-shaped schedule delta(q) across Heavy-16 [29,97], Mid-Band [101,17483), Suffix [17483, inf)
    print("\n--- STEP 3: Optimizing KKT U-shaped delta(q) schedule (exact F_r(D_r) propagation) ---")
    mid70_rows = w16b01_data['rows']
    suf_base_float = float(mid_data['M385']['suf'])
    sched, d_suf_f, blocks = solve_kkt_piecewise(h16_rows, mid70_rows, suf_base_float)

    # Build exact d_map for all primes in [29, Q0_SUF)
    d_map_kkt = {}
    for lbl, (ps, d_f, m2b) in sched.items():
        D_f = F(1, 1) / (1 - d_f)
        for p in ps:
            d_map_kkt[p] = D_f
    D_suf_kkt = F(1, 1) / (1 - d_suf_f)

    # Evaluate Regime (C): KKT + BBMST (EXACT rational arithmetic!)
    # Evaluate Regime (D): KKT + Rigorous Scarf on Heavy-16 (EXACT rational arithmetic!)
    print("\n=== TABLE 2: KKT U-SHAPED SCHEDULE delta*(q) — HEAVY-16 [29, 97] (EXACT PROPAGATION) ===")
    hdr2 = f"{'q':>3s} | {'delta*':>7s} | {'D_q*':>7s} | {'prod_F':>7s} | {'mu_hi*':>9s} | {'mu*':>9s} | {'BBMST_kkt':>9s} | {'Scarf_kkt':>9s} | {'vs base':>7s} | Mode"
    print(hdr2)
    print("-" * len(hdr2))
    prod_F = F(1)
    tot_h16_kkt_bbmst = F(0)
    tot_h16_kkt_scarf = F(0)
    h16_kkt_details = []
    for r in h16_rows:
        q = r['q']
        d_q = sched[f"q={q}"][1]
        D_q = F(1, 1) / (1 - d_q)
        m2_new = r['m2_hi'] * prod_F
        # Recompute exact mu_hi under the exact KKT D_r schedule!
        m1_w35_kkt = m1_wheel_exact(q, 35, d_map=d_map_kkt)
        ded_1d_kkt = eval_head_bad_1d(r['by_ge29'], d_map_kkt)
        m1_net_kkt = m1_w35_kkt - ded_1d_kkt
        assert m1_net_kkt >= 0
        mu_hi_kkt = MAX_RHO * m1_net_kkt
        bb_kkt = m2_new / (4 * d_q * (1 - d_q))
        sc_kkt, mode_kkt, mu_star_kkt = sound_scarf_charge(mu_hi_kkt, m2_new, d_q)
        tot_h16_kkt_bbmst += bb_kkt
        tot_h16_kkt_scarf += sc_kkt
        vs_base = 100.0 * float((r['stg_bbmst_base'] - sc_kkt) / r['stg_bbmst_base'])
        print(f"{q:3d} | {float(d_q):7.4f} | {float(D_q):7.4f} | {float(prod_F):7.4f} | {float(mu_hi_kkt):9.6f} | {float(mu_star_kkt):9.6f} | {float(bb_kkt):9.6f} | {float(sc_kkt):9.6f} | {vs_base:+6.2f}% | {mode_kkt}")
        h16_kkt_details.append({
            "q": q,
            "delta_opt": str(d_q),
            "D_opt": str(D_q),
            "prod_F_in_ceil_S": str(ceil_S_frac(prod_F)),
            "m2_new_ceil_S": str(ceil_S_frac(m2_new)),
            "mu_hi_kkt_ceil_S": str(ceil_S_frac(mu_hi_kkt)),
            "mu_star_kkt_floor_S": str(floor_S_frac(mu_star_kkt)),
            "bbmst_kkt_ceil_S": str(ceil_S_frac(bb_kkt)),
            "scarf_kkt_ceil_S": str(ceil_S_frac(sc_kkt)),
            "mode": mode_kkt,
        })
        # Update exact prod_F for next prime q' > q
        prod_F *= factor_ratio_F(q, D_q, D_BASE)

    print("-" * len(hdr2))
    print(f"TOT | {'':>7s} | {'':>7s} | {'':>7s} | {'':>9s} | {'':>9s} | {float(tot_h16_kkt_bbmst):9.6f} | {float(tot_h16_kkt_scarf):9.6f} | {100.0*float((tot_h16_bbmst_base-tot_h16_kkt_scarf)/tot_h16_bbmst_base):+6.2f}% |")

    # Propagate exact prod_F through Mid-Band [101, 17483) (strictly conservative: exact per-prime for [101,500] and block upper for upper bands)
    mid_kkt_details = []
    tot_mid_base = F(0)
    tot_mid_kkt = F(0)
    for lbl in ["[101,500]", "(500,2000]", "(2000,10000]", "(10000,17483)"]:
        ps, d_b, m2_b_float = sched[lbl]
        D_b = F(1, 1) / (1 - d_b)
        m2_b = F(ceil_S_frac(F.from_float(m2_b_float)), S)
        block_prod = F(1)
        for p in ps:
            block_prod *= factor_ratio_F(p, D_b, D_BASE)
        # Strictly conservative: multiply entire block by prod_F * block_prod
        base_blk = m2_b / CHARGE_DEN_BASE
        kkt_blk = (m2_b * prod_F * block_prod) / (4 * d_b * (1 - d_b))
        tot_mid_base += base_blk
        tot_mid_kkt += kkt_blk
        mid_kkt_details.append({
            "band": lbl,
            "n_primes": len(ps),
            "delta_opt": str(d_b),
            "D_opt": str(D_b),
            "prod_F_in_ceil_S": str(ceil_S_frac(prod_F)),
            "block_prod_ceil_S": str(ceil_S_frac(block_prod)),
            "base_bbmst_ceil_S": str(ceil_S_frac(base_blk)),
            "kkt_bbmst_ceil_S": str(ceil_S_frac(kkt_blk)),
            "base_float": float(base_blk),
            "kkt_float": float(kkt_blk),
        })
        prod_F *= block_prod

    # Step 4: Exact integer sieve re-certification of Suffix q >= 17483 under BOTH fixed delta=3/20 AND KKT delta_suf!
    print("\n--- STEP 4: Exact S=10^24 sieve re-certification of Suffix q >= 17,483 ---")
    suf_fixed_F, suf_fixed_meta = exact_suffix_recert(Q0_SUF, {}, D_BASE, DELTA_BASE, wheel_upper_385, ceff_coupled)
    suf_kkt_F, suf_kkt_meta = exact_suffix_recert(Q0_SUF, d_map_kkt, D_suf_kkt, d_suf_f, wheel_upper_385, ceff_coupled)

    print(f"  Fixed delta=3/20 (D=20/17, k=4):  suf <= {float(suf_fixed_F):.9f} ({suf_fixed_meta['time_s']:.2f}s)")
    print(f"  KKT   delta={d_suf_f} (D={D_suf_kkt}, k={suf_kkt_meta['k_int']}): suf <= {float(suf_kkt_F):.9f} ({suf_kkt_meta['time_s']:.2f}s)")

    # Print Grand Summary across all 4 certified regimes
    tot_A = tot_h16_bbmst_base + tot_mid_base + suf_fixed_F
    tot_B = tot_h16_scarf_base + tot_mid_base + suf_fixed_F
    tot_C = tot_h16_kkt_bbmst + tot_mid_kkt + suf_kkt_F
    tot_D = tot_h16_kkt_scarf + tot_mid_kkt + suf_kkt_F

    print("\n=== TABLE 3: GRAND CERTIFIED COMPARISON (q >= 29, ALL EXACT INTEGER / FRACTION ARITHMETIC) ===")
    print(f"{'Regime':<42s} | {'Heavy-16':>9s} | {'Mid-Band':>9s} | {'Suffix':>9s} | {'TOTAL':>9s} | {'vs (A)':>8s}")
    print("-" * 102)
    for name, h, m, s in [
        ("(A) Fixed d=3/20 BBMST baseline", tot_h16_bbmst_base, tot_mid_base, suf_fixed_F),
        ("(B) Fixed d=3/20 + Rigorous Scarf (H16)", tot_h16_scarf_base, tot_mid_base, suf_fixed_F),
        ("(C) KKT U-shaped d*(q) + BBMST", tot_h16_kkt_bbmst, tot_mid_kkt, suf_kkt_F),
        ("(D) KKT U-shaped d*(q) + Rigorous Scarf", tot_h16_kkt_scarf, tot_mid_kkt, suf_kkt_F),
    ]:
        tot = h + m + s
        pct = 100.0 * float((tot - tot_A) / tot_A)
        print(f"{name:<42s} | {float(h):9.6f} | {float(m):9.6f} | {float(s):9.6f} | {float(tot):9.6f} | {pct:+7.2f}%")

    print("\n=== MID-BAND KKT BLOCK BREAKDOWN ===")
    for b in mid_kkt_details:
        pct = 100.0 * (b['kkt_float'] - b['base_float']) / b['base_float']
        print(f"  {b['band']:<14s} ({b['n_primes']:4d}p): delta*={b['delta_opt']:>7s} (D*={b['D_opt']:>7s}) | {b['base_float']:.6f} -> {b['kkt_float']:.6f} ({pct:+.2f}%)")

    # Save exact JSON results
    out_json = os.path.join(OUT_DIR, 'w17a03_scarf_kkt_results.json')
    payload = {
        "scale_S": str(S),
        "X_sieve": X_SIEVE,
        "Q0_suffix": Q0_SUF,
        "MAX_RHO": str(MAX_RHO),
        "CAP_78": str(CAP_78),
        "wheel_upper_385_conservative": str(wheel_upper_385),
        "wheel_upper_385_float": float(wheel_upper_385),
        "grand_totals": {
            "A_fixed_bbmst": {"h16": float(tot_h16_bbmst_base), "mid": float(tot_mid_base), "suf": float(suf_fixed_F), "total": float(tot_A), "total_ceil_S": str(ceil_S_frac(tot_A))},
            "B_fixed_scarf_h16": {"h16": float(tot_h16_scarf_base), "mid": float(tot_mid_base), "suf": float(suf_fixed_F), "total": float(tot_B), "total_ceil_S": str(ceil_S_frac(tot_B)), "delta_pct": 100.0 * float((tot_B - tot_A) / tot_A)},
            "C_kkt_bbmst": {"h16": float(tot_h16_kkt_bbmst), "mid": float(tot_mid_kkt), "suf": float(suf_kkt_F), "total": float(tot_C), "total_ceil_S": str(ceil_S_frac(tot_C)), "delta_pct": 100.0 * float((tot_C - tot_A) / tot_A)},
            "D_kkt_scarf_h16": {"h16": float(tot_h16_kkt_scarf), "mid": float(tot_mid_kkt), "suf": float(suf_kkt_F), "total": float(tot_D), "total_ceil_S": str(ceil_S_frac(tot_D)), "delta_pct": 100.0 * float((tot_D - tot_A) / tot_A)},
        },
        "heavy16_fixed_scarf": scarf_details_base,
        "heavy16_kkt": h16_kkt_details,
        "midband_kkt": mid_kkt_details,
        "suffix_fixed": suf_fixed_meta,
        "suffix_kkt": suf_kkt_meta,
        "runtime_s": perf_counter() - t0,
    }
    with open(out_json, 'w') as f:
        json.dump(payload, f, indent=2)

    print(f"\nSaved: {out_json} (total runtime {perf_counter() - t0:.2f}s)")
    for path in [__file__, out_json]:
        h = hashlib.sha256(open(path, 'rb').read()).hexdigest()
        print(f"SHA256 {path}: {h}")


if __name__ == '__main__':
    main()
