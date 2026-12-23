#!/usr/bin/env python3
"""W30-S9: Direct B0/B1 Tightening via exact cross_upper theorem for:
  - w27b04 (q in [211, 241], 7 primes at E=30M, NO DP1)
  - w28c01..04 (q in [251, 499], 42 primes at E=30M, NO DP1) — double-check W29-S3
  - w24a03 (q in [503, 1999], 208 primes at E=10M/5M, NO DP1)

Guarantees:
  - Pure int / fractions.Fraction arithmetic at scale S = 10^24.
  - Zero float literals anywhere.
  - Zero bare assert statements (python3 -B -O safe).
"""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, gcd, isqrt
from pathlib import Path
import json
import time

S = 10 ** 24
D = F(20, 17)
M_WHEEL = 385
CHARGE_NUM = 100
CHARGE_DEN = 51
E_CUT_30M = 30_000_000
W29_GLOBAL_TOTAL_S = 2377993048186900678702996

REF = Path('w28audit/bundles')
W23_DIR = Path('/working_dir/c_9c56483d0cfa6916')
OUT_DIR = Path('w29audit/out/cross_replay')

RHO_PATH = Path('w28audit/deliver/prior_w21/w17audit/deliver/rho_table.json')
MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def check(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def cdiv(a, b):
    check(b > 0, "cdiv denominator must be positive")
    return -((-a) // b)


def fdiv(a, b):
    check(b > 0, "fdiv denominator must be positive")
    return a // b


def ceil_frac(x):
    return -((-x.numerator) // x.denominator)


def q_to_stg_hi(q_S):
    return cdiv(q_S * CHARGE_NUM, CHARGE_DEN)


def fmt_S(val_S):
    if val_S < 0:
        return "-" + fmt_S(-val_S)
    return f"{val_S // S}.{val_S % S:024d}"


def fmt_12(val_S):
    neg = val_S < 0
    v = -val_S if neg else val_S
    scale = 10 ** 12
    scaled = (v * scale + (S // 2)) // S
    return f"{'-' if neg else ''}{scaled // scale}.{scaled % scale:012d}"


def coeff_C2(q):
    a = F(3 * q, 20)
    k = a.numerator // a.denominator + 1
    n = max(k, (2 * a).numerator // (2 * a).denominator)
    return (n - a) / F(q) * F(20, 17) / comb(n, 2)


def is_prime_det(n):
    if n < 2:
        return False
    for p in MR_BASES:
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in MR_BASES:
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def primes_up_to(n):
    sieve = bytearray(b'\x01') * (n + 1)
    sieve[0:2] = b'\x00\x00'
    for i in range(2, isqrt(n) + 1):
        if sieve[i]:
            sieve[i * i:n + 1:i] = b'\x00' * (((n - i * i) // i) + 1)
    return tuple(i for i in range(2, n + 1) if sieve[i])


def make_base_sum(rho):
    def g(A, B):
        return rho[(min(A, 4), min(B, 2))] / ((1 << A) * (3 ** B))

    def branch_count(a, b):
        return int(a >= 1 and not (a >= 3 and b >= 1)) + int((a >= 2 and b >= 1) or (a == 0 and b == 0))

    @lru_cache(None)
    def base_sum(A, B):
        a0 = A if A >= 4 else 4
        b0 = B if B >= 2 else 2
        out = F(0)
        for a in range(a0 + 2):
            aw = F(2, 1) if a == a0 + 1 else F(1, 1)
            for b in range(b0 + 2):
                bw = F(3, 2) if b == b0 + 1 else F(1, 1)
                bc = branch_count(a, b)
                if bc:
                    out += aw * bw * bc * g(A if A >= a else a, B if B >= b else b)
        return out

    return base_sum


def branches(a, b):
    out = ()
    if a >= 1 and not (a >= 3 and b >= 1):
        out += (1,)
    if (a >= 2 and b >= 1) or (a == 0 and b == 0):
        out += (2,)
    return out


def compute_cross_upper(q, e_cut, base_sum, all_primes):
    """Exact cross_upper theorem matching redteam_w28/joint_law/cross_upper.py
    and wave29_bundle/scripts/w29_s3_full42.py:
        E_q = 2*D*(D-1) * sum_{bad disj 5/7, e<=e_cut} weight * mass * base_sum(a, b)
    where:
        weight = (n_bad * 2^a * 3^b / e) * D^{#{r in ex : 11 <= r < q}}
        mass   = (1 / ((6 if v5 else 4) * (q - 1)))
                 * prod_{11 <= r < q} (1 + D/(r-1) if k=0 else 1 + k + 1/(r-1))
    """
    ps = tuple(p for p in all_primes if p <= q)
    other = ps[:-1]
    n_other = len(other)
    ps_prior = tuple(p for p in other if p >= 11)

    k0_fac = {}
    prod_k0 = F(1, 1)
    for r in ps_prior:
        val = F(1, 1) + D / (r - 1)
        k0_fac[r] = val
        prod_k0 *= val

    # Precompute reciprocal-scaled replacement factor for k>=1 to keep exact Fractions fast
    # mass_factor(r, k) = (1 + k + 1/(r-1)) / (1 + D/(r-1))
    @lru_cache(None)
    def repl_fac(r, k):
        return (F(1 + k, 1) + F(1, r - 1)) / k0_fac[r]

    n_gen = 0
    n_adm = 0
    n_bad = 0
    n_surv = 0
    n_disj = 0
    upper = F(0)
    two_d_dm1 = 2 * D * (D - 1)
    mass_v5 = prod_k0 / (6 * (q - 1))
    mass_v7 = prod_k0 / (4 * (q - 1))

    def dfs(i, e, ex):
        nonlocal n_gen, n_adm, n_bad, n_surv, n_disj, upper
        a = 0
        b = 0
        v5 = 0
        v7 = 0
        for r, k in ex:
            if r == 2:
                a = k
            elif r == 3:
                b = k
            elif r == 5:
                v5 = k
            elif r == 7:
                v7 = k
        br = branches(a, b)
        if br:
            n_gen += len(br)
            adm_e = 0
            bad_e = 0
            for idx_b in br:
                p = idx_b * e + 1
                if gcd(p, M_WHEEL) != 1:
                    continue
                adm_e += 1
                if (
                    not is_prime_det(p)
                    or pow(2, e, p) != 1
                    or pow(3, e, p) != 1
                    or any(pow(2, e // r, p) == 1 and pow(3, e // r, p) == 1 for r, _ in ex)
                ):
                    bad_e += 1
            n_adm += adm_e
            n_bad += bad_e
            n_surv += (adm_e - bad_e)
            if bad_e and ((v5 > 0) ^ (v7 > 0)):
                n_prior_11 = 0
                mass = mass_v5 if v5 > 0 else mass_v7
                for r, k in ex:
                    if 11 <= r < q:
                        n_prior_11 += 1
                        mass *= repl_fac(r, k)
                weight = F(bad_e * (1 << a) * (3 ** b), e) * (D ** n_prior_11)
                upper += two_d_dm1 * weight * mass * base_sum(a, b)
                n_disj += bad_e

        for j in range(i, n_other):
            p = other[j]
            ne = e * p
            if ne > e_cut:
                break
            k = 1
            while ne <= e_cut:
                dfs(j + 1, ne, ex + ((p, k),))
                ne *= p
                k += 1

    e_q = q
    k_q = 1
    while e_q <= e_cut:
        dfs(0, e_q, ((q, k_q),))
        e_q *= q
        k_q += 1

    return {
        'n_gen': n_gen,
        'n_adm': n_adm,
        'n_bad': n_bad,
        'n_surv': n_surv,
        'n_disj': n_disj,
        'upper_S': ceil_frac(upper * S),
    }


def main():
    t0 = time.monotonic_ns()
    rho = {
        (x['A'], x['B']): F(x['rho_exact'])
        for x in json.loads(RHO_PATH.read_text())['buckets'].values()
    }
    check(len(rho) == 15, f"expected 15 rho buckets, got {len(rho)}")
    base_sum = make_base_sum(rho)
    all_primes = primes_up_to(2000)

    # ------------------------------------------------------------------
    # BAND 1: w27b04 (q in [211, 241], 7 primes at E = 30M, NO DP1)
    # ------------------------------------------------------------------
    w27b04 = json.loads((REF / 'wave27/w27b04_q211_241_modelb_30m_results.json').read_text())
    w29s2 = json.loads((Path('w29audit/Wave29/scripts/reprice_w29_s2_q101_250_results.json')).read_text())
    w29s2_map = {r['q']: r for r in w29s2['rows']}

    b1_rows = []
    for r in w27b04['rows']:
        q = r['q']
        d = r['m2_decomposition']
        st = r['stats_30M']
        qw = int(d['qw_mb_hi_S'])
        corr30 = int(d['corr_pg_30M_lo_S'])
        comb_mb = int(d['comb_mb_all_save_lo_S'])
        diag_mb = int(d['diag_gen_mb_lo_S'])
        w24_S = int(r['w24a01_baseline']['stg_exact_ab_hi_S'])
        w29_S = int(w29s2_map[q]['reprice_S'])
        w29_1720_corr = (17 * corr30) // 20

        cu = compute_cross_upper(q, E_CUT_30M, base_sum, all_primes)
        census_ok = (cu['n_gen'], cu['n_adm'], cu['n_bad'], cu['n_surv']) == (
            st['n_gen'], st['n_adm'], st['n_bad'], st['n_surv']
        )
        check(census_ok, f"w27b04 q={q} census mismatch: {cu} vs {st}")

        ub30 = cu['upper_S']
        corr_cu = max(0, corr30 - ub30)
        corr_best = max(w29_1720_corr, corr_cu)
        q_pg = qw - corr_best
        m2_nodiag = q_pg - comb_mb
        m2_dropdiag = q_pg - diag_mb
        m2_best = min(m2_nodiag, m2_dropdiag)
        new_S = ceil_frac(coeff_C2(q) * F(q * q, 2) * m2_best)
        sel_S = min(w24_S, new_S)
        # Also verify our W29-S2 reproduction with 17/20
        q_pg_w29 = qw - w29_1720_corr
        m2_w29 = min(q_pg_w29 - comb_mb, q_pg_w29 - diag_mb)
        chk_w29 = ceil_frac(coeff_C2(q) * F(q * q, 2) * m2_w29)
        check(chk_w29 == w29_S, f"w27b04 q={q} W29-S2 check mismatch: {chk_w29} vs {w29_S}")

        b1_rows.append({
            'q': q,
            'cutoff': E_CUT_30M,
            'census_match': True,
            'n_gen': cu['n_gen'],
            'n_adm': cu['n_adm'],
            'n_bad': cu['n_bad'],
            'n_surv': cu['n_surv'],
            'n_disj_bad': cu['n_disj'],
            'w24_S': str(w24_S),
            'w29_s2_1720_S': str(w29_S),
            'corr30_S': str(corr30),
            'corr_1720_S': str(w29_1720_corr),
            'cross_ub30_S': str(ub30),
            'corr_cross_S': str(corr_cu),
            'method_used': 'cross_upper' if corr_cu >= w29_1720_corr else 'scale_17_20',
            'new_raw_S': str(new_S),
            'new_sel_S': str(sel_S),
            'recovery_vs_w29_S': str(sel_S - w29_S),
            'w29_s2_buggy_cross_ub_S': str(w29s2_map[q]['details']['cross_upper_exc_S']),
        })

    b1_sum_w24 = sum(int(r['w24_S']) for r in b1_rows)
    b1_sum_w29 = sum(int(r['w29_s2_1720_S']) for r in b1_rows)
    b1_sum_new = sum(int(r['new_sel_S']) for r in b1_rows)
    b1_sum_ub = sum(int(r['cross_ub30_S']) for r in b1_rows)
    b1_sum_corr = sum(int(r['corr30_S']) for r in b1_rows)
    b1_summary = {
        'band': 'w27b04 [211, 241]',
        'n_primes': len(b1_rows),
        'cutoff': E_CUT_30M,
        'census_matched_all': len(b1_rows),
        'sum_w24_S': str(b1_sum_w24),
        'sum_w29_s2_1720_S': str(b1_sum_w29),
        'sum_new_sel_S': str(b1_sum_new),
        'sum_corr30_S': str(b1_sum_corr),
        'sum_cross_ub30_S': str(b1_sum_ub),
        'recovery_vs_w29_S': str(b1_sum_new - b1_sum_w29),
        'recovery_vs_w29_dec12': fmt_12(b1_sum_new - b1_sum_w29),
        'diff_vs_w24_S': str(b1_sum_new - b1_sum_w24),
    }

    # ------------------------------------------------------------------
    # BAND 2: w28c01..04 (q in [251, 499], 42 primes at E = 30M, NO DP1)
    # ------------------------------------------------------------------
    w29s3 = json.loads((Path('w29audit/Wave29/scripts/w29_s3_full42_results.json')).read_text())
    w29s3_map = {r['q']: r for r in w29s3['rows']}
    w24a02 = {
        r['q']: r
        for r in json.loads((REF / 'wave24/w24a02_verify_ab_rho_250_500_results.json').read_text())['rows']
    }
    w28_map = {}
    slice_map = {}
    for fn, sl in [
        ('w28c01_q157_167_retry_and_q251_293_modelb_30m_results.json', 'C01'),
        ('w28c02_q307_367_modelb_30m_results.json', 'C02'),
        ('w28c03_q373_433_modelb_30m_results.json', 'C03'),
        ('w28c04_q439_499_modelb_30m_results.json', 'C04'),
    ]:
        for r in json.loads((REF / 'wave28' / fn).read_text())['rows']:
            if 251 <= r['q'] <= 500:
                w28_map[r['q']] = r
                slice_map[r['q']] = sl

    b2_rows = []
    for q in sorted(w28_map.keys()):
        r = w28_map[q]
        d = r['m2_decomposition']
        st = r['stats_30M']
        b24 = int(w24a02[q]['stg_exact_ab_hi_S'])
        qw = int(d['qw_mb_hi_S'])
        corr30 = int(d['corr_pg_30M_lo_S'])
        diag_lo = int(d['diag_gen_mb_lo_S'])
        cmb_lo = int(d['comb_mb_all_save_lo_S'])

        cu = compute_cross_upper(q, E_CUT_30M, base_sum, all_primes)
        census_ok = (cu['n_gen'], cu['n_adm'], cu['n_bad'], cu['n_surv']) == (
            st['n_gen'], st['n_adm'], st['n_bad'], st['n_surv']
        )
        check(census_ok, f"w28 q={q} census mismatch: {cu} vs {st}")

        ub30 = cu['upper_S']
        corr_cu = max(0, corr30 - ub30)
        q_pg = qw - corr_cu
        m2_best = min(q_pg - cmb_lo, q_pg - diag_lo)
        raw_S = ceil_frac(coeff_C2(q) * F(q * q, 2) * m2_best)
        sel_S = min(b24, raw_S)

        s3r = w29s3_map[q]
        exact_match_s3 = (ub30 == int(s3r['cross_ub30_S']) and sel_S == int(s3r['sel_30_cross_S']))
        check(exact_match_s3, f"w28 q={q} W29-S3 mismatch: ub {ub30} vs {s3r['cross_ub30_S']}, sel {sel_S} vs {s3r['sel_30_cross_S']}")

        b2_rows.append({
            'q': q,
            'slice': slice_map[q],
            'cutoff': E_CUT_30M,
            'census_match': True,
            'exact_match_w29s3': True,
            'n_gen': cu['n_gen'],
            'n_adm': cu['n_adm'],
            'n_bad': cu['n_bad'],
            'n_surv': cu['n_surv'],
            'n_disj_bad': cu['n_disj'],
            'w24_S': str(b24),
            'corr30_S': str(corr30),
            'cross_ub30_S': str(ub30),
            'sel_30_cross_S': str(sel_S),
            'tag': 'CONSERVATIVE_UPPER' if sel_S < b24 else 'NO_GO_RETAINED',
        })

    b2_sum_w24 = sum(int(r['w24_S']) for r in b2_rows)
    b2_sum_sel = sum(int(r['sel_30_cross_S']) for r in b2_rows)
    b2_sum_ub = sum(int(r['cross_ub30_S']) for r in b2_rows)
    b2_nogo = [r['q'] for r in b2_rows if r['tag'] == 'NO_GO_RETAINED']
    b2_summary = {
        'band': 'w28c01..04 [251, 499]',
        'n_primes': len(b2_rows),
        'cutoff': E_CUT_30M,
        'census_matched_all': len(b2_rows),
        'exact_match_w29s3_all': len(b2_rows),
        'sum_w24_S': str(b2_sum_w24),
        'sum_w29_s3_sel_S': str(w29s3['summary']['sum_30_cross_sel_S']),
        'sum_new_sel_S': str(b2_sum_sel),
        'sum_cross_ub30_S': str(b2_sum_ub),
        'recovery_vs_w29_S': str(b2_sum_sel - int(w29s3['summary']['sum_30_cross_sel_S'])),
        'n_nogo': len(b2_nogo),
        'nogo_qs': b2_nogo,
    }

    # ------------------------------------------------------------------
    # BAND 3: w24a03 (q in [503, 1999], 208 primes at 10M/5M, NO DP1)
    # ------------------------------------------------------------------
    w23b02 = json.loads((Path('w28audit/bundles/wave23/W23B-02_500_1000/w23b02_modelb_exact_500_1000_results.json')).read_text())['rows']
    w23b03 = json.loads((Path('w28audit/bundles/wave23/W23B-03_1000_2000/w23b03_modelb_exact_1000_2000_results.json')).read_text())['rows_1000_2000']

    b3_rows = []
    for sub_name, rows, corr_key, w19_key, stg_w23_key, stg_w24_key in [
        ('500_1000', w23b02, 'corr_d2d6_lo_S', 'w19a03_dir_hi_S', 'stg_d2d4d6_hi_S', 'stg_d2d4d6_ratscarf_hi_S'),
        ('1000_2000', w23b03, 'corr_pos_gcd_lo_S', 'w19a03_stg_pos_gcd_dir_hi_S', 'stg_pos_gcd_dir_hi_S', 'stg_pos_gcd_dir_hi_S'),
    ]:
        for r in rows:
            q = r['q']
            cutoff = int(r['cutoff'])
            st = r['stats']
            qw_hi = int(r['ball_qw_rho_hi_S'])
            corr_flawed = int(r[corr_key])
            comb_save = int(r['comb_aff_dir_save_lo_S'])
            w19_dir = int(r[w19_key])
            stg_w23 = int(r[stg_w23_key])
            stg_w24 = int(r[stg_w24_key])

            corr_1720 = fdiv(corr_flawed * 17, 20)
            q_1720 = qw_hi - corr_1720 - comb_save
            stg_1720 = q_to_stg_hi(q_1720)
            w29_s4_sel = min(stg_1720, w19_dir)

            cu = compute_cross_upper(q, cutoff, base_sum, all_primes)
            census_ok = (cu['n_gen'], cu['n_adm'], cu['n_bad'], cu['n_surv']) == (
                st['n_gen'], st['n_adm'], st['n_bad'], st['n_surv']
            )
            check(census_ok, f"w24a03 q={q} census mismatch: {cu} vs {st}")

            ub = cu['upper_S']
            corr_cu = max(0, corr_flawed - ub)
            corr_best = max(corr_1720, corr_cu)
            q_best = qw_hi - corr_best - comb_save
            stg_cu = q_to_stg_hi(q_best)
            new_sel = min(stg_cu, w19_dir)

            b3_rows.append({
                'q': q,
                'subband': sub_name,
                'cutoff': cutoff,
                'census_match': True,
                'n_gen': cu['n_gen'],
                'n_adm': cu['n_adm'],
                'n_bad': cu['n_bad'],
                'n_surv': cu['n_surv'],
                'n_disj_bad': cu['n_disj'],
                'w19a03_dir_S': str(w19_dir),
                'w23_bbmst_flawed_S': str(stg_w23),
                'w24_ab_flawed_S': str(stg_w24),
                'w29_s4_min_S': str(w29_s4_sel),
                'corr_flawed_S': str(corr_flawed),
                'corr_1720_S': str(corr_1720),
                'cross_ub_S': str(ub),
                'corr_cross_S': str(corr_cu),
                'method_used': 'cross_upper' if corr_cu >= corr_1720 else 'scale_17_20',
                'stg_cross_S': str(stg_cu),
                'new_sel_S': str(new_sel),
                'winner': 'cross_upper' if stg_cu < w19_dir else 'w19a03',
                'recovery_vs_w29_S': str(new_sel - w29_s4_sel),
            })

    b3_500 = [r for r in b3_rows if r['subband'] == '500_1000']
    b3_1000 = [r for r in b3_rows if r['subband'] == '1000_2000']

    def sub_sum(rows, key):
        return sum(int(r[key]) for r in rows)

    b3_sum_w24 = sub_sum(b3_rows, 'w24_ab_flawed_S')
    b3_sum_w23 = sub_sum(b3_rows, 'w23_bbmst_flawed_S')
    b3_sum_w19 = sub_sum(b3_rows, 'w19a03_dir_S')
    b3_sum_w29 = sub_sum(b3_rows, 'w29_s4_min_S')
    b3_sum_new = sub_sum(b3_rows, 'new_sel_S')
    b3_sum_ub = sub_sum(b3_rows, 'cross_ub_S')
    b3_sum_corr = sub_sum(b3_rows, 'corr_flawed_S')

    check(b3_sum_w29 == 436155113149350844934085, f"W29-S4 total mismatch: {b3_sum_w29}")
    check(b3_sum_w24 == 415139366579430360785288, f"W24A-03 total mismatch: {b3_sum_w24}")

    b3_summary = {
        'band': 'w24a03 [503, 1999]',
        'n_primes': len(b3_rows),
        'census_matched_all': len(b3_rows),
        'sub_500_1000': {
            'n_primes': len(b3_500),
            'sum_w24_ab_flawed_S': str(sub_sum(b3_500, 'w24_ab_flawed_S')),
            'sum_w19a03_S': str(sub_sum(b3_500, 'w19a03_dir_S')),
            'sum_w29_s4_S': str(sub_sum(b3_500, 'w29_s4_min_S')),
            'sum_new_sel_S': str(sub_sum(b3_500, 'new_sel_S')),
            'sum_cross_ub_S': str(sub_sum(b3_500, 'cross_ub_S')),
            'recovery_vs_w29_S': str(sub_sum(b3_500, 'new_sel_S') - sub_sum(b3_500, 'w29_s4_min_S')),
            'n_cross_beats_w19': sum(1 for r in b3_500 if r['winner'] == 'cross_upper'),
            'n_cross_beats_1720': sum(1 for r in b3_500 if r['method_used'] == 'cross_upper'),
        },
        'sub_1000_2000': {
            'n_primes': len(b3_1000),
            'sum_w24_ab_flawed_S': str(sub_sum(b3_1000, 'w24_ab_flawed_S')),
            'sum_w19a03_S': str(sub_sum(b3_1000, 'w19a03_dir_S')),
            'sum_w29_s4_S': str(sub_sum(b3_1000, 'w29_s4_min_S')),
            'sum_new_sel_S': str(sub_sum(b3_1000, 'new_sel_S')),
            'sum_cross_ub_S': str(sub_sum(b3_1000, 'cross_ub_S')),
            'recovery_vs_w29_S': str(sub_sum(b3_1000, 'new_sel_S') - sub_sum(b3_1000, 'w29_s4_min_S')),
            'n_cross_beats_w19': sum(1 for r in b3_1000 if r['winner'] == 'cross_upper'),
            'n_cross_beats_1720': sum(1 for r in b3_1000 if r['method_used'] == 'cross_upper'),
        },
        'sum_w19a03_S': str(b3_sum_w19),
        'sum_w23_bbmst_flawed_S': str(b3_sum_w23),
        'sum_w24_ab_flawed_S': str(b3_sum_w24),
        'sum_w29_s4_S': str(b3_sum_w29),
        'sum_new_sel_S': str(b3_sum_new),
        'sum_corr_flawed_S': str(b3_sum_corr),
        'sum_cross_ub_S': str(b3_sum_ub),
        'recovery_vs_w29_S': str(b3_sum_new - b3_sum_w29),
        'recovery_vs_w29_dec12': fmt_12(b3_sum_new - b3_sum_w29),
        'gap_vs_w24_ab_flawed_S': str(b3_sum_new - b3_sum_w24),
        'gap_vs_w23_bbmst_flawed_S': str(b3_sum_new - b3_sum_w23),
        'n_cross_beats_w19': sum(1 for r in b3_rows if r['winner'] == 'cross_upper'),
        'n_cross_beats_1720': sum(1 for r in b3_rows if r['method_used'] == 'cross_upper'),
    }

    total_recovery_S = (b1_sum_new - b1_sum_w29) + (b2_sum_sel - int(w29s3['summary']['sum_30_cross_sel_S'])) + (b3_sum_new - b3_sum_w29)
    new_global_S = W29_GLOBAL_TOTAL_S + total_recovery_S
    elapsed_ms = (time.monotonic_ns() - t0) // 1_000_000

    payload = {
        'task': 'W30-S9 Direct B0/B1 Tightening via exact cross_upper',
        'scale_S': str(S),
        'elapsed_ms': elapsed_ms,
        'global_impact': {
            'w29_global_total_S': str(W29_GLOBAL_TOTAL_S),
            'w29_global_dec12': fmt_12(W29_GLOBAL_TOTAL_S),
            'total_recovery_S': str(total_recovery_S),
            'total_recovery_dec12': fmt_12(total_recovery_S),
            'new_global_total_S': str(new_global_S),
            'new_global_dec12': fmt_12(new_global_S),
        },
        'band1_w27b04_211_241': b1_summary,
        'band2_w28c_251_499': b2_summary,
        'band3_w24a03_503_1999': b3_summary,
        'rows_w27b04': b1_rows,
        'rows_w28c': b2_rows,
        'rows_w24a03': b3_rows,
    }

    out_path = OUT_DIR / 'w30_s9_cross_upper_tighten_results.json'
    out_path.write_text(json.dumps(payload, indent=2))

    print(f"DONE in {elapsed_ms} ms")
    print(json.dumps({
        'global_impact': payload['global_impact'],
        'band1_w27b04_211_241': b1_summary,
        'band2_w28c_251_499': b2_summary,
        'band3_w24a03_503_1999': b3_summary,
    }, indent=2))
    print("\n--- w27b04 (211..241) per-prime ---")
    for r in b1_rows:
        print(f"q={r['q']} | w29={r['w29_s2_1720_S']} | new={r['new_sel_S']} | rec={r['recovery_vs_w29_S']} | ub30={r['cross_ub30_S']} | corr={r['corr30_S']} | disj={r['n_disj_bad']}")


if __name__ == '__main__':
    main()
