#!/usr/bin/env python3
"""W29-S3: Exact pure-integer (S=10^24, zero float literals, python3 -O safe)
row-support & C04 repair audit for all 42 primes q in [251, 500].
"""
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, isqrt, comb
from pathlib import Path
import json, time

S = 10**24
D = F(20, 17)
M_WHEEL = 385
E_CUT_30M = 30_000_000
E_CUT_20M = 20_000_000

ROOT = Path('/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate')
OUT_DIR = Path('/working_dir/c_33dd6c3976af6c05')
RHO_PATH = ROOT / 'redteam_w28/prior_w21/w17audit/deliver/rho_table.json'
rho = {(x['A'], x['B']): F(x['rho_exact']) for x in json.loads(RHO_PATH.read_text())['buckets'].values()}

def ceil_frac(x):
    return -((-x.numerator) // x.denominator)

def coeff_C2(q):
    a = F(3 * q, 20)
    k = a.numerator // a.denominator + 1
    n = max(k, (2 * a).numerator // (2 * a).denominator)
    return (n - a) / F(q) * F(20, 17) / comb(n, 2)

def g(A, B):
    return rho[min(A, 4), min(B, 2)] / (2**A * 3**B)

def branches(a, b):
    out = ()
    if a >= 1 and not (a >= 3 and b >= 1):
        out += (1,)
    if (a >= 2 and b >= 1) or (a == 0 and b == 0):
        out += (2,)
    return out

def branch_count(a, b):
    return int(a >= 1 and not (a >= 3 and b >= 1)) + int((a >= 2 and b >= 1) or (a == 0 and b == 0))

@lru_cache(None)
def base_sum(A, B):
    a0, b0 = max(A, 4), max(B, 2)
    out = F(0)
    for a in range(a0 + 2):
        aw = F(2, 1) if a == a0 + 1 else F(1, 1)
        for b in range(b0 + 2):
            bw = F(3, 2) if b == b0 + 1 else F(1, 1)
            out += aw * bw * branch_count(a, b) * g(max(A, a), max(B, b))
    return out

def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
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

def gen_smooth_q(q, limit):
    ps = primes_up_to(q)
    other = tuple(p for p in ps if p != q)
    def dfs(i, e, ex):
        yield e, ex
        n = len(other)
        for j in range(i, n):
            p = other[j]
            ne = e * p
            if ne > limit:
                break
            k = 1
            while ne <= limit:
                yield from dfs(j + 1, ne, ex + ((p, k),))
                ne *= p
                k += 1
    e = q
    k = 1
    while e <= limit:
        yield from dfs(0, e, ((q, k),))
        e *= q
        k += 1

def compute_cross_excess(q):
    """Compute exact cross_upper excess E_q for e <= 30M AND e <= 20M in a single pass."""
    ps_prior = tuple(p for p in primes_up_to(q - 1) if p >= 11)
    prod_k0 = F(1, 1)
    k0_fac = {}
    for r in ps_prior:
        val = F(1, 1) + D / (r - 1)
        k0_fac[r] = val
        prod_k0 *= val
    n_adm_30 = n_bad_30 = n_surv_30 = n_disj_30 = 0
    n_disj_20 = 0
    upper_30 = F(0)
    upper_20 = F(0)
    for e, ex in gen_smooth_q(q, E_CUT_30M):
        v = dict(ex)
        a = v.get(2, 0)
        b = v.get(3, 0)
        v5 = v.get(5, 0)
        v7 = v.get(7, 0)
        br = branches(a, b)
        if not br:
            continue
        bad_e = 0
        adm_e = 0
        for i in br:
            p = i * e + 1
            if gcd(p, M_WHEEL) != 1:
                continue
            adm_e += 1
            if (not is_prime(p)
                or pow(2, e, p) != 1
                or pow(3, e, p) != 1
                or any(pow(2, e // r, p) == 1 and pow(3, e // r, p) == 1 for r, _ in ex)):
                bad_e += 1
        n_adm_30 += adm_e
        n_bad_30 += bad_e
        n_surv_30 += (adm_e - bad_e)
        if not bad_e or not (bool(v5) ^ bool(v7)):
            continue
        n_prior_11 = sum(1 for r, _ in ex if 11 <= r < q)
        weight = F(bad_e * (2**a) * (3**b), e) * (D ** n_prior_11)
        mass = prod_k0 / ((6 if v5 else 4) * (q - 1))
        for r, k in ex:
            if 11 <= r < q:
                mass = mass / k0_fac[r] * (F(1 + k, 1) + F(1, r - 1))
        term = 2 * D * (D - 1) * weight * mass * base_sum(a, b)
        upper_30 += term
        n_disj_30 += bad_e
        if e <= E_CUT_20M:
            upper_20 += term
            n_disj_20 += bad_e
    return (n_adm_30, n_bad_30, n_surv_30, n_disj_30, ceil_frac(upper_30 * S), n_disj_20, ceil_frac(upper_20 * S))

def main():
    t_all = time.monotonic_ns()
    w23_path = next(ROOT.rglob('w23b01_modelb_exact_250_500_results.json'))
    w24_path = next(ROOT.rglob('w24a02_verify_ab_rho_250_500_results.json'))
    w23 = {r['q']: r for r in json.loads(w23_path.read_text())['rows']}
    w24 = {r['q']: r for r in json.loads(w24_path.read_text())['rows']}
    fb = {r['q']: r for r in json.loads((ROOT / 'redteam_w28/dp1/fallback.json').read_text())['rows']}

    w28 = {}
    slice_map = {}
    dmax_map = {}
    for fn, sl, dm_def in [
        ('w28c01_q157_167_retry_and_q251_293_modelb_30m_results.json', 'C01', 5000),
        ('w28c02_q307_367_modelb_30m_results.json', 'C02', 5000),
        ('w28c03_q373_433_modelb_30m_results.json', 'C03', 2000),
        ('w28c04_q439_499_modelb_30m_results.json', 'C04', 5000),
    ]:
        j = json.loads((ROOT / 'wave28_bundle' / fn).read_text())
        for r in j['rows']:
            q = r['q']
            if 251 <= q <= 500:
                w28[q] = r
                slice_map[q] = sl
                pr = r.get('params_run') or r.get('params_grid') or r.get('params_q') or {}
                dmax_map[q] = int(pr.get('dmax', dm_def))

    qs = sorted(w28.keys())
    assert len(qs) == 42 and qs == sorted(w24.keys()) and qs == sorted(w23.keys())

    results = []
    for q in qs:
        r = w28[q]
        d = r['m2_decomposition']
        b24 = int(w24[q]['stg_exact_ab_hi_S'])
        qw = int(d['qw_mb_hi_S'])
        corr30 = int(d['corr_pg_30M_lo_S'])
        corr20 = int(w23[q]['corr_d2d6_lo_S'])
        diag_lo = int(d['diag_gen_mb_lo_S'])
        cmb_lo = int(d['comb_mb_all_save_lo_S'])
        off_gen_lo = int(d['off_gen_mb_lo_S'])
        off_dp1_hi = int(d['off_dp1_hi_S'])
        q_pg_w28 = int(d['q_pg_hi_pre_sxs_S'])
        assert qw - corr30 == q_pg_w28

        # W28 reported (selected min with W24)
        w28_raw = int(r['new_Ip_S'])
        w28_sel = min(b24, w28_raw)
        fb_safe = int(fb[q]['chosen_safe'])
        fb_dp1 = min(b24, int(fb[q]['dp1_row']))
        assert fb_dp1 == w28_sel

        n_adm, n_bad, n_surv, n_disj30, ub30, n_disj20, ub20 = compute_cross_excess(q)
        st = r['stats_30M']
        assert (n_adm, n_bad, n_surv) == (st['n_adm'], st['n_bad'], st['n_surv']), f"census mismatch q={q}"

        fac = coeff_C2(q) * F(q * q, 2)

        # Native W28 DMAX (C01/C02/C04=5000, C03=2000), cutoff=30M: cross_ub repair + restored MB (no DP1)
        corr30_cross = max(0, corr30 - ub30)
        qpg30_cross = qw - corr30_cross
        m2_30_cross = min(qpg30_cross - cmb_lo, qpg30_cross - diag_lo)
        raw_30_cross = ceil_frac(fac * m2_30_cross)
        sel_30_cross = min(b24, raw_30_cross)
        tag_30_cross = 'CONSERVATIVE_UPPER' if sel_30_cross < b24 else 'NO_GO_RETAINED'

        # Native W28 DMAX, cutoff=30M: naive 17/20 scalar repair + restored MB (no DP1)
        corr30_1720 = (corr30 * 17) // 20
        qpg30_1720 = qw - corr30_1720
        m2_30_1720 = min(qpg30_1720 - cmb_lo, qpg30_1720 - diag_lo)
        raw_30_1720 = ceil_frac(fac * m2_30_1720)
        sel_30_1720 = min(b24, raw_30_1720)

        # Consistent DMAX=2000 across ALL 42 primes (W23B01 cutoff=20M, DMAX=2000) + restored MB (no DP1)
        # Note: use W23B01's own comb_aff_dir_save_lo_S if present, or note we compare against W24 baseline
        corr20_cross = max(0, corr20 - ub20)
        qpg20_cross = qw - corr20_cross
        # W23B01's own SxS save is comb_aff_dir_save_lo_S (true MB law at 20M)
        cmb20_lo = int(w23[q]['comb_aff_dir_save_lo_S'])
        m2_20_cross = qpg20_cross - cmb20_lo
        raw_20_cross = ceil_frac(fac * m2_20_cross)
        sel_20_cross = min(b24, raw_20_cross)
        tag_20_cross = 'CONSERVATIVE_UPPER' if sel_20_cross < b24 else 'NO_GO_RETAINED'

        # Also W23B01 DMAX=2000 with 17/20 scalar
        corr20_1720 = (corr20 * 17) // 20
        qpg20_1720 = qw - corr20_1720
        m2_20_1720 = qpg20_1720 - cmb20_lo
        raw_20_1720 = ceil_frac(fac * m2_20_1720)
        sel_20_1720 = min(b24, raw_20_1720)

        rec = {
            'q': q,
            'slice': slice_map[q],
            'dmax_w28': dmax_map[q],
            'w24_baseline_S': b24,
            'w28_dp1_raw_S': w28_raw,
            'w28_dp1_sel_S': w28_sel,
            'dp1_fb_safe_S': fb_safe,
            'n_adm_30M': n_adm,
            'n_bad_30M': n_bad,
            'n_surv_30M': n_surv,
            'n_disj_bad_30M': n_disj30,
            'corr30_S': corr30,
            'cross_ub30_S': ub30,
            'corr30_cross_S': corr30_cross,
            'raw_30_cross_S': raw_30_cross,
            'sel_30_cross_S': sel_30_cross,
            'diff_vs_w28_S': sel_30_cross - w28_sel,
            'diff_vs_fb_S': sel_30_cross - fb_safe,
            'diff_vs_w24_S': sel_30_cross - b24,
            'tag_30_cross': tag_30_cross,
            'raw_30_1720_S': raw_30_1720,
            'sel_30_1720_S': sel_30_1720,
            'corr20_S': corr20,
            'cross_ub20_S': ub20,
            'corr20_cross_S': corr20_cross,
            'raw_20_cross_S': raw_20_cross,
            'sel_20_cross_S': sel_20_cross,
            'tag_20_cross': tag_20_cross,
            'sel_20_1720_S': sel_20_1720,
        }
        results.append(rec)

    elapsed_ms = (time.monotonic_ns() - t_all) // 1_000_000
    summary = {
        'n_primes': len(results),
        'elapsed_ms': elapsed_ms,
        'scale_S': str(S),
        'sum_w24_S': sum(r['w24_baseline_S'] for r in results),
        'sum_w28_dp1_sel_S': sum(r['w28_dp1_sel_S'] for r in results),
        'sum_dp1_fb_safe_S': sum(r['dp1_fb_safe_S'] for r in results),
        'sum_30_cross_sel_S': sum(r['sel_30_cross_S'] for r in results),
        'sum_30_1720_sel_S': sum(r['sel_30_1720_S'] for r in results),
        'sum_20_cross_sel_S': sum(r['sel_20_cross_S'] for r in results),
        'sum_20_1720_sel_S': sum(r['sel_20_1720_S'] for r in results),
        'sum_cross_ub30_S': sum(r['cross_ub30_S'] for r in results),
        'sum_cross_ub20_S': sum(r['cross_ub20_S'] for r in results),
        'n_conservative_upper_30_cross': sum(1 for r in results if r['tag_30_cross'] == 'CONSERVATIVE_UPPER'),
        'n_nogo_30_cross': sum(1 for r in results if r['tag_30_cross'] == 'NO_GO_RETAINED'),
        'nogo_30_cross_qs': [r['q'] for r in results if r['tag_30_cross'] == 'NO_GO_RETAINED'],
        'n_conservative_upper_20_cross': sum(1 for r in results if r['tag_20_cross'] == 'CONSERVATIVE_UPPER'),
        'n_nogo_20_cross': sum(1 for r in results if r['tag_20_cross'] == 'NO_GO_RETAINED'),
        'nogo_20_cross_qs': [r['q'] for r in results if r['tag_20_cross'] == 'NO_GO_RETAINED'],
    }
    summary['diff_30_cross_vs_w28_S'] = summary['sum_30_cross_sel_S'] - summary['sum_w28_dp1_sel_S']
    summary['diff_30_cross_vs_fb_S'] = summary['sum_30_cross_sel_S'] - summary['sum_dp1_fb_safe_S']
    summary['diff_30_cross_vs_w24_S'] = summary['sum_30_cross_sel_S'] - summary['sum_w24_S']
    summary['diff_20_cross_vs_w28_S'] = summary['sum_20_cross_sel_S'] - summary['sum_w28_dp1_sel_S']
    summary['diff_20_cross_vs_fb_S'] = summary['sum_20_cross_sel_S'] - summary['sum_dp1_fb_safe_S']

    payload = {'summary': summary, 'rows': results}
    (OUT_DIR / 'w29_s3_full42_results.json').write_text(json.dumps(payload, indent=2))
    print(f"DONE in {elapsed_ms} ms")
    print(json.dumps(summary, indent=2))
    print("\nPer-prime summary (q, slice, dmax, w28_sel, fb_safe, sel_30_cross, diff_vs_w28, diff_vs_fb, tag, sel_20_cross, tag20):")
    for r in results:
        print(f"{r['q']:3d} {r['slice']} d={r['dmax_w28']} | "
              f"w28={r['w28_dp1_sel_S']} fb={r['dp1_fb_safe_S']} rep30={r['sel_30_cross_S']} "
              f"dw28={r['diff_vs_w28_S']} dfb={r['diff_vs_fb_S']} {r['tag_30_cross']} | "
              f"rep20={r['sel_20_cross_S']} {r['tag_20_cross']}")

if __name__ == '__main__':
    main()
