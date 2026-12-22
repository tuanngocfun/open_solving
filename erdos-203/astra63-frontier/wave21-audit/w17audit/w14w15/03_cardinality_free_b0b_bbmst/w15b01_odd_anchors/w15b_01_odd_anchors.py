#!/usr/bin/env python3
"""W15B-01: Odd-Anchor-Augmented B0b Stage-Local Analysis.

Checks:
1. Exact verification of all candidate singleton odd anchors across q in {5,7,11,13,17,19,23}.
2. Exact verification of W15A-02's all-8-anchor alpha_exact[(A,B)] and C_eff = 65500/2257.
3. Exact baseline B0b (0 odd anchors) reproduction of W15A-03 (head + suffix).
4. Exact odd-anchor-augmented B0b stage charges using:
   - Codex Wave 14 monotone positive gcd-convolution infinite-series correction (e <= 2M, NO tail truncation)
   - W15A-02 proved all-8-anchor alpha_exact[(A,B)] base multiplier (replacing plain D0)
   - Off-diagonal pair-only bound with Codex denominator (1-delta)*(sqrt(delta)+sqrt(delta-b))^2
     and rational upper bound (1-delta)*(4*delta-3*b), PLUS standard 4*delta*(1-delta)
   - Exact combined distortion cap D_q^total = D_q^anchor * 1/(1 - delta_q) carried into ALL r > q and suffix!
   - Both conservative uniform C_q = D_q^anchor AND uninflated (C_q=1) reference to isolate the exact effect!
5. Comparisons:
   (A) Baseline B0b (0 odd anchors)
   (B) B0b + 1-per-stage ({11, 29, 23, 53, 47})
   (C) B0b + 2-per-stage ({11, 41} at 5, {29, 43} at 7, {23, 67} at 11, {53, 79} at 13, {47} at 23)
   (D) Optimal subset of odd anchors minimizing 100% single-law total base_smooth + head(5..23) + suffix(>=50k).
"""
import json
import sys
from collections import defaultdict
from fractions import Fraction as F
from math import isqrt, prod, sqrt
from time import perf_counter

sys.path.insert(0, "/working_dir/c_ae1a4b206f86aab7")
from trackA_bonf2 import compute_C_eff_from_table

HEAD_Q = [5, 7, 11, 13, 17, 19, 23]
CUTOFF_E = 2_000_000
P_LIMIT = 2 * CUTOFF_E + 1
S_CORR = 10**18
D0 = F(5184, 2257)
C_EFF_CODEX = F(73423, 2257)
C_MOD24 = F(63, 4)
BASE_SMOOTH_ANCHOR = F(72322955810, 10**12)  # from W15A-02 trackC_smooth23.py (~0.072322955809)

ALPHA_EXACT = {
    (0, 0): F(2257, 5184),
    (0, 1): F(533, 864),
    (0, 2): F(179, 288),
    (1, 0): F(211, 288),
    (1, 1): F(41, 48),
    (1, 2): F(41, 48),
    (2, 0): F(107, 144),
    (2, 1): F(7, 8),
    (2, 2): F(7, 8),
    (3, 0): F(107, 144),
    (3, 1): F(7, 8),
    (3, 2): F(7, 8),
    (4, 0): F(107, 144),
    (4, 1): F(7, 8),
    (4, 2): F(7, 8),
}

def ceil_div(a, b):
    return (a + b - 1) // b

def sieve_primes(n):
    s = bytearray(b'\1') * (n + 1)
    s[:2] = b'\0\0'
    for p in range(2, isqrt(n) + 1):
        if s[p]:
            s[p * p::p] = b'\0' * ((n - p * p) // p + 1)
    return s

def factorize(n):
    res = {}
    d = 2
    while d * d <= n:
        v = 0
        while n % d == 0:
            n //= d
            v += 1
        if v:
            res[d] = v
        d += 1 if d == 2 else 2
    if n > 1:
        res[n] = 1
    return res

def exact_order_23(p):
    """Return (e, i_p, fac_dict) where e = ord(<2,3> mod p)."""
    pm1 = p - 1
    fac = factorize(pm1)
    e = pm1
    for r, v in list(fac.items()):
        for _ in range(v):
            if pow(2, e // r, p) == 1 and pow(3, e // r, p) == 1:
                e //= r
            else:
                break
    return e, pm1 // e, factorize(e)

def geom(r, k):
    return F(r, r**k * (r - 1))

def branches(a, b):
    res = []
    if a >= 1 and not (a >= 3 and b >= 1):
        res.append(1)
    if (a >= 2 and b >= 1) or (a == 0 and b == 0):
        res.append(2)
    return res

def prior_base_mass(a, b):
    i1 = geom(2, max(a, 1)) * geom(3, b) - geom(2, max(a, 3)) * geom(3, max(b, 1))
    i2 = geom(2, max(a, 2)) * geom(3, max(b, 1)) + (1 if a == 0 and b == 0 else 0)
    return i1 + i2

def smooth_orders(q, prior_primes, P):
    limit = P // q
    if limit < 1:
        return
    stack = [(1, 0, ())]
    while stack:
        u, start, fac = stack.pop()
        e = q * u
        a = 1
        while e <= P:
            yield e, a, fac
            e *= q
            a += 1
        for j in range(start, len(prior_primes)):
            r = prior_primes[j]
            if r > limit // u:
                break
            if fac and fac[-1][0] == r:
                new = fac[:-1] + ((r, fac[-1][1] + 1),)
            else:
                new = fac + ((r, 1),)
            stack.append((u * r, j, new))

def divisor_weights_custom(fac, D_map):
    result = [(1, F(1))]
    for r, k in fac:
        D = F(1) if r in (2, 3) else D_map[r]
        local = [(1, F(1))]
        for j in range(1, k + 1):
            hj = F(r, D) - 1 if j == 1 else F(r**j - r**(j - 1), D)
            assert hj >= 0, f"nonpositive h for r={r}, D={D}"
            local.append((r**j, hj))
        result = [(d * s, h * g) for d, h in result for s, g in local]
    return result

def euler_mass_custom(q, d, fac_d, baseline, D_map):
    a = fac_d.get(2, 0)
    b = fac_d.get(3, 0)
    out = baseline * prior_base_mass(a, b)
    for r, v in fac_d.items():
        if r in (2, 3):
            continue
        Dr = D_map[r]
        out *= Dr * geom(r, v) / (1 + Dr / (r - 1))
    return out

def raw_product_bound_q(q, D_map):
    out = C_MOD24 / F((q - 1)**2)
    for r in HEAD_Q:
        if r >= q:
            break
        Dr = D_map[r]
        out *= 1 + Dr * F(3 * r - 1, (r - 1)**2)
    return out

def raw_diagonal_bound_q(q, D_map):
    """Exact generic diagonal sum sum_all_rows K(x, x) where
    K(x, x) = (1/q^{2a_q}) * prod_{r|u, r>=5} (D_r / r^{v_r(u)}) * (1/2^{v_2(u)}) * (1/3^{v_3(u)}).
    Base sum over (a,b) with branches(a,b):
      index 1: (a>=1, b>=0) \ (a>=3, b>=1): sum 2^{-a} 3^{-b} = (1)*(3/2) - (1/4)*(1/2) = 11/8
      index 2: (a>=2, b>=1) U (0,0): sum 2^{-a} 3^{-b} = (1/2)*(1/2) + 1 = 5/4
      total base = 11/8 + 5/4 = 21/8.
    q-sum: sum_{a_q >= 1} q^{-2 a_q} = 1 / (q^2 - 1).
    Each prior odd r in [5, q-1]: sum_{v>=0} (1 if v==0 else D_r / r^v) = 1 + D_r / (r - 1).
    """
    base_diag = F(21, 8)
    q_diag = F(1, q * q - 1)
    out = base_diag * q_diag
    for r in HEAD_Q:
        if r >= q:
            break
        out *= 1 + D_map[r] / (r - 1)
    return out

def check_toy_offdiag():
    """Verify exact off-diagonal monotone correction identity on a synthetic set of rows."""
    q = 5
    rows = [(10, 1), (10, 2), (15, 2), (20, 1), (25, 2), (50, 1)]
    removed = {rows[1], rows[3]}
    D_map = {5: F(5, 4)}
    def kernel(x, y):
        e, f = x[0], y[0]
        E, G = factorize(e), factorize(f)
        a, b = E.pop(q), G.pop(q)
        z = F(1, q**(a + b))
        for r in E.keys() | G.keys():
            D = F(1) if r in (2, 3) else D_map[r]
            z *= D / r**max(E.get(r, 0), G.get(r, 0))
        return z
    masses = defaultdict(F)
    delete = defaultdict(F)
    h = {}
    diag_full = F(0)
    diag_rem = F(0)
    for row in rows:
        e, _ = row
        fac_d = factorize(e)
        aq = fac_d.pop(q)
        fac = tuple(sorted(fac_d.items()))
        w = prod((F(1) if r in (2, 3) else D_map[r] for r, _ in fac), start=F(1)) / e
        kxx = kernel(row, row)
        diag_full += kxx
        if row in removed:
            diag_rem += kxx
        for d, hd in divisor_weights_custom(fac, D_map):
            h[d] = hd
            masses[d] += w
            if row in removed:
                delete[d] += w
    full = sum(h[d] * m * m for d, m in masses.items())
    corr = sum(h[d] * x * (2 * masses[d] - x) for d, x in delete.items())
    offdiag_corrected = (full - diag_full) - corr + diag_rem
    brute_offdiag = sum(
        kernel(x, y) for x in rows for y in rows
        if x not in removed and y not in removed and x is not y
    )
    assert offdiag_corrected == brute_offdiag, f"toy offdiag mismatch: {offdiag_corrected} != {brute_offdiag}"
    print("toy off-diagonal correction PASS:", offdiag_corrected)

def F_r(r, D_r):
    return 1 + D_r * F(3 * r - 1, (r - 1)**2)

def exact_suffix(suffix_data, D_map, delta_tail_str, q0, coeff):
    S = int(suffix_data["S"])
    ent = suffix_data["entries"][delta_tail_str]
    d_tail = F(delta_tail_str)
    raw = int(ent["raw_by_q0"][str(q0)])
    prod_X = int(ent["prod_X"])
    crf_n, crf_d = map(int, suffix_data["common_rem_fac"])
    common_rem_fac = F(crf_n, crf_d)

    prefix_head = prod((F_r(r, D_map[r]) for r in HEAD_Q), start=F(1))
    prefix_tail = F(int(ent["prefix23_num"]), int(ent["prefix23_den"]))
    Phi = prefix_head / prefix_tail

    rem = F(prod_X, S) * common_rem_fac
    fac = coeff / (4 * d_tail * (1 - d_tail))
    uninflated = fac * (F(raw, S) + rem)
    inflated = Phi * uninflated
    return Phi, uninflated, inflated

def verify_candidates(is_prime):
    candidates = {
        5: [11, 41, 31, 61],
        7: [29, 43, 127, 211],
        11: [23, 67, 89, 199],
        13: [53, 79, 131, 157],
        17: [103, 137, 239, 307],
        19: [191, 229, 419],
        23: [47, 139, 277],
    }
    print("\n=== STEP 1: Exact Verification of Candidate Singleton Odd Anchors ===")
    verified = {}
    for q in HEAD_Q:
        verified[q] = []
        for p in candidates[q]:
            assert is_prime[p], f"{p} is not prime!"
            e, ip, fac = exact_order_23(p)
            max_r = max(fac.keys())
            status = "OK" if (ip <= 2 and max_r == q) else f"SKIP(ip={ip},P+={max_r})"
            print(f"  q={q:2d} | p={p:3d} | p-1={p-1:3d} | e={e:3d} | i_p={ip} | fac(e)={fac} | {status}")
            if ip <= 2 and max_r == q:
                verified[q].append((p, e, ip, fac))
    return verified

def main():
    t0 = perf_counter()
    # Verify C_eff from W15A-02
    c_w15a02 = compute_C_eff_from_table(ALPHA_EXACT, D0)
    print(f"=== W15A-02 Exact Verification ===")
    print(f"C_eff(all-8-anchor alpha_exact * D0) = {c_w15a02} = {float(c_w15a02):.10f}")
    assert c_w15a02 == F(65500, 2257), f"Unexpected C_eff: {c_w15a02}"
    print(f"Codex C_eff = {C_EFF_CODEX} = {float(C_EFF_CODEX):.10f}")
    print(f"Plain (63/4)*D0 = {C_MOD24*D0} = {float(C_MOD24*D0):.10f}")
    print(f"BASE_SMOOTH_ANCHOR (W15A-02) ≈ {float(BASE_SMOOTH_ANCHOR):.12f}")

    # Verify toy off-diagonal identity
    check_toy_offdiag()

    # Sieve primes
    is_prime = sieve_primes(P_LIMIT)
    print(f"\nSieved primes to {P_LIMIT:,} in {perf_counter()-t0:.2f}s", flush=True)

    verified = verify_candidates(is_prime)

    # Check exact worst-case anchor density inflation for 1 or 2 anchors at stage q
    def anchor_D_q(q, anchor_list):
        """Exact worst-case conditional density inflation D_q^anchor on coordinate q
        after deleting singleton odd anchors in anchor_list (each has (p, e, ip, fac)).
        On ANY fixed fiber of all coordinates < q, each anchor (p, e_p = q^{a_p} * u_p)
        removes AT MOST 1 residue class mod q^{a_p} on the q-coordinate.
        Worst case: ALL anchors match their u_p fiber simultaneously AND hit DISTINCT classes mod q^A
        where A = max_p a_p.
        Then removed fraction <= sum_p 1/q^{a_p}, so D_q^anchor = 1 / (1 - sum_p 1/q^{a_p}).
        """
        if not anchor_list:
            return F(1)
        removed_frac = sum((F(1, q ** fac[q]) for _, _, _, fac in anchor_list), F(0))
        assert removed_frac < 1
        return F(1, 1 - removed_frac)

    # Build cache of all rows (generic, rejected, kept_e2M, kept_p2M) with per-row (e, a_q, i, fac)
    print("\n=== Building Exact Head Cache (e <= 2,000,000) ===", flush=True)
    cache = {}
    for q in HEAD_Q:
        tq = perf_counter()
        prior_primes = [2, 3] + [r for r in HEAD_Q if r < q]
        rejected_base = []
        valid_rows = {}  # (e, i) -> (fac, a_q, p)
        n_gen = 0
        n_rem_base = 0
        for e, a_q, fac in smooth_orders(q, prior_primes, CUTOFF_E):
            v = dict(fac)
            bs = branches(v.get(2, 0), v.get(3, 0))
            if not bs:
                continue
            n_gen += len(bs)
            all_fac = fac + ((q, a_q),)
            k_bad = 0
            for i in bs:
                p = i * e + 1
                rej = (p > P_LIMIT) or (not is_prime[p])
                if not rej:
                    if pow(2, e, p) != 1 or pow(3, e, p) != 1:
                        rej = True
                    elif any(pow(2, e // r, p) == 1 and pow(3, e // r, p) == 1 for r, _ in all_fac):
                        rej = True
                if rej:
                    k_bad += 1
                else:
                    valid_rows[(e, i)] = (fac, a_q, p)
            n_rem_base += k_bad
            if k_bad:
                rejected_base.append((e, a_q, fac, k_bad))
        cache[q] = {
            "n_generic": n_gen,
            "n_rem_base": n_rem_base,
            "rejected_base": rejected_base,
            "valid_rows": valid_rows,
        }
        print(f"  q={q:2d}: generic={n_gen:5d}, valid(e<=2M)={len(valid_rows):4d}, rej_base={n_rem_base:5d} ({perf_counter()-tq:.2f}s)", flush=True)

    # Double-check all candidate anchors are in cache[q]["valid_rows"]!
    for q in HEAD_Q:
        for p, e, ip, fac in verified[q]:
            assert (e, ip) in cache[q]["valid_rows"], f"Anchor p={p} missing from valid_rows!"
            assert cache[q]["valid_rows"][(e, ip)][2] == p

    def eval_stage_q(q, D_prior_map, delta_q, anchor_primes_set, dmax=5000, use_exact_alpha=True, use_offdiag=True, include_Cq=True):
        """Evaluate EXACT stage-q charge using:
        - D_prior_map: {r: D_r} for r < q (already includes anchor distortion at prior stages r!)
        - anchor_primes_set: set of prime values p deleted as singleton anchors at stage q
        - delta_q: threshold deleted AFTER anchor deletion
        - include_Cq: if True, multiplies moment by C_q^2 = (D_q^anchor)^2 (conservative universal bound).
        Returns dict with exact Fraction metrics.
        """
        info = cache[q]
        prior_odd = [r for r in HEAD_Q if r < q]
        anchor_tuples = []
        for p_a in sorted(anchor_primes_set):
            e_a, ip_a, fac_a = exact_order_23(p_a)
            anchor_tuples.append((p_a, e_a, ip_a, fac_a))
        Dq_anchor = anchor_D_q(q, anchor_tuples)
        Dq_total = Dq_anchor / (1 - delta_q)
        C_q = Dq_anchor if include_Cq else F(1)

        baseline = prod((1 + D_prior_map[r] / (r - 1) for r in prior_odd), start=F(1)) / F(q - 1)

        # Build rejected list = base rejected + deleted anchor rows
        delta_m = defaultdict(F)
        h_map = {}
        diag_rem = F(0)

        def add_rejected_row(e, a_q, fac, k_bad):
            nonlocal diag_rem
            w = F(k_bad, e) * prod((D_prior_map[r] for r, _ in fac if r >= 5), start=F(1))
            # diagonal kernel K(x,x) per row = k_bad * (1/q^{2 a_q}) * prod_{r|u} (D_r / r^{v_r})
            kxx = F(k_bad, q**(2 * a_q)) * prod(
                ((F(1) if r in (2, 3) else D_prior_map[r]) / F(r**v) for r, v in fac),
                start=F(1)
            )
            diag_rem += kxx
            for d, hd in divisor_weights_custom(fac, D_prior_map):
                if d <= dmax:
                    delta_m[d] += w
                    h_map[d] = hd

        for e, a_q, fac, k_bad in info["rejected_base"]:
            add_rejected_row(e, a_q, fac, k_bad)
        for p_a, e_a, ip_a, fac_a in anchor_tuples:
            fac_u = tuple(sorted((r, v) for r, v in fac_a.items() if r != q))
            add_rejected_row(e_a, fac_a[q], fac_u, 1)

        def factor_small(d):
            res = {}
            x = d
            for r in (2, 3) + tuple(prior_odd):
                v = 0
                while x % r == 0:
                    x //= r
                    v += 1
                if v:
                    res[r] = v
                if x == 1:
                    break
            assert x == 1
            return res

        raw_q = raw_product_bound_q(q, D_prior_map)
        diag_full = raw_diagonal_bound_q(q, D_prior_map)

        corr_int = 0
        for d, x in delta_m.items():
            fd = factor_small(d)
            m = euler_mass_custom(q, d, fd, baseline, D_prior_map)
            assert 0 <= x <= m, f"q={q}, d={d}: x={float(x)} > m={float(m)}"
            c = h_map[d] * x * (2 * m - x)
            corr_int += c.numerator * S_CORR // c.denominator

        Q_corr = raw_q - F(corr_int, S_CORR)
        Q_offdiag = (raw_q - diag_full) - F(corr_int, S_CORR) + diag_rem
        assert Q_corr >= 0 and Q_offdiag >= 0

        # Base multiplier: alpha_exact gives C_eff/C_mod24 = (65500/2257) / (63/4) ≈ 1.8427 vs D0 = 5184/2257 ≈ 2.2969
        # Ratio = (65500/2257) / ((63/4)*(5184/2257)) = 65500 / 81648 ≈ 0.802224
        base_mult = (c_w15a02 / C_MOD24) if use_exact_alpha else D0

        # Charge denominators
        denom_std = 4 * delta_q * (1 - delta_q)
        b = C_q / q
        if use_offdiag and delta_q > b:
            # Exact irrational denominator (1-delta)*(sqrt(delta)+sqrt(delta-b))^2
            # Rational lower bound (1-delta)*(4*delta-3*b)
            denom_rat = (1 - delta_q) * (4 * delta_q - 3 * b)
            denom_exact_flt = float(1 - delta_q) * (sqrt(float(delta_q)) + sqrt(float(delta_q - b)))**2
            Q_use = Q_offdiag
        else:
            denom_rat = denom_std
            denom_exact_flt = float(denom_std)
            Q_use = Q_corr

        # Note: C_q^2 multiplies Q!
        chg_std_D0 = (Q_corr * (C_q**2) * D0) / denom_std
        chg_std_alpha = (Q_corr * (C_q**2) * base_mult) / denom_std
        chg_offdiag_rat = (Q_use * (C_q**2) * base_mult) / denom_rat
        chg_offdiag_sqrt = float(Q_use * (C_q**2) * base_mult) / denom_exact_flt

        return {
            "q": q,
            "anchors": sorted(anchor_primes_set),
            "Dq_anchor": Dq_anchor,
            "delta_q": delta_q,
            "Dq_total": Dq_total,
            "C_q": C_q,
            "b": b,
            "Q_raw": raw_q,
            "Q_corr": Q_corr,
            "Q_offdiag": Q_offdiag,
            "chg_std_D0": chg_std_D0,
            "chg_std_alpha": chg_std_alpha,
            "chg_offdiag_rat": chg_offdiag_rat,
            "chg_offdiag_sqrt": chg_offdiag_sqrt,
        }

    with open("/working_dir/c_96aefb9049c5cf99/suffix_data.json") as f:
        suffix_data = json.load(f)

    def run_config(name, anchor_map, delta_map, d_tail_str="3/20", q0=50_000, dmax=5000, include_Cq=True):
        D_map = {}
        results = {}
        for q in HEAD_Q:
            res = eval_stage_q(
                q, D_map, delta_map[q], set(anchor_map.get(q, [])),
                dmax=dmax, use_exact_alpha=True, use_offdiag=True, include_Cq=include_Cq
            )
            D_map[q] = res["Dq_total"]
            results[q] = res
        Phi, uninf, inf = exact_suffix(suffix_data, D_map, d_tail_str, q0, coeff=c_w15a02)
        h_std_D0 = sum(results[q]["chg_std_D0"] for q in HEAD_Q)
        h_std_al = sum(results[q]["chg_std_alpha"] for q in HEAD_Q)
        h_off_rat = sum(results[q]["chg_offdiag_rat"] for q in HEAD_Q)
        h_off_sq = sum(results[q]["chg_offdiag_sqrt"] for q in HEAD_Q)
        return {
            "name": name,
            "D_map": D_map,
            "results": results,
            "Phi": Phi,
            "suffix_50k": inf,
            "h_std_D0": h_std_D0,
            "h_std_al": h_std_al,
            "h_off_rat": h_off_rat,
            "h_off_sq": h_off_sq,
            "tot_std_D0": h_std_D0 + inf,
            "tot_std_al": h_std_al + inf,
            "tot_off_rat": h_off_rat + inf,
            "tot_off_sq": h_off_sq + float(inf),
            "grand_off_rat": BASE_SMOOTH_ANCHOR + h_off_rat + inf,
            "grand_std_al": BASE_SMOOTH_ANCHOR + h_std_al + inf,
        }

    # --- STEP 2: Single-stage ablation (holding delta_q fixed at W15A-03 optimum) ---
    print("\n=== STEP 2: Single-Stage Anchor Ablation (Impact on q-stage charge & D_q^total) ===")
    base_deltas = {5: F(50,100), 7: F(45,100), 11: F(30,100), 13: F(30,100), 17: F(30,100), 19: F(30,100), 23: F(30,100)}
    # Also test smaller delta_q with anchor!
    print(f"{'q':>2} {'anchors':>10} {'d_q':>5} {'D_anc':>7} {'D_tot':>7} {'C_q^2':>7} | {'Q_corr':>10} {'Q_offd':>10} | {'std(D0)':>9} {'std(al)':>9} {'off(rat)':>9} {'off(sqrt)':>9}")
    print("-" * 115)
    D_base_so_far = {}
    for q in HEAD_Q:
        sets_to_test = [[]]
        if q == 5: sets_to_test += [[11], [41], [11, 41]]
        elif q == 7: sets_to_test += [[29], [43], [29, 43]]
        elif q == 11: sets_to_test += [[23], [67], [23, 67]]
        elif q == 13: sets_to_test += [[53], [79], [53, 79]]
        elif q == 17: sets_to_test += [[103], [137]]
        elif q == 19: sets_to_test += [[191], [229]]
        elif q == 23: sets_to_test += [[47]]
        for anc in sets_to_test:
            r = eval_stage_q(q, D_base_so_far, base_deltas[q], set(anc), dmax=5000, include_Cq=True)
            print(
                f"{q:2d} {str(anc):>10} {float(r['delta_q']):5.2f} {float(r['Dq_anchor']):7.4f} {float(r['Dq_total']):7.4f} {float(r['C_q']**2):7.4f} | "
                f"{float(r['Q_corr']):10.6f} {float(r['Q_offdiag']):10.6f} | "
                f"{float(r['chg_std_D0']):9.5f} {float(r['chg_std_alpha']):9.5f} {float(r['chg_offdiag_rat']):9.5f} {r['chg_offdiag_sqrt']:9.5f}"
            )
        # Advance baseline D_map using 0-anchor case
        D_base_so_far[q] = F(1, 1 - base_deltas[q])

    # --- STEP 3: Compare (A) Baseline, (B) 1-per-stage, (C) 2-per-stage ---
    print("\n=== STEP 3: Full Single-Law Config Comparison (d_tail=0.15, q0=50k, dmax=5000, CONSERVATIVE C_q=D_q^anchor) ===")
    cfg_A = run_config("(A) Baseline B0b (0 odd anchors)", {}, base_deltas)
    anc_B = {5: [11], 7: [29], 11: [23], 13: [53], 23: [47]}
    cfg_B = run_config("(B) 1-per-stage {11,29,23,53,47}", anc_B, base_deltas)
    anc_C = {5: [11, 41], 7: [29, 43], 11: [23, 67], 13: [53, 79], 23: [47]}
    cfg_C = run_config("(C) 2-per-stage {11,41;29,43;23,67;53,79;47}", anc_C, base_deltas)

    for cfg in (cfg_A, cfg_B, cfg_C):
        print(f"\n{cfg['name']}")
        print(f"  Phi(D_5..23; D_tail=20/17) = {float(cfg['Phi']):.6f} | suffix(>=50k) = {float(cfg['suffix_50k']):.6f}")
        print(f"  head std(D0)={float(cfg['h_std_D0']):.6f} | head std(alpha)={float(cfg['h_std_al']):.6f} | head off(rat)={float(cfg['h_off_rat']):.6f} | head off(sqrt)={cfg['h_off_sq']:.6f}")
        print(f"  head+suf std(D0)={float(cfg['tot_std_D0']):.6f} | std(al)={float(cfg['tot_std_al']):.6f} | off(rat)={float(cfg['tot_off_rat']):.6f} | off(sqrt)={cfg['tot_off_sq']:.6f}")
        print(f"  base_smooth + head + suf (off_rat) = {float(cfg['grand_off_rat']):.6f}  |  (std_al) = {float(cfg['grand_std_al']):.6f}")
        for q in HEAD_Q:
            r = cfg["results"][q]
            print(f"    q={q:2d} anc={str(r['anchors']):>10} D_tot={float(r['Dq_total']):6.3f} | chg_std(al)={float(r['chg_std_alpha']):8.5f} chg_off(rat)={float(r['chg_offdiag_rat']):8.5f}")

    # --- STEP 4: Also run (A)/(B)/(C) with C_q=1 (sensitivity: no worst-case C_q^2 penalty) ---
    print("\n=== STEP 4: Sensitivity Check WITHOUT C_q^2 Penalty (C_q=1, keep D_q^total=D_q^anchor/(1-d_q)) ===")
    for name, anc in [("(A) Baseline (0 anc)", {}), ("(B) 1-per-stage", anc_B), ("(C) 2-per-stage", anc_C)]:
        cfg = run_config(name, anc, base_deltas, include_Cq=False)
        print(
            f"  {name:22s} | Phi={float(cfg['Phi']):.5f} | suf50k={float(cfg['suffix_50k']):.5f} | "
            f"h_std(al)={float(cfg['h_std_al']):.5f} | h_off(rat)={float(cfg['h_off_rat']):.5f} | "
            f"grand(std_al)={float(cfg['grand_std_al']):.5f} | grand(off_rat)={float(cfg['grand_off_rat']):.5f}"
        )

    # --- STEP 5: Optimize (D) over anchor subsets AND per-stage delta_q (with conservative C_q=D_q^anchor!) ---
    print("\n=== STEP 5: Optimize (D) Anchor Subset + Delta Schedule (CONSERVATIVE C_q=D_q^anchor, d_tail=0.15, q0=50k) ===")
    # Test greedy / per-stage optimization of (anchor_set, delta_q) for q = 5..23
    # For each q, also allow smaller delta_q (e.g., 0.30, 0.40, 0.50) since anchor reduces Q!
    cand_anc_by_q = {
        5: [[], [11], [41], [11, 41]],
        7: [[], [29], [43], [29, 43]],
        11: [[], [23], [67], [23, 67]],
        13: [[], [53], [79], [53, 79]],
        17: [[], [103], [137]],
        19: [[], [191], [229]],
        23: [[], [47]],
    }
    # Test with baseline deltas first: find exact best subset minimizing grand_std_al and grand_off_rat!
    best_std = None
    best_off = None
    # Actually 4*4*4*4*3*3*2 = 4608 combinations — let's do exact coordinate-by-coordinate greedy + check top alternatives
    best_anc_std = {}
    best_anc_off = {}
    cur_D_std = {}
    cur_D_off = {}
    for q in HEAD_Q:
        # Pick anchor for q minimizing stage charge + rough suffix proxy F_q(D_q^total)
        # Better: pick anchor with exact delta=base_deltas[q] that minimizes stage charge
        # Wait: let's evaluate all 4 choices of anchor at q in context of remaining stages at 0-anchor
        opts_std = []
        opts_off = []
        for anc in cand_anc_by_q[q]:
            r = eval_stage_q(q, cur_D_std, base_deltas[q], set(anc), dmax=5000, include_Cq=True)
            f_ratio = F_r(q, r["Dq_total"]) / F_r(q, F(1, 1 - base_deltas[q]))
            opts_std.append((r["chg_std_alpha"], r["Dq_total"], f_ratio, anc, r))
            r2 = eval_stage_q(q, cur_D_off, base_deltas[q], set(anc), dmax=5000, include_Cq=True)
            f_ratio2 = F_r(q, r2["Dq_total"]) / F_r(q, F(1, 1 - base_deltas[q]))
            opts_off.append((r2["chg_offdiag_rat"], r2["Dq_total"], f_ratio2, anc, r2))
        opts_std.sort(key=lambda x: x[0])
        opts_off.sort(key=lambda x: x[0])
        best_anc_std[q] = opts_std[0][3]
        cur_D_std[q] = opts_std[0][1]
        best_anc_off[q] = opts_off[0][3]
        cur_D_off[q] = opts_off[0][1]

    cfg_D_std = run_config("(D-std) Greedy optimal anchors (std_al)", best_anc_std, base_deltas)
    cfg_D_off = run_config("(D-off) Greedy optimal anchors (off_rat)", best_anc_off, base_deltas)
    for cfg in (cfg_D_std, cfg_D_off):
        print(f"\n{cfg['name']}: { {q: cfg['results'][q]['anchors'] for q in HEAD_Q} }")
        print(f"  Phi={float(cfg['Phi']):.6f} | suffix(50k)={float(cfg['suffix_50k']):.6f}")
        print(f"  head std(al)={float(cfg['h_std_al']):.6f} | head off(rat)={float(cfg['h_off_rat']):.6f} | head off(sqrt)={cfg['h_off_sq']:.6f}")
        print(f"  base_smooth + head + suf: std(al)={float(cfg['grand_std_al']):.6f} | off(rat)={float(cfg['grand_off_rat']):.6f} | off(sqrt)={float(BASE_SMOOTH_ANCHOR)+cfg['tot_off_sq']:.6f}")

    # Also test a tuned delta schedule (higher delta_5, delta_7 to cut head, balanced vs Phi)
    tuned_deltas = {5: F(55,100), 7: F(50,100), 11: F(35,100), 13: F(30,100), 17: F(25,100), 19: F(25,100), 23: F(22,100)}
    print("\n=== STEP 6: Tuned Higher-Head Delta Schedule (d5=0.55,d7=0.50,d11=0.35,d13=0.30,d17=0.25,d19=0.25,d23=0.22) ===")
    for name, anc in [("(A-tuned) 0 anc", {}), ("(B-tuned) 1-per-stage", anc_B), ("(C-tuned) 2-per-stage", anc_C), ("(D-tuned) {11,29}", {5:[11], 7:[29]})]:
        cfg = run_config(name, anc, tuned_deltas, include_Cq=True)
        print(
            f"  {name:24s} | Phi={float(cfg['Phi']):.5f} | suf50k={float(cfg['suffix_50k']):.5f} | "
            f"h_std(al)={float(cfg['h_std_al']):.5f} | h_off(rat)={float(cfg['h_off_rat']):.5f} | "
            f"grand(std_al)={float(cfg['grand_std_al']):.5f} | grand(off_rat)={float(cfg['grand_off_rat']):.5f}"
        )

    print(f"\nCompleted in {perf_counter()-t0:.2f}s.")

if __name__ == "__main__":
    main()
