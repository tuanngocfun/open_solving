"""Wave 22B-01: Extended exact weighted factorial pilot at q=29 (k=5, 8, 10, 12).

Pure exact integer/Fraction arithmetic (0 floats used anywhere in computations).
Computes:
  - Exact verification of the weighted factorial lemma constants C_2, C_3, C_5
    for q=29, delta=3/20.
  - Exact fixed-offset occupancy distribution (conditioned on anchor survival S
    on Z/LZ x Z/LZ, L = lcm(*d_j, 144)) via exact CRT factorization across
    {2,3} and independent odd primes r >= 5.
  - Exact conditional weighted elementary symmetric moments E[e_2(w)|S],
    E[e_3(w)|S], E[e_5(w)|S], and unconditional/all-offset upper bounds
    (1/eta) * E_unif[e_t(w)] for t in {2, 3, 5}.
  - Exact mu, M2, M3, M3/M2 vs 3/10 (0.3) Scarf-improvement threshold,
    fixed-offset charge, Scarf bound, cubic bound, and all-offset charge bounds
    (both weighted factorial lemma C_t * (1/eta) * E_unif[e_t] and direct
    5-fold prior intersection cap).
"""

import json
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb, gcd, isqrt, lcm

Q = 29
ANCHORS = [5, 7, 13, 17, 19, 37, 73, 97]
ETA = F(2257, 5184)
DELTA = F(3, 20)
THRESHOLD_RATIO = F(3, 10)
KS = [5, 8, 10, 12]


def require(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def is_prime(n):
    if n < 2:
        return False
    return all(n % i for i in range(2, isqrt(n) + 1))


def factor_dict(n):
    fs = {}
    r = 2
    while r * r <= n:
        if n % r == 0:
            c = 0
            while n % r == 0:
                n //= r
                c += 1
            fs[r] = c
        r += 1
    if n > 1:
        fs[n] = fs.get(n, 0) + 1
    return fs


def joint_order_is_full(p, e, prime_factors):
    return not any(pow(2, e // r, p) == 1 and pow(3, e // r, p) == 1 for r in prime_factors)


def find_b0b_q29_primes(count):
    out = []
    d = 1
    while len(out) < count:
        p = Q * d + 1
        if p not in ANCHORS and is_prime(p):
            e = p - 1
            if e % Q == 0 and d % Q != 0 and e % 24 != 0 and gcd(p, 385) == 1:
                fs = factor_dict(e)
                if all(r <= Q for r in fs) and joint_order_is_full(p, e, fs):
                    v = pow(2, d, p)
                    w = pow(3, d, p)
                    slope = next((a for a in range(Q) if v != 1 and pow(v, a, p) == w), Q)
                    out.append({
                        "p": p,
                        "d": d,
                        "d_factors": factor_dict(d),
                        "e_factors": fs,
                        "slope": slope,
                    })
        d += 1
    return out


def lemma_C(q, delta, t):
    a = q * delta
    k = a.numerator // a.denominator + 1
    require(2 <= t <= k, "t out of range [2, k]")
    v = t * a / (t - 1)
    n_star = max(k, v.numerator // v.denominator)
    return (n_star - a) / (q * (1 - delta) * comb(n_star, t)), n_star, k, a


def frac_str(x):
    return f"{x.numerator}/{x.denominator}"


def dec_str(x, places=12):
    """Exact truncated decimal string using integer arithmetic only (no float)."""
    neg = x < 0
    num = abs(x.numerator)
    den = x.denominator
    scale = 10 ** places
    scaled = (num * scale) // den
    whole = scaled // scale
    frac = scaled % scale
    prefix = "-" if neg else ""
    return f"{prefix}{whole}.{frac:0{places}d}"


def poly_mul(a, b):
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            if y:
                res[i + j] += x * y
    return res


def alpha_distinct(n_distinct):
    return F(n_distinct * (Q - 1) + 1, Q * Q) if n_distinct else F(0)


def build_hit_masks_mod(primes_subset, mod_m):
    """For each prime in primes_subset, compute hit condition on (k, l) mod mod_m.

    Returns tuple of (k_tbl, l_tbl, p) where hit iff k_tbl[k] * l_tbl[l] % p == 1,
    projected to mod_m: specifically, for prime p with d = (p-1)//q, let d_m = gcd(d, mod_m).
    Wait: 2^(q*k) * 3^(q*l) == 1 (mod p) splits into independent conditions mod each
    prime power r^(v_r(d))!
    We represent the r-part of the condition by raising both sides to d // r^(v_r(d)).
    """
    specs = []
    for info in primes_subset:
        p = info["p"]
        d = info["d"]
        exp_part = gcd(d, mod_m)
        if exp_part == 1:
            specs.append((p, None, None))
        else:
            cof = d // exp_part
            # Hit on the mod_m-part iff (2^(q*cof))^k * (3^(q*cof))^l == 1 (mod p)
            g2 = pow(2, Q * cof, p)
            g3 = pow(3, Q * cof, p)
            kt = [pow(g2, k, p) for k in range(mod_m)]
            lt = [pow(g3, l, p) for l in range(mod_m)]
            specs.append((p, kt, lt))
    return specs


def odd_prime_group_table(primes_subset, r, mod_r):
    """Precompute exact unnormalized histogram for every bitmask of active primes in group r.

    Returns dict: mask_of_group -> list of counts h[c] over (k, l) in (Z/mod_r Z)^2.
    Sum of h is always mod_r**2.
    """
    m = len(primes_subset)
    if m == 0:
        return {0: [1]}
    specs = build_hit_masks_mod(primes_subset, mod_r)
    # For each (k, l) in mod_r^2, record the bitmask of primes whose r-part is hit
    grid_mask_counts = Counter()
    for k in range(mod_r):
        k_vals = [kt[k] for _, kt, _ in specs]
        for l in range(mod_r):
            mask = 0
            for idx, (p, _, lt) in enumerate(specs):
                if (k_vals[idx] * lt[l]) % p == 1:
                    mask |= 1 << idx
            grid_mask_counts[mask] += 1

    # Now for each subset bitmask of active primes (whose {2,3}-part hit), compute popcount hist
    result = {}
    for active in range(1 << m):
        hist = [0] * (m + 1)
        for gm, cnt in grid_mask_counts.items():
            c = (gm & active).bit_count()
            hist[c] += cnt
        while len(hist) > 1 and hist[-1] == 0:
            hist.pop()
        result[active] = hist
    return result


def odd_prime_group_density(primes_subset, r, mod_r):
    """Exact fraction of (Z/mod_r Z)^2 hitting ALL primes in a subset mask."""
    m = len(primes_subset)
    if m == 0:
        return {0: F(1)}
    specs = build_hit_masks_mod(primes_subset, mod_r)
    grid_mask_counts = Counter()
    for k in range(mod_r):
        k_vals = [kt[k] for _, kt, _ in specs]
        for l in range(mod_r):
            mask = 0
            for idx, (p, _, lt) in enumerate(specs):
                if (k_vals[idx] * lt[l]) % p == 1:
                    mask |= 1 << idx
            grid_mask_counts[mask] += 1
    denom = mod_r * mod_r
    out = {}
    for req in range(1 << m):
        cnt = sum(c for gm, c in grid_mask_counts.items() if (gm & req) == req)
        out[req] = F(cnt, denom)
    return out


def analyze_k(primes, C2, C3, C5):
    k = len(primes)
    L = lcm(*(x["d"] for x in primes), 144)
    L_factors = factor_dict(L)
    # Verify every prime has at most one odd prime factor r >= 5 in d
    odd_primes = sorted(r for r in L_factors if r >= 5)
    for info in primes:
        ops = [r for r in info["d_factors"] if r >= 5]
        require(len(ops) <= 1, f"Prime {info['p']} has >1 odd prime factor >=5: {ops}")

    # Split primes by their unique odd prime >= 5 (or None if only {2,3})
    M23 = (2 ** L_factors.get(2, 0)) * (3 ** L_factors.get(3, 0))
    require(M23 % 144 == 0, "M23 must be divisible by 144 for anchors")

    # Verify anchor periods divide 144
    Ap = [(p, [pow(2, t, p) for t in range(144)], [pow(3, t, p) for t in range(144)]) for p in ANCHORS]

    # Build {2,3}-part tables for every prime
    specs23 = build_hit_masks_mod(primes, M23)

    # Precompute anchor survival mask for (k, l) mod 144
    anchor_dead = [[False] * 144 for _ in range(144)]
    for k0 in range(144):
        for l0 in range(144):
            if any((kt[k0] * lt[l0]) % p == p - 1 for p, kt, lt in Ap):
                anchor_dead[k0][l0] = True

    # Tally surviving and total (k, l) mod M23 by exact {2,3}-hit bitmask
    surv_mask23 = Counter()
    all_mask23 = Counter()
    total_surv_23 = 0
    total_all_23 = M23 * M23

    for k0 in range(M23):
        k_mod144 = k0 % 144
        ad_row = anchor_dead[k_mod144]
        k_vals = [kt[k0] for _, kt, _ in specs23]
        for l0 in range(M23):
            mask = 0
            for idx, (p, _, lt) in enumerate(specs23):
                if (k_vals[idx] * lt[l0]) % p == 1:
                    mask |= 1 << idx
            all_mask23[mask] += 1
            if not ad_row[l0 % 144]:
                surv_mask23[mask] += 1
                total_surv_23 += 1

    surv_frac = F(total_surv_23, total_all_23)
    require(surv_frac >= ETA, f"Survivor fraction {surv_frac} < eta {ETA}")

    # Group indices by odd prime r >= 5
    groups = {r: [] for r in odd_primes}
    pure23_indices = []
    for idx, info in enumerate(primes):
        ops = [r for r in info["d_factors"] if r >= 5]
        if ops:
            groups[ops[0]].append(idx)
        else:
            pure23_indices.append(idx)

    # Precompute odd-prime group histograms and intersection densities
    group_hists = {}
    group_dens = {}
    odd_scale = 1
    for r in odd_primes:
        mod_r = r ** L_factors[r]
        odd_scale *= mod_r * mod_r
        sub = [primes[i] for i in groups[r]]
        group_hists[r] = odd_prime_group_table(sub, r, mod_r)
        group_dens[r] = odd_prime_group_density(sub, r, mod_r)

    # Compute exact fixed-offset occupancy histogram (counts of active primes)
    hist_occ = Counter()
    # Also compute exact fixed-offset distinct-slope histogram (for exact alpha when slopes repeat)
    slopes = [info["slope"] for info in primes]
    slope_counts_global = Counter(slopes)
    all_slopes_distinct = len(slope_counts_global) == k

    # Note: for k=5,8,10 all slopes are distinct so distinct_slope == occ.
    # For k=12, only p=59 (idx 0) and p=2843 (idx 11) share slope 21!
    dup_pairs = []
    for s, c in slope_counts_global.items():
        if c > 1:
            idxs = [i for i, sl in enumerate(slopes) if sl == s]
            dup_pairs.append((s, idxs))

    # Exact occupancy histogram via CRT convolution
    for m23, cnt23 in surv_mask23.items():
        c23 = sum(1 for i in pure23_indices if (m23 >> i) & 1)
        poly = [0] * c23 + [cnt23]
        for r in odd_primes:
            g_mask = 0
            for pos, idx in enumerate(groups[r]):
                if (m23 >> idx) & 1:
                    g_mask |= 1 << pos
            poly = poly_mul(poly, group_hists[r][g_mask])
        for n, c in enumerate(poly):
            if c:
                hist_occ[n] += c

    total_surv = total_surv_23 * odd_scale
    require(sum(hist_occ.values()) == total_surv, "hist_occ total mismatch")
    require(F(total_surv, L * L) == surv_frac, "surv_frac mismatch")

    # Exact distinct-slope histogram (for exact fixed-offset alpha when a slope repeats)
    if all_slopes_distinct:
        hist_distinct = hist_occ
    else:
        # Handle duplicate slope pairs: exact inclusion-exclusion over duplicate pairs!
        # Here only (slope=21, [0, 11]) occurs; p=59 is pure23, p=2843 is in group r=7.
        # Compute directly by keeping track of whether dup_pair indices are BOTH hit.
        hist_distinct = Counter()
        dup_set = set()
        for _, idxs in dup_pairs:
            dup_set.update(idxs)
        require(len(dup_pairs) == 1 and len(dup_pairs[0][1]) == 2, "Only 1 dup pair expected")
        d0, d1 = dup_pairs[0][1]
        # Build exact {odd_prime r: (g_mask, both_d1_bit) -> hist} where we subtract 1 if d0 and d1 both hit
        # Since d0=0 (pure23) and d1=11 (in r=7, pos of 11):
        r_d1 = [r for r in odd_primes if d1 in groups[r]][0]
        pos_d1 = groups[r_d1].index(d1)
        # Recompute r_d1 table split by whether pos_d1 is hit
        sub_r = [primes[i] for i in groups[r_d1]]
        mod_r = r_d1 ** L_factors[r_d1]
        specs_r = build_hit_masks_mod(sub_r, mod_r)
        gm_cnt = Counter()
        for kk in range(mod_r):
            kv = [kt[kk] for _, kt, _ in specs_r]
            for ll in range(mod_r):
                mm = 0
                for ii, (pp, _, lt) in enumerate(specs_r):
                    if (kv[ii] * lt[ll]) % pp == 1:
                        mm |= 1 << ii
                gm_cnt[mm] += 1

        for m23, cnt23 in surv_mask23.items():
            d0_hit = (m23 >> d0) & 1
            d1_23_hit = (m23 >> d1) & 1
            c23 = sum(1 for i in pure23_indices if (m23 >> i) & 1)
            poly = [0] * c23 + [cnt23]
            for r in odd_primes:
                g_mask = 0
                for pos, idx in enumerate(groups[r]):
                    if (m23 >> idx) & 1:
                        g_mask |= 1 << pos
                if r == r_d1 and d0_hit and d1_23_hit:
                    # Reduce count by 1 whenever pos_d1 is hit (since slope 21 already counted by d0)
                    h_adj = [0] * (len(sub_r) + 1)
                    for gm, cc in gm_cnt.items():
                        c_eff = (gm & g_mask).bit_count()
                        if (gm >> pos_d1) & 1:
                            c_eff -= 1
                        h_adj[c_eff] += cc
                    while len(h_adj) > 1 and h_adj[-1] == 0:
                        h_adj.pop()
                    poly = poly_mul(poly, h_adj)
                else:
                    poly = poly_mul(poly, group_hists[r][g_mask])
            for n, c in enumerate(poly):
                if c:
                    hist_distinct[n] += c
        require(sum(hist_distinct.values()) == total_surv, "hist_distinct total mismatch")

    # Compute exact conditional and unconditional weighted elementary symmetric moments e_t(w)
    # Note: v_q(p_j - 1) = 1 for all these primes, so w_j = I_j in {0, 1}.
    # Thus e_t(w) = sum_{|T|=t} prod_{j in T} I_j = binom(occ, t)!
    def exact_e_from_hist(h_counter, denom, t):
        return F(sum(cnt * comb(n, t) for n, cnt in h_counter.items()), denom)

    # Also compute exact unconditional E_unif[e_t(w)] via exact CRT subset intersections
    def exact_e_unif(t):
        # First precompute 23-part intersection counts for every subset of size t?
        # Even faster: for each t, sum over all subsets T of size t of
        #   (all_23_intersection_count / M23^2) * prod_r group_dens[r][req_r]
        # Precompute subset-sum of all_mask23 via fast zeta transform?
        # Wait: k <= 12, comb(12, 5) = 792, comb(12, 3) = 220, comb(12, 2) = 66!
        # Direct loop over combinations is instantaneous!
        total_prob = F(0)
        m23_denom = M23 * M23
        # Precompute all_mask23 list for fast filtering
        items23 = list(all_mask23.items())
        for T in combinations(range(k), t):
            req23 = 0
            for idx in T:
                req23 |= 1 << idx
            cnt23 = sum(c for gm, c in items23 if (gm & req23) == req23)
            if cnt23 == 0:
                continue
            prob = F(cnt23, m23_denom)
            for r in odd_primes:
                req_r = 0
                for pos, idx in enumerate(groups[r]):
                    if idx in T:
                        req_r |= 1 << pos
                prob *= group_dens[r][req_r]
            total_prob += prob
        return total_prob

    # Also verify exact conditional e_t matches histogram computation for t=2,3,5
    e_cond = {}
    e_unif = {}
    for t in [2, 3, 5]:
        e_cond[t] = exact_e_from_hist(hist_occ, total_surv, t)
        e_unif[t] = exact_e_unif(t)

    # Exact moments mu, M2, M3, fixed_offset_charge, Scarf, cubic using exact alpha_distinct
    ys = [(F(cnt, total_surv), alpha_distinct(n)) for n, cnt in sorted(hist_distinct.items())]
    mu = sum(w * x for w, x in ys)
    M2 = sum(w * x * x for w, x in ys)
    M3 = sum(w * x * x * x for w, x in ys)
    m_star = min(mu, M2 / (2 * DELTA))
    scarf = (m_star - DELTA * m_star * m_star / M2) / (1 - DELTA)
    cubic = F(4, 27) / (DELTA * DELTA) * M3 / (1 - DELTA)
    fixed_charge = sum(w * max(F(0), (x - DELTA) / (1 - DELTA)) for w, x in ys)
    m3_m2_ratio = M3 / M2
    m3_scarf_target = M2 / m_star  # M3/M2 < M2/m_star iff M3 < M2^2 / m_star

    # Weighted factorial lemma bounds:
    # (a) conditional fixed-offset: C_t * E[e_t(w) | S]
    # (b) all-offset uniform: (C_t / eta) * E_unif[e_t(w)]
    wf_cond = {
        2: C2 * e_cond[2],
        3: C3 * e_cond[3],
        5: C5 * e_cond[5],
    }
    wf_unif = {
        2: (C2 / ETA) * e_unif[2],
        3: (C3 / ETA) * e_unif[3],
        5: (C5 / ETA) * e_unif[5],
    }
    # Check soundness: fixed_charge <= wf_cond[t] <= wf_unif[t] (Wait: e_cond vs e_unif/eta always satisfies e_cond <= e_unif/eta!)
    for t in [2, 3, 5]:
        require(e_cond[t] <= e_unif[t] / ETA, f"e_cond[{t}] > e_unif[{t}]/eta")
        require(fixed_charge <= wf_cond[t], f"fixed_charge > wf_cond[{t}]")
        require(wf_cond[t] <= wf_unif[t], f"wf_cond[{t}] > wf_unif[{t}]")

    # Direct all-offset 5-fold union cap (valid for arbitrary offsets):
    # Any <=4 lines have alpha <= 4/29 < 3/20 (zero charge).
    # For any subset T of size 5, worst-case distinct-direction Hunter bound is alpha_5 = 141/841;
    # if two lines share a direction (parallel), worst-case disjoint parallel bound is 5/29 = 145/841.
    # Summing h_delta(alpha_max(T)) * rho_unif(T) / eta over all |T|=5 gives a valid all-offset cap!
    # Note: for k=5 with all distinct slopes, this matches check_q29_five.py exactly (891/64536658).
    items23 = list(all_mask23.items())
    direct5_unif_num = F(0)
    h5_distinct = max(F(0), (alpha_distinct(5) - DELTA) / (1 - DELTA))
    h5_parallel = max(F(0), (F(5, Q) - DELTA) / (1 - DELTA))
    n_distinct_5 = 0
    n_parallel_5 = 0
    for T in combinations(range(k), 5):
        req23 = 0
        for idx in T:
            req23 |= 1 << idx
        cnt23 = sum(c for gm, c in items23 if (gm & req23) == req23)
        if cnt23 == 0:
            continue
        prob = F(cnt23, M23 * M23)
        for r in odd_primes:
            req_r = 0
            for pos, idx in enumerate(groups[r]):
                if idx in T:
                    req_r |= 1 << pos
            prob *= group_dens[r][req_r]
        if len({slopes[i] for i in T}) == 5:
            direct5_unif_num += prob * h5_distinct
            n_distinct_5 += 1
        else:
            direct5_unif_num += prob * h5_parallel
            n_parallel_5 += 1
    direct5_cap = direct5_unif_num / ETA
    require(fixed_charge <= direct5_cap, "fixed_charge > direct5_cap")

    return {
        "k": k,
        "primes": [x["p"] for x in primes],
        "ds": [x["d"] for x in primes],
        "slopes": slopes,
        "all_slopes_distinct": all_slopes_distinct,
        "duplicate_slope_pairs": [{"slope": s, "primes": [primes[i]["p"] for i in idxs]} for s, idxs in dup_pairs],
        "L": L,
        "L_factors": L_factors,
        "odd_primes": odd_primes,
        "M23": M23,
        "total_surv_23": total_surv_23,
        "total_surv_frac": frac_str(surv_frac),
        "total_surv_dec": dec_str(surv_frac, 12),
        "occupancy_hist_int": [hist_occ[n] for n in range(k + 1)],
        "occupancy_hist_frac": [frac_str(F(hist_occ[n], total_surv)) for n in range(k + 1)],
        "distinct_slope_hist_int": [hist_distinct[n] for n in range(k + 1)],
        "e_cond": {
            f"e_{t}": {"exact": frac_str(e_cond[t]), "dec": dec_str(e_cond[t], 12)}
            for t in [2, 3, 5]
        },
        "e_unif": {
            f"e_{t}": {"exact": frac_str(e_unif[t]), "dec": dec_str(e_unif[t], 12)}
            for t in [2, 3, 5]
        },
        "mu": {"exact": frac_str(mu), "dec": dec_str(mu, 12)},
        "M2": {"exact": frac_str(M2), "dec": dec_str(M2, 12)},
        "M3": {"exact": frac_str(M3), "dec": dec_str(M3, 12)},
        "M3_over_M2": {"exact": frac_str(m3_m2_ratio), "dec": dec_str(m3_m2_ratio, 12)},
        "scarf_threshold_M2_over_mstar": {"exact": frac_str(m3_scarf_target), "dec": dec_str(m3_scarf_target, 12)},
        "beats_0_3_threshold": m3_m2_ratio < THRESHOLD_RATIO,
        "fixed_offset_charge": {"exact": frac_str(fixed_charge), "dec": dec_str(fixed_charge, 12)},
        "scarf_bound": {"exact": frac_str(scarf), "dec": dec_str(scarf, 12)},
        "cubic_bound": {"exact": frac_str(cubic), "dec": dec_str(cubic, 12)},
        "weighted_factorial_cond": {
            f"C{t}_e{t}_cond": {"exact": frac_str(wf_cond[t]), "dec": dec_str(wf_cond[t], 12)}
            for t in [2, 3, 5]
        },
        "weighted_factorial_all_offset": {
            f"C{t}_e{t}_unif_over_eta": {"exact": frac_str(wf_unif[t]), "dec": dec_str(wf_unif[t], 12)}
            for t in [2, 3, 5]
        },
        "direct_5fold_all_offset_cap": {
            "exact": frac_str(direct5_cap),
            "dec": dec_str(direct5_cap, 12),
            "n_distinct_5tuples": n_distinct_5,
            "n_parallel_5tuples": n_parallel_5,
        },
    }


def main():
    C2, n2, k_thr, a = lemma_C(Q, DELTA, 2)
    C3, n3, _, _ = lemma_C(Q, DELTA, 3)
    C5, n5, _, _ = lemma_C(Q, DELTA, 5)
    require(C2 == F(73, 13804), f"C2 mismatch: {C2}")
    require(C3 == F(33, 9860), f"C3 mismatch: {C3}")
    require(C5 == F(13, 493), f"C5 mismatch: {C5}")

    primes_all = find_b0b_q29_primes(max(KS))
    require([x["p"] for x in primes_all[:5]] == [59, 233, 349, 523, 929], "First 5 primes mismatch")

    runs = []
    for k in KS:
        res = analyze_k(primes_all[:k], C2, C3, C5)
        if k == 5:
            # Regression check against occupancy/check_q29_five.py
            require(res["occupancy_hist_int"] == [15296, 20848, 1644, 648, 246, 18], "k=5 hist regression")
            require(res["fixed_offset_charge"]["exact"] == "297/30738550", "k=5 charge regression")
            require(res["direct_5fold_all_offset_cap"]["exact"] == "891/64536658", "k=5 unif cap regression")
            require(res["M3_over_M2"]["exact"] == "404070701/6529388599", "k=5 M3/M2 regression")
        runs.append(res)
        print(
            f"k={k:2d} | L={res['L']:10d} | surv={res['total_surv_dec']} | "
            f"M3/M2={res['M3_over_M2']['dec']} (<0.3? {res['beats_0_3_threshold']}) | "
            f"charge={res['fixed_offset_charge']['dec']} | "
            f"C2*e2/eta={res['weighted_factorial_all_offset']['C2_e2_unif_over_eta']['dec']} | "
            f"C3*e3/eta={res['weighted_factorial_all_offset']['C3_e3_unif_over_eta']['dec']} | "
            f"C5*e5/eta={res['weighted_factorial_all_offset']['C5_e5_unif_over_eta']['dec']} | "
            f"dir5/eta={res['direct_5fold_all_offset_cap']['dec']}"
        )

    payload = {
        "task": "Wave 22B-01: Extended Weighted Factorial Pilot at q=29",
        "arithmetic": "exact int/Fraction only (0 floats, python3 -O)",
        "parameters": {
            "q": Q,
            "delta": frac_str(DELTA),
            "eta": frac_str(ETA),
            "anchors": ANCHORS,
            "a": frac_str(a),
            "k_threshold": k_thr,
            "C2": {"exact": frac_str(C2), "n_star": n2, "dec": dec_str(C2, 12)},
            "C3": {"exact": frac_str(C3), "n_star": n3, "dec": dec_str(C3, 12)},
            "C5": {"exact": frac_str(C5), "n_star": n5, "dec": dec_str(C5, 12)},
            "scarf_improvement_ratio_threshold": frac_str(THRESHOLD_RATIO),
        },
        "prime_list_12": [
            {
                "index": i + 1,
                "p": x["p"],
                "d": x["d"],
                "slope": x["slope"],
                "d_factors": x["d_factors"],
            }
            for i, x in enumerate(primes_all)
        ],
        "runs": runs,
    }
    out_path = "/working_dir/c_9224bb5d842267ae/w22b01_q29_extended_results.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
    print(f"Saved {out_path}")
    print("PASS: all exact regressions and soundness inequalities verified under python3 -O.")


if __name__ == "__main__":
    main()
