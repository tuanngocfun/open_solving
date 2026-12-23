"""Wave 22B-03: Genuine q=37 Weighted 3-Way Factorial Moment Pilot.

Exact Fraction / integer arithmetic only (zero floats).
Compatible with `python3 -O` (uses explicit `need()` instead of `assert`).
"""

from collections import Counter
from fractions import Fraction as F
import json
from math import comb, gcd, isqrt, lcm

Q = 37
DELTA = F(3, 20)
ETA = F(2257, 5184)
ANCHORS = [5, 7, 13, 17, 19, 37, 73, 97]
THRESHOLD_RATIO = F(3, 10)  # 0.3 Scarf-improvement threshold


def need(cond, msg):
    if not cond:
        raise ValueError(msg)


def frac_floor(x):
    return x.numerator // x.denominator


def frac_dict(x):
    # Exact rational representation with no floating-point conversion.
    # decimal_6_down / decimal_6_up computed purely via integer division.
    scale = 10**6
    num = x.numerator * scale
    den = x.denominator
    q_down = num // den
    q_up = -((-num) // den)
    return {
        "num": str(x.numerator),
        "den": str(x.denominator),
        "exact": f"{x.numerator}/{x.denominator}",
        "dec6_floor": f"{q_down // scale}.{q_down % scale:06d}",
        "dec6_ceil": f"{q_up // scale}.{q_up % scale:06d}",
    }


def factor(n):
    fs = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            fs[d] = fs.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        fs[n] = fs.get(n, 0) + 1
    return fs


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


def joint_order(p):
    e = p - 1
    for r in factor(e):
        while e % r == 0 and pow(2, e // r, p) == 1 and pow(3, e // r, p) == 1:
            e //= r
    return e


def q_direction(p, d):
    v = pow(2, d, p)
    w = pow(3, d, p)
    if v == 1:
        need(w != 1, f"degenerate q-generator for p={p}")
        return Q  # infinity
    for a in range(Q):
        if pow(v, a, p) == w:
            return a
    raise ValueError(f"direction not found for p={p}")


def C_t_lemma(q, delta, t):
    a = q * delta
    k = frac_floor(a) + 1
    need(2 <= t <= k, f"t={t} out of range [2, {k}]")
    n_star = max(k, frac_floor(t * a / (t - 1)))
    c_val = (n_star - a) / (q * (1 - delta) * comb(n_star, t))
    return a, k, n_star, c_val


def h_delta(alpha, delta=DELTA):
    if alpha <= delta:
        return F(0)
    return (alpha - delta) / (1 - delta)


def find_smallest_q37_rows(count=8):
    rows = []
    k = 1
    while len(rows) < count:
        p = 1 + k * Q
        k += 1
        if not is_prime(p):
            continue
        if p in ANCHORS or gcd(p, 385) != 1:
            continue
        e = joint_order(p)
        if e % Q != 0:
            continue
        d = e // Q
        if d % Q == 0 or e % 24 == 0:
            continue
        fs = factor(e)
        if max(fs) != Q or e > 5_000_000:
            continue
        idx = (p - 1) // e
        dir_a = q_direction(p, d)
        rows.append({
            "p": p,
            "e": e,
            "d": d,
            "v_q": 1,
            "index": idx,
            "direction": dir_a,
            "d_factors": {str(r): v for r, v in sorted(factor(d).items())},
        })
    return rows


def max_alpha_for_subset(dirs, q=Q):
    n = len(dirs)
    if n == 0:
        return F(0)
    # Exact Hunter bound when all directions are distinct.
    if len(set(dirs)) == n:
        return F(n * (q - 1) + 1, q * q)
    # Universal bound allowing parallel disjoint lines (safe upper bound for any offsets).
    return min(F(1), F(n, q))


def local_hit_counts_prime_power(rows, r, exp):
    """Exact hit mask counts on (Z/r^exp Z)^2 for rows modulo their r-part of d."""
    mod = r**exp
    n_rows = len(rows)
    row_tables = []
    for row in rows:
        p = row["p"]
        d = row["d"]
        d_r = 1
        tmp = d
        while tmp % r == 0:
            d_r *= r
            tmp //= r
        # Project onto the r-adic subgroup by raising to (d // d_r) * Q.
        b = Q * (d // d_r)
        a_tab = [pow(2, b * (k % d_r), p) for k in range(mod)]
        b_tab = [pow(3, b * (l % d_r), p) for l in range(mod)]
        row_tables.append((p, a_tab, b_tab))

    mask_counts = Counter()
    for k in range(mod):
        for l in range(mod):
            mask = 0
            for idx, (p, a_tab, b_tab) in enumerate(row_tables):
                if (a_tab[k] * b_tab[l]) % p == 1:
                    mask |= 1 << idx
            mask_counts[mask] += 1
    return mod * mod, mask_counts


def subset_sums_from_exact_counts(exact_counts, n_rows):
    """Convert exact-mask counts to superset counts (all rows in T hit)."""
    total_masks = 1 << n_rows
    sup = [0] * total_masks
    for mask, cnt in exact_counts.items():
        sup[mask] += cnt
    # SOS DP over supersets
    for bit in range(n_rows):
        step = 1 << bit
        for mask in range(total_masks):
            if not (mask & step):
                sup[mask] += sup[mask | step]
    return sup


def mobius_exact_from_supersets(sup_fracs, n_rows):
    """Invert superset fractions back to exact-subset fractions (exact Fraction)."""
    total_masks = 1 << n_rows
    exact = list(sup_fracs)
    for bit in range(n_rows):
        step = 1 << bit
        for mask in range(total_masks):
            if not (mask & step):
                exact[mask] -= exact[mask | step]
    return exact


def analyze_prefix(rows):
    n_rows = len(rows)
    ds = [r["d"] for r in rows]
    M = lcm(*ds, 144)
    M_factors = factor(M)

    # Verify anchor orders divide 144.
    for ap in ANCHORS:
        need(144 % joint_order(ap) == 0, f"anchor {ap} order does not divide 144")

    # Separate (2,3)-part (which carries the anchor filter) from r >= 5 prime powers.
    exp2 = M_factors.get(2, 0)
    exp3 = M_factors.get(3, 0)
    need(exp2 >= 4 and exp3 >= 2, "144 must divide M_23")
    M23 = (2**exp2) * (3**exp3)
    other_primes = sorted(r for r in M_factors if r not in (2, 3))

    # Build (2,3)-part tables.
    ap_tables = [
        (ap, [pow(2, k, ap) for k in range(M23)], [pow(3, l, ap) for l in range(M23)])
        for ap in ANCHORS
    ]
    row_23_tables = []
    for row in rows:
        p = row["p"]
        d = row["d"]
        d_23 = 1
        tmp = d
        for r in (2, 3):
            while tmp % r == 0:
                d_23 *= r
                tmp //= r
        b = Q * (d // d_23)
        a_tab = [pow(2, b * (k % d_23), p) for k in range(M23)]
        b_tab = [pow(3, b * (l % d_23), p) for l in range(M23)]
        row_23_tables.append((p, a_tab, b_tab))

    unif_23_exact = Counter()
    surv_23_exact = Counter()
    surv_23_total = 0
    for k in range(M23):
        dead_k_list = [ap for ap, a_tab, b_tab in ap_tables]
        for l in range(M23):
            mask = 0
            for idx, (p, a_tab, b_tab) in enumerate(row_23_tables):
                if (a_tab[k] * b_tab[l]) % p == 1:
                    mask |= 1 << idx
            unif_23_exact[mask] += 1
            dead = False
            for ap, a_tab, b_tab in ap_tables:
                if (a_tab[k] * b_tab[l]) % ap == ap - 1:
                    dead = True
                    break
            if not dead:
                surv_23_total += 1
                surv_23_exact[mask] += 1

    need(F(surv_23_total, M23 * M23) >= ETA, "surviving fraction below eta")
    need(sum(unif_23_exact.values()) == M23 * M23, "unif_23 count mismatch")

    sup_unif_23 = subset_sums_from_exact_counts(unif_23_exact, n_rows)
    sup_surv_23 = subset_sums_from_exact_counts(surv_23_exact, n_rows)

    other_sup = []
    other_den = 1
    for r in other_primes:
        exp = M_factors[r]
        den_r, exact_r = local_hit_counts_prime_power(rows, r, exp)
        other_den *= den_r
        other_sup.append((r, den_r, subset_sums_from_exact_counts(exact_r, n_rows)))

    need((M23 * M23) * other_den == M * M, "CRT grid size mismatch")

    # Combine CRT superset fractions for all 2^n_rows subsets.
    total_masks = 1 << n_rows
    sup_unif_fracs = [F(0)] * total_masks
    sup_surv_fracs = [F(0)] * total_masks
    for mask in range(total_masks):
        fu = F(sup_unif_23[mask], M23 * M23)
        fs = F(sup_surv_23[mask], surv_23_total)
        for _r, den_r, sr in other_sup:
            fr = F(sr[mask], den_r)
            fu *= fr
            fs *= fr
        sup_unif_fracs[mask] = fu
        sup_surv_fracs[mask] = fs

    # Sanity check: empty mask fraction is 1.
    need(sup_unif_fracs[0] == 1 and sup_surv_fracs[0] == 1, "superset empty mask != 1")

    # Mobius inversion for exact surviving occupancy subsets.
    exact_surv_fracs = mobius_exact_from_supersets(sup_surv_fracs, n_rows)
    need(all(v >= 0 for v in exact_surv_fracs), "negative exact surviving prob")
    need(sum(exact_surv_fracs) == 1, "exact surviving probs do not sum to 1")

    exact_unif_fracs = mobius_exact_from_supersets(sup_unif_fracs, n_rows)
    need(all(v >= 0 for v in exact_unif_fracs), "negative exact uniform prob")
    need(sum(exact_unif_fracs) == 1, "exact uniform probs do not sum to 1")

    # Fixed-offset surviving occupancy histogram by count n and max alpha.
    hist_counts = [0] * (n_rows + 1)
    hist_fracs = [F(0)] * (n_rows + 1)
    total_surv_grid = surv_23_total * other_den
    for mask in range(total_masks):
        cnt = mask.bit_count()
        fval = exact_surv_fracs[mask]
        scaled = fval * total_surv_grid
        need(scaled.denominator == 1, "non-integer surviving histogram count")
        hist_counts[cnt] += scaled.numerator
        hist_fracs[cnt] += fval

    # Moments under fixed-offset surviving base law using alpha_max for each exact active subset.
    mu = F(0)
    M2 = F(0)
    M3 = F(0)
    fixed_charge = F(0)
    for mask in range(total_masks):
        p_m = exact_surv_fracs[mask]
        if p_m == 0:
            continue
        dirs_m = [rows[i]["direction"] for i in range(n_rows) if (mask >> i) & 1]
        a_m = max_alpha_for_subset(dirs_m, Q)
        mu += p_m * a_m
        M2 += p_m * a_m * a_m
        M3 += p_m * a_m * a_m * a_m
        fixed_charge += p_m * h_delta(a_m, DELTA)

    opt_m = min(mu, M2 / (2 * DELTA))
    scarf = (opt_m - DELTA * opt_m * opt_m / M2) / (1 - DELTA)
    cubic = F(4, 27) / (DELTA * DELTA) * M3 / (1 - DELTA)
    m3_over_m2 = M3 / M2

    # Exact weighted factorial moments e_2(w), e_3(w) (w_j = I_j in {0,1} since v_j = 1).
    # Surviving (fixed offset) and uniform (for all-offset bound via 1/eta).
    e2_surv = F(0)
    e3_surv = F(0)
    e2_unif = F(0)
    e3_unif = F(0)
    pair_details = []
    triple_details = []
    triple_min_unif = None
    triple_max_unif = None

    for mask in range(total_masks):
        sz = mask.bit_count()
        if sz == 2:
            e2_surv += sup_surv_fracs[mask]
            e2_unif += sup_unif_fracs[mask]
            idxs = [i for i in range(n_rows) if (mask >> i) & 1]
            cnt_u = sup_unif_fracs[mask] * (M * M)
            need(cnt_u.denominator == 1, "non-integer pair count")
            pair_details.append({
                "primes": [rows[i]["p"] for i in idxs],
                "dirs": [rows[i]["direction"] for i in idxs],
                "unif_count": cnt_u.numerator,
                "unif_frac": frac_dict(sup_unif_fracs[mask]),
                "surv_frac": frac_dict(sup_surv_fracs[mask]),
            })
        elif sz == 3:
            e3_surv += sup_surv_fracs[mask]
            e3_unif += sup_unif_fracs[mask]
            idxs = [i for i in range(n_rows) if (mask >> i) & 1]
            cnt_u = sup_unif_fracs[mask] * (M * M)
            need(cnt_u.denominator == 1, "non-integer triple count")
            u_val = sup_unif_fracs[mask]
            if triple_min_unif is None or u_val < triple_min_unif:
                triple_min_unif = u_val
            if triple_max_unif is None or u_val > triple_max_unif:
                triple_max_unif = u_val
            triple_details.append({
                "primes": [rows[i]["p"] for i in idxs],
                "dirs": [rows[i]["direction"] for i in idxs],
                "unif_count": cnt_u.numerator,
                "unif_frac": frac_dict(u_val),
                "surv_frac": frac_dict(sup_surv_fracs[mask]),
            })

    # Verify e_2, e_3 against histogram binomial moments.
    need(e2_surv == sum(hist_fracs[n] * comb(n, 2) for n in range(n_rows + 1)), "e2_surv mismatch")
    need(e3_surv == sum(hist_fracs[n] * comb(n, 3) for n in range(n_rows + 1)), "e3_surv mismatch")

    _, _, _, C2 = C_t_lemma(Q, DELTA, 2)
    _, _, _, C3 = C_t_lemma(Q, DELTA, 3)

    # All-offset weighted factorial charge bounds via 1/eta.
    e2_all_offset_cap = e2_unif / ETA
    e3_all_offset_cap = e3_unif / ETA
    charge_c2_surv = C2 * e2_surv
    charge_c3_surv = C3 * e3_surv
    charge_c2_all_offset = C2 * e2_all_offset_cap
    charge_c3_all_offset = C3 * e3_all_offset_cap

    # Direct all-offset subset-union charge bound:
    # For any offset assignment and any subset T with |T| >= 6, its homogeneous intersection
    # fraction is <= P_unif(T); conditioned on survival it is <= P_unif(T) / eta.
    # Summing h_delta(alpha_max(T)) * P_unif(T) / eta over all |T| >= 6 is a valid upper bound
    # (exact for |T| == 6 when no |T| >= 7 exists; conservative union bound for |T| >= 7).
    direct_all_offset_sup_cap = F(0)
    direct_all_offset_exact_unif_cap = F(0)
    for mask in range(total_masks):
        sz = mask.bit_count()
        if sz >= 6:
            dirs_m = [rows[i]["direction"] for i in range(n_rows) if (mask >> i) & 1]
            a_m = max_alpha_for_subset(dirs_m, Q)
            hd = h_delta(a_m, DELTA)
            direct_all_offset_sup_cap += (sup_unif_fracs[mask] / ETA) * hd
            direct_all_offset_exact_unif_cap += (exact_unif_fracs[mask] / ETA) * hd

    # Check lemma inequalities.
    need(fixed_charge <= charge_c2_surv, "fixed_charge > C2 * e2_surv")
    need(fixed_charge <= charge_c3_surv, "fixed_charge > C3 * e3_surv")

    # Sort triples by unif_count descending, keep summary + top/bottom.
    triple_details_sorted = sorted(triple_details, key=lambda x: (-x["unif_count"], x["primes"]))

    return {
        "n_rows": n_rows,
        "primes": [r["p"] for r in rows],
        "ds": ds,
        "indices": [r["index"] for r in rows],
        "directions": [r["direction"] for r in rows],
        "distinct_directions": len(set(r["direction"] for r in rows)),
        "M": M,
        "M_factors": {str(k): v for k, v in sorted(M_factors.items())},
        "M_squared": M * M,
        "surv_23_total": surv_23_total,
        "M23_squared": M23 * M23,
        "surv_frac": frac_dict(F(surv_23_total, M23 * M23)),
        "fixed_offset_histogram": hist_counts,
        "mu": frac_dict(mu),
        "M2": frac_dict(M2),
        "M3": frac_dict(M3),
        "M3_over_M2": frac_dict(m3_over_m2),
        "beats_0p3_scarf_threshold": m3_over_m2 < THRESHOLD_RATIO,
        "fixed_offset_charge": frac_dict(fixed_charge),
        "scarf_bound": frac_dict(scarf),
        "cubic_bound": frac_dict(cubic),
        "e2_surv": frac_dict(e2_surv),
        "e3_surv": frac_dict(e3_surv),
        "e2_unif": frac_dict(e2_unif),
        "e3_unif": frac_dict(e3_unif),
        "e2_all_offset_cap": frac_dict(e2_all_offset_cap),
        "e3_all_offset_cap": frac_dict(e3_all_offset_cap),
        "charge_C2_e2_surv": frac_dict(charge_c2_surv),
        "charge_C3_e3_surv": frac_dict(charge_c3_surv),
        "charge_C2_e2_all_offset": frac_dict(charge_c2_all_offset),
        "charge_C3_e3_all_offset": frac_dict(charge_c3_all_offset),
        "direct_all_offset_sup_cap": frac_dict(direct_all_offset_sup_cap),
        "direct_all_offset_exact_unif_note": (
            "For |P|>=6 with heterogeneous offsets, distinct maximal subsets cannot all be "
            "translated simultaneously, so the superset-sum cap is universally valid while "
            "the homogeneous exact-subset sum is shown for fixed-offset reference only."
        ),
        "direct_fixed_offset_unif_over_eta": frac_dict(direct_all_offset_exact_unif_cap),
        "num_pairs": len(pair_details),
        "num_triples": len(triple_details),
        "triple_min_unif_frac": frac_dict(triple_min_unif) if triple_min_unif is not None else None,
        "triple_max_unif_frac": frac_dict(triple_max_unif) if triple_max_unif is not None else None,
        "top_5_triples_by_unif_count": triple_details_sorted[:5],
        "bottom_5_triples_by_unif_count": triple_details_sorted[-5:],
        "all_pairs": pair_details,
        "all_triples": triple_details_sorted,
    }


def main():
    a = Q * DELTA
    k = frac_floor(a) + 1
    _, _, n2, C2 = C_t_lemma(Q, DELTA, 2)
    _, _, n3, C3 = C_t_lemma(Q, DELTA, 3)

    rows_8 = find_smallest_q37_rows(8)
    print(f"=== Wave 22B-03: q={Q}, delta={DELTA}, eta={ETA} ===")
    print(f"a = {a} ({frac_dict(a)['dec6_floor']}), k = {k}")
    print(f"t=2: n*={n2}, C_2 = {C2} (~{frac_dict(C2)['dec6_floor']})")
    print(f"t=3: n*={n3}, C_3 = {C3} (~{frac_dict(C3)['dec6_floor']})")
    print("\nSmallest 8 genuine q=37 B0b-filtered rows:")
    for r in rows_8:
        print(f"  p={r['p']:5d} e={r['e']:5d} d={r['d']:3d} idx={r['index']} dir={r['direction']:2d} d_factors={r['d_factors']}")

    results_by_size = {}
    for m in (5, 6, 7, 8):
        res = analyze_prefix(rows_8[:m])
        results_by_size[str(m)] = res
        print(f"\n--- Prefix m={m}: P={res['primes']} ---")
        print(f"  M={res['M']} ({res['M_factors']}), surv_frac={res['surv_frac']['exact']} (~{res['surv_frac']['dec6_floor']})")
        print(f"  distinct_dirs={res['distinct_directions']}, hist={res['fixed_offset_histogram']}")
        print(f"  mu={res['mu']['dec6_floor']}, M2={res['M2']['dec6_floor']}, M3={res['M3']['dec6_floor']}")
        print(f"  M3/M2 = {res['M3_over_M2']['exact']} (~{res['M3_over_M2']['dec6_floor']})  beats 0.3? {res['beats_0p3_scarf_threshold']}")
        print(f"  fixed_charge = {res['fixed_offset_charge']['exact']} (~{res['fixed_offset_charge']['dec6_ceil']})")
        print(f"  Scarf        = {res['scarf_bound']['exact']} (~{res['scarf_bound']['dec6_ceil']})")
        print(f"  e2_surv={res['e2_surv']['exact']} (~{res['e2_surv']['dec6_floor']}), C2*e2_surv={res['charge_C2_e2_surv']['dec6_ceil']}")
        print(f"  e3_surv={res['e3_surv']['exact']} (~{res['e3_surv']['dec6_floor']}), C3*e3_surv={res['charge_C3_e3_surv']['dec6_ceil']}")
        print(f"  e2_unif/eta={res['e2_all_offset_cap']['dec6_ceil']}, C2*e2_all_offset={res['charge_C2_e2_all_offset']['dec6_ceil']}")
        print(f"  e3_unif/eta={res['e3_all_offset_cap']['dec6_ceil']}, C3*e3_all_offset={res['charge_C3_e3_all_offset']['dec6_ceil']}")
        print(f"  direct_all_offset_sup_cap = {res['direct_all_offset_sup_cap']['exact']} (~{res['direct_all_offset_sup_cap']['dec6_ceil']})")

    output = {
        "wave": "22B-03",
        "title": "Genuine q=37 Weighted 3-Way Factorial Moment Pilot",
        "parameters": {
            "q": Q,
            "delta": frac_dict(DELTA),
            "eta": frac_dict(ETA),
            "anchors": ANCHORS,
            "scarf_m3_over_m2_threshold": frac_dict(THRESHOLD_RATIO),
            "a": frac_dict(a),
            "k": k,
            "t2": {"n_star": n2, "C_2": frac_dict(C2)},
            "t3": {"n_star": n3, "C_3": frac_dict(C3)},
        },
        "genuine_rows_8": rows_8,
        "prefixes": results_by_size,
    }
    out_path = "w22b03_q37_weighted_results.json"
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(output, fh, indent=2)
    print(f"\nPASS: saved {out_path} (zero floats, exact Fraction arithmetic).")


if __name__ == "__main__":
    main()
