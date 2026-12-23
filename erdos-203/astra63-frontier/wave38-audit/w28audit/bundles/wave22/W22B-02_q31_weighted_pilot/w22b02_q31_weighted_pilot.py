"""Wave 22B-02: Genuine q=31 Weighted 3-Way Factorial Moment Pilot.

Zero-float exact integer/Fraction script runnable under `python3 -O`.
Local finite-row pilot only; no global stage or global cover claim.
"""
from fractions import Fraction as F
from itertools import combinations
from math import comb, gcd, isqrt, lcm
import json

Q = 31
DELTA = F(3, 20)
ETA = F(2257, 5184)
ANCHORS = [5, 7, 13, 17, 19, 37, 73, 97]
WHEEL_385 = 385  # 5 * 7 * 11
M_ANCHOR = 144   # 2^4 * 3^2
MAX_E = 5_000_000
SCARF_THRESHOLD = F(3, 10)  # 0.3 for q=31, delta=3/20


def require(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    for i in range(3, isqrt(n) + 1, 2):
        if n % i == 0:
            return False
    return True


def prime_factorization(n):
    out = {}
    d = 2
    while d * d <= n:
        if n % d == 0:
            c = 0
            while n % d == 0:
                n //= d
                c += 1
            out[d] = c
        d += 1
    if n > 1:
        out[n] = 1
    return out


def joint_order(p):
    phi = p - 1
    e = phi
    for r in prime_factorization(phi):
        while e % r == 0 and pow(2, e // r, p) == 1 and pow(3, e // r, p) == 1:
            e //= r
    return e


def v_p(n, ell):
    c = 0
    while n % ell == 0:
        n //= ell
        c += 1
    return c


def q_direction(p, e, q):
    d = e // q
    v = pow(2, d, p)
    w = pow(3, d, p)
    if v == 1:
        return "inf"
    for a in range(q):
        if pow(v, a, p) == w:
            return a
    raise RuntimeError(f"no q-direction found for p={p}")


def factorial_lemma_params(q, delta, t):
    a = q * delta
    k = a.numerator // a.denominator + 1
    require(2 <= t <= k, f"t={t} out of range [2, {k}]")
    ratio = t * a / (t - 1)
    n_star = max(k, ratio.numerator // ratio.denominator)
    c_t = (n_star - a) / (q * (1 - delta) * comb(n_star, t))
    return {
        "t": t,
        "a": a,
        "k": k,
        "t_a_over_t_minus_1": ratio,
        "n_star": n_star,
        "binom_n_star_t": comb(n_star, t),
        "C_t": c_t,
    }


def frac_str(x):
    if isinstance(x, F):
        return f"{x.numerator}/{x.denominator}"
    return str(x)


def frac_dec_str(x, digits=12):
    """Exact truncated decimal string using integer arithmetic only (0 floats)."""
    x = F(x)
    neg = x < 0
    if neg:
        x = -x
    q, r = divmod(x.numerator, x.denominator)
    scale = 10 ** digits
    frac_part = (r * scale) // x.denominator
    sign = "-" if neg else ""
    return f"{sign}{q}.{frac_part:0{digits}d}"


def build_anchor_survivors():
    """Return list of (k, l) in [0, 144)^2 avoiding -1 mod p for all anchors p in A."""
    tables = [
        (p, [pow(2, t, p) for t in range(M_ANCHOR)], [pow(3, t, p) for t in range(M_ANCHOR)])
        for p in ANCHORS
    ]
    surv = []
    for k in range(M_ANCHOR):
        for l in range(M_ANCHOR):
            hit = False
            for p, a, b in tables:
                if (a[k] * b[l]) % p == p - 1:
                    hit = True
                    break
            if not hit:
                surv.append((k, l))
    require(F(len(surv), M_ANCHOR * M_ANCHOR) >= ETA, "anchor survivor fraction < eta")
    return surv


def find_generator_mod_p(p):
    pf = prime_factorization(p - 1)
    for g in range(2, p):
        if all(pow(g, (p - 1) // r, p) != 1 for r in pf):
            return g
    raise RuntimeError(f"no primitive root for p={p}")


def build_congruence_for_prime(p, q):
    """Return (d, u, v, r) representing 2^(qk) 3^(ql) == 1 (mod p) as u*k + v*l == 0 (mod d).

    Matches check_q29_five.py convention where m == -1 (mod P) and m == 1 (mod A),
    so m * 2^(qk) * 3^(ql) == -1 (mod p) iff 2^(qk) * 3^(ql) == 1 (mod p).
    Valid for full-order primes (ord_p(2,3) == p-1) with q | p-1 and gcd(q, d) == 1.
    """
    e = joint_order(p)
    require(e == p - 1, f"expected full-order prime for linear dlog helper, got p={p}, e={e}")
    d = e // q
    require(d % q != 0, f"q^2 | e for p={p}")
    g = find_generator_mod_p(p)
    log_tab = {}
    cur = 1
    for i in range(p - 1):
        log_tab[cur] = i
        cur = (cur * g) % p
    u = log_tab[2] % d
    v = log_tab[3] % d
    r = 0
    for k in range(min(d, 10)):
        for l in range(min(d, 10)):
            lhs = (pow(2, q * k, p) * pow(3, q * l, p)) % p == 1
            rhs = (u * k + v * l) % d == r
            require(lhs == rhs, f"dlog mismatch for p={p} at ({k},{l})")
    return (d, u, v, r)


def count_linear_system_mod_ell_pow(congs, ell_pow):
    """Exact count of (k, l) in [0, ell_pow)^2 satisfying all (u, v, r) mod ell_pow."""
    if not congs:
        return ell_pow * ell_pow
    cnt = 0
    for k in range(ell_pow):
        for l in range(ell_pow):
            ok = True
            for u, v, r in congs:
                if (u * k + v * l - r) % ell_pow != 0:
                    ok = False
                    break
            if ok:
                cnt += 1
    return cnt


def analyze_prime_set(label, q, primes, surv_144, lem_c2, lem_c3, check_all_triples=True):
    """Exact CRT analysis of a genuine prime set P on the B0b anchor-surviving base grid."""
    m = len(primes)
    meta = []
    congs = []
    for p in primes:
        e = joint_order(p)
        d = e // q
        vq = v_p(e, q)
        dr = q_direction(p, e, q)
        d_chk, u, v, r = build_congruence_for_prime(p, q)
        require(d_chk == d, "d mismatch")
        active_possible = u is not None
        meta.append({
            "p": p,
            "e": e,
            "idx": (p - 1) // e,
            "v_q": vq,
            "w_if_hit": f"{q**(1 - vq)}" if vq == 1 else f"1/{q**(vq - 1)}",
            "d": d,
            "dir": str(dr),
            "neg_one_in_prior_coset": active_possible,
            "linear_cong": None if u is None else f"{u}*k + {v}*l == {r} (mod {d})",
        })
        congs.append((d, u, v, r))

    # Full period M = lcm(*ds, 144)
    M = lcm(*(x["d"] for x in meta), M_ANCHOR)
    pf_M = prime_factorization(M)
    non_anchor_ell_pows = [(ell, ell ** a) for ell, a in sorted(pf_M.items()) if ell not in (2, 3)]
    a2_max = max(4, pf_M.get(2, 0))
    a3_max = max(2, pf_M.get(3, 0))
    mod2_full = 2 ** a2_max
    mod3_full = 3 ** a3_max
    m23_full = mod2_full * mod3_full

    # Expand surv_144 to surv_m23 when m23_full > 144
    if m23_full == M_ANCHOR:
        surv_m23 = surv_144
    else:
        scale = m23_full // M_ANCHOR
        surv_m23 = [
            (k + sk * M_ANCHOR, l + sl * M_ANCHOR)
            for k, l in surv_144
            for sk in range(scale)
            for sl in range(scale)
        ]

    # Precompute for each prime p its congruence reduced to mod 2^{v_2(d)} * 3^{v_3(d)}
    anchor_fixed_hits = []
    anchor_hom_hits = []
    for (d, u, v, r) in congs:
        b2 = v_p(d, 2)
        b3 = v_p(d, 3)
        m23 = (2 ** b2) * (3 ** b3)
        if u is None:
            anchor_fixed_hits.append(None)
            anchor_hom_hits.append(None)
        else:
            f_mask = [((u * k + v * l - r) % m23 == 0) for k, l in surv_m23]
            anchor_fixed_hits.append((m23, u % m23, v % m23, r % m23, f_mask))
            anchor_hom_hits.append((m23, u % m23, v % m23, 0))

    total_surv_m23 = len(surv_m23)

    # Precompute non-anchor factor counts per subset using memoization on tuple of active prime indices
    def subset_prob_fixed(subset_idx):
        # If any prime in subset cannot hit -1 in prior coset, probability is 0
        for i in subset_idx:
            if congs[i][1] is None:
                return F(0)
        # Anchor part (mod 144, conditioned on surv_144)
        if not subset_idx:
            p_anc = F(1)
        else:
            cnt = 0
            masks = [anchor_fixed_hits[i][4] for i in subset_idx]
            for pos in range(total_surv_m23):
                ok = True
                for mk in masks:
                    if not mk[pos]:
                        ok = False
                        break
                if ok:
                    cnt += 1
            p_anc = F(cnt, total_surv_m23)
            if p_anc == 0:
                return F(0)
        # Non-anchor primes (independent by CRT)
        prob = p_anc
        for ell, ell_pow in non_anchor_ell_pows:
            sub_congs = []
            for i in subset_idx:
                d, u, v, r = congs[i]
                b = v_p(d, ell)
                if b > 0:
                    mod_b = ell ** b
                    sub_congs.append((u % mod_b, v % mod_b, r % mod_b, mod_b))
            if sub_congs:
                c_ell = 0
                for k in range(ell_pow):
                    for l in range(ell_pow):
                        ok = True
                        for u, v, r, mod_b in sub_congs:
                            if (u * k + v * l - r) % mod_b != 0:
                                ok = False
                                break
                        if ok:
                            c_ell += 1
                prob *= F(c_ell, ell_pow * ell_pow)
                if prob == 0:
                    return F(0)
        return prob

    def subset_prob_hom_uncond(subset_idx):
        """Exact homogeneous intersection fraction over full M^2 (unconditioned on anchors)."""
        sub_anc = []
        for i in subset_idx:
            m23, u, v, _ = anchor_hom_hits[i] if anchor_hom_hits[i] is not None else (
                (2 ** v_p(congs[i][0], 2)) * (3 ** v_p(congs[i][0], 3)), 0, 0, 0
            )
            p = meta[i]["p"]
            g = find_generator_mod_p(p)
            log_tab = {}
            cur = 1
            for t in range(p - 1):
                log_tab[cur] = t
                cur = (cur * g) % p
            u0 = log_tab[2] % m23
            v0 = log_tab[3] % m23
            sub_anc.append((u0, v0, m23))
        if not sub_anc:
            p_anc = F(1)
        else:
            c2 = 0
            for k in range(mod2_full):
                for l in range(mod2_full):
                    ok = True
                    for u0, v0, m23 in sub_anc:
                        mod2 = gcd(m23, mod2_full)
                        if mod2 > 1 and (u0 * k + v0 * l) % mod2 != 0:
                            ok = False
                            break
                    if ok:
                        c2 += 1
            c3 = 0
            for k in range(mod3_full):
                for l in range(mod3_full):
                    ok = True
                    for u0, v0, m23 in sub_anc:
                        mod3 = gcd(m23, mod3_full)
                        if mod3 > 1 and (u0 * k + v0 * l) % mod3 != 0:
                            ok = False
                            break
                    if ok:
                        c3 += 1
            p_anc = F(c2, mod2_full * mod2_full) * F(c3, mod3_full * mod3_full)
        prob = p_anc
        for ell, ell_pow in non_anchor_ell_pows:
            sub_congs = []
            for i in subset_idx:
                p = meta[i]["p"]
                d = congs[i][0]
                b = v_p(d, ell)
                if b > 0:
                    mod_b = ell ** b
                    g = find_generator_mod_p(p)
                    log_tab = {}
                    cur = 1
                    for t in range(p - 1):
                        log_tab[cur] = t
                        cur = (cur * g) % p
                    sub_congs.append((log_tab[2] % mod_b, log_tab[3] % mod_b, mod_b))
            if sub_congs:
                c_ell = 0
                for k in range(ell_pow):
                    for l in range(ell_pow):
                        ok = True
                        for u0, v0, mod_b in sub_congs:
                            if (u0 * k + v0 * l) % mod_b != 0:
                                ok = False
                                break
                        if ok:
                            c_ell += 1
                prob *= F(c_ell, ell_pow * ell_pow)
        return prob

    # Precompute all subset probabilities for sizes 1..m (m <= 8 => <= 255 subsets)
    sub_fixed = {}
    sub_hom = {}
    for s in range(1, m + 1):
        for comb_idx in combinations(range(m), s):
            sub_fixed[comb_idx] = subset_prob_fixed(comb_idx)
            sub_hom[comb_idx] = subset_prob_hom_uncond(comb_idx)

    # Exact fixed-offset binomial moments S_k = sum_{|A|=k} P(all in A hit) = E[C(N, k)]
    # Notice: since all v_q = 1, w_j = I_j, so e_t(w) == C(N, t)!
    S_fixed = [F(1)] + [
        sum(sub_fixed[c] for c in combinations(range(m), s))
        for s in range(1, m + 1)
    ]
    # Exact all-offset upper bounds on E[e_t(w)] = sum_{|A|=t} P_all_offset(A)
    # where P_all_offset(A) <= sub_hom[A] / ETA
    S_all_offset_cap = [F(1)] + [
        sum(sub_hom[c] for c in combinations(range(m), s)) / ETA
        for s in range(1, m + 1)
    ]

    # Exact fixed-offset occupancy histogram P(N = j | anchor survives) via inclusion-exclusion
    hist_probs = {}
    for j in range(m + 1):
        pj = sum(((-1) ** (s - j)) * comb(s, j) * S_fixed[s] for s in range(j, m + 1))
        require(pj >= 0, f"negative probability {pj} at j={j}")
        hist_probs[j] = pj
    require(sum(hist_probs.values()) == 1, "histogram probabilities do not sum to 1")

    # Alpha(n) for Hunter union bound (when all directions distinct) vs general linear union bound
    def alpha_hunter(n):
        return F(n * (q - 1) + 1, q * q) if n > 0 else F(0)

    def alpha_union(n):
        return min(F(1), F(n, q))

    # Fixed-offset moments using Hunter when distinct directions else min(1, n/q)
    # Note: for fixed offset, if two primes share the same direction, we use alpha_union(n) to stay rigorous
    all_dirs_distinct = len(set(x["dir"] for x in meta)) == m
    alpha_fn = alpha_hunter if all_dirs_distinct else alpha_union

    mu = sum(hist_probs[n] * alpha_fn(n) for n in range(m + 1))
    M2 = sum(hist_probs[n] * (alpha_fn(n) ** 2) for n in range(m + 1))
    M3 = sum(hist_probs[n] * (alpha_fn(n) ** 3) for n in range(m + 1))
    m3_over_m2 = M3 / M2 if M2 > 0 else F(0)
    opt_m = min(mu, M2 / (2 * DELTA))
    scarf = (opt_m - DELTA * opt_m * opt_m / M2) / (1 - DELTA) if M2 > 0 else F(0)
    cubic = F(4, 27) / (DELTA ** 2) * M3 / (1 - DELTA)
    exact_fixed_charge = sum(hist_probs[n] * max(F(0), (alpha_fn(n) - DELTA) / (1 - DELTA)) for n in range(m + 1))

    # Exact all-offset direct subset charge bound:
    # Since <= 4 active primes have alpha <= 4/31 < 3/20 = delta, charge > 0 ONLY when >= 5 primes are active!
    # For each subset S of size >= 5, if we bound sum_{N>=5} h_delta(alpha(N)) by
    # sum_{|S|=5} P(S active) * h_delta(alpha(m)) or exact Möbius/union:
    # Even tighter: for any point with exactly set T active (|T| >= 5), h_delta(alpha(T)) > 0.
    # For |T|=5, charge <= h_delta(alpha(5)); for |T|=6, etc.
    # Safe all-offset upper bound by union over subsets of size >= 5:
    # h_delta(alpha(T)) <= sum_{S subset T, |S|=5} h_delta(alpha(5)) + ...
    # Actually the exact safe upper bound using only P_all_offset(T) is:
    # E[h_delta(alpha)] <= sum_{s=5..m} h_delta(alpha(s)) * sum_{|S|=s} P_all_offset(S)
    # (valid because for any active set T with |T|>=5, T itself is counted at s=|T| with coefficient h_delta(alpha(|T|)) >= 0,
    #  and all smaller subsets contribute nonnegative terms!).
    all_offset_direct_subset_cap = sum(
        max(F(0), (alpha_fn(s) - DELTA) / (1 - DELTA)) * S_all_offset_cap[s]
        for s in range(5, m + 1)
    )
    # Also for exact m=5 (where there is only 1 subset of size 5), that equals P_all_offset(P) * h_delta(alpha(5))!
    # Using linear union bound alpha_union(s) = s/q for comparison:
    all_offset_union_subset_cap = sum(
        max(F(0), (alpha_union(s) - DELTA) / (1 - DELTA)) * S_all_offset_cap[s]
        for s in range(5, m + 1)
    )

    # Weighted factorial lemma charge bounds: h_delta(alpha) <= C_t * e_t(w)
    e2_fixed = S_fixed[2]
    e3_fixed = S_fixed[3]
    e2_all_offset_cap = S_all_offset_cap[2]
    e3_all_offset_cap = S_all_offset_cap[3]

    # Collect 3-way prior-CRT intersection counts (both fixed-offset and homogeneous)
    triples_detail = []
    if check_all_triples:
        for c in combinations(range(m), 3):
            p_trip = [meta[i]["p"] for i in c]
            pf_f = sub_fixed[c]
            ph_h = sub_hom[c]
            triples_detail.append({
                "primes": p_trip,
                "fixed_cond_prob": frac_str(pf_f),
                "fixed_cond_prob_dec": frac_dec_str(pf_f, 10),
                "fixed_exact_count_on_surv": str(int(pf_f * total_surv_m23 * (M // m23_full) * (M // m23_full))),
                "hom_uncond_prob": frac_str(ph_h),
                "hom_uncond_prob_dec": frac_dec_str(ph_h, 10),
                "hom_all_offset_cond_cap": frac_str(ph_h / ETA),
                "hom_all_offset_cond_cap_dec": frac_dec_str(ph_h / ETA, 10),
                "hom_exact_count_on_M2": str(int(ph_h * M * M)),
            })

    # Verify lemma inequalities hold on exact expectations
    require(exact_fixed_charge <= lem_c2 * e2_fixed, "fixed charge > C2 * E[e2]")
    require(exact_fixed_charge <= lem_c3 * e3_fixed, "fixed charge > C3 * E[e3]")
    require(all_offset_union_subset_cap <= lem_c2 * e2_all_offset_cap, "all-offset charge > C2 * E[e2]")
    require(all_offset_union_subset_cap <= lem_c3 * e3_all_offset_cap, "all-offset charge > C3 * E[e3]")

    return {
        "label": label,
        "q": q,
        "num_rows": m,
        "primes": primes,
        "all_directions_distinct": all_dirs_distinct,
        "alpha_model": "Hunter (d*(q-1)+1)/q^2" if all_dirs_distinct else "Union min(1, n/q)",
        "M_period": M,
        "M_squared": M * M,
        "anchor_survivors_mod_144": len(surv_144),
        "row_metadata": meta,
        "fixed_offset_histogram_probs": {str(k): frac_str(v) for k, v in hist_probs.items()},
        "fixed_offset_histogram_dec": {str(k): frac_dec_str(v, 10) for k, v in hist_probs.items()},
        "moments_fixed_offset": {
            "mu": frac_str(mu),
            "mu_dec": frac_dec_str(mu, 10),
            "M2": frac_str(M2),
            "M2_dec": frac_dec_str(M2, 10),
            "M3": frac_str(M3),
            "M3_dec": frac_dec_str(M3, 10),
            "M3_over_M2": frac_str(m3_over_m2),
            "M3_over_M2_dec": frac_dec_str(m3_over_m2, 10),
            "scarf_improvement_threshold": frac_str(SCARF_THRESHOLD),
            "scarf_improvement_threshold_dec": frac_dec_str(SCARF_THRESHOLD, 10),
            "beats_0_3_threshold": bool(m3_over_m2 < SCARF_THRESHOLD),
            "exact_fixed_charge": frac_str(exact_fixed_charge),
            "exact_fixed_charge_dec": frac_dec_str(exact_fixed_charge, 10),
            "Scarf_bound": frac_str(scarf),
            "Scarf_bound_dec": frac_dec_str(scarf, 10),
            "cubic_bound": frac_str(cubic),
            "cubic_bound_dec": frac_dec_str(cubic, 10),
        },
        "weighted_factorial_moments": {
            "e2_fixed": frac_str(e2_fixed),
            "e2_fixed_dec": frac_dec_str(e2_fixed, 10),
            "e3_fixed": frac_str(e3_fixed),
            "e3_fixed_dec": frac_dec_str(e3_fixed, 10),
            "C2_times_e2_fixed": frac_str(lem_c2 * e2_fixed),
            "C2_times_e2_fixed_dec": frac_dec_str(lem_c2 * e2_fixed, 10),
            "C3_times_e3_fixed": frac_str(lem_c3 * e3_fixed),
            "C3_times_e3_fixed_dec": frac_dec_str(lem_c3 * e3_fixed, 10),
            "e2_all_offset_cap": frac_str(e2_all_offset_cap),
            "e2_all_offset_cap_dec": frac_dec_str(e2_all_offset_cap, 10),
            "e3_all_offset_cap": frac_str(e3_all_offset_cap),
            "e3_all_offset_cap_dec": frac_dec_str(e3_all_offset_cap, 10),
            "C2_times_e2_all_offset_cap": frac_str(lem_c2 * e2_all_offset_cap),
            "C2_times_e2_all_offset_cap_dec": frac_dec_str(lem_c2 * e2_all_offset_cap, 10),
            "C3_times_e3_all_offset_cap": frac_str(lem_c3 * e3_all_offset_cap),
            "C3_times_e3_all_offset_cap_dec": frac_dec_str(lem_c3 * e3_all_offset_cap, 10),
        },
        "all_offset_charge_bounds": {
            "direct_subset_cap": frac_str(all_offset_direct_subset_cap),
            "direct_subset_cap_dec": frac_dec_str(all_offset_direct_subset_cap, 10),
            "union_subset_cap": frac_str(all_offset_union_subset_cap),
            "union_subset_cap_dec": frac_dec_str(all_offset_union_subset_cap, 10),
            "note": (
                "All-offset cap for this finite subset of rows ONLY under fixed uniform B0b base law; "
                "NOT a cap for the entire q=31 stage."
            ),
        },
        "three_way_intersections": {
            "num_triples": len(triples_detail),
            "max_fixed_cond_prob_dec": max((t["fixed_cond_prob_dec"] for t in triples_detail), default="0"),
            "max_hom_all_offset_cond_cap_dec": max((t["hom_all_offset_cond_cap_dec"] for t in triples_detail), default="0"),
            "triples": triples_detail,
        },
    }


def main():
    # 1. Exact weighted factorial lemma parameters for q=31, delta=3/20
    lem_params = {}
    for t in (2, 3, 4, 5):
        p = factorial_lemma_params(Q, DELTA, t)
        lem_params[f"t={t}"] = {
            "t": p["t"],
            "a": frac_str(p["a"]),
            "k": p["k"],
            "t_a_over_t_minus_1": frac_str(p["t_a_over_t_minus_1"]),
            "n_star": p["n_star"],
            "binom_n_star_t": p["binom_n_star_t"],
            "C_t": frac_str(p["C_t"]),
            "C_t_dec": frac_dec_str(p["C_t"], 12),
        }
    c2 = factorial_lemma_params(Q, DELTA, 2)["C_t"]
    c3 = factorial_lemma_params(Q, DELTA, 3)["C_t"]

    # 2. Cross-check our exact CRT engine against W21's q=29 five-row reference!
    surv_144 = build_anchor_survivors()
    q29_c2 = factorial_lemma_params(29, DELTA, 2)["C_t"]
    q29_c3 = factorial_lemma_params(29, DELTA, 3)["C_t"]
    require(q29_c2 == F(73, 13804) and q29_c3 == F(33, 9860), "q=29 C2/C3 mismatch")
    q29_check = analyze_prime_set("q29_regression", 29, [59, 233, 349, 523, 929], surv_144, q29_c2, q29_c3, check_all_triples=False)
    require(q29_check["moments_fixed_offset"]["exact_fixed_charge"] == "297/30738550", "q=29 fixed charge mismatch")
    require(q29_check["all_offset_charge_bounds"]["direct_subset_cap"] == "891/64536658", "q=29 all-offset cap mismatch")
    require(q29_check["moments_fixed_offset"]["M3_over_M2"] == "404070701/6529388599", "q=29 M3/M2 mismatch")

    # 3. Discover smallest genuine q=31 B0b primes
    skipped = []
    genuine_8 = []
    for m in range(1, 500):
        p = 2 * Q * m + 1
        if not is_prime(p):
            continue
        if p in ANCHORS or gcd(p, WHEEL_385) != 1:
            continue
        e = joint_order(p)
        if e % Q != 0 or e > MAX_E:
            continue
        pf_e = prime_factorization(e)
        if max(pf_e) != Q:
            continue
        if e % 24 == 0:
            skipped.append({"p": p, "e": e, "reason": "e divisible by 24 (B0b wheel filter)"})
            continue
        if e % 2 != 0:
            skipped.append({"p": p, "e": e, "reason": "e odd: -1 not in <2,3> mod p"})
            continue
        genuine_8.append(p)
        if len(genuine_8) == 8:
            break
    require(len(genuine_8) == 8, "did not find 8 genuine q=31 primes")

    # 4. Run exact pilots for smallest 5 (all distinct dirs) and smallest 8 genuine q=31 rows
    p5 = genuine_8[:5]
    p8 = genuine_8[:8]
    res_p5 = analyze_prime_set("q31_top5_distinct_dirs", Q, p5, surv_144, c2, c3, check_all_triples=True)
    res_p8 = analyze_prime_set("q31_top8_smallest_genuine", Q, p8, surv_144, c2, c3, check_all_triples=True)

    # 5. Also verify exact vector checks for q=31, delta=3/20, t=2,3 on small fractional grid
    from itertools import product
    vec_checks = 0
    for t_val, c_val in [(2, c2), (3, c3)]:
        for xs in product([F(0), F(1, 3), F(2, 3), F(1)], repeat=6):
            s = sum(xs)
            e_t = F(0)
            for idxs in combinations(range(6), t_val):
                prod_v = F(1)
                for ii in idxs:
                    prod_v *= xs[ii]
                e_t += prod_v
            require(max(F(0), (min(F(1), s / Q) - DELTA) / (1 - DELTA)) <= c_val * e_t, "vector lemma fail")
            vec_checks += 1

    output = {
        "task": "Wave 22B-02 Genuine q=31 Weighted 3-Way Factorial Moment Pilot",
        "parameters": {
            "q": Q,
            "delta": frac_str(DELTA),
            "eta": frac_str(ETA),
            "anchors": ANCHORS,
            "wheel_coprime": WHEEL_385,
            "anchor_period_mod": M_ANCHOR,
            "zero_floats": True,
            "fractional_vector_checks_passed": vec_checks,
        },
        "weighted_factorial_lemma": lem_params,
        "q29_crt_regression_check": {
            "status": "PASS",
            "fixed_charge": q29_check["moments_fixed_offset"]["exact_fixed_charge"],
            "all_offset_cap": q29_check["all_offset_charge_bounds"]["direct_subset_cap"],
            "M3_over_M2": q29_check["moments_fixed_offset"]["M3_over_M2"],
        },
        "skipped_smaller_candidates": skipped,
        "pilots": {
            "q31_top5": res_p5,
            "q31_top8": res_p8,
        },
    }

    out_path = "w22b02_q31_weighted_results.json"
    with open(out_path, "w", encoding="utf-8") as fp:
        json.dump(output, fp, indent=2)

    print("=== Wave 22B-02: Genuine q=31 Weighted 3-Way Factorial Moment Pilot ===")
    print(f"q={Q}, delta={DELTA}, a={Q*DELTA}, k={(Q*DELTA).numerator//(Q*DELTA).denominator + 1}")
    for key in ("t=2", "t=3", "t=4", "t=5"):
        lp = lem_params[key]
        print(f"  {key}: n*={lp['n_star']}, C_{lp['t']}={lp['C_t']} (~{lp['C_t_dec']})")
    print(f"q=29 CRT regression check: PASS (fixed={q29_check['moments_fixed_offset']['exact_fixed_charge']}, all_off={q29_check['all_offset_charge_bounds']['direct_subset_cap']})")
    print(f"Fractional vector checks (q=31, t=2,3): PASS ({vec_checks} vectors)")
    for tag, res in [("Top 5 (distinct dirs)", res_p5), ("Top 8 (smallest genuine)", res_p8)]:
        mf = res["moments_fixed_offset"]
        wf = res["weighted_factorial_moments"]
        ao = res["all_offset_charge_bounds"]
        print(f"\n--- {tag}: P={res['primes']} ---")
        print(f"  M = {res['M_period']}, M^2 = {res['M_squared']}, all_dirs_distinct={res['all_directions_distinct']}")
        print(f"  alpha model: {res['alpha_model']}")
        print(f"  fixed mu      = {mf['mu']} (~{mf['mu_dec']})")
        print(f"  fixed M2      = {mf['M2']} (~{mf['M2_dec']})")
        print(f"  fixed M3      = {mf['M3']} (~{mf['M3_dec']})")
        print(f"  fixed M3/M2   = {mf['M3_over_M2']} (~{mf['M3_over_M2_dec']}) vs 0.3 -> beats_0_3={mf['beats_0_3_threshold']}")
        print(f"  fixed charge  = {mf['exact_fixed_charge']} (~{mf['exact_fixed_charge_dec']})")
        print(f"  Scarf bound   = {mf['Scarf_bound']} (~{mf['Scarf_bound_dec']})")
        print(f"  cubic bound   = {mf['cubic_bound']} (~{mf['cubic_bound_dec']})")
        print(f"  e2(w) fixed   = {wf['e2_fixed_dec']}, C2*e2 = {wf['C2_times_e2_fixed_dec']}")
        print(f"  e3(w) fixed   = {wf['e3_fixed_dec']}, C3*e3 = {wf['C3_times_e3_fixed_dec']}")
        print(f"  e2(w) all-off = {wf['e2_all_offset_cap_dec']}, C2*e2 = {wf['C2_times_e2_all_offset_cap_dec']}")
        print(f"  e3(w) all-off = {wf['e3_all_offset_cap_dec']}, C3*e3 = {wf['C3_times_e3_all_offset_cap_dec']}")
        print(f"  all-offset direct subset cap = {ao['direct_subset_cap']} (~{ao['direct_subset_cap_dec']})")
        print(f"  all-offset union subset cap  = {ao['union_subset_cap']} (~{ao['union_subset_cap_dec']})")
        print(f"  triples={res['three_way_intersections']['num_triples']}, max_fixed={res['three_way_intersections']['max_fixed_cond_prob_dec']}, max_all_off={res['three_way_intersections']['max_hom_all_offset_cond_cap_dec']}")
    print(f"\nSaved: {out_path}")


if __name__ == "__main__":
    main()
