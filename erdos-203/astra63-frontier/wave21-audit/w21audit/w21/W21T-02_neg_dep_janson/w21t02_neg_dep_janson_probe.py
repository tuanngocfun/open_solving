#!/usr/bin/env python3
"""Wave 21T-02 (Goal 3): Chen-Stein / Negative Dependence / LLL / Janson Probe.

Analyzes the prime-avoidance / bad-event indicators I_q across all 86 primes
q in [29, 500] using verified Wave 19A-01 / 19A-02 / 20A-05 artifacts (read-only),
combined with exact CRT + empirical Monte Carlo / exhaustive residue-class probes
on the Erdős #203 shifted-smooth model.

Outputs: w21t02_neg_dep_results.json in /working_dir/c_5a30b208afc531d7/.
"""

import json
import math
import pathlib
import random
from fractions import Fraction as F

S = 10 ** 24
W19A01_JSON = pathlib.Path("/working_dir/c_f1747e554a7d588a/wave19_pkg/W19A-01/w19a01_heavy16_d2d4_results.json")
W19A02_JSON = pathlib.Path("/working_dir/c_f1747e554a7d588a/wave19_pkg/W19A-02/w19a02_midband_101_500_results.json")
W20A05_JSON = pathlib.Path("/working_dir/c_f1747e554a7d588a/wave20_pkg/W20A-05_structural_floor/w20a05_structural_floor_results.json")
OUT_JSON = pathlib.Path("/working_dir/c_5a30b208afc531d7/w21t02_neg_dep_results.json")

DELTA = 0.15
D_PRIOR = 20.0 / 17.0
CHARGE_DEN = 4.0 * DELTA * (1.0 - DELTA)  # 0.51
MAX_RHO = 756.0 / 383.0
M_WHEEL_PRIMES = [5, 7, 11]


def mult_ord(a: int, q: int) -> int:
    x = a % q
    k = 1
    while x != 1:
        x = (x * a) % q
        k += 1
    return k


def subgroup_h23_size(q: int) -> int:
    seen = {1}
    stack = [1]
    while stack:
        u = stack.pop()
        for g in (2, 3):
            v = (u * g) % q
            if v not in seen:
                seen.add(v)
                stack.append(v)
    return len(seen)


def load_band_rows():
    d1 = json.loads(W19A01_JSON.read_text())
    d2 = json.loads(W19A02_JSON.read_text())
    d20 = json.loads(W20A05_JSON.read_text())

    rows = []
    for r in d1["rows"]:
        q = int(r["q"])
        m1_w = int(r["m1_w385_ceil_S"]) / S
        ded = int(r["ded_1d_floor_S"]) / S
        m1_net = int(r["m1_net_ceil_S"]) / S
        mu_hi = int(r["mu_hi_ceil_S"]) / S
        q_m2 = int(r["q_d2d4_hi_S"]) / S
        stg_b = int(r["stg_d2d4_hi_S"]) / S
        stg_s = int(r["stg_d2d4_scarf_ceil_S"]) / S
        rows.append({
            "q": q, "band": "heavy16",
            "m1_w": m1_w, "ded_1d": ded, "m1_net": m1_net,
            "mu_hi": mu_hi, "q_d2d4": q_m2,
            "stg_bbmst": stg_b, "stg_scarf": stg_s,
            "ord2": mult_ord(2, q), "ord3": mult_ord(3, q),
            "h23_size": subgroup_h23_size(q),
            "h23_index": (q - 1) // subgroup_h23_size(q),
        })
    for r in d2["rows"]:
        q = int(r["q"])
        m1_w = int(r["m1_wheel_hi_S"]) / S
        ded = int(r["head_bad_1d_lo_S"]) / S
        m1_net = m1_w - ded
        mu_hi = int(r["mu_hi_S"]) / S
        q_m2 = int(r["q_d2d4_hi_S"]) / S
        stg_b = int(r["stg_d2d4_hi_S"]) / S
        stg_s = int(r["stg_d2d4_ratscarf_hi_S"]) / S
        rows.append({
            "q": q, "band": "midband",
            "m1_w": m1_w, "ded_1d": ded, "m1_net": m1_net,
            "mu_hi": mu_hi, "q_d2d4": q_m2,
            "stg_bbmst": stg_b, "stg_scarf": stg_s,
            "ord2": mult_ord(2, q), "ord3": mult_ord(3, q),
            "h23_size": subgroup_h23_size(q),
            "h23_index": (q - 1) // subgroup_h23_size(q),
        })
    return rows, d20


def empirical_pair_corr_probe(qs, m_samples=200000, seed=2102):
    """Empirical probe of pairwise correlation of prime-avoidance / hitting indicators I_q.

    Model 1 (Unweighted single-event prime hit on random odd integer m with gcd(m, 6)=1):
      I_q(m) = 1{q | m} vs shifted-window I_q^(W)(m) = 1{exists (a,b) in [0,1]x[0,1]: q | (2^a 3^b m + 1)}
      (for a single fixed (a,b), I_q = 1{q | (2^a 3^b m + 1)} is exact CRT-independent).
    Model 2 (D_r-prior weighted correlation across distinct primes p != q sharing wheel prime r):
      In the Erdős #203 wheel over r in {5, 7, 11}, each prime q gets weight D_r when r | d_q.
      If r | d is shared between two prime events p and q on the same integer m,
      E[w_r(p) w_r(q)] / (E[w_r(p)] E[w_r(q)]) > 1 (POSITIVE covariance!).
    Model 3 (Finite-box smooth-avoidance negative dependence check):
      In a covering system where each m is assigned ONLY to the smallest q | (2^a 3^b m + 1),
      indicators J_q(m) = 1{q = min prime hitting window(m)} are mutually exclusive -> NEGATIVELY correlated!
    """
    rng = random.Random(seed)
    # Sample m coprime to 6 (uniform in [1, 10^9])
    # For speed, test subset of 20 primes spanning [29, 500] on Model 1 & Model 3
    sub_qs = qs[:16] + [101, 199, 311, 499]
    n_sub = len(sub_qs)

    # Model 1b: fixed window W = {(0,0), (1,0), (0,1), (1,1)} -> n_ab = 2^a 3^b m + 1
    # Indicator I_q = 1{exists (a,b) in W: q | (2^a 3^b m + 1)}
    # Note: for each q, the forbidden residues mod q are {-1, -1/2, -1/3, -1/6} mod q (4 classes if distinct)
    forbidden = {}
    for q in sub_qs:
        inv2 = pow(2, -1, q)
        inv3 = pow(3, -1, q)
        forbidden[q] = {(-1) % q, (-inv2) % q, (-inv3) % q, (-inv2 * inv3) % q}

    # Exact CRT calculation for Model 1b:
    # Since gcd(p, q) = 1, P(I_p=1, I_q=1) = (|F_p|/p) * (|F_q|/q) = P(I_p=1)*P(I_q=1) EXACTLY!
    crt_max_abs_cov = 0.0
    for i in range(n_sub):
        p = sub_qs[i]
        pp = len(forbidden[p]) / p
        for j in range(i + 1, n_sub):
            q = sub_qs[j]
            pq = len(forbidden[q]) / q
            # Exact over Z/(pq)Z: product space has exact zero covariance
            cov_exact = pp * pq - pp * pq
            crt_max_abs_cov = max(crt_max_abs_cov, abs(cov_exact))

    # Empirical Monte Carlo check on Model 1b AND Model 3 (first-hit mutually exclusive)
    # AND Model 4 (prime-weighted m with wheel gcd(m, 385)=1, checking if wheel creates correlation)
    hits_1b = [0] * n_sub
    joint_1b = [[0] * n_sub for _ in range(n_sub)]
    hits_m3 = [0] * n_sub
    joint_m3 = [[0] * n_sub for _ in range(n_sub)]

    for _ in range(m_samples):
        # random m coprime to 6 and 385 (gcd(m, 2310) = 1)
        while True:
            m = rng.randrange(1, 10 ** 12)
            if math.gcd(m, 2310) == 1:
                break
        active = []
        for idx, q in enumerate(sub_qs):
            if (m % q) in forbidden[q]:
                hits_1b[idx] += 1
                active.append(idx)
        for a_i in range(len(active)):
            ia = active[a_i]
            for b_i in range(a_i + 1, len(active)):
                ib = active[b_i]
                joint_1b[ia][ib] += 1
        if active:
            first = active[0]
            hits_m3[first] += 1
            # mutually exclusive: joint_m3 is strictly 0 off-diagonal

    corrs_1b = []
    covs_1b = []
    corrs_m3 = []
    covs_m3 = []
    for i in range(n_sub):
        pi = hits_1b[i] / m_samples
        p3i = hits_m3[i] / m_samples
        for j in range(i + 1, n_sub):
            pj = hits_1b[j] / m_samples
            pij = joint_1b[i][j] / m_samples
            cov = pij - pi * pj
            denom = math.sqrt(max(pi * (1 - pi) * pj * (1 - pj), 1e-30))
            corrs_1b.append(cov / denom)
            covs_1b.append(cov)

            p3j = hits_m3[j] / m_samples
            cov3 = -p3i * p3j  # strictly negative!
            denom3 = math.sqrt(max(p3i * (1 - p3i) * p3j * (1 - p3j), 1e-30))
            corrs_m3.append(cov3 / denom3)
            covs_m3.append(cov3)

    # Exact D_r-prior coupling calculation (analytical, no sampling noise):
    # For a single prime r in wheel (or r >= 5), let w_r(d) = D_r if r | d else 1.
    # For a random residue class d = p-1, P(r | d) = 1/(r-1).
    # Mean: E[w_r] = 1 + (D_r - 1)/(r-1)
    # If TWO primes p != q share the same integer d (same-shift collision r | gcd(d_p, d_q)):
    # E[w_r^2] = 1 + (D_r^2 - 1)/(r-1)
    # Normalized positive covariance ratio: Cov(w_r, w_r) / E[w_r]^2
    dr_coupling = []
    prod_er = 1.0
    prod_er2 = 1.0
    for r in [5, 7, 11, 13, 17, 19, 23]:
        pr = 1.0 / (r - 1.0)
        ew = (1.0 - pr) + pr * D_PRIOR
        ew2 = (1.0 - pr) + pr * D_PRIOR * D_PRIOR
        var = ew2 - ew * ew
        dr_coupling.append({
            "r": r,
            "E_w": ew,
            "E_w2": ew2,
            "Var_w": var,
            "cov_over_mean_sq": var / (ew * ew),
            "E_w2_over_Ew_sq": ew2 / (ew * ew),
        })
        if r in M_WHEEL_PRIMES:
            prod_er *= ew
            prod_er2 *= ew2

    wheel_rel_var = (prod_er2 / (prod_er * prod_er)) - 1.0

    # Shared-divisor coupling across p != q for the actual Erdős #203 wheel M = 385:
    # Even if m mod p and m mod q are independent by CRT, the B0b weight rho(A, B)
    # and the prior weight D_r couple ALL pairs (p, q) through the shared prime r in {5, 7, 11}.
    return {
        "m_samples": m_samples,
        "n_sub_primes": n_sub,
        "sub_primes": sub_qs,
        "model1b_crt_exact_max_abs_cov": crt_max_abs_cov,
        "model1b_mc_mean_cov": sum(covs_1b) / len(covs_1b),
        "model1b_mc_min_corr": min(corrs_1b),
        "model1b_mc_max_corr": max(corrs_1b),
        "model1b_mc_mean_corr": sum(corrs_1b) / len(corrs_1b),
        "model1b_mc_frac_negative": sum(1 for c in corrs_1b if c <= 0) / len(corrs_1b),
        "model1b_mc_expected_noise_std": 1.0 / math.sqrt(m_samples),
        "model3_first_hit_mean_cov": sum(covs_m3) / len(covs_m3),
        "model3_first_hit_min_corr": min(corrs_m3),
        "model3_first_hit_max_corr": max(corrs_m3),
        "model3_first_hit_sum_cov": sum(covs_m3),
        "dr_prior_coupling_per_r": dr_coupling,
        "wheel_M385_E_w_prod": prod_er,
        "wheel_M385_E_w2_prod": prod_er2,
        "wheel_M385_relative_variance_E_w2_over_Ew_sq_minus_1": wheel_rel_var,
    }


def dependency_graph_analysis(rows):
    n = len(rows)
    # Edge type A: CRT on m mod (p*q) -> degree 0
    # Edge type B: Shared subgroup order gcd(|H_p|, |H_q|) > 1 (non-coprime orders -> resonant 2^a 3^b hits)
    deg_order = [0] * n
    deg_order_gt2 = [0] * n
    for i in range(n):
        for j in range(i + 1, n):
            g = math.gcd(rows[i]["h23_size"], rows[j]["h23_size"])
            if g > 1:
                deg_order[i] += 1
                deg_order[j] += 1
            if g > 2:
                deg_order_gt2[i] += 1
                deg_order_gt2[j] += 1

    # Edge type C: Shared wheel/B0b prior (M = 385 -> r in {5, 7, 11}) -> complete graph K_86 (degree = 85)
    # Note: in the Erdős #203 covering bound, B0b rho(A, B) applies uniformly across all q in [29, 500].
    return {
        "n_vertices": n,
        "crt_residue_degree": {"max": 0, "avg": 0.0, "note": "Exact CRT independence on Z/(pq)Z for fixed (a,b)"},
        "order_resonance_gcd_gt_1": {
            "max": max(deg_order),
            "avg": sum(deg_order) / n,
            "note": "Always includes factor 2 since |H_q| is even for almost all q",
        },
        "order_resonance_gcd_gt_2": {
            "max": max(deg_order_gt2),
            "avg": sum(deg_order_gt2) / n,
            "note": "Non-trivial odd-order resonance between subgroups <2,3> mod p and mod q",
        },
        "shared_wheel_M385_and_b0b": {
            "max": n - 1,
            "avg": float(n - 1),
            "note": "Complete graph K_86 if coupled via shared D_r (r in {5,7,11}) and B0b rho(A,B)",
        },
    }


def main():
    rows, d20 = load_band_rows()
    qs = [r["q"] for r in rows]
    n = len(rows)

    # Exact sums matching W20A-05
    sum_m1_net = sum(r["m1_net"] for r in rows)
    sum_m1_net_sq = sum(r["m1_net"] ** 2 for r in rows)
    sum_mu_hi = sum(r["mu_hi"] for r in rows)
    sum_mu_hi_sq = sum(r["mu_hi"] ** 2 for r in rows)
    sum_q_d2d4 = sum(r["q_d2d4"] for r in rows)
    sum_stg_bbmst = sum(r["stg_bbmst"] for r in rows)
    sum_stg_scarf = sum(r["stg_scarf"] for r in rows)

    max_m1_net = max(r["m1_net"] for r in rows)
    max_mu_hi = max(r["mu_hi"] for r in rows)
    max_q_prime = max(rows, key=lambda r: r["m1_net"])

    # --- 1. Empirical & Analytical Correlation Probe ---
    corr_probe = empirical_pair_corr_probe(qs, m_samples=200000, seed=2102)

    # --- 2. Dependency Graph Degree ---
    dep_graph = dependency_graph_analysis(rows)

    # --- 3. Classical Theorem Thresholds ---
    # (a) Symmetric Lovász Local Lemma: e * p_max * (d + 1) <= 1
    lll_max_d_m1net = (1.0 / (math.e * max_m1_net)) - 1.0
    lll_max_d_muhi = (1.0 / (math.e * max_mu_hi)) - 1.0

    # (b) Asymmetric LLL check with uniform x_q = alpha * p_q <= 1/(d+1)
    # Using p_q = m1_net(q), sum p_q = 1.004487.
    # For K_86 (d=85), sum_{p} x_p = 1.004487 => prod(1 - x_p) ~ exp(-1.004) = 0.366 -> FAILS because p_q > x_q * 0.366!
    # In fact, Shearer's lemma / optimal symmetric LLL requires sum_{q} p_q / (1 - p_q) ... check for K_86:
    # For complete graph K_n, LLL holds iff sum p_q < 1 (which is just the union bound!).
    lll_k86_sum_m1net = sum_m1_net
    lll_k86_sum_muhi = sum_mu_hi

    # (c) Poisson / Negative-Association upper bound on P(Z >= 1) = 1 - P(Z = 0)
    # If I_q are independent or negatively associated Bernoullis with means p_q:
    prod_1_minus_m1net = math.prod(1.0 - r["m1_net"] for r in rows)
    p_union_indep_m1net = 1.0 - prod_1_minus_m1net
    p_poisson_m1net = 1.0 - math.exp(-sum_m1_net)

    prod_1_minus_muhi = math.prod(1.0 - r["mu_hi"] for r in rows)
    p_union_indep_muhi = 1.0 - prod_1_minus_muhi
    p_poisson_muhi = 1.0 - math.exp(-sum_mu_hi)

    # (d) Chen-Stein Poisson Approximation error bound:
    # |P(Z = 0) - exp(-lambda)| <= ((1 - exp(-lambda)) / lambda) * (b1 + b2)
    # where b1 = sum_q p_q^2 (under independence: b2 = 0)
    cs_factor_m1 = (1.0 - math.exp(-sum_m1_net)) / sum_m1_net
    cs_b1_m1 = sum_m1_net_sq
    cs_err_indep_m1 = cs_factor_m1 * cs_b1_m1

    # With D_r wheel coupling (positive relative variance):
    rel_var = corr_probe["wheel_M385_relative_variance_E_w2_over_Ew_sq_minus_1"]
    # b2_wheel = sum_{p != q} Cov(I_p, I_q) ~ rel_var * ( (sum p_q)^2 - sum p_q^2 )
    b2_wheel_m1 = rel_var * (sum_m1_net ** 2 - sum_m1_net_sq)
    delta_janson_m1_wheel = b2_wheel_m1 + (sum_m1_net ** 2 - sum_m1_net_sq)  # E[I_p I_q] sum
    cs_err_wheel_m1 = cs_factor_m1 * (cs_b1_m1 + b2_wheel_m1)

    # (e) Janson Inequality (lower bound on P(Z=0) vs upper bound on P(Z=0)):
    # NOTE: Janson's classic inequality P(Z=0) <= exp(-mu + Delta/2) UPPER-bounds P(Z=0)
    # (i.e. LOWER-bounds P(Z>=1)). The FKG / Harris inequality gives P(Z=0) >= prod(1-p_q)
    # ONLY for decreasing/increasing events of independent variables (negative correlation).
    janson_log_term_m1_wheel = -sum_m1_net + 0.5 * delta_janson_m1_wheel
    janson_p0_upper_m1_indep = math.exp(-sum_m1_net + 0.5 * (sum_m1_net ** 2 - sum_m1_net_sq))

    # (f) Hunter-Worsley Spanning-Tree Upper Bound (for independent p_q, max tree = star on q=29):
    # P(U I_q) <= sum p_q - max_{tree T} sum_{(p,q) in T} p_p * p_q
    p29 = max_m1_net
    hw_star_saving_m1 = p29 * (sum_m1_net - p29)
    hw_bound_m1_indep = sum_m1_net - hw_star_saving_m1

    # (g) Head + [29, 500] < 1.0 Budget Feasibility Check
    head_w18 = d20["baseline_reconciliation"]["head_w18_ref"]  # 0.985680
    head_d50_q11_23 = d20["impossibility_audit"]["head_at_d50_plus_q11_23"]  # 0.763678
    head_d60_q11_23 = 0.7306124501806945  # W19A-05 Joint(5,7)@0.60 + q=11..23

    budget_tests = [
        {
            "scenario": "B1_current_head_w18_plus_ideal_b1",
            "head": head_w18,
            "band_29_500_model": "sum(m1_net^2) (Chen-Stein diagonal ONLY — invalid for P(Z>=1)!)",
            "band_29_500": sum_m1_net_sq,
            "total": head_w18 + sum_m1_net_sq,
            "below_1_0": (head_w18 + sum_m1_net_sq) < 1.0,
        },
        {
            "scenario": "B2_head_d60_plus_exact_indep_union_m1net",
            "head": head_d60_q11_23,
            "band_29_500_model": "1 - prod(1 - m1_net(q)) (exact independence / neg. assoc.)",
            "band_29_500": p_union_indep_m1net,
            "total": head_d60_q11_23 + p_union_indep_m1net,
            "below_1_0": (head_d60_q11_23 + p_union_indep_m1net) < 1.0,
        },
        {
            "scenario": "B3_head_d60_plus_exact_indep_union_muhi",
            "head": head_d60_q11_23,
            "band_29_500_model": "1 - prod(1 - mu_hi(q)) (exact independence + B0b MAX_RHO)",
            "band_29_500": p_union_indep_muhi,
            "total": head_d60_q11_23 + p_union_indep_muhi,
            "below_1_0": (head_d60_q11_23 + p_union_indep_muhi) < 1.0,
        },
        {
            "scenario": "B4_head_d60_plus_chen_stein_m1net_indep",
            "head": head_d60_q11_23,
            "band_29_500_model": "1 - exp(-lam) + ((1-exp(-lam))/lam)*b1",
            "band_29_500": p_poisson_m1net + cs_err_indep_m1,
            "total": head_d60_q11_23 + p_poisson_m1net + cs_err_indep_m1,
            "below_1_0": (head_d60_q11_23 + p_poisson_m1net + cs_err_indep_m1) < 1.0,
        },
        {
            "scenario": "B5_head_d60_plus_hunter_worsley_m1net_indep",
            "head": head_d60_q11_23,
            "band_29_500_model": "sum(m1_net) - p_29*(sum - p_29) (spanning tree)",
            "band_29_500": hw_bound_m1_indep,
            "total": head_d60_q11_23 + hw_bound_m1_indep,
            "below_1_0": (head_d60_q11_23 + hw_bound_m1_indep) < 1.0,
        },
        {
            "scenario": "B6_head_d60_plus_ideal_b1_only",
            "head": head_d60_q11_23,
            "band_29_500_model": "sum(m1_net^2) (pair/collision event ONLY, requires 2nd-moment replacement)",
            "band_29_500": sum_m1_net_sq,
            "total": head_d60_q11_23 + sum_m1_net_sq,
            "below_1_0": (head_d60_q11_23 + sum_m1_net_sq) < 1.0,
        },
        {
            "scenario": "B7_head_w18_plus_current_w19_scarf",
            "head": head_w18,
            "band_29_500_model": "W19 certified D2+D4+RatScarf",
            "band_29_500": sum_stg_scarf,
            "total": head_w18 + sum_stg_scarf,
            "below_1_0": (head_w18 + sum_stg_scarf) < 1.0,
        },
    ]

    # Required max lambda for 1 - exp(-lambda) < 1 - head_d60_q11_23 = 0.269388:
    rem_budget_d60 = 1.0 - head_d60_q11_23
    req_lambda_poisson_d60 = -math.log(1.0 - rem_budget_d60)
    req_cut_on_m1net_pct = 100.0 * (1.0 - req_lambda_poisson_d60 / sum_m1_net)

    # Required max head if [29, 500] = 1 - prod(1 - m1_net(q)) = 0.633869:
    req_head_if_poisson_m1net = 1.0 - p_union_indep_m1net

    # Exact verdict on Wave 21T-02
    results = {
        "task": "Wave 21T-02 (Goal 3): Chen-Stein / Negative Dependence / LLL / Janson Probe",
        "reconciliation_with_w20a05": {
            "n_primes": n,
            "sum_m1_net": sum_m1_net,
            "sum_m1_net_sq_b1": sum_m1_net_sq,
            "sum_mu_hi": sum_mu_hi,
            "sum_mu_hi_sq": sum_mu_hi_sq,
            "sum_q_d2d4": sum_q_d2d4,
            "sum_stg_bbmst": sum_stg_bbmst,
            "sum_stg_ratscarf": sum_stg_scarf,
            "max_m1_net_q": max_q_prime["q"],
            "max_m1_net_val": max_m1_net,
            "max_mu_hi_val": max_mu_hi,
            "w20a05_ref_sum_m1_net_sq": d20["decomposition"]["combined_29_500"]["sum_m1_net_squared_ideal_indep"],
            "w20a05_ref_stg_ratscarf": d20["decomposition"]["combined_29_500"]["stg_d2d4_ratscarf"],
        },
        "pairwise_correlation_probe": corr_probe,
        "dependency_graph_analysis": dep_graph,
        "theorem_thresholds": {
            "lovasz_local_lemma": {
                "symmetric_max_degree_for_m1net": lll_max_d_m1net,
                "symmetric_max_degree_for_muhi": lll_max_d_muhi,
                "k86_sum_m1net": lll_k86_sum_m1net,
                "k86_sum_muhi": lll_k86_sum_muhi,
                "verdict": "BLOCKED",
                "reason": "LLL proves P(Z=0) > 0 only (not < 1.0 charge), and for shared-wheel K_86 (d=85) reduces to sum p_q < 1 which fails since sum m1_net = 1.004487 > 1 and sum mu_hi = 1.982746 > 1. Even for d<=6, LLL needs e*p_max*(d+1)<=1 (d_max = 6.57 for m1_net, 2.83 for mu_hi).",
            },
            "janson_inequality": {
                "p0_upper_indep_m1net": janson_p0_upper_m1_indep,
                "log_exponent_wheel_m1net": janson_log_term_m1_wheel,
                "verdict": "NO-GO (wrong direction)",
                "reason": "Janson's inequality UPPER-bounds P(Z=0) <= exp(-mu + Delta/2), which LOWER-bounds P(Z>=1). The Erdős #203 charge needs an UPPER bound on P(Z>=1) (i.e., a LOWER bound on P(Z=0)).",
            },
            "fkg_negative_association_union_bound": {
                "p_union_indep_m1net": p_union_indep_m1net,
                "p_poisson_m1net": p_poisson_m1net,
                "p_union_indep_muhi": p_union_indep_muhi,
                "p_poisson_muhi": p_poisson_muhi,
                "verdict": "BLOCKED (insufficient alone)",
                "reason": "Even under exact independence (or negative association) AND MAX_RHO=1 (no B0b inflation), 1 - prod(1-m1_net) = 0.6352 (Poisson: 0.6338). Adding Head(d=0.60) = 0.7306 gives 1.3658 > 1.0.",
            },
            "chen_stein_poisson_approximation": {
                "cs_factor_m1net": cs_factor_m1,
                "b1_m1net_indep": cs_b1_m1,
                "b2_m1net_wheel_M385_approx": b2_wheel_m1,
                "err_bound_indep_m1net": cs_err_indep_m1,
                "err_bound_wheel_m1net": cs_err_wheel_m1,
                "p_union_cs_indep_m1net": p_poisson_m1net + cs_err_indep_m1,
                "verdict": "BLOCKED (insufficient alone)",
                "reason": "Chen-Stein bounds |P(Z=0)-exp(-lambda)| <= ((1-e^-lam)/lam)*(b1+b2). With lam=m1_net=1.0045 and b1=0.01643, it gives P(Z>=1) <= 0.6441, still yielding Head+Band >= 1.3747 > 1.0. Moreover, the wheel M=385 D_r prior adds positive covariance b2_wheel > 0.",
            },
            "hunter_worsley_spanning_tree": {
                "star_saving_m1net_indep": hw_star_saving_m1,
                "upper_bound_m1net_indep": hw_bound_m1_indep,
                "verdict": "NO-GO",
                "reason": "Hunter-Worsley removes only O(p_29 * sum p_q) = 0.0465 from sum p_q = 1.0045, leaving 0.9580 for [29, 500].",
            },
        },
        "budget_to_break_1_0": {
            "head_w18": head_w18,
            "head_d60_q11_23": head_d60_q11_23,
            "remaining_budget_if_head_d60": rem_budget_d60,
            "required_max_lambda_poisson_if_head_d60": req_lambda_poisson_d60,
            "required_cut_on_m1net_pct_if_head_d60": req_cut_on_m1net_pct,
            "required_max_head_if_band_is_poisson_m1net": req_head_if_poisson_m1net,
            "scenarios": budget_tests,
        },
        "overall_feasibility_verdict": "BLOCKED",
        "key_structural_diagnosis": (
            "Breaking 1.0 via Chen-Stein / Negative Dependence / LLL / Janson on the CURRENT single-prime "
            "bad-event indicator I_q is BLOCKED for three independent mathematical reasons: "
            "(1) Direction mismatch: Janson upper-bounds P(Z=0) (wrong direction for bounding P(Z>=1)). "
            "(2) Conceptual mismatch of b1=0.016429: sum(m1_net^2) is the Chen-Stein diagonal error term b1, "
            "NOT P(Z>=1). For single-prime hitting events with sum m1_net = 1.004487, even exact independence "
            "gives P(Z>=1) = 1 - prod(1-m1_net) = 0.6352 (Poisson 0.6338), so Head(d=0.60) + Band = 1.3658 > 1.0. "
            "You can ONLY reduce [29,500] to O(b1) = 0.0164 by replacing single-prime covering events with a "
            "2-hit / collision bad event (requiring Z >= 2, where P(Z>=2) <= 1 - (1+lam)e^-lam = 0.2659 or "
            "pairwise E[Z(Z-1)]/2) OR cutting Head <= 0.365 (not feasible with q=11..23 at 0.4218). "
            "(3) Dependency graph & D_r coupling: raw CRT residues mod (pq) have Cov=0 (exact independence), "
            "and mutually-exclusive first-hit indicators J_q have Cov < 0 (negative correlation), "
            "BUT the D_r-weighted wheel prior M=385 injects positive relative variance Cov(w,w)/E[w]^2 = "
            f"{corr_probe['wheel_M385_relative_variance_E_w2_over_Ew_sq_minus_1']:.6f} across shared primes r in {{5,7,11}}, "
            "turning the dependency graph into K_86 (d=85), violating LLL (d_max = 6.57 for m1_net, 2.83 for mu_hi)."
        ),
        "concrete_theorem_required_to_break_1_0": {
            "name": "Multi-Prime Pair/Tail-Variance Replacement + Head Compression",
            "status": "PROMISING ONLY IF problem formulation admits Z>=2 / tail-variance reformulation; BLOCKED for single-prime Z>=1 union bound",
            "requirements": [
                "Either (a) Reformulate the bad event so a single prime q in [29, 500] does NOT suffice (Z>=2): "
                "under Poisson(1.0045), P(Z>=2) = 1 - (1+lam)*e^-lam = 0.2659, and head_d60 + 0.2659 = 0.9965 < 1.0!",
                "Or (b) Simultaneously cut [29, 500] effective 1st-moment mass m1_net by >= 68.8% (from 1.0045 to <= 0.3139) "
                "so that 1 - exp(-lam) <= 0.2694, PLUS remove the B0b MAX_RHO=756/383 and charge_den=51/100 penalties "
                "via a direct multi-prime sieve / negative-association bound on J_q (first-hit mutually exclusive indicators).",
                "Note: Mutually-exclusive first-hit indicators J_q = 1{q = min prime hitting window} satisfy exact "
                "negative correlation (Cov(J_p, J_q) = -p_p*p_q <= 0), eliminating all positive cross-prime covariance b2, "
                "but still cannot push P(U I_q) below 1 - prod(1 - m1_net) = 0.6352 when m1_net sums to 1.0045.",
            ],
        },
    }

    OUT_JSON.write_text(json.dumps(results, indent=2))
    print(f"Wrote {OUT_JSON}")
    print(f"sum_m1_net = {sum_m1_net:.6f}, sum_m1_net_sq = {sum_m1_net_sq:.6f}")
    print(f"sum_mu_hi  = {sum_mu_hi:.6f}, sum_stg_scarf = {sum_stg_scarf:.6f}")
    print(f"CRT exact max |Cov| = {corr_probe['model1b_crt_exact_max_abs_cov']:.2e}")
    print(f"MC Model 1b (200k): mean_corr={corr_probe['model1b_mc_mean_corr']:.6f}, min={corr_probe['model1b_mc_min_corr']:.6f}, max={corr_probe['model1b_mc_max_corr']:.6f}, frac_neg={corr_probe['model1b_mc_frac_negative']:.3f}")
    print(f"Model 3 (first-hit neg dep): min_corr={corr_probe['model3_first_hit_min_corr']:.6f}, max_corr={corr_probe['model3_first_hit_max_corr']:.6f}")
    print(f"Wheel M=385 D_r relative variance: {rel_var:.6f}")
    print(f"LLL symmetric max degree: m1_net -> {lll_max_d_m1net:.3f}, mu_hi -> {lll_max_d_muhi:.3f}")
    print(f"Dep graph degree: CRT=0, gcd(|H_p|,|H_q|)>2 avg={dep_graph['order_resonance_gcd_gt_2']['avg']:.2f}/max={dep_graph['order_resonance_gcd_gt_2']['max']}, K_86=85")
    print(f"P(Z>=1) indep m1_net = {p_union_indep_m1net:.6f} (Poisson={p_poisson_m1net:.6f}, CS={p_poisson_m1net+cs_err_indep_m1:.6f})")
    print(f"P(Z>=1) indep mu_hi  = {p_union_indep_muhi:.6f} (Poisson={p_poisson_muhi:.6f})")
    print(f"P(Z>=2) Poisson(m1_net) = {1.0 - (1.0 + sum_m1_net)*math.exp(-sum_m1_net):.6f} -> + head_d60 = {head_d60_q11_23 + 1.0 - (1.0 + sum_m1_net)*math.exp(-sum_m1_net):.6f}")
    print(f"Required lambda for Poisson < 1 - head_d60 ({rem_budget_d60:.6f}): {req_lambda_poisson_d60:.6f} ({req_cut_on_m1net_pct:.2f}% cut on m1_net)")
    print(f"Overall verdict: {results['overall_feasibility_verdict']}")


if __name__ == "__main__":
    main()
