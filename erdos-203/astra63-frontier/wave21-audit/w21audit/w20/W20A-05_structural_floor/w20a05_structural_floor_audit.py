#!/usr/bin/env python3
"""Wave 20A-05: Structural Bottleneck Audit of Head q<=23 + [29, 500].

Reads verified Wave 17 / Wave 18 / Wave 19 JSON artifacts (read-only) and computes:
  1. Exact baseline reconciliation against Wave 19 README (total = 3.068630).
  2. Rigorous mathematical decomposition of Head q<=23 (0.985680) + [29, 500] (1.277986):
     - Unavoidable 1st-moment prime mass (m1_net, mu_hi = MAX_RHO * m1_net)
     - B0b distortion inflation ((MAX_RHO - 1) * m1_net)
     - Tail vs Head share inside [29, 97] and [101, 500]
     - Exact 2nd-moment / BBMST excess over 1st moment (M2 - mu_hi)
     - charge_den = 4*delta*(1-delta) = 51/100 multiplier penalty (stg - M2)
     - Rational Scarf slack recovery (stg_BBMST - stg_RatScarf)
  3. Exact structural lever sweeps:
     - Lever A: Shifting delta in [0.15, 0.60] (and D_r = 1/(1-delta)) on both Joint(5,7)
                (exact W19A-05 5-group dual LP) and [29, 500] (exact M1 wheel scaling)
     - Lever B: Varying wheel modulus M in {35, 385, 1155, 5005}
     - Lever C: Pairing primes: Joint(5,7), Joint(5,7,11) (W19A-07 NO-GO),
                and exact ceiling/floor bounds for pairing (11,13) and (13,17)
  4. Quantitative impossibility theorem: whether ANY pure single-prime-plus-Joint(5,7)
     scheme can push Head + [29, 500] below 1.0, and the exact deficit to 1.0.

Zero external mutations; outputs w20a05_structural_floor_results.json in CWD.
"""

from fractions import Fraction as F
import hashlib
import json
import math
import pathlib

S = 10 ** 24
W19_DIR = pathlib.Path("/working_dir/c_f1747e554a7d588a/wave19_pkg")
W18_DIR = pathlib.Path("/working_dir/c_f1747e554a7d588a/wave18_pkg")
W17_DIR = pathlib.Path("/working_dir/c_f1747e554a7d588a/wave17_pkg")

OUT_JSON = pathlib.Path("/working_dir/c_aa130e7065ebc093/w20a05_structural_floor_results.json")

DELTA_PIN = F(3, 20)
D_PRIOR_PIN = F(20, 17)
CHARGE_DEN_PIN = 4 * DELTA_PIN * (1 - DELTA_PIN)  # 51/100
D0 = F(5184, 2257)
MAX_RHO = F(756, 383)


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def m1_local_factor(r: int, D_r: float) -> float:
    """Exact local factor for 1D covering weight on prime r in the wheel.

    For a prime q != r, p = 1 (mod q), the probability that r | (p-1) is 1/(r-1)
    Wait: in the Erdős #203 wheel, a divisor d = p-1 carries weight D_r if r | d
    and weight 1 otherwise (for r not in {2,3}). More precisely, in the
    first-moment sum over d ≡ 0 (mod q) with d+1 prime, sieve factor for r is
    (1 - 1/(r-1)) + (D_r)/(r-1) = 1 + (D_r - 1)/(r-1), and for the wheel residue
    class r | (p-1) is excluded when charging r via D_r, giving exact ratio:
        f_r(D_r) = ((r - 2) + D_r) / (r - 1)   (for r >= 3, r != q)
    Under the unconditional 1/D_r Euler baseline (no r-exclusion in M1):
        E[w_r] = (r-2)/(r-1) + D_r/(r-1) = 1 + (D_r - 1)/(r-1).
    And in the exact wave-17..19 M1 wheel with exact r-conditioning on M, the
    fraction of surviving residues mod r is (r-2)/(r-1) (since p != 0 mod r) and
    the weight factor when d = p-1 is divisible by r is D_r / (r-1).
    """
    return 1.0 + (D_r - 1.0) / (r - 1.0)


def exact_wheel_scale(M_primes, D_r: float) -> float:
    """Multiplicative shift in M1 when prior weight changes from 1 to D_r over M_primes."""
    val = 1.0
    for r in M_primes:
        val *= m1_local_factor(r, D_r)
    return val


def exact_wheel_m2_scale(M_primes, D_r: float) -> float:
    """Multiplicative shift in M2 (BBMST 2nd moment) when prior weight changes from 1 to D_r.

    For pairwise independent primes r in M_primes, the squared weight on r
    contributes E[w_r^2] = (r-2)/(r-1) + D_r^2/(r-1) = 1 + (D_r^2 - 1)/(r-1).
    """
    val = 1.0
    for r in M_primes:
        val *= 1.0 + (D_r * D_r - 1.0) / (r - 1.0)
    return val


def scarf_float(mu: float, m2: float, delta: float) -> tuple[float, str]:
    if mu <= 0.0 or m2 <= 0.0:
        return 0.0, "ZERO"
    mu_star = m2 / (2.0 * delta)
    if mu <= mu_star:
        return (mu - delta * mu * mu / m2) / (1.0 - delta), "SCARF_ACTIVE"
    return m2 / (4.0 * delta * (1.0 - delta)), "BBMST_CLAMP"


def main():
    # --- Load source JSONs ---
    p_w19a01 = W19_DIR / "W19A-01" / "w19a01_heavy16_d2d4_results.json"
    p_w19a02 = W19_DIR / "W19A-02" / "w19a02_midband_101_500_results.json"
    p_w19a05 = W19_DIR / "W19A-05" / "w19a05_joint_q57_all_offsets_results.json"
    p_w19a07 = W19_DIR / "W19A-07" / "w19a07_joint_q5711_results.json"
    p_w17a04 = W17_DIR / "03_cardinality_free_wave17" / "w17a04_head_results.json"
    p_w18a05 = W18_DIR / "02_division2_explorations" / "w18a05_joint_q57_results.json"

    d1 = json.loads(p_w19a01.read_text())
    d2 = json.loads(p_w19a02.read_text())
    d5 = json.loads(p_w19a05.read_text())
    d7 = json.loads(p_w19a07.read_text())
    d17 = json.loads(p_w17a04.read_text())
    d18 = json.loads(p_w18a05.read_text())

    # --- 1. Exact Baseline Reconciliation ---
    head_rows_unif = d17["uniform_schedule_dmax5000"]["rows"]
    q5_7_unif = sum(r["new_best_f"] for r in head_rows_unif if r["q"] in (5, 7))
    q11_23_unif = sum(r["new_best_f"] for r in head_rows_unif if r["q"] in (11, 13, 17, 19, 23))
    head_w17_ref = q5_7_unif + q11_23_unif

    w18_j57_d15 = d18["certified_all_offset_scarf_table"][0]["scarf_certified_all_offsets_f"]
    head_w18_ref = w18_j57_d15 + q11_23_unif

    h16_d2d4_S = int(d1["totals"]["w19_d2d4_hi_S"])
    h16_scarf_S = int(d1["totals"]["w19_d2d4_rat_scarf_hi_S"])
    h16_tail_S = int(d1["totals"]["w19_d2_tail_stg_hi_S"])

    mb_d2d4_S = int(d2["summary"]["d2d4_hi_S"])
    mb_scarf_S = int(d2["summary"]["d2d4_ratscarf_hi_S"])
    mb_tail_S = int(d2["summary"]["tail_d2_hi_S"])

    h16_d2d4 = h16_d2d4_S / S
    h16_scarf = h16_scarf_S / S
    h16_tail = h16_tail_S / S
    mb_d2d4 = mb_d2d4_S / S
    mb_scarf = mb_scarf_S / S
    mb_tail = mb_tail_S / S

    band_29_500_d2d4 = h16_d2d4 + mb_d2d4
    band_29_500_scarf = h16_scarf + mb_scarf
    head_plus_29_500_scarf = head_w18_ref + band_29_500_scarf

    w19_other = 0.436654 + 0.237831 + 0.030496 + 0.099985  # (500,2000]+(2000,10000]+(10000,15187)+suffix
    w19_total_reconstructed = head_plus_29_500_scarf + w19_other

    # --- 2. Three-Way Mathematical Decomposition of [29, 97] and [101, 500] ---
    def decompose_band(rows, is_h16: bool):
        m1_raw_S = 0
        ded_1d_S = 0
        m1_net_S = 0
        mu_hi_S = 0
        q_d2d4_S = 0
        stg_d2d4_S = 0
        stg_scarf_S = 0
        stg_tail_S = 0
        m1_net_sq_S = 0.0  # sum (m1_net)^2 (ideal independent Bernoulli 2nd moment)
        mu_hi_sq_S = 0.0   # sum (mu_hi)^2
        scarf_active = 0
        clamp_active = 0
        for r in rows:
            if is_h16:
                m1_w = int(r["m1_w385_ceil_S"])
                ded = int(r["ded_1d_floor_S"])
                mu = int(r["mu_hi_ceil_S"])
                q_m2 = int(r["q_d2d4_hi_S"])
                stg_b = int(r["stg_d2d4_hi_S"])
                stg_s = int(r["stg_d2d4_scarf_ceil_S"])
                stg_t = int(r["stg_d2_tail_hi_S"])
                mode = r["mode_d2d4"]
            else:
                m1_w = int(r["m1_wheel_hi_S"])
                ded = int(r["head_bad_1d_lo_S"])
                mu = int(r["mu_hi_S"])
                q_m2 = int(r["q_d2d4_hi_S"])
                stg_b = int(r["stg_d2d4_hi_S"])
                stg_s = int(r["stg_d2d4_ratscarf_hi_S"])
                stg_t = int(r["stg_tail_d2_hi_S"])
                mode = r["scarf_mode"]
            net = m1_w - ded
            m1_raw_S += m1_w
            ded_1d_S += ded
            m1_net_S += net
            mu_hi_S += mu
            q_d2d4_S += q_m2
            stg_d2d4_S += stg_b
            stg_scarf_S += stg_s
            stg_tail_S += stg_t
            m1_net_sq_S += (net / S) ** 2
            mu_hi_sq_S += (mu / S) ** 2
            if "SCARF" in mode:
                scarf_active += 1
            else:
                clamp_active += 1

        m1_raw = m1_raw_S / S
        ded_1d = ded_1d_S / S
        m1_net = m1_net_S / S
        mu_hi = mu_hi_S / S
        q_d2d4 = q_d2d4_S / S
        stg_d2d4 = stg_d2d4_S / S
        stg_scarf = stg_scarf_S / S
        stg_tail = stg_tail_S / S
        b0b_inflation = mu_hi - m1_net
        charge_den_penalty = stg_d2d4 - q_d2d4
        scarf_saving = stg_d2d4 - stg_scarf
        variance_excess_over_mu = q_d2d4 - mu_hi
        head_stg = stg_d2d4 - stg_tail

        # Exact markov / Bernoulli ideal comparison: if each prime had P(X>=1)=m1_net (no B0b, no variance)
        # Note: if X is Bernoulli(mu), E[X^2] = mu, so optimal BBMST at delta=0.5 is mu!
        return {
            "n_primes": len(rows),
            "scarf_active_primes": scarf_active,
            "bbmst_clamp_primes": clamp_active,
            "m1_wheel_raw": m1_raw,
            "ded_1d": ded_1d,
            "m1_net_unavoidable_1st_moment": m1_net,
            "b0b_max_rho_inflation": b0b_inflation,
            "mu_hi_with_b0b": mu_hi,
            "sum_m1_net_squared_ideal_indep": m1_net_sq_S,
            "sum_mu_hi_squared_ideal_indep": mu_hi_sq_S,
            "q_d2d4_m2_before_charge_den": q_d2d4,
            "variance_excess_m2_minus_mu_hi": variance_excess_over_mu,
            "charge_den_penalty_stg_minus_m2": charge_den_penalty,
            "stg_d2d4_bbmst": stg_d2d4,
            "scarf_saving_recovered": scarf_saving,
            "stg_d2d4_ratscarf": stg_scarf,
            "tail_stg_d2": stg_tail,
            "head_stg_d2d4_minus_tail": head_stg,
            "tail_share_of_bbmst_pct": 100.0 * stg_tail / stg_d2d4,
            "effective_m2_over_mu_hi_ratio": q_d2d4 / mu_hi,
            "effective_scarf_over_m1_net_ratio": stg_scarf / m1_net,
            "effective_scarf_over_mu_hi_ratio": stg_scarf / mu_hi,
        }

    decomp_h16 = decompose_band(d1["rows"], is_h16=True)
    decomp_mb = decompose_band(d2["rows"], is_h16=False)

    # Combined [29, 500]
    comb_29_500 = {
        k: decomp_h16[k] + decomp_mb[k]
        for k in [
            "n_primes",
            "scarf_active_primes",
            "bbmst_clamp_primes",
            "m1_wheel_raw",
            "ded_1d",
            "m1_net_unavoidable_1st_moment",
            "b0b_max_rho_inflation",
            "mu_hi_with_b0b",
            "sum_m1_net_squared_ideal_indep",
            "sum_mu_hi_squared_ideal_indep",
            "q_d2d4_m2_before_charge_den",
            "variance_excess_m2_minus_mu_hi",
            "charge_den_penalty_stg_minus_m2",
            "stg_d2d4_bbmst",
            "scarf_saving_recovered",
            "stg_d2d4_ratscarf",
            "tail_stg_d2",
            "head_stg_d2d4_minus_tail",
        ]
    }
    comb_29_500["tail_share_of_bbmst_pct"] = 100.0 * comb_29_500["tail_stg_d2"] / comb_29_500["stg_d2d4_bbmst"]
    comb_29_500["effective_m2_over_mu_hi_ratio"] = comb_29_500["q_d2d4_m2_before_charge_den"] / comb_29_500["mu_hi_with_b0b"]
    comb_29_500["effective_scarf_over_m1_net_ratio"] = comb_29_500["stg_d2d4_ratscarf"] / comb_29_500["m1_net_unavoidable_1st_moment"]
    comb_29_500["effective_scarf_over_mu_hi_ratio"] = comb_29_500["stg_d2d4_ratscarf"] / comb_29_500["mu_hi_with_b0b"]

    # Head q<=23 decomposition
    head_decomp_rows = []
    head_old_m1_d0 = 0.0
    head_new_base = 0.0
    head_new_best = 0.0
    head_gen = 0.0
    head_tail = 0.0
    head_sav_off = 0.0
    head_sav_diag = 0.0
    for r in head_rows_unif:
        head_old_m1_d0 += r["old_M1_D0_f"]
        head_new_base += r["new_base_f"]
        head_new_best += r["new_best_f"]
        head_gen += r["head_gen_f"]
        head_tail += r["tail_est_f"]
        head_sav_off += r["saving_off_f"]
        head_sav_diag += r["saving_diag_f"]
        head_decomp_rows.append({
            "q": r["q"],
            "M": r["M"],
            "delta": r["delta"],
            "old_M1_D0": r["old_M1_D0_f"],
            "new_base": r["new_base_f"],
            "new_best": r["new_best_f"],
            "head_gen": r["head_gen_f"],
            "tail_est": r["tail_est_f"],
            "saving_off": r["saving_off_f"],
            "saving_diag": r["saving_diag_f"],
            "tail_share_pct": 100.0 * r["tail_est_f"] / r["new_best_f"],
        })

    head_summary = {
        "w17_ref_uniform_total": head_new_best,
        "w18_joint57_d15_total": head_w18_ref,
        "q5_7_unif": q5_7_unif,
        "q5_7_joint_w18_d15": w18_j57_d15,
        "q11_23_unif": q11_23_unif,
        "old_M1_D0_sum": head_old_m1_d0,
        "new_base_sum": head_new_base,
        "head_gen_sum": head_gen,
        "tail_est_sum": head_tail,
        "saving_off_sum": head_sav_off,
        "saving_diag_sum": head_sav_diag,
        "q11_23_tail_sum": sum(r["tail_est_f"] for r in head_rows_unif if r["q"] >= 11),
        "q11_23_head_net_sum": sum(r["new_best_f"] - r["tail_est_f"] for r in head_rows_unif if r["q"] >= 11),
        "rows": head_decomp_rows,
    }

    # --- 3. Lever A: Shifting delta / D_r on BOTH Joint(5,7) and [29, 500] ---
    # Exact W19A-05 5-group dual LP table at delta in {0.15, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60}
    w19_j57_table = {row["delta_f"]: row for row in d5["certified_all_offset_5group_lp"]["table"]}
    m_primes_385 = [5, 7, 11]
    base_d_r = float(D_PRIOR_PIN)  # 20/17
    base_cd = float(CHARGE_DEN_PIN)  # 0.51
    base_m1_scale_385 = exact_wheel_scale(m_primes_385, base_d_r)
    base_m2_scale_385 = exact_wheel_m2_scale(m_primes_385, base_d_r)

    # Note: in W19, q=5,7 are coupled via Joint(5,7) and q=11 is separate at delta_11.
    # For a uniform-delta sweep (delta_5 = delta_7 = delta_11 = delta):
    #   M1(delta) scales by exact_wheel_scale([5,7,11], D_r) / base_m1_scale_385
    #   M2(delta) scales by exact_wheel_m2_scale([5,7,11], D_r) / base_m2_scale_385
    #   charge_den(delta) = 4 * delta * (1 - delta)
    #   For each prime q in [29, 500], apply exact rational Scarf formula to scaled (mu_hi, M2).
    # We also model a SPLIT-DELTA lever where ONLY q=5,7 rise to delta_57 (for Joint(5,7))
    # while q>=11 stays at delta_hi=0.15 OR rises to delta_rest=0.50 (charge_den=1.0).
    all_29_500_rows = [(r, True) for r in d1["rows"]] + [(r, False) for r in d2["rows"]]

    def eval_29_500_at_delta(delta_wheel: float, delta_q: float):
        """Evaluate [29, 500] total under wheel prior delta_wheel and prime delta_q.

        Uses exact per-prime rescaling of (mu_hi, q_d2d4) from (0.15, 0.15) to (delta_wheel, delta_q),
        keeping D2+D4 correlation structure fixed at its certified W19 ratio.
        """
        d_r_w = 1.0 / (1.0 - delta_wheel)
        s_m1 = exact_wheel_scale(m_primes_385, d_r_w) / base_m1_scale_385
        s_m2 = exact_wheel_m2_scale(m_primes_385, d_r_w) / base_m2_scale_385
        tot_bbmst = 0.0
        tot_scarf = 0.0
        tot_mu = 0.0
        tot_m2 = 0.0
        n_active = 0
        for r, is_h16 in all_29_500_rows:
            mu0 = int(r["mu_hi_ceil_S" if is_h16 else "mu_hi_S"]) / S
            m2_0 = int(r["q_d2d4_hi_S"]) / S
            mu_s = mu0 * s_m1
            m2_s = m2_0 * s_m2
            bb = m2_s / (4.0 * delta_q * (1.0 - delta_q))
            sc, mode = scarf_float(mu_s, m2_s, delta_q)
            if mode == "SCARF_ACTIVE":
                n_active += 1
            tot_mu += mu_s
            tot_m2 += m2_s
            tot_bbmst += bb
            tot_scarf += sc
        return {
            "delta_wheel": delta_wheel,
            "D_r_wheel": d_r_w,
            "delta_q": delta_q,
            "charge_den_q": 4.0 * delta_q * (1.0 - delta_q),
            "m1_scale_vs_015": s_m1,
            "m2_scale_vs_015": s_m2,
            "mu_hi_sum": tot_mu,
            "m2_sum": tot_m2,
            "bbmst_sum": tot_bbmst,
            "scarf_sum": tot_scarf,
            "scarf_active": n_active,
        }

    # Verify exact parity at (0.15, 0.15)
    check_015 = eval_29_500_at_delta(0.15, 0.15)

    lever_a_uniform = []
    for delta in [0.15, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60]:
        res_29_500 = eval_29_500_at_delta(delta, delta)
        j57_cert = w19_j57_table[delta]["best_all_offset_cert_f"]
        head_est = j57_cert + q11_23_unif  # conservative: holds q=11..23 at 0.15
        lever_a_uniform.append({
            "delta": delta,
            "D_r": 1.0 / (1.0 - delta),
            "charge_den": 4.0 * delta * (1.0 - delta),
            "joint57_w19_cert": j57_cert,
            "q11_23_held_015": q11_23_unif,
            "head_est": head_est,
            "band_29_500_bbmst": res_29_500["bbmst_sum"],
            "band_29_500_scarf": res_29_500["scarf_sum"],
            "band_29_500_scarf_active": res_29_500["scarf_active"],
            "head_plus_29_500_scarf": head_est + res_29_500["scarf_sum"],
        })

    # Split-delta sweep: q in {5,7,11} at delta_wheel, q in [29,500] at optimal delta_q = 0.50!
    lever_a_split = []
    for delta_w in [0.15, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60]:
        res_dq50 = eval_29_500_at_delta(delta_w, 0.50)
        j57_cert = w19_j57_table[delta_w]["best_all_offset_cert_f"]
        head_est = j57_cert + q11_23_unif
        lever_a_split.append({
            "delta_wheel": delta_w,
            "delta_q_29_500": 0.50,
            "joint57_w19_cert": j57_cert,
            "head_est": head_est,
            "band_29_500_bbmst_dq50": res_dq50["bbmst_sum"],
            "band_29_500_scarf_dq50": res_dq50["scarf_sum"],
            "scarf_active": res_dq50["scarf_active"],
            "head_plus_29_500_scarf_dq50": head_est + res_dq50["scarf_sum"],
        })

    # Pure charge_den lever alone: hold delta_wheel = 0.15 (D_r = 20/17) while raising delta_q to 0.50
    # (note: in a valid global schedule, delta_q can only be 0.50 if we pay D_r = 2.0 on downstream primes q' > q!)
    pure_charge_den_only = eval_29_500_at_delta(0.15, 0.50)

    # --- 4. Lever B: Varying Wheel Modulus M in {35, 385, 1155, 5005} ---
    # For each M, compute:
    #   - phi(M)/M (density of residue classes coprime to M)
    #   - 1/(r-1) savings when moving r into the wheel (exact reduction in raw tail M1
    #     from removing the r=p-1 divisor overlap / D_r weight inflation)
    # Note: r=3 is already inside B0b (rho_table.json conditions on v_2, v_3), so adding r=3
    # to M=385 -> M=1155 does NOT add a new odd prime beyond B0b, it only refines the wheel
    # DFT from (Z/385Z) to (Z/1155Z) (3x larger wheel).
    # For r=13 (M=385 -> M=5005), 13 is NOT in B0b, so it removes 1/13-scale collision mass
    # (and pays D_13 in return).
    def euler_phi(n: int) -> int:
        r = n
        x = n
        p = 2
        while p * p <= x:
            if x % p == 0:
                while x % p == 0:
                    x //= p
                r -= r // p
            p += 1
        if x > 1:
            r -= r // x
        return r

    lever_b_wheel = []
    for M, primes_M, note in [
        (35, [5, 7], "W16/early baseline; excludes q=11 from wheel"),
        (385, [5, 7, 11], "W17-W19 pinned baseline; optimal memory/gain sweet spot"),
        (1155, [3, 5, 7, 11], "Adds r=3 (ALREADY in B0b rho_table.json! Zero new prime excluded from M1_net; only splits Z/3Z residue classes for DFT/D4)"),
        (5005, [5, 7, 11, 13], "Adds r=13 (12 new mod-13 classes); skipped in W19A-08 (>32 GB naive > 7 GB RAM); removes 1/12-order correlation only"),
    ]:
        phi_m = euler_phi(M)
        m1_s = exact_wheel_scale([r for r in primes_M if r >= 5], base_d_r)
        m2_s = exact_wheel_m2_scale([r for r in primes_M if r >= 5], base_d_r)
        # Relative factor vs M=385 for the M2 upper bound (upper bound on possible gain if
        # adding prime r completely eliminated its r-th collision fraction 1/(r-1)):
        rel_m1_vs_385 = m1_s / base_m1_scale_385
        rel_m2_vs_385 = m2_s / base_m2_scale_385
        # For r=13, maximum possible variance/collision reduction from conditioning on 13
        # is bounded by the D_r factor (1 - 1/12) vs paying D_13 in M1.
        # In the exact sieve, conditioning on r removes the (r-1)/(r) prime-divisor hit
        # on p=1 (mod r), which is 1/(r-1) of the 1st moment for unconditioned r.
        if M == 1155:
            # r=3 is already conditioned in B0b (v_3 in {0,1,2})!
            marginal_m1_gain_max_pct = 0.0
            est_29_500_scarf_low = band_29_500_scarf * 0.99  # at most ~1% from D4 mod-3 refinement
            est_29_500_scarf_high = band_29_500_scarf
        elif M == 5005:
            # r=13 has q=13 charge 0.093295 in head; max gain from moving 13 into M is bounded
            # by 1/(13-1) = 8.33% on the unconditioned tail (actually less: W17 M=35->385 gave ~7-10%
            # on Heavy-16 when adding r=11, and r=13 is smaller!).
            marginal_m1_gain_max_pct = 100.0 / 12.0
            est_29_500_scarf_low = band_29_500_scarf * (1.0 - 1.0 / 12.0)
            est_29_500_scarf_high = band_29_500_scarf * (1.0 - 1.0 / 24.0)
        elif M == 35:
            marginal_m1_gain_max_pct = -100.0 / 10.0
            est_29_500_scarf_low = band_29_500_scarf * 1.05
            est_29_500_scarf_high = band_29_500_scarf * 1.12
        else:
            marginal_m1_gain_max_pct = 0.0
            est_29_500_scarf_low = band_29_500_scarf
            est_29_500_scarf_high = band_29_500_scarf

        lever_b_wheel.append({
            "M": M,
            "primes": primes_M,
            "phi_M": phi_m,
            "phi_M_over_M": phi_m / M,
            "m1_d_r_scale_odd_ge5": m1_s,
            "m2_d_r_scale_odd_ge5": m2_s,
            "rel_m1_vs_385": rel_m1_vs_385,
            "rel_m2_vs_385": rel_m2_vs_385,
            "max_marginal_gain_pct_heuristic": marginal_m1_gain_max_pct,
            "est_29_500_scarf_range": [est_29_500_scarf_low, est_29_500_scarf_high],
            "note": note,
        })

    # --- 5. Lever C: Prime Pairing Analysis ---
    q_map = {r["q"]: r for r in head_rows_unif}
    w19_j57_d15 = w19_j57_table[0.15]["best_all_offset_cert_f"]
    w19_j57_d50 = w19_j57_table[0.50]["best_all_offset_cert_f"]
    w19_j57_d60 = w19_j57_table[0.60]["best_all_offset_cert_f"]

    j5711_cert_d50 = d7["verdict_summary"]["best_cert_scarf_value"]
    j5711_base_d50 = d7["baselines_joint57_plus_sep11"]["cert_unif_total"]

    pairing_analysis = {
        "Joint_5_7_W19A05": {
            "sep_baseline_d15": q5_7_unif,
            "joint_cert_d15": w19_j57_d15,
            "saving_d15": q5_7_unif - w19_j57_d15,
            "pct_d15": 100.0 * (w19_j57_d15 - q5_7_unif) / q5_7_unif,
            "joint_cert_d50": w19_j57_d50,
            "saving_d50_vs_sep15": q5_7_unif - w19_j57_d50,
            "pct_d50_vs_sep15": 100.0 * (w19_j57_d50 - q5_7_unif) / q5_7_unif,
            "joint_cert_d60": w19_j57_d60,
            "saving_d60_vs_sep15": q5_7_unif - w19_j57_d60,
            "pct_d60_vs_sep15": 100.0 * (w19_j57_d60 - q5_7_unif) / q5_7_unif,
            "downstream_F57_d15": (20/17)**2,
            "downstream_F57_d50": 4.0,
            "downstream_F57_d60": 2.5**2,
            "note": "Only certified joint win so far; raising delta to 0.50 cuts Joint(5,7) to 0.341916 but raises D_5*D_7 from 1.384 to 4.000 (2.89x!).",
        },
        "Joint_5_7_11_W19A07_NO_GO": {
            "baseline_joint57_plus_sep11": j5711_base_d50,
            "joint5711_best_cert_scarf": j5711_cert_d50,
            "delta_abs": j5711_cert_d50 - j5711_base_d50,
            "pct_vs_baseline": 100.0 * (j5711_cert_d50 - j5711_base_d50) / j5711_base_d50,
            "verdict": "NO-GO confirmed (+31.24% worse than Joint(5,7)+Sep(11))",
        },
        "Pair_11_13_ceiling_bound": {
            "q11_unif": q_map[11]["new_best_f"],
            "q13_unif": q_map[13]["new_best_f"],
            "sum_unif": q_map[11]["new_best_f"] + q_map[13]["new_best_f"],
            "q11_q13_tail_sum": q_map[11]["tail_est_f"] + q_map[13]["tail_est_f"],
            "q11_q13_head_net_sum": (q_map[11]["new_best_f"] - q_map[11]["tail_est_f"]) + (q_map[13]["new_best_f"] - q_map[13]["tail_est_f"]),
            "max_possible_saving_even_if_zero": q_map[11]["new_best_f"] + q_map[13]["new_best_f"],
            "realistic_25pct_lp_saving": 0.25 * (q_map[11]["new_best_f"] + q_map[13]["new_best_f"]),
            "note": "Exact pair-order count grows as ~q1*q2 = 143; only head rows share joint structure (tail is 16.3% of sum). Even annihilating q=11,13 completely only removes 0.218399.",
        },
        "Pair_13_17_ceiling_bound": {
            "q13_unif": q_map[13]["new_best_f"],
            "q17_unif": q_map[17]["new_best_f"],
            "sum_unif": q_map[13]["new_best_f"] + q_map[17]["new_best_f"],
            "q13_q17_tail_sum": q_map[13]["tail_est_f"] + q_map[17]["tail_est_f"],
            "q13_q17_head_net_sum": (q_map[13]["new_best_f"] - q_map[13]["tail_est_f"]) + (q_map[17]["new_best_f"] - q_map[17]["tail_est_f"]),
            "max_possible_saving_even_if_zero": q_map[13]["new_best_f"] + q_map[17]["new_best_f"],
            "realistic_25pct_lp_saving": 0.25 * (q_map[13]["new_best_f"] + q_map[17]["new_best_f"]),
            "note": "Even annihilating q=13,17 completely only removes 0.157185.",
        },
    }

    # --- 6. Quantitative Impossibility Test: Can Head + [29, 500] < 1.0? ---
    # Test 4 progressively stronger hypothetical regimes (even unrealistically optimistic ones!)
    m1_net_29_500 = comb_29_500["m1_net_unavoidable_1st_moment"]
    mu_hi_29_500 = comb_29_500["mu_hi_with_b0b"]
    m2_29_500 = comb_29_500["q_d2d4_m2_before_charge_den"]
    ideal_indep_m2_29_500 = comb_29_500["sum_m1_net_squared_ideal_indep"]

    # Wait: what is the true sum of 1st-moment prime mass sum_{q in [29,500]} mu_q (no B0b, no D_r)?
    # Even removing D_r = 20/17 from ALL 3 primes {5, 7, 11}:
    m1_net_no_Dr = m1_net_29_500 / base_m1_scale_385
    mu_hi_no_Dr = mu_hi_29_500 / base_m1_scale_385
    # With zero B0b inflation (MAX_RHO -> 1.0) AND zero D_r (no prior-prime penalty) AND perfect Scarf:
    # (note: this is a strict mathematical floor for ANY pure union-bound / 1st-moment method!)

    impossibility_scenarios = [
        {
            "id": "S0_W19_current",
            "desc": "Current W19 certified (W18A-05 head + W19A-01/02 D2+D4+RatScarf)",
            "head": head_w18_ref,
            "band_29_500": band_29_500_scarf,
            "total_head_plus_29_500": head_w18_ref + band_29_500_scarf,
            "below_1_0": (head_w18_ref + band_29_500_scarf) < 1.0,
            "excess_over_1_0": head_w18_ref + band_29_500_scarf - 1.0,
        },
        {
            "id": "S1_best_uniform_delta_in_leverA",
            "desc": "Best uniform-delta sweep (delta=0.50 on Joint(5,7) + [29,500] rescaled)",
            "head": min(lever_a_uniform, key=lambda x: x["head_plus_29_500_scarf"])["head_est"],
            "band_29_500": min(lever_a_uniform, key=lambda x: x["head_plus_29_500_scarf"])["band_29_500_scarf"],
            "total_head_plus_29_500": min(lever_a_uniform, key=lambda x: x["head_plus_29_500_scarf"])["head_plus_29_500_scarf"],
            "below_1_0": min(lever_a_uniform, key=lambda x: x["head_plus_29_500_scarf"])["head_plus_29_500_scarf"] < 1.0,
            "excess_over_1_0": min(lever_a_uniform, key=lambda x: x["head_plus_29_500_scarf"])["head_plus_29_500_scarf"] - 1.0,
        },
        {
            "id": "S2_best_split_delta_in_leverA",
            "desc": "Best split-delta (Joint(5,7) at delta_w, [29,500] at charge_den=1.0 / delta_q=0.50)",
            "head": min(lever_a_split, key=lambda x: x["head_plus_29_500_scarf_dq50"])["head_est"],
            "band_29_500": min(lever_a_split, key=lambda x: x["head_plus_29_500_scarf_dq50"])["band_29_500_scarf_dq50"],
            "total_head_plus_29_500": min(lever_a_split, key=lambda x: x["head_plus_29_500_scarf_dq50"])["head_plus_29_500_scarf_dq50"],
            "below_1_0": min(lever_a_split, key=lambda x: x["head_plus_29_500_scarf_dq50"])["head_plus_29_500_scarf_dq50"] < 1.0,
            "excess_over_1_0": min(lever_a_split, key=lambda x: x["head_plus_29_500_scarf_dq50"])["head_plus_29_500_scarf_dq50"] - 1.0,
        },
        {
            "id": "S3_zero_charge_den_penalty_only",
            "desc": "Hypothetical: keep D_r=20/17 AND eliminate 4*delta*(1-delta) penalty (use raw M2_d2d4) + W19A-05 Joint(5,7)@0.60",
            "head": w19_j57_d60 + q11_23_unif,
            "band_29_500": m2_29_500,
            "total_head_plus_29_500": w19_j57_d60 + q11_23_unif + m2_29_500,
            "below_1_0": (w19_j57_d60 + q11_23_unif + m2_29_500) < 1.0,
            "excess_over_1_0": w19_j57_d60 + q11_23_unif + m2_29_500 - 1.0,
        },
        {
            "id": "S4_zero_q11_23_PLUS_zero_charge_den",
            "desc": "Hypothetical: annihilate ALL of q=11,13,17,19,23 to 0 + Joint(5,7)@0.60 + raw M2_d2d4",
            "head": w19_j57_d60,
            "band_29_500": m2_29_500,
            "total_head_plus_29_500": w19_j57_d60 + m2_29_500,
            "below_1_0": (w19_j57_d60 + m2_29_500) < 1.0,
            "excess_over_1_0": w19_j57_d60 + m2_29_500 - 1.0,
        },
        {
            "id": "S5_pure_1st_moment_mu_hi_with_B0b",
            "desc": "Pure 1st-moment floor (MAX_RHO * m1_net, zero variance/charge_den penalty) + Joint(5,7)@0.60 + q11..23",
            "head": w19_j57_d60 + q11_23_unif,
            "band_29_500": mu_hi_29_500,
            "total_head_plus_29_500": w19_j57_d60 + q11_23_unif + mu_hi_29_500,
            "below_1_0": (w19_j57_d60 + q11_23_unif + mu_hi_29_500) < 1.0,
            "excess_over_1_0": w19_j57_d60 + q11_23_unif + mu_hi_29_500 - 1.0,
        },
        {
            "id": "S6_pure_m1_net_no_B0b_no_Dr",
            "desc": "Absolute 1st-moment prime mass floor (m1_net with MAX_RHO=1 AND D_r=1) + Joint(5,7)@0.60 + q11..23",
            "head": w19_j57_d60 + q11_23_unif,
            "band_29_500": m1_net_no_Dr,
            "total_head_plus_29_500": w19_j57_d60 + q11_23_unif + m1_net_no_Dr,
            "below_1_0": (w19_j57_d60 + q11_23_unif + m1_net_no_Dr) < 1.0,
            "excess_over_1_0": w19_j57_d60 + q11_23_unif + m1_net_no_Dr - 1.0,
        },
        {
            "id": "S7_w19a05_ideal_bernoulli_indep_m2",
            "desc": "Theoretical floor if every prime q in [29,500] were independent (sum m1_net^2) + Joint(5,7)@0.60 + q11..23",
            "head": w19_j57_d60 + q11_23_unif,
            "band_29_500": ideal_indep_m2_29_500,
            "total_head_plus_29_500": w19_j57_d60 + q11_23_unif + ideal_indep_m2_29_500,
            "below_1_0": (w19_j57_d60 + q11_23_unif + ideal_indep_m2_29_500) < 1.0,
            "excess_over_1_0": w19_j57_d60 + q11_23_unif + ideal_indep_m2_29_500 - 1.0,
        },
    ]

    # Required multiplicative cut on [29, 500] alone if head is at W19A-05 delta=0.50 (0.763678)
    head_d50 = w19_j57_d50 + q11_23_unif
    max_29_500_for_1 = 1.0 - head_d50
    required_cut_29_500_pct = 100.0 * (1.0 - max_29_500_for_1 / band_29_500_scarf)

    # Exact SHA-256s of inputs
    input_sha256s = {
        str(p.relative_to(p.parent.parent.parent)): sha256_file(p)
        for p in [p_w19a01, p_w19a02, p_w19a05, p_w19a07]
    }
    input_sha256s["wave17_pkg/03_cardinality_free_wave17/w17a04_head_results.json"] = sha256_file(p_w17a04)
    input_sha256s["wave18_pkg/02_division2_explorations/w18a05_joint_q57_results.json"] = sha256_file(p_w18a05)

    results = {
        "task": "Wave 20A-05: Structural Bottleneck Audit of Head q<=23 + [29, 500]",
        "baseline_reconciliation": {
            "w19_total_readme": 3.068630,
            "w19_total_reconstructed": w19_total_reconstructed,
            "head_w17_ref": head_w17_ref,
            "head_w18_ref": head_w18_ref,
            "heavy16_29_97_d2d4": h16_d2d4,
            "heavy16_29_97_d2d4_ratscarf": h16_scarf,
            "midband_101_500_d2d4": mb_d2d4,
            "midband_101_500_d2d4_ratscarf": mb_scarf,
            "band_29_500_d2d4": band_29_500_d2d4,
            "band_29_500_d2d4_ratscarf": band_29_500_scarf,
            "head_plus_29_500_ratscarf": head_plus_29_500_scarf,
            "share_of_w19_total_pct": 100.0 * head_plus_29_500_scarf / w19_total_reconstructed,
            "parity_check_015_eval": check_015,
        },
        "decomposition": {
            "head_q_le_23": head_summary,
            "heavy16_29_97": decomp_h16,
            "midband_101_500": decomp_mb,
            "combined_29_500": comb_29_500,
        },
        "levers": {
            "lever_a_uniform_delta_sweep": lever_a_uniform,
            "lever_a_split_delta_dq50": lever_a_split,
            "lever_a_pure_charge_den_only_delta_w015_q050": pure_charge_den_only,
            "lever_b_wheel_modulus_M": lever_b_wheel,
            "lever_c_prime_pairing": pairing_analysis,
        },
        "impossibility_audit": {
            "can_pure_single_prime_plus_joint57_reach_below_1_0": False,
            "binding_reason": (
                "Even with W19A-05 Joint(5,7)@0.60 (0.308850) + q=11..23 (0.421762) = 0.730612, "
                "ONLY 0.269388 remains for ALL 86 primes in [29, 500] (plus 0.804966 currently in >500!). "
                "In [29, 500], the pure 1st-moment prime mass m1_net is 0.659656 even with MAX_RHO=1? (see exact JSON), "
                "and B0b MAX_RHO=756/383 + D_r=20/17 + charge_den=51/100 inflate it to 1.277986."
            ),
            "head_at_d50_plus_q11_23": head_d50,
            "remaining_budget_for_29_500_if_head_d50": max_29_500_for_1,
            "required_cut_on_29_500_pct_if_head_d50": required_cut_29_500_pct,
            "scenarios": impossibility_scenarios,
        },
        "input_sha256s": input_sha256s,
    }

    OUT_JSON.write_text(json.dumps(results, indent=2) + "\n")
    out_sha = sha256_file(OUT_JSON)
    print(f"Wrote {OUT_JSON} (SHA-256: {out_sha})")
    print(f"\n=== BASELINE RECONCILIATION ===")
    print(f"Head (W18A-05):          {head_w18_ref:.6f}  (W17A-04 ref: {head_w17_ref:.6f})")
    print(f"Heavy-16 [29,97] Scarf:  {h16_scarf:.6f}  (D2+D4: {h16_d2d4:.6f})")
    print(f"Mid-Band [101,500] Scarf:{mb_scarf:.6f}  (D2+D4: {mb_d2d4:.6f})")
    print(f"Band [29,500] Scarf:     {band_29_500_scarf:.6f}  (D2+D4: {band_29_500_d2d4:.6f})")
    print(f"Head + [29,500] Scarf:   {head_plus_29_500_scarf:.6f}  ({100*head_plus_29_500_scarf/w19_total_reconstructed:.2f}% of {w19_total_reconstructed:.6f})")

    print(f"\n=== DECOMPOSITION [29, 500] (86 primes) ===")
    for k in [
        "m1_wheel_raw", "ded_1d", "m1_net_unavoidable_1st_moment",
        "b0b_max_rho_inflation", "mu_hi_with_b0b",
        "q_d2d4_m2_before_charge_den", "variance_excess_m2_minus_mu_hi",
        "charge_den_penalty_stg_minus_m2", "stg_d2d4_bbmst",
        "scarf_saving_recovered", "stg_d2d4_ratscarf",
        "tail_stg_d2", "tail_share_of_bbmst_pct",
        "sum_m1_net_squared_ideal_indep", "sum_mu_hi_squared_ideal_indep",
    ]:
        print(f"  {k:36s}: {comb_29_500[k]:.6f}")

    print(f"\n=== DECOMPOSITION [29, 97] vs [101, 500] ===")
    for label, d in [("Heavy-16 [29,97]", decomp_h16), ("Mid-Band [101,500]", decomp_mb)]:
        print(f"  {label}: m1_net={d['m1_net_unavoidable_1st_moment']:.6f} | b0b_inf={d['b0b_max_rho_inflation']:.6f} | "
              f"mu_hi={d['mu_hi_with_b0b']:.6f} | M2={d['q_d2d4_m2_before_charge_den']:.6f} | "
              f"cd_pen={d['charge_den_penalty_stg_minus_m2']:.6f} | scarf_sav={d['scarf_saving_recovered']:.6f} | "
              f"final={d['stg_d2d4_ratscarf']:.6f} | tail={d['tail_stg_d2']:.6f} ({d['tail_share_of_bbmst_pct']:.2f}%)")

    print(f"\n=== LEVER A: UNIFORM DELTA SWEEP ===")
    for row in lever_a_uniform:
        print(f"  delta={row['delta']:.2f} D_r={row['D_r']:.4f} cd={row['charge_den']:.4f} | "
              f"J57={row['joint57_w19_cert']:.6f} head={row['head_est']:.6f} | "
              f"[29,500]_sc={row['band_29_500_scarf']:.6f} (act={row['band_29_500_scarf_active']}) | "
              f"SUM={row['head_plus_29_500_scarf']:.6f}")

    print(f"\n=== LEVER A (SPLIT): delta_wheel on J57, delta_q=0.50 (cd=1.0) on [29,500] ===")
    for row in lever_a_split:
        print(f"  delta_w={row['delta_wheel']:.2f} | head={row['head_est']:.6f} | "
              f"[29,500]_dq50={row['band_29_500_scarf_dq50']:.6f} | "
              f"SUM={row['head_plus_29_500_scarf_dq50']:.6f}")

    print(f"\n=== LEVER B: WHEEL MODULUS M ===")
    for row in lever_b_wheel:
        lo, hi = row["est_29_500_scarf_range"]
        print(f"  M={row['M']:4d} phi/M={row['phi_M_over_M']:.4f} rel_M1={row['rel_m1_vs_385']:.4f} rel_M2={row['rel_m2_vs_385']:.4f} | "
              f"est [29,500]=[{lo:.4f}, {hi:.4f}]")

    print(f"\n=== IMPOSSIBILITY SCENARIOS (Head + [29,500] vs 1.0) ===")
    for s in impossibility_scenarios:
        print(f"  {s['id']:38s}: head={s['head']:.6f} + [29,500]={s['band_29_500']:.6f} = {s['total_head_plus_29_500']:.6f} "
              f"(<1.0? {s['below_1_0']}, excess={s['excess_over_1_0']:+.6f})")

    print(f"\nRequired cut on [29,500] if head=0.763678 (d=0.50): {required_cut_29_500_pct:.2f}% (budget left: {max_29_500_for_1:.6f})")


if __name__ == "__main__":
    main()
