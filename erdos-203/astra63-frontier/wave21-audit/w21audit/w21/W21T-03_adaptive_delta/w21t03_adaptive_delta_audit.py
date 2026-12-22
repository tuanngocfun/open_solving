#!/usr/bin/env python3
"""Wave 21T-03 (Goal 3): Non-Uniform Per-Prime delta_q & Weighted BBMST Optimizer.

Analyzes rigorously what happens when delta_q is chosen per-prime or per-band
instead of uniform delta = 3/20 (D_r = 20/17, charge_den = 51/100), enforcing
strict causal B0b/BBMST coupling (no cheating):
  - Raising delta_r increases charge_den(delta_r) = 4*delta_r*(1-delta_r)
    (up to 1.0 at delta_r = 0.50, removing the +96.08% penalty),
    BUT simultaneously inflates D_r = 1 / (1 - delta_r) on ALL downstream
    primes q > r (including the infinite suffix q >= 15,187).
  - Lowering delta_r toward 0 drives D_r -> 1 (removing downstream inflation),
    and for Scarf-active primes, Scarf(mu, M2, delta_r) stays bounded (limits
    to mu), whereas for BBMST-clamped primes it blows up like M2/(4*delta_r).

Three models are kept strictly separated:
  - Model I (INVALID / Diagnostic): Decoupled delta_q = 0.50 with D_r frozen
    at 20/17 (shows why ignoring the B0b feedback creates an illusory win).
  - Model II (RIGOROUS M2-Factorized Causal Coupling, W20A-05 standard):
    L_r^(1)(D_r) = 1 + (D_r - 1)/(r - 1) on mu_q (q > r),
    L_r^(2)(D_r) = 1 + (D_r^2 - 1)/(r - 1) on M2_q (q > r).
  - Model III (CONSERVATIVE Upper-Bound Coupling, W20A-07 standard):
    F_r(D_r) = 1 + D_r * (3r - 1) / (r - 1)^2 applied to downstream mass.

Zero bare asserts. Exact Fractions for baseline reconciliation and key checks.
"""

from __future__ import annotations

from fractions import Fraction as F
import hashlib
import json
import math
from pathlib import Path

S = 10 ** 24
S_SUF = 10 ** 12

W20 = Path("/working_dir/c_f1747e554a7d588a/wave20_pkg")
W19 = Path("/working_dir/c_f1747e554a7d588a/wave19_pkg")
OUT_JSON = Path("/working_dir/c_a8a81e3c7d60664f/w21t03_adaptive_delta_results.json")

DELTA_0 = F(3, 20)
D_0 = F(20, 17)
CD_0 = F(51, 100)  # 4 * (3/20) * (17/20)
DELTA_0_F = 0.15
D_0_F = 20.0 / 17.0
CD_0_F = 0.51


def need(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def ceil_6_frac(fr: F) -> str:
    q = (fr.numerator * 1_000_000 + fr.denominator - 1) // fr.denominator
    return f"{q // 1_000_000}.{q % 1_000_000:06d}"


def L1(r: int, D: float) -> float:
    return 1.0 + (D - 1.0) / (r - 1.0)


def L2(r: int, D: float) -> float:
    return 1.0 + (D * D - 1.0) / (r - 1.0)


def F_w20a07(r: int, D: float) -> float:
    return 1.0 + D * (3.0 * r - 1.0) / ((r - 1.0) * (r - 1.0))


def scarf(mu: float, m2: float, delta: float) -> tuple[float, str]:
    if m2 <= 0.0:
        return 0.0, "ZERO"
    if mu > 0.0 and delta < m2 / (2.0 * mu):
        return (mu - delta * mu * mu / m2) / (1.0 - delta), "SCARF_ACTIVE"
    return m2 / (4.0 * delta * (1.0 - delta)), "BBMST_CLAMP"


def d_scarf_d_delta(mu: float, m2: float, delta: float) -> float:
    """Exact derivative d/d(delta) of Scarf(mu, m2, delta)."""
    if m2 <= 0.0:
        return 0.0
    if mu > 0.0 and delta < m2 / (2.0 * mu):
        # d/dd [ (mu - d*mu^2/m2)/(1-d) ] = (mu - mu^2/m2) / (1-d)^2
        return (mu - (mu * mu) / m2) / ((1.0 - delta) * (1.0 - delta))
    # d/dd [ m2 / (4*d*(1-d)) ] = -m2*(1-2d) / (4*d^2*(1-d)^2)
    return -m2 * (1.0 - 2.0 * delta) / (4.0 * delta * delta * (1.0 - delta) * (1.0 - delta))


def ratio_L1(r: int, delta: float) -> float:
    D = 1.0 / (1.0 - delta)
    return L1(r, D) / L1(r, D_0_F)


def ratio_L2(r: int, delta: float) -> float:
    D = 1.0 / (1.0 - delta)
    return L2(r, D) / L2(r, D_0_F)


def ratio_F(r: int, delta: float) -> float:
    D = 1.0 / (1.0 - delta)
    return F_w20a07(r, D) / F_w20a07(r, D_0_F)


def d_log_ratio_L2(r: int, delta: float) -> float:
    """d/d(delta) ln L2(r, 1/(1-delta))."""
    D = 1.0 / (1.0 - delta)
    # d(D^2)/d(delta) = 2*D^3
    return (2.0 * D * D * D) / ((r - 1.0) + D * D - 1.0)


def d_log_ratio_F(r: int, delta: float) -> float:
    """d/d(delta) ln F_w20a07(r, 1/(1-delta))."""
    D = 1.0 / (1.0 - delta)
    c = (3.0 * r - 1.0) / ((r - 1.0) * (r - 1.0))
    return (c * D * D) / (1.0 + c * D)


def main() -> None:
    paths = {
        "W19A-05": W19 / "W19A-05" / "w19a05_joint_q57_all_offsets_results.json",
        "W20A-01": W20 / "W20A-01_head_q11_23" / "w20a01_head_q11_23_results.json",
        "W20A-02": W20 / "W20A-02_heavy16" / "w20a02_heavy16_d6_scarf_results.json",
        "W20A-03": W20 / "W20A-03_mid_101_250" / "w20a03_midband_101_250_results.json",
        "W20A-04": W20 / "W20A-04_mid_250_500" / "w20a04_midband_250_500_results.json",
        "W19A-03": W19 / "W19A-03" / "w19a03_midband_500_2000_results.json",
        "W19A-04": W19 / "W19A-04" / "w19a04_upper_mid_results.json",
        "W19A-08": W19 / "W19A-08" / "w19a08_deep_suffix_results.json",
    }
    raw = {}
    sha = {}
    for k, p in paths.items():
        raw[k] = json.loads(p.read_text(encoding="utf-8"))
        sha[k] = {"path": str(p), "sha256": sha256_file(p)}

    # --- 1. Exact baseline reconciliation (W20A conservative = 2.839099) ---
    lp57 = raw["W19A-05"]["certified_all_offset_5group_lp"]["table"]
    row57_015 = next(r for r in lp57 if r["delta"] == "3/20")
    q57_S = int(F(row57_015["best_all_offset_cert_exact"]) * S)
    # Check exact fraction for q57
    q57_fr = F(row57_015["best_all_offset_cert_exact"])

    # W20A-01 q=11..23
    q11_23_S = int(raw["W20A-01"]["totals_q11_23"]["d2d4_all_rat_scarf_hi_S"])
    q11_23_fr = F(q11_23_S, S)

    b_29_97_fr = F(int(raw["W20A-02"]["totals"]["w20_scf_unif_hi_S"]), S)
    b_101_250_fr = F(int(raw["W20A-03"]["summary"]["d2d4d6_ratscarf_maxrho_hi_S"]), S)
    b_250_500_fr = F(int(raw["W20A-04"]["summary"]["d2d4_ratscarf_hi_S"]), S)
    b_500_2000_fr = F(int(raw["W19A-03"]["summary"]["sum_stg_pg_dir_hi_S"]), S)
    b_2000_10000_fr = F(int(raw["W19A-04"]["summary_2000_10000"]["final_S"]), S)
    b_10000_15187_fr = F(int(raw["W19A-04"]["summary_10000_15187"]["final_S"]), S)
    b_suffix_fr = F(int(raw["W19A-08"]["cutoffs"]["M=385"]["101"]["cutoff_lt_0_10"]["val_at_q0_ceil_1e12"]), S_SUF)

    total_base_fr = (
        q57_fr + q11_23_fr + b_29_97_fr + b_101_250_fr + b_250_500_fr
        + b_500_2000_fr + b_2000_10000_fr + b_10000_15187_fr + b_suffix_fr
    )
    need(ceil_6_frac(total_base_fr) == "2.839099", f"Baseline mismatch: {ceil_6_frac(total_base_fr)}")

    # --- 2. Build unified prime-by-prime table for all 1,763 primes in [29, 15187) ---
    primes = []

    def add_prime(q: int, band: str, mu: float | None, m2: float, stg_base: float, has_mu: bool) -> None:
        primes.append({
            "q": q,
            "band": band,
            "mu0": mu,
            "m20": m2,
            "stg0": stg_base,
            "has_mu": has_mu,
        })

    # [29, 97] — 16 primes
    for r in raw["W20A-02"]["rows"]:
        add_prime(
            int(r["q"]), "[29,97]",
            int(r["mu_unif_hi_ceil_S"]) / S,
            int(r["q_d2p_d4all_hi_S"]) / S,
            int(r["stg_w20_scf_unif_ceil_S"]) / S,
            True,
        )
    # [101, 250] — 28 primes
    for r in raw["W20A-03"]["rows"]:
        add_prime(
            int(r["q"]), "[101,250]",
            int(r["mu_maxrho_hi_S"]) / S,
            int(r["q_d2d4d6_hi_S"]) / S,
            int(r["stg_d2d4d6_ratscarf_maxrho_hi_S"]) / S,
            True,
        )
    # (250, 500] — 42 primes
    for r in raw["W20A-04"]["rows"]:
        add_prime(
            int(r["q"]), "(250,500]",
            int(r["mu_hi_S"]) / S,
            int(r["q_d2d4_hi_S"]) / S,
            int(r["stg_d2d4_ratscarf_hi_S"]) / S,
            True,
        )
    # (500, 2000] — 208 primes
    for r in raw["W19A-03"]["rows_500_2000"]:
        m2_v = int(r["q_pos_gcd_dir_hi_S"]) / S
        stg_v = int(r["stg_pos_gcd_dir_hi_S"]) / S
        add_prime(int(r["q"]), "(500,2000]", None, m2_v, stg_v, False)
    # (2000, 15187) — 926 + 543 = 1,469 primes
    for r in raw["W19A-04"]["rows_2000_15187"]:
        q = int(r["q"])
        band = "(2000,10000]" if q <= 10000 else "(10000,15187)"
        m2_v = int(r["q_final_hi_S"]) / S
        stg_v = int(r["stg_fin_hi_S"]) / S
        add_prime(q, band, None, m2_v, stg_v, False)

    primes.sort(key=lambda x: x["q"])
    n_primes = len(primes)
    need(n_primes == 1763, f"Expected 1763 primes in [29, 15187), got {n_primes}")
    # Check unique sorted
    qs = [p["q"] for p in primes]
    need(len(set(qs)) == n_primes and qs[0] == 29 and qs[-1] == 15173, "Prime list error")

    # Verify per-band sums match baseline
    head_base = float(q57_fr + q11_23_fr)
    suffix_base = float(b_suffix_fr)
    sum_29_15187 = sum(p["stg0"] for p in primes)
    recon_total = head_base + sum_29_15187 + suffix_base
    need(abs(recon_total - float(total_base_fr)) < 1e-6, f"Recon mismatch: {recon_total} vs {float(total_base_fr)}")

    # Count baseline Scarf-active vs BBMST-clamp primes
    n_scarf_active_015 = 0
    for p in primes:
        if p["has_mu"]:
            _, mode = scarf(p["mu0"], p["m20"], DELTA_0_F)
            if mode == "SCARF_ACTIVE":
                n_scarf_active_015 += 1

    # --- 3. Exact Model I (INVALID diagnostic: delta_q = 0.50 with D_r frozen) ---
    model1_invalid_29_15187 = 0.0
    for p in primes:
        if p["has_mu"]:
            val, _ = scarf(p["mu0"], p["m20"], 0.50)
        else:
            val = p["m20"] / (4.0 * 0.50 * 0.50)
        model1_invalid_29_15187 += val
    model1_invalid_total = head_base + model1_invalid_29_15187 + suffix_base
    model1_saving_illusory = recon_total - model1_invalid_total

    # --- 4. Helper to evaluate ANY delta vector {delta_q} under Model II or Model III ---
    def eval_schedule(deltas: list[float], model: str = "II") -> dict:
        """Strictly causal evaluation: prime r's delta_r inflates ALL q > r and suffix."""
        cum_m1 = 1.0
        cum_m2 = 1.0
        band_sums: dict[str, float] = {}
        tot_mid = 0.0
        n_active = 0
        for p, d in zip(primes, deltas):
            r = p["q"]
            if p["has_mu"]:
                mu_eff = p["mu0"] * cum_m1
                m2_eff = p["m20"] * cum_m2
                c, mode = scarf(mu_eff, m2_eff, d)
                if mode == "SCARF_ACTIVE":
                    n_active += 1
            else:
                m2_eff = p["m20"] * cum_m2
                c = m2_eff / (4.0 * d * (1.0 - d))
            band_sums[p["band"]] = band_sums.get(p["band"], 0.0) + c
            tot_mid += c
            if model == "II":
                cum_m1 *= ratio_L1(r, d)
                cum_m2 *= ratio_L2(r, d)
            elif model == "III":
                f_r = ratio_F(r, d)
                cum_m1 *= f_r
                cum_m2 *= f_r
            else:
                raise ValueError(model)
        suf_eff = suffix_base * cum_m2
        tot = head_base + tot_mid + suf_eff
        return {
            "total": tot,
            "delta_vs_w20a": tot - recon_total,
            "pct_vs_w20a": 100.0 * (tot - recon_total) / recon_total,
            "head_q5_23": head_base,
            "mid_29_15187": tot_mid,
            "suffix_ge_15187": suf_eff,
            "suffix_multiplier": cum_m2,
            "m1_end_multiplier": cum_m1,
            "band_sums": band_sums,
            "scarf_active_in_29_500": n_active,
        }

    # --- 5. First-Order Condition (FOC) at uniform delta = 3/20 ---
    # Compute exact downstream mass T_{>r} for each prime
    tail_after = [0.0] * n_primes
    running = suffix_base
    for i in range(n_primes - 1, -1, -1):
        tail_after[i] = running
        running += primes[i]["stg0"]

    foc_rows = []
    crossover_m2 = None
    crossover_m3 = None
    n_neg_grad_m2 = 0
    n_neg_grad_m3 = 0
    for i, p in enumerate(primes):
        r = p["q"]
        if p["has_mu"]:
            own_grad = d_scarf_d_delta(p["mu0"], p["m20"], DELTA_0_F)
            _, mode = scarf(p["mu0"], p["m20"], DELTA_0_F)
        else:
            own_grad = -p["m20"] * (1.0 - 2.0 * DELTA_0_F) / (
                4.0 * DELTA_0_F * DELTA_0_F * (1.0 - DELTA_0_F) * (1.0 - DELTA_0_F)
            )
            mode = "BBMST_CLAMP"
        # Note: strictly speaking, for Scarf-active primes in [29,500] downstream,
        # the multiplier on mu_q is L1 and on M2_q is L2; using L2*tail_after is exact
        # for BBMST-clamped primes and slightly conservative for Scarf-active primes.
        down_grad_m2 = d_log_ratio_L2(r, DELTA_0_F) * tail_after[i]
        down_grad_m3 = d_log_ratio_F(r, DELTA_0_F) * tail_after[i]
        g2 = own_grad + down_grad_m2
        g3 = own_grad + down_grad_m3
        if g2 < 0.0:
            n_neg_grad_m2 += 1
            if crossover_m2 is None:
                crossover_m2 = r
        if g3 < 0.0:
            n_neg_grad_m3 += 1
            if crossover_m3 is None:
                crossover_m3 = r
        if r in (29, 31, 37, 43, 59, 97, 101, 251, 503, 1009, 2003, 5003, 10007, 15173):
            foc_rows.append({
                "q": r,
                "mode": mode,
                "C_q": p["stg0"],
                "T_after_q": tail_after[i],
                "own_dC_ddelta": own_grad,
                "down_dT_ddelta_M2": down_grad_m2,
                "net_grad_M2": g2,
                "down_dT_ddelta_M3": down_grad_m3,
                "net_grad_M3": g3,
                "direction_M2": "RAISE" if g2 < 0 else "LOWER",
            })

    # --- 6. Test the prompt's direct hypothesis: delta_w=3/20, delta_q=0.50 on q>=29 ---
    uniform_015_eval_m2 = eval_schedule([DELTA_0_F] * n_primes, "II")
    uniform_015_eval_m3 = eval_schedule([DELTA_0_F] * n_primes, "III")
    all_050_eval_m2 = eval_schedule([0.50] * n_primes, "II")
    all_050_eval_m3 = eval_schedule([0.50] * n_primes, "III")

    # Band-by-band test: raise ONLY one band to 0.50 while keeping all others at 3/20
    band_order = ["[29,97]", "[101,250]", "(250,500]", "(500,2000]", "(2000,10000]", "(10000,15187)"]
    single_band_050_tests = []
    for b in band_order:
        ds = [0.50 if p["band"] == b else DELTA_0_F for p in primes]
        ev2 = eval_schedule(ds, "II")
        ev3 = eval_schedule(ds, "III")
        single_band_050_tests.append({
            "band": b,
            "model_II_total": ev2["total"],
            "model_II_delta": ev2["delta_vs_w20a"],
            "model_II_suffix_mult": ev2["suffix_multiplier"],
            "model_III_total": ev3["total"],
            "model_III_delta": ev3["delta_vs_w20a"],
            "model_III_suffix_mult": ev3["suffix_multiplier"],
        })

    # Tail-cutoff sweep: keep q < Q_cut at 3/20, set q >= Q_cut to 0.50
    tail_cutoff_050 = []
    for q_cut in [29, 101, 251, 500, 1000, 2000, 5000, 10000, 12000, 14000, 15000]:
        ds = [0.50 if p["q"] >= q_cut else DELTA_0_F for p in primes]
        ev2 = eval_schedule(ds, "II")
        ev3 = eval_schedule(ds, "III")
        tail_cutoff_050.append({
            "q_cut": q_cut,
            "n_raised": sum(1 for p in primes if p["q"] >= q_cut),
            "model_II_total": ev2["total"],
            "model_II_delta": ev2["delta_vs_w20a"],
            "model_II_suffix_mult": ev2["suffix_multiplier"],
            "model_III_total": ev3["total"],
            "model_III_delta": ev3["delta_vs_w20a"],
        })

    # --- 7. Exact Per-Prime Backward Coordinate Descent Optimizer ---
    # Key mathematical fact: for a fixed downstream suffix (m1_after, m2_after, T_after),
    # prime i's contribution + downstream inflation depends ONLY on delta_i!
    # So a single backward pass computes a near-exact global minimum in O(n_primes * |grid|)!
    # We iterate 3 passes to ensure convergence across Scarf-active transitions.
    GRID = [0.005 * k for k in range(1, 101)]  # 0.005 to 0.500 (100 points)

    def optimize_per_prime(model: str, min_delta: float = 0.005, max_delta: float = 0.50) -> tuple[list[float], dict]:
        deltas = [DELTA_0_F] * n_primes
        # Restrict grid
        g = [x for x in GRID if min_delta <= x <= max_delta]
        for _pass in range(4):
            # Forward compute prefix multipliers (m1_before[i], m2_before[i])
            m1_bef = [1.0] * n_primes
            m2_bef = [1.0] * n_primes
            cm1 = 1.0
            cm2 = 1.0
            for i, p in enumerate(primes):
                m1_bef[i] = cm1
                m2_bef[i] = cm2
                r = p["q"]
                if model == "II":
                    cm1 *= ratio_L1(r, deltas[i])
                    cm2 *= ratio_L2(r, deltas[i])
                else:
                    fr = ratio_F(r, deltas[i])
                    cm1 *= fr
                    cm2 *= fr

            # Backward pass: exact single-coordinate minimization given current prefix & suffix
            # Note: since updating delta_i changes the downstream factor applied to T_after_i,
            # we track the exact tail mass normalized to the *end* of prime i (i.e. BEFORE ratio_i).
            # In Model II, for prime j > i that is BBMST-clamped, cost scales with ratio_L2(r_i, d_i).
            # For exactness on Scarf-active downstream primes, we check total objective when changing d_i
            # using suffix_m2_base = T_after / m2_after (where m2_after = m2_bef[i] * r_i).
            # Wait: let's track exact unnormalized tail mass directly from suffix backwards!
            tail_m2 = suffix_base * (cm2 / (ratio_L2(primes[-1]["q"], deltas[-1]) if model == "II" else ratio_F(primes[-1]["q"], deltas[-1])))
            # Even simpler and exact for all BBMST-clamped downstream primes:
            # Let downstream_at_i be sum_{j>i} C_j(current). Changing delta_i from old_d to new_d
            # multiplies all BBMST-clamped j > i by r(new_d) / r(old_d)!
            downstream = suffix_base * cm2
            # Wait: cm2 already includes r(deltas[-1])! So after i=n-1, downstream before removing i is suffix_base * cm2.
            changed = 0
            for i in range(n_primes - 1, -1, -1):
                p = primes[i]
                r = p["q"]
                old_d = deltas[i]
                old_r2 = ratio_L2(r, old_d) if model == "II" else ratio_F(r, old_d)
                # Remove old_r2 from downstream to get un-multiplied base_down
                base_down = downstream / old_r2
                mu_i = (p["mu0"] * m1_bef[i]) if p["has_mu"] else None
                m2_i = p["m20"] * m2_bef[i]

                best_d = old_d
                best_obj = float("inf")
                for cand in g:
                    if p["has_mu"]:
                        c_i, _ = scarf(mu_i, m2_i, cand)
                    else:
                        c_i = m2_i / (4.0 * cand * (1.0 - cand))
                    r2 = ratio_L2(r, cand) if model == "II" else ratio_F(r, cand)
                    obj = c_i + r2 * base_down
                    if obj < best_obj:
                        best_obj = obj
                        best_d = cand
                deltas[i] = best_d
                new_r2 = ratio_L2(r, best_d) if model == "II" else ratio_F(r, best_d)
                if p["has_mu"]:
                    c_best, _ = scarf(mu_i, m2_i, best_d)
                else:
                    c_best = m2_i / (4.0 * best_d * (1.0 - best_d))
                if abs(best_d - old_d) > 1e-12:
                    changed += 1
                downstream = c_best + new_r2 * base_down
            if changed == 0:
                break
        return deltas, eval_schedule(deltas, model)

    # Optimize under several realistic delta bounds (full [0.005, 0.50], guarded [0.05, 0.50], [0.10, 0.50], raise-only [0.15, 0.50])
    opt_results = {}
    for label, lo, hi in [
        ("raise_only_015_050", 0.15, 0.50),
        ("guarded_010_050", 0.10, 0.50),
        ("guarded_005_050", 0.05, 0.50),
        ("wide_0005_050", 0.005, 0.50),
    ]:
        ds_m2, ev_m2 = optimize_per_prime("II", lo, hi)
        ds_m3, ev_m3 = optimize_per_prime("III", lo, hi)
        # Summarize delta_q distribution by band for Model II
        band_stats_m2 = {}
        for b in band_order:
            vals = [ds_m2[i] for i, p in enumerate(primes) if p["band"] == b]
            band_stats_m2[b] = {
                "n": len(vals),
                "min": min(vals),
                "median": sorted(vals)[len(vals) // 2],
                "max": max(vals),
                "n_raised": sum(1 for v in vals if v > 0.1501),
                "n_lowered": sum(1 for v in vals if v < 0.1499),
            }
        band_stats_m3 = {}
        for b in band_order:
            vals = [ds_m3[i] for i, p in enumerate(primes) if p["band"] == b]
            band_stats_m3[b] = {
                "n": len(vals),
                "min": min(vals),
                "median": sorted(vals)[len(vals) // 2],
                "max": max(vals),
                "n_raised": sum(1 for v in vals if v > 0.1501),
                "n_lowered": sum(1 for v in vals if v < 0.1499),
            }
        opt_results[label] = {
            "bounds": [lo, hi],
            "model_II": {
                **ev_m2,
                "band_delta_stats": band_stats_m2,
                "sample_deltas": {str(primes[i]["q"]): ds_m2[i] for i in range(n_primes) if primes[i]["q"] in (29, 31, 43, 59, 97, 101, 251, 503, 1009, 2003, 5003, 10007, 15173)},
            },
            "model_III": {
                **ev_m3,
                "band_delta_stats": band_stats_m3,
                "sample_deltas": {str(primes[i]["q"]): ds_m3[i] for i in range(n_primes) if primes[i]["q"] in (29, 31, 43, 59, 97, 101, 251, 503, 1009, 2003, 5003, 10007, 15173)},
            },
        }

    # --- 8. Exact per-band uniform delta sweep (one delta shared per band) ---
    # Also test a simple two-tier scheme: delta_1 on [29, q_cut), delta_2 on [q_cut, 15187)
    best_two_tier_m2 = {"total": recon_total}
    for q_cut in [101, 251, 500, 1000, 2000, 5000, 10000]:
        for d1 in [0.05, 0.08, 0.10, 0.12, 0.15]:
            for d2 in [0.15, 0.20, 0.25, 0.30, 0.40, 0.50]:
                ds = [d1 if p["q"] < q_cut else d2 for p in primes]
                ev = eval_schedule(ds, "II")
                if ev["total"] < best_two_tier_m2["total"]:
                    best_two_tier_m2 = {
                        "q_cut": q_cut,
                        "d_low": d1,
                        "d_high": d2,
                        **ev,
                    }

    # Save JSON report
    report = {
        "task": "Wave 21T-03 (Goal 3): Non-Uniform Per-Prime delta_q & Weighted BBMST Optimizer",
        "baseline_w20a": {
            "total_exact_S": str(int(total_base_fr * S)),
            "total_ceil6": ceil_6_frac(total_base_fr),
            "total_f": float(total_base_fr),
            "n_primes_29_15187": n_primes,
            "scarf_active_015_in_29_500": n_scarf_active_015,
            "bands": {
                "q5_7_W19A05": float(q57_fr),
                "q11_23_W20A01": float(q11_23_fr),
                "29_97_W20A02": float(b_29_97_fr),
                "101_250_W20A03": float(b_101_250_fr),
                "250_500_W20A04": float(b_250_500_fr),
                "500_2000_W19A03": float(b_500_2000_fr),
                "2000_10000_W19A04": float(b_2000_10000_fr),
                "10000_15187_W19A04": float(b_10000_15187_fr),
                "suffix_ge_15187_W19A08": float(b_suffix_fr),
            },
        },
        "model_I_invalid_decoupled_delta050": {
            "valid": False,
            "reason": "Freezes D_r = 20/17 on downstream primes q' > q instead of updating D_r = 1/(1-delta_r) = 2.",
            "illusory_total": model1_invalid_total,
            "illusory_saving": model1_saving_illusory,
            "illusory_pct": -100.0 * model1_saving_illusory / recon_total,
        },
        "uniform_050_on_all_q_ge_29": {
            "model_II_M2_factorized": all_050_eval_m2,
            "model_III_W20A07_conservative": all_050_eval_m3,
        },
        "foc_audit_at_uniform_015": {
            "crossover_prime_raise_model_II": crossover_m2,
            "n_primes_wanting_raise_model_II": n_neg_grad_m2,
            "n_primes_wanting_lower_model_II": n_primes - n_neg_grad_m2,
            "crossover_prime_raise_model_III": crossover_m3,
            "n_primes_wanting_raise_model_III": n_neg_grad_m3,
            "sample_rows": foc_rows,
        },
        "single_band_raise_to_050": single_band_050_tests,
        "tail_cutoff_raise_to_050": tail_cutoff_050,
        "per_prime_optimal_schedules": opt_results,
        "best_two_tier_model_II": best_two_tier_m2,
        "input_sha256": sha,
    }

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(report, indent=2), encoding="utf-8")

    # Concise summary stdout
    print(f"=== W21T-03 AUDIT COMPLETE ({n_primes} primes in [29, 15187)) ===")
    print(f"Baseline W20A (uniform delta=3/20): {ceil_6_frac(total_base_fr)} (exact={float(total_base_fr):.6f})")
    print(f"Model I  (INVALID decoupled 0.50):  {model1_invalid_total:.6f} ({model1_invalid_total - recon_total:+.6f}) -- INVALID")
    print(f"All q>=29 raised to 0.50 (Model II): {all_050_eval_m2['total']:.6f} ({all_050_eval_m2['delta_vs_w20a']:+.6f}, suffix_mult={all_050_eval_m2['suffix_multiplier']:.2f}x)")
    print(f"All q>=29 raised to 0.50 (Model III):{all_050_eval_m3['total']:.6f} ({all_050_eval_m3['delta_vs_w20a']:+.6f}, suffix_mult={all_050_eval_m3['suffix_multiplier']:.2f}x)")
    print(f"FOC @ 0.15: Model II raise-crossover q*={crossover_m2} ({n_neg_grad_m2}/{n_primes} want raise), Model III q*={crossover_m3} ({n_neg_grad_m3}/{n_primes} want raise)")
    print("\n--- Single-band raise to 0.50 ---")
    for r in single_band_050_tests:
        print(f"  {r['band']:14s} | M2={r['model_II_total']:.6f} ({r['model_II_delta']:+.6f}, suf*{r['model_II_suffix_mult']:.3f}) | M3={r['model_III_total']:.6f} ({r['model_III_delta']:+.6f})")
    print("\n--- Per-prime backward CD optimizer ---")
    for k, v in opt_results.items():
        m2 = v["model_II"]
        m3 = v["model_III"]
        print(f"  {k:20s} | M2={m2['total']:.6f} ({m2['delta_vs_w20a']:+.6f}, {m2['pct_vs_w20a']:+.2f}%) | M3={m3['total']:.6f} ({m3['delta_vs_w20a']:+.6f}, {m3['pct_vs_w20a']:+.2f}%)")
    print(f"\n--- Best simple 2-tier (Model II) ---")
    print(f"  q_cut={best_two_tier_m2.get('q_cut')} d_low={best_two_tier_m2.get('d_low')} d_high={best_two_tier_m2.get('d_high')} -> {best_two_tier_m2['total']:.6f} ({best_two_tier_m2.get('delta_vs_w20a', 0):+.6f})")
    print(f"\nSaved: {OUT_JSON}")


if __name__ == "__main__":
    main()
