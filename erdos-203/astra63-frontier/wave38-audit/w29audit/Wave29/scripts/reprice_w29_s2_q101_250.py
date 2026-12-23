#!/usr/bin/env python3
"""W29-S2: Exact pure-integer (S=10^24, zero-float, python3 -O safe) reprice of q in [101, 250].

Audits all 28 primes in [101, 250]:
- W27B-01/02/03 (21 primes: 101..199, incl. 157 & 167 at DMAX=2000):
  Uses TRUE row-support B0/B1 split (`w21.compute_pos_gcd_modelb_lo` +
  `w21.compute_cross_c1c2_hi_S`), NO `h_57_joint`, WITH invalid DP1 (`D_prior_SxS=1`).
  Restores exact Model B prior caps (`off_mb_hi`) -> EXACT_REPAIRED.
- W27B-04 (7 primes: 211..241) and W28C-01 retry (157, 167 at DMAX=5000):
  Uses DEFECTIVE `w22c.compute_pos_gcd_correction_lo_fast_modelb` (`h_57_joint` gcd
  convolution) AND invalid DP1, without exporting `off_mb_hi`.
  For W27B-04 (211..241): computes rigorous conservative upper bound via BOTH
  exact 17/20 scaling and independent `cross_upper` disjoint-5/7 excess bound
  on the full 30M bad population, takes the tighter valid lower bound on true K
  bad-row correction, and restores Model B prior caps (NO DP1) using safe
  no-diagonal / drop-diagonal bounds -> CONSERVATIVE_UPPER.
  For 157 & 167: compares W27B-02 EXACT_REPAIRED vs W28C-01 CONSERVATIVE_UPPER.
"""
import ast
import json
from fractions import Fraction as F
from functools import lru_cache
from math import gcd
from pathlib import Path
from time import perf_counter

S = 10 ** 24
D_PRIOR = F(20, 17)
M_WHEEL = 385
CUTOFF_30M = 30_000_000

REF = Path("/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate")
OUT_JSON = Path("/working_dir/c_8409c4bddd1bb881/reprice_w29_s2_q101_250_results.json")

MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def ceil_frac(x):
    return -((-x.numerator) // x.denominator)


def ceil_S_frac(x):
    return -((-(x.numerator * S)) // x.denominator)


def val_S(x):
    if isinstance(x, dict):
        return int(x["exact_S"])
    return int(x)


def C2_exact(q):
    a = F(3 * q, 20)
    n = max(int(a) + 1, int(2 * a))
    return (n - a) / (q * F(17, 20) * F(n * (n - 1), 2))


def fmt_dec_S(n_S, digits=12):
    neg = n_S < 0
    v = -n_S if neg else n_S
    scale = 10 ** digits
    scaled = (v * scale + (S // 2)) // S
    ip = scaled // scale
    fp = scaled % scale
    return f"{'-' if neg else ''}{ip}.{fp:0{digits}d}"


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


def primes_upto(n):
    sieve = [True] * (n + 1)
    sieve[0] = False
    if n >= 1:
        sieve[1] = False
    i = 2
    while i * i <= n:
        if sieve[i]:
            j = i * i
            while j <= n:
                sieve[j] = False
                j += i
        i += 1
    return [i for i in range(2, n + 1) if sieve[i]]


def branches(a, b):
    out = []
    if a >= 1 and not (a >= 3 and b >= 1):
        out.append(1)
    if (a >= 2 and b >= 1) or (a == 0 and b == 0):
        out.append(2)
    return out


def branches_count(a, b):
    return (1 if (a >= 1 and not (a >= 3 and b >= 1)) else 0) + (
        1 if ((a >= 2 and b >= 1) or (a == 0 and b == 0)) else 0
    )


def load_rho_map():
    w24 = json.loads((REF / "wave24_bundle/w24a01_verify_ab_rho_101_250_results.json").read_text())
    rho = {}
    for b in w24["rho_table_audit"]["buckets"]:
        rho[(int(b["A"]), int(b["B"]))] = F(b["rho_exact"])
    require(len(rho) == 15, f"expected 15 rho buckets, got {len(rho)}")
    return rho


def compute_cross_upper_30m(q, cutoff, rho_map):
    """Exact certified upward bound on ALL disjoint 5-only x 7-only excess pairs
    touching any known bad row with e = q * e0 <= cutoff (e0 is q-smooth).
    Follows redteam_w28/joint_law/cross_upper.py exactly with pure integers/Fractions.
    """
    t0 = perf_counter()
    prior_ps = tuple(primes_upto(q))
    # Indices: 2, 3, 5, 7, then 11..q-1, then q (extra exponent vq_extra >= 0, total vq = 1 + vq_extra)
    require(prior_ps[:4] == (2, 3, 5, 7) and prior_ps[-1] == q, "unexpected prime list")
    odd_ge11 = prior_ps[4:-1]
    max_e0 = cutoff // q

    def g_ab(A, B):
        return rho_map[(A if A < 4 else 4, B if B < 2 else 2)] / ((1 << A) * (3 ** B))

    @lru_cache(None)
    def base_sum(A, B):
        a0 = A if A >= 4 else 4
        b0 = B if B >= 2 else 2
        out = F(0)
        for a in range(a0 + 2):
            aw = 2 if a == a0 + 1 else 1
            for b in range(b0 + 2):
                bw = F(3, 2) if b == b0 + 1 else 1
                bc = branches_count(a, b)
                if bc:
                    out += aw * bw * bc * g_ab(A if A >= a else a, B if B >= b else b)
        return out

    # Precompute per-prime partner factors for odd r in [11, q-1]
    # k = 0 -> 1 + D / (r - 1); k >= 1 -> 1 + k + 1 / (r - 1)
    r_fac_k0 = [1 + D_PRIOR / (r - 1) for r in odd_ge11]
    base_mass_ge11 = F(1)
    for f0 in r_fac_k0:
        base_mass_ge11 *= f0

    n_gen = 0
    n_adm = 0
    n_bad = 0
    n_bad_disjoint57 = 0
    upper_exc = F(0)

    def dfs_fast(idx, cur_e0, fac_list):
        nonlocal n_gen, n_adm, n_bad, n_bad_disjoint57, upper_exc
        limit = max_e0 // cur_e0
        j = idx
        n_p = len(prior_ps)
        e = cur_e0 * q
        a = 0
        b = 0
        v5 = 0
        v7 = 0
        vq_extra = 0
        ge11_count = 0
        for r, k in fac_list:
            if r == 2:
                a = k
            elif r == 3:
                b = k
            elif r == 5:
                v5 = k
            elif r == 7:
                v7 = k
            elif r == q:
                vq_extra = k
            else:
                ge11_count += 1
        bs = branches(a, b)
        if bs:
            n_gen += len(bs)
            all_fac = [(r, k) for r, k in fac_list if r != q] + [(q, 1 + vq_extra)]
            k_bad = 0
            for i in bs:
                p = i * e + 1
                if gcd(p, M_WHEEL) != 1:
                    continue
                n_adm += 1
                bad = False
                if not is_prime_det(p):
                    bad = True
                elif pow(2, e, p) != 1 or pow(3, e, p) != 1:
                    bad = True
                elif any(pow(2, e // r, p) == 1 and pow(3, e // r, p) == 1 for r, _ in all_fac):
                    bad = True
                if bad:
                    k_bad += 1
            n_bad += k_bad
            if k_bad and ((v5 > 0) ^ (v7 > 0)):
                n_bad_disjoint57 += k_bad
                u_odd = e // ((1 << a) * (3 ** b))
                weight = F(k_bad, u_odd) * (D_PRIOR ** ge11_count)
                # Partner has v_q >= 1; bad row has v_q = 1 + vq_extra.
                # sum_{v >= 1} q^{v_q - max(v_q, v)} = v_q + 1/(q - 1).
                q_partner = F(1 + vq_extra) + F(1, q - 1)
                # Note: 1/u_odd already has q^{-v_q}, so multiply by q_partner / q?
                # Wait: for vq=1: sum_{v>=1} q^{-max(1,v)} = 1/q * (1 + 1/(q-1)) = 1/(q-1).
                # Since weight has 1/u_odd (which has 1/q^vq), we need sum_{v>=1} q^{vq - max(vq, v)}
                # = (vq - 1 + 1) + 1/(q-1) = vq + 1/(q-1)... WAIT: check vq=1!
                # At vq=1, partner has v=1 (gives q^-1), v>=2 (gives q^-2 + ... = 1/(q(q-1))).
                # Total = 1/q * (1 + 1/(q-1)) = 1/(q-1)!
                # So sum_{v>=1} q^{1 - max(1,v)} = 1 + 1/(q-1) = q/(q-1).
                # Dividing by q gives 1/(q-1).
                # At vq=2: v=1 gives q^-2, v=2 gives q^-2, v>=3 gives 1/(q^2(q-1)).
                # Dividing out q^-2 gives 2 + 1/(q-1)!
                # Wait: at vq=1, v=0 is NOT allowed for partner! So sum_{v>=1} q^{1 - max(1,v)} = 1 + 1/(q-1) = q/(q-1),
                # which relative to 1/q (from bad row) is (q/(q-1)) * 1 = q/(q-1) -- wait, NO:
                # 1/u_odd has q^-1, and partner contributes q^-max(1,v) * q^min(1,v) = q^0 / q^v * q^1!
                # At vq=1: 1/u_odd * (1 + 1/(q-1)) = q^-1 * q/(q-1) = 1/(q-1)!
                # At vq=2: 1/u_odd * (2 + 1/(q-1))!
                mass = base_mass_ge11 * F(1, 6 if v5 > 0 else 4) * q_partner
                for r, k in fac_list:
                    if r >= 11 and r != q:
                        mass *= (1 + k + F(1, r - 1)) / (1 + D_PRIOR / (r - 1))
                upper_exc += 2 * D_PRIOR * (D_PRIOR - 1) * weight * mass * base_sum(a, b)

        while j < n_p:
            p = prior_ps[j]
            if p > limit:
                break
            pk = p
            k = 1
            while pk <= limit:
                fac_list.append((p, k))
                dfs_fast(j + 1, cur_e0 * pk, fac_list)
                fac_list.pop()
                pk *= p
                k += 1
            j += 1

    dfs_fast(0, 1, [])
    elapsed_ms = int((perf_counter() - t0) * 1000)
    return {
        "n_gen": n_gen,
        "n_adm": n_adm,
        "n_bad": n_bad,
        "n_bad_disjoint57": n_bad_disjoint57,
        "upper_exc_ceil_S": ceil_S_frac(upper_exc),
        "elapsed_ms": elapsed_ms,
    }


def verify_zero_floats(py_path):
    tree = ast.parse(Path(py_path).read_text())
    bad = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            bad.append((node.lineno, node.value))
    require(not bad, f"float literals found in {py_path}: {bad}")


def main():
    verify_zero_floats(__file__)
    rho_map = load_rho_map()

    fb = json.loads((REF / "redteam_w28/dp1/fallback.json").read_text())
    fb_by_q = {r["q"]: r for r in fb["rows"] if 101 <= r["q"] <= 250}
    require(len(fb_by_q) == 28, f"expected 28 primes in fallback.json, got {len(fb_by_q)}")

    w24 = json.loads((REF / "wave24_bundle/w24a01_verify_ab_rho_101_250_results.json").read_text())
    w24_by_q = {r["q"]: r for r in w24["rows"]}

    # Load W27B-01/02/03 (true row-support B0/B1 split!)
    w27_true = {}
    for fname in (
        "w27b01_q101_131_modelb_30m_results.json",
        "w27b02_q137_167_modelb_30m_results.json",
        "w27b03_q173_199_modelb_30m_results.json",
    ):
        j = json.loads((REF / "wave27_bundle" / fname).read_text())
        for r in j["rows"]:
            w27_true[r["q"]] = (fname, r)

    # Load W27B-04 and W28C-01 (defective h_57_joint!)
    w27b04_j = json.loads((REF / "wave27_bundle/w27b04_q211_241_modelb_30m_results.json").read_text())
    w27b04_by_q = {r["q"]: r for r in w27b04_j["rows"]}

    w28c01_j = json.loads(
        (REF / "wave28_bundle/w28c01_q157_167_retry_and_q251_293_modelb_30m_results.json").read_text()
    )
    w28c01_by_q = {r["q"]: r for r in w28c01_j["rows"] if r["q"] in (157, 167)}

    results = []
    tot_w28_reported_S = 0
    tot_fb_safe_S = 0
    tot_reprice_S = 0
    tot_w24_S = 0

    print("=== W29-S2 q=101..250 ROW-SUPPORT + NO-DP1 REPRICE (S=10^24) ===")
    for q in sorted(fb_by_q.keys()):
        fb_row = fb_by_q[q]
        w24_S = int(w24_by_q[q]["stg_exact_ab_hi_S"])
        w28_rep_S = int(fb_row["dp1_row"])
        fb_safe_S = int(fb_row["chosen_safe"])
        c2 = C2_exact(q)
        half_q2 = F(q * q, 2)

        def charge_S(m2_S):
            return ceil_S_frac(c2 * half_q2 * F(m2_S, S))

        if q in w27_true:
            src_name, r = w27_true[q]
            d = r["m2_decomposition"]
            qw_mb_hi_S = val_S(d["qw_mb_hi"])
            corr_c1_lo_S = val_S(d["corr_c1_lo"])
            corr_c2_lo_S = val_S(d["corr_c2_lo"])
            cross_hi_S = val_S(d["cross_c1c2_hi"])
            corr_pg_lo_S = val_S(d["corr_pg_lo"])
            q_pg_hi_S = val_S(d["q_pg_hi_pre_sxs"])
            comb_mb_save_S = val_S(d["comb_mb_all_save_lo"])
            diag_gen_mb_lo_S = val_S(d["diag_gen_mb_lo"])
            off_gen_mb_lo_S = val_S(d["off_gen_mb_lo"])
            off_mb_hi_S = val_S(d["off_mb_hi"])
            tail_rem_S = val_S(d["tail_rem_e_gt_cutoff_plus_d2rem"])

            # Verify exact decomposition identities!
            require(corr_c1_lo_S + corr_c2_lo_S - cross_hi_S == corr_pg_lo_S, f"q={q}: C1/C2 mismatch")
            require(qw_mb_hi_S - corr_pg_lo_S == q_pg_hi_S, f"q={q}: q_pg_hi mismatch")
            require(
                q_pg_hi_S - diag_gen_mb_lo_S - off_gen_mb_lo_S == tail_rem_S,
                f"q={q}: tail_rem mismatch",
            )

            m2_mb_full_diag_S = tail_rem_S + off_mb_hi_S
            m2_mb_nodiag_S = q_pg_hi_S - comb_mb_save_S
            m2_best_S = min(m2_mb_full_diag_S, m2_mb_nodiag_S)
            reprice_S = charge_S(m2_best_S)
            if q not in w28c01_by_q:
                require(reprice_S == fb_safe_S or (m2_mb_nodiag_S < m2_mb_full_diag_S), f"q={q}: mismatch vs fallback")
            tag = "EXACT_REPAIRED"
            kernel_note = f"{src_name}: TRUE row-support B0/B1 (w21 C1/C2-cross); restored MB off_mb_hi (no DP1)"

            extra = {
                "corr_c1_lo_S": str(corr_c1_lo_S),
                "corr_c2_lo_S": str(corr_c2_lo_S),
                "cross_c1c2_hi_S": str(cross_hi_S),
                "corr_pg_lo_S": str(corr_pg_lo_S),
                "m2_mb_full_diag_S": str(m2_mb_full_diag_S),
                "m2_mb_nodiag_S": str(m2_mb_nodiag_S),
            }
            if q in w28c01_by_q:
                r28 = w28c01_by_q[q]
                d28 = r28["m2_decomposition"]
                qw28 = int(d28["qw_mb_hi_S"])
                corr28 = int(d28["corr_pg_30M_lo_S"])
                corr28_scale = (17 * corr28) // 20
                cu = compute_cross_upper_30m(q, CUTOFF_30M, rho_map)
                st28 = r28["stats_30M"]
                require(cu["n_gen"] == st28["n_gen"], f"q={q} n_gen mismatch {cu['n_gen']} vs {st28['n_gen']}")
                require(cu["n_adm"] == st28["n_adm"], f"q={q} n_adm mismatch {cu['n_adm']} vs {st28['n_adm']}")
                require(cu["n_bad"] == st28["n_bad"], f"q={q} n_bad mismatch {cu['n_bad']} vs {st28['n_bad']}")
                corr28_cu = max(0, corr28 - cu["upper_exc_ceil_S"])
                corr28_best = max(corr28_scale, corr28_cu)
                q_pg28_hi = qw28 - corr28_best
                m2_28_safe = min(q_pg28_hi - int(d28["comb_mb_all_save_lo_S"]), q_pg28_hi - int(d28["diag_gen_mb_lo_S"]))
                w28_cons_S = charge_S(m2_28_safe)
                extra["w28c01_dmax5000_check"] = {
                    "w28c01_dp1_reported_S": str(r28["new_Ip_S"]),
                    "corr_pg_30M_lo_S": str(corr28),
                    "corr_scale_17_20_lo_S": str(corr28_scale),
                    "cross_upper_exc_S": str(cu["upper_exc_ceil_S"]),
                    "corr_cross_upper_lo_S": str(corr28_cu),
                    "w28c01_cons_upper_S": str(w28_cons_S),
                    "chosen_source": "W27B-02_EXACT_REPAIRED" if reprice_S <= w28_cons_S else "W28C-01_CONSERVATIVE_UPPER",
                    "n_bad_disjoint57": cu["n_bad_disjoint57"],
                    "elapsed_ms": cu["elapsed_ms"],
                }
                if w28_cons_S < reprice_S:
                    reprice_S = w28_cons_S
                    tag = "CONSERVATIVE_UPPER"
                    kernel_note = "w28c01 h57 repaired via cross_upper/17-20 < w27b02"
        else:
            r = w27b04_by_q[q]
            d = r["m2_decomposition"]
            st = r["stats_30M"]
            qw_mb_hi_S = int(d["qw_mb_hi_S"])
            corr_pg_30M_lo_S = int(d["corr_pg_30M_lo_S"])
            q_pg_old_S = int(d["q_pg_hi_pre_sxs_S"])
            comb_mb_save_S = int(d["comb_mb_all_save_lo_S"])
            diag_gen_mb_lo_S = int(d["diag_gen_mb_lo_S"])
            require(qw_mb_hi_S - corr_pg_30M_lo_S == q_pg_old_S, f"q={q}: q_pg_old mismatch")

            corr_scale_lo_S = (17 * corr_pg_30M_lo_S) // 20
            cu = compute_cross_upper_30m(q, CUTOFF_30M, rho_map)
            require(cu["n_gen"] == st["n_gen"], f"q={q} n_gen mismatch {cu['n_gen']} vs {st['n_gen']}")
            require(cu["n_adm"] == st["n_adm"], f"q={q} n_adm mismatch {cu['n_adm']} vs {st['n_adm']}")
            require(cu["n_bad"] == st["n_bad"], f"q={q} n_bad mismatch {cu['n_bad']} vs {st['n_bad']}")
            corr_cu_lo_S = max(0, corr_pg_30M_lo_S - cu["upper_exc_ceil_S"])
            corr_true_lo_S = max(corr_scale_lo_S, corr_cu_lo_S)
            method_used = "cross_upper" if corr_cu_lo_S >= corr_scale_lo_S else "scale_17_20"

            q_pg_true_hi_S = qw_mb_hi_S - corr_true_lo_S
            m2_nodiag_S = q_pg_true_hi_S - comb_mb_save_S
            m2_dropdiag_S = q_pg_true_hi_S - diag_gen_mb_lo_S
            m2_best_S = min(m2_nodiag_S, m2_dropdiag_S)
            reprice_S = charge_S(m2_best_S)
            tag = "CONSERVATIVE_UPPER"
            kernel_note = (
                f"w27b04 h57 defective + DP1; repaired corr via {method_used} "
                f"(census matched n_gen={cu['n_gen']}, n_adm={cu['n_adm']}, n_bad={cu['n_bad']}); "
                f"restored MB (no-diag/drop-diag, no off_mb_hi exported)"
            )
            extra = {
                "corr_pg_30M_lo_S": str(corr_pg_30M_lo_S),
                "corr_scale_17_20_lo_S": str(corr_scale_lo_S),
                "cross_upper_exc_S": str(cu["upper_exc_ceil_S"]),
                "corr_cross_upper_lo_S": str(corr_cu_lo_S),
                "corr_true_lo_S": str(corr_true_lo_S),
                "corr_method_used": method_used,
                "m2_nodiag_S": str(m2_nodiag_S),
                "m2_dropdiag_S": str(m2_dropdiag_S),
                "n_bad_disjoint57": cu["n_bad_disjoint57"],
                "census_match": True,
                "elapsed_ms": cu["elapsed_ms"],
            }

        delta_vs_w28_S = reprice_S - w28_rep_S
        delta_vs_fb_S = reprice_S - fb_safe_S
        tot_w24_S += w24_S
        tot_w28_reported_S += w28_rep_S
        tot_fb_safe_S += fb_safe_S
        tot_reprice_S += reprice_S

        row_out = {
            "q": q,
            "tag": tag,
            "w24_S": str(w24_S),
            "w28_reported_S": str(w28_rep_S),
            "fb_safe_S": str(fb_safe_S),
            "reprice_S": str(reprice_S),
            "reprice_dec12": fmt_dec_S(reprice_S, 12),
            "delta_vs_w28_S": str(delta_vs_w28_S),
            "delta_vs_fb_S": str(delta_vs_fb_S),
            "kernel_note": kernel_note,
            "details": extra,
        }
        results.append(row_out)
        print(
            f"q={q:3d} | {tag:18s} | reprice={reprice_S} ({fmt_dec_S(reprice_S, 12)}) | "
            f"d_w28={delta_vs_w28_S:+d} | d_fb={delta_vs_fb_S:+d}"
        )

    summary = {
        "band": "q in [101, 250]",
        "n_primes": len(results),
        "n_exact_repaired": sum(1 for r in results if r["tag"] == "EXACT_REPAIRED"),
        "n_conservative_upper": sum(1 for r in results if r["tag"] == "CONSERVATIVE_UPPER"),
        "n_conditional": sum(1 for r in results if r["tag"] == "CONDITIONAL"),
        "scale_S": str(S),
        "sum_w24_S": str(tot_w24_S),
        "sum_w28_reported_S": str(tot_w28_reported_S),
        "sum_fb_safe_S": str(tot_fb_safe_S),
        "sum_reprice_S": str(tot_reprice_S),
        "sum_reprice_dec12": fmt_dec_S(tot_reprice_S, 12),
        "delta_vs_w28_S": str(tot_reprice_S - tot_w28_reported_S),
        "delta_vs_w28_dec12": fmt_dec_S(tot_reprice_S - tot_w28_reported_S, 12),
        "delta_vs_fb_S": str(tot_reprice_S - tot_fb_safe_S),
        "delta_vs_fb_dec12": fmt_dec_S(tot_reprice_S - tot_fb_safe_S, 12),
    }

    print("\n=== SUMMARY ===")
    for k, v in summary.items():
        print(f"  {k}: {v}")

    OUT_JSON.write_text(json.dumps({"summary": summary, "rows": results}, indent=2) + "\n")
    print(f"\nSaved: {OUT_JSON}")


if __name__ == "__main__":
    main()
