#!/usr/bin/env python3
"""Wave 103 Track 3: Cutoff comparison and Joint Center-Coupled Hybrid Bound verifier.

Portable, zero assert statements, clean under python3 -B and python3 -BO.
"""

import hashlib
import json
import math
import subprocess
import time
from pathlib import Path

WORK_DIR = Path(__file__).resolve().parent
GMP_BIN = WORK_DIR / "w103_hybrid_coupled_gmp"
W102_SUMMARY_PATH = WORK_DIR / "w102_hybrid_obstruction_summary.json"
REF_CUTOFF_PATH = WORK_DIR / "cutoff_comparison.json"

R = 40
T = 50
N = R * T
CORE_CANDS = [5, 7, 11, 13]
Q_CAPS = [25000, 50000, 100000, 200000]
Q_MINS = [100, 500, 1000]


def sha256_int_list(vals):
    return hashlib.sha256(",".join(str(x) for x in vals).encode("ascii")).hexdigest()


def is_prime(n):
    if n < 2:
        return False
    if n < 4:
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        composite = True
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                composite = False
                break
        if composite:
            return False
    return True


def sieve_primes_from_5(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit**0.5) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * ((limit - i * i) // i + 1)
    return [q for q in range(5, limit + 1, 2) if sieve[q]]


def max_weight_box(q, r_dim, t_dim):
    counts = {}
    p2 = 1
    for _ in range(r_dim):
        v = p2
        for _ in range(t_dim):
            counts[v] = counts.get(v, 0) + 1
            v = (v * 3) % q
        p2 = (p2 * 2) % q
    return max(counts.values())


def fibre_max_rem(q, r_dim, t_dim, u_set):
    counts = {}
    p2 = 1
    pos = 0
    for _ in range(r_dim):
        v = p2
        for _ in range(t_dim):
            if pos not in u_set:
                counts[v] = counts.get(v, 0) + 1
            v = (v * 3) % q
            pos += 1
        p2 = (p2 * 2) % q
    return max(counts.values()) if counts else 0


def build_union_set(core_primes, argmax_res, r_dim, t_dim):
    u_set = set()
    for q, target_r in zip(core_primes, argmax_res):
        p2 = 1
        pos = 0
        for _ in range(r_dim):
            v = p2
            for _ in range(t_dim):
                if v == target_r:
                    u_set.add(pos)
                v = (v * 3) % q
                pos += 1
            p2 = (p2 * 2) % q
    return u_set


def run_gmp_fan(core, tail):
    cmd = [str(GMP_BIN), str(R), str(T), str(len(core)), str(len(tail))]
    cmd.extend(str(q) for q in core)
    cmd.extend(str(q) for q in tail)
    out = subprocess.check_output(cmd, text=True)
    return json.loads(out.strip())


def reconstruct_pool(L, all_primes_200k):
    if L <= 100000:
        g = math.gcd(pow(2, L) - 1, pow(3, L) - 1)
        rem = g
        pool = []
        for q in all_primes_200k:
            if rem % q == 0:
                while rem % q == 0:
                    rem //= q
                pool.append(q)
        if rem > 1 and is_prime(rem):
            pool.append(rem)
            rem = 1
        return sorted(set(pool)), (rem == 1)

    pool = [q for q in all_primes_200k if pow(2, L, q) == 1 and pow(3, L, q) == 1]
    for k in range(1, 31):
        q = k * L + 1
        if q > 200000 and is_prime(q) and pow(2, L, q) == 1 and pow(3, L, q) == 1:
            pool.append(q)
    return sorted(set(pool)), False


def main():
    t0 = time.time()
    w102 = json.loads(W102_SUMMARY_PATH.read_text(encoding="utf-8"))
    ref_cutoff = json.loads(REF_CUTOFF_PATH.read_text(encoding="utf-8"))

    all_primes_200k = sieve_primes_from_5(200000)
    print(f"Sieved {len(all_primes_200k)} primes in [5, 200000].")

    t_w = time.time()
    w_cache = {}
    for q in all_primes_200k:
        if q > 100:
            w_cache[q] = max_weight_box(q, R, T)
    print(f"Computed exact w_q(S) for {len(w_cache)} primes in (100, 200000] ({time.time() - t_w:.2f}s).")

    pinned_pools = {}
    base_checks = []
    mod5_checks = []
    base_matches = 0
    mod5_matches = 0

    for entry in w102["periods"]:
        L = entry["L"]
        pool, exact_factored = reconstruct_pool(L, all_primes_200k)
        pool_set = set(pool)
        core = [q for q in CORE_CANDS if q in pool_set]
        tail = [q for q in pool if q not in core]

        pool_match_meta = (
            len(pool) == entry["pool_size"]
            and pool[-1] == entry["pool_primes_max"]
            and pool[:10] == entry["pool_primes_sample_head"]
        )

        fan_res = run_gmp_fan(core, tail)
        reported_B = entry["fan_result"]["B_C"]
        b_match = (fan_res["B_C"] == reported_B)
        if b_match:
            base_matches += 1

        core_no5 = [q for q in core if q != 5]
        fan_no5 = run_gmp_fan(core_no5, tail)
        reported_no5_B = entry["hybrid_mod5"]["case_5_divides_m"]["B_C"]
        no5_match = (fan_no5["B_C"] == reported_no5_B)
        if no5_match:
            mod5_matches += 1

        pinned_pools[L] = {
            "L": L,
            "type": entry["type"],
            "exact_completely_factored": exact_factored,
            "pool_size": len(pool),
            "pool_max": pool[-1],
            "pool_sha256": sha256_int_list(pool),
            "pool_primes": pool,
            "core_primes": core,
            "tail_primes": tail,
            "pool_matches_w102_metadata": pool_match_meta,
            "base_fan": fan_res,
            "mod5_fan": fan_no5,
        }
        base_checks.append({
            "L": L,
            "pool_size": len(pool),
            "pool_max": pool[-1],
            "reported_B": reported_B,
            "gmp_B": fan_res["B_C"],
            "gap": fan_res["gap"],
            "U_at_max": fan_res["U_at_max"],
            "tail_at_max": fan_res["tail_at_max"],
            "assignments": fan_res["assignments"],
            "match": b_match,
        })
        mod5_checks.append({
            "L": L,
            "reported_B_no5": reported_no5_B,
            "gmp_B_no5": fan_no5["B_C"],
            "gap_no5": fan_no5["gap"],
            "assignments": fan_no5["assignments"],
            "match": no5_match,
        })

    print(f"Base match: {base_matches}/7; mod-5 deletion match: {mod5_matches}/7.")

    cutoff_summary = []
    cutoff_details = {}
    failed_200k_cases = []
    aug_50k_matches = 0
    aug_50k_total = 0

    for cap in Q_CAPS:
        k_matches = 0
        wsum_matches = 0
        rows_out = []
        for entry in w102["periods"]:
            L = entry["L"]
            pp = pinned_pools[L]
            pool_set = set(pp["pool_primes"])
            B_base = pp["base_fan"]["B_C"]
            gap = pp["base_fan"]["gap"]

            for q_min in Q_MINS:
                key = str(q_min)
                rep = entry["out_of_pool_K_max"][key]
                rep_K = rep["K_max_worst_case_actual"]
                rep_sum = rep["sum_w_at_K_max"]

                cands = [
                    (w_cache[q], q)
                    for q in w_cache
                    if q_min < q <= cap and q not in pool_set
                ]
                cands.sort(key=lambda x: (-x[0], x[1]))

                cum = 0
                k_max = 0
                for idx, (w, _q) in enumerate(cands, start=1):
                    if cum + w < gap:
                        cum += w
                        k_max = idx
                    else:
                        break

                sum_at_rep_K = sum(w for w, _q in cands[:rep_K])
                k_ok = (k_max == rep_K)
                s_ok = (cum == rep_sum)
                if k_ok:
                    k_matches += 1
                if s_ok:
                    wsum_matches += 1

                row = {
                    "L": L,
                    "q_min": q_min,
                    "q_cap": cap,
                    "gap": gap,
                    "reported_K": rep_K,
                    "reported_sum_w": rep_sum,
                    "actual_K_max": k_max,
                    "actual_sum_at_K_max": cum,
                    "sum_at_reported_K": sum_at_rep_K,
                    "additive_bound_at_reported_K": B_base + sum_at_rep_K,
                    "strict_additive_pass_at_reported_K": (sum_at_rep_K < gap),
                    "K_match": k_ok,
                    "sum_match": s_ok,
                }
                rows_out.append(row)

                if cap == 50000 and rep["verification"] is not None:
                    aug_50k_total += 1
                    q_ext = [q for _w, q in cands[:rep_K]]
                    aug_res = run_gmp_fan(pp["core_primes"], pp["tail_primes"] + q_ext)
                    rep_aug_B = rep["verification"]["exact_B_C_augmented"]
                    if aug_res["B_C"] == rep_aug_B:
                        aug_50k_matches += 1

                if cap == 200000 and sum_at_rep_K >= gap:
                    failed_200k_cases.append((entry, row, cands[:rep_K], cands))

        cutoff_summary.append({
            "cap": cap,
            "K_matches": k_matches,
            "weight_sum_matches": wsum_matches,
            "rows": len(rows_out),
            "additive_failures_at_reported_K": sum(
                1 for r in rows_out if not r["strict_additive_pass_at_reported_K"]
            ),
        })
        cutoff_details[str(cap)] = rows_out
        print(
            f"cap={cap}: K_matches={k_matches}/21, weight_sum_matches={wsum_matches}/21, "
            f"additive_failures_at_rep_K={cutoff_summary[-1]['additive_failures_at_reported_K']}"
        )

    print(f"Augmented replay at q<=50,000: {aug_50k_matches}/{aug_50k_total} exact matches.")

    coupled_results = []
    for _entry, row, ext_pairs, all_cands_200k in failed_200k_cases:
        L = row["L"]
        q_min = row["q_min"]
        rep_K = row["reported_K"]
        pp = pinned_pools[L]
        core = pp["core_primes"]
        base_tail = pp["tail_primes"]
        base_B = pp["base_fan"]["B_C"]
        gap = pp["base_fan"]["gap"]

        q_ext = [q for _w, q in ext_pairs]
        w_ext = [w for w, _q in ext_pairs]
        sum_w_ext = sum(w_ext)
        additive_bound = base_B + sum_w_ext

        coupled_res = run_gmp_fan(core, base_tail + q_ext)
        coupled_B = coupled_res["B_C"]
        coupled_gap = N - coupled_B
        gain = additive_bound - coupled_B
        recovers = (coupled_B < N)

        u_star = build_union_set(core, coupled_res["argmax_res"], R, T)
        base_tail_at_star = sum(fibre_max_rem(p, R, T, u_star) for p in base_tail)
        ext_tail_at_star = sum(fibre_max_rem(q, R, T, u_star) for q in q_ext)
        base_tail_overlap_shift = pp["base_fan"]["tail_at_max"] - base_tail_at_star
        base_U_shift = coupled_res["U_at_max"] - pp["base_fan"]["U_at_max"]
        base_obj_drop = base_B - (coupled_res["U_at_max"] + base_tail_at_star)
        ext_overlap_reduction = sum_w_ext - ext_tail_at_star

        heavy_ext = [(q, w) for w, q in ext_pairs if w >= 2]
        singleton_ext = [(q, w) for w, q in ext_pairs if w == 1]

        lo = 0
        hi = min(len(all_cands_200k), 450)
        while hi < len(all_cands_200k):
            q_try = [q for _w, q in all_cands_200k[:hi]]
            r_try = run_gmp_fan(core, base_tail + q_try)
            if r_try["B_C"] >= N:
                break
            lo = hi
            hi = min(len(all_cands_200k), hi * 2)
        best_k_coupled = lo
        best_res_coupled = None
        while lo <= hi:
            mid = (lo + hi) // 2
            q_try = [q for _w, q in all_cands_200k[:mid]]
            r_try = run_gmp_fan(core, base_tail + q_try)
            if r_try["B_C"] < N:
                best_k_coupled = mid
                best_res_coupled = r_try
                lo = mid + 1
            else:
                hi = mid - 1

        coupled_case = {
            "L": L,
            "q_min": q_min,
            "q_cap": 200000,
            "reported_K": rep_K,
            "n": N,
            "base_B_C": base_B,
            "base_gap": gap,
            "base_U_at_max": pp["base_fan"]["U_at_max"],
            "base_tail_at_max": pp["base_fan"]["tail_at_max"],
            "base_argmax_res": pp["base_fan"]["argmax_res"],
            "Q_ext_size": len(q_ext),
            "Q_ext_primes": q_ext,
            "Q_ext_weights": w_ext,
            "Q_ext_sha256": sha256_int_list(q_ext),
            "Q_ext_heavy_count": len(heavy_ext),
            "Q_ext_singleton_count": len(singleton_ext),
            "sum_w_ext_S": sum_w_ext,
            "additive_upper_bound": additive_bound,
            "additive_gap": N - additive_bound,
            "additive_strict_certified": (additive_bound < N),
            "coupled_B_C": coupled_B,
            "coupled_gap": coupled_gap,
            "coupled_U_at_max": coupled_res["U_at_max"],
            "coupled_tail_at_max": coupled_res["tail_at_max"],
            "coupled_argmax_res": coupled_res["argmax_res"],
            "coupled_assignments": coupled_res["assignments"],
            "coupling_gain_vs_additive": gain,
            "recovers_strict_certification": recovers,
            "decomposition_at_coupled_argmax": {
                "base_U_shift": base_U_shift,
                "base_tail_at_coupled_argmax": base_tail_at_star,
                "base_tail_overlap_shift": base_tail_overlap_shift,
                "base_obj_drop_from_argmax_move": base_obj_drop,
                "ext_tail_at_coupled_argmax": ext_tail_at_star,
                "ext_overlap_reduction": ext_overlap_reduction,
                "identity_check_gain": (base_obj_drop + ext_overlap_reduction == gain),
                "identity_check_coupled_B": (
                    coupled_res["U_at_max"] + base_tail_at_star + ext_tail_at_star == coupled_B
                ),
            },
            "exact_coupled_K_max_at_200k": {
                "K_max_coupled_200k": best_k_coupled,
                "additive_K_max_200k": row["actual_K_max"],
                "K_gain_coupled_vs_additive": best_k_coupled - row["actual_K_max"],
                "B_C_at_K_max_coupled": (
                    best_res_coupled["B_C"] if best_res_coupled is not None else None
                ),
                "gap_at_K_max_coupled": (
                    best_res_coupled["gap"] if best_res_coupled is not None else None
                ),
            },
        }
        coupled_results.append(coupled_case)
        print(
            f"COUPLED L={L} q>{q_min} K={rep_K}: "
            f"add={additive_bound} (gap={N-additive_bound}), "
            f"coupled={coupled_B} (gap={coupled_gap}), "
            f"gain={gain}, recovers={recovers}, "
            f"K_max_add={row['actual_K_max']} -> K_max_coupled={best_k_coupled}"
        )

    ref_match = True
    for r_ref in ref_cutoff:
        found = next((x for x in cutoff_summary if x["cap"] == r_ref["cap"]), None)
        if found is None or (
            found["K_matches"] != r_ref["K_matches"]
            or found["weight_sum_matches"] != r_ref["weight_sum_matches"]
        ):
            ref_match = False

    report = {
        "track": "Wave 103 Track 3: Cutoff-Free Hybrid Obstruction & Non-Additive Coupling",
        "grid_definition": "S = {0,...,39} x {0,...,49}, n = 2000",
        "core_primes_rule": "C = P_L intersect {5, 7, 11, 13}",
        "tie_breaking_policy": "descending w_q(S), then ascending q",
        "toolchain": {
            "cpp_source": str(WORK_DIR / "hybrid_coupled_gmp.cpp"),
            "cpp_binary": str(GMP_BIN),
            "compile_flags": "-std=c++17 -O3 -Wall -Wextra -Wpedantic -Werror -lgmpxx -lgmp",
            "python_script": str(Path(__file__).resolve()),
        },
        "pinned_period_pools": {
            str(L): {
                "L": d["L"],
                "type": d["type"],
                "exact_completely_factored": d["exact_completely_factored"],
                "pool_size": d["pool_size"],
                "pool_max": d["pool_max"],
                "pool_sha256": d["pool_sha256"],
                "pool_matches_w102_metadata": d["pool_matches_w102_metadata"],
                "core_primes": d["core_primes"],
                "tail_size": len(d["tail_primes"]),
                "pool_primes": d["pool_primes"],
            }
            for L, d in pinned_pools.items()
        },
        "base_and_mod5_verification": {
            "base_matches": base_matches,
            "base_total": len(base_checks),
            "mod5_matches": mod5_matches,
            "mod5_total": len(mod5_checks),
            "aug_50k_matches": aug_50k_matches,
            "aug_50k_total": aug_50k_total,
            "base_rows": base_checks,
            "mod5_rows": mod5_checks,
        },
        "cutoff_comparison": {
            "matches_ref_cutoff_comparison_json": ref_match,
            "summary": cutoff_summary,
            "details_by_cap": {
                "50000": cutoff_details["50000"],
                "200000": cutoff_details["200000"],
            },
        },
        "joint_center_coupled_failed_4_at_200k": coupled_results,
        "scope_boundary_finite_vs_cutoff_free": {
            "finite_cutoff_empirical_checks": (
                "All cutoff tables (25k, 50k, 100k, 200k) and the 4 center-coupled recoveries "
                "apply ONLY to the explicitly pinned finite prime lists P_L and Q_ext <= Q_cap. "
                "None of them prove a global cutoff-free bound on arbitrary external primes q > 200,000."
            ),
            "non_additive_coupling_theorem": (
                "For any fixed finite pool P, core C <= P, finite set S of size n, and finite disjoint "
                "external prime set Q_ext: every actual covering using residues r_p (p in P union Q_ext) "
                "satisfies |bigcup_{p in P union Q_ext} A_{p,r_p}| <= B_C^{coupled}(P union Q_ext, S) "
                "<= B_C(P, S) + sum_{q in Q_ext} w_q(S), where "
                "B_C^{coupled}(P union Q_ext, S) = max_{r_C} (|U(r_C)| + sum_{p in (P union Q_ext)\\C} "
                "max_r |A_{p,r} \\ U(r_C)|). Exact fibre-partition shortcut: for every prime p > 3, "
                "max_r |A_{p,r} \\ U| = 0 if U = S, else max(1, max_{r: |A_{p,r}| >= 2} |A_{p,r} \\ U|)."
            ),
            "global_cutoff_free_requirements": (
                "To upgrade from finite Q_cap to a global cutoff-free weight budget on S = 40x50, "
                "one must (1) completely factor all 3,910 canonical difference classes "
                "2^{da} 3^{db} - 1 (or |2^{da} - 3^{db}|) for -39 <= da <= 39, -49 <= db <= 49, "
                "(da, db) != (0, 0) to certify the complete heavy-prime set H(S) = {q > 3 : w_q(S) > 1}, "
                "and (2) separately bound the count |Q_ext| of fresh singleton primes (w_q(S) = 1)."
            ),
        },
        "elapsed_seconds": round(time.time() - t0, 3),
    }

    out_path = WORK_DIR / "track3_hybrid_coupled_report.json"
    out_path.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"Saved {out_path} in {report['elapsed_seconds']}s.")


if __name__ == "__main__":
    main()
