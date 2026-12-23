"""W30-S6: Unified Simultaneous D_q + Mixed-Depth Factorial Theorem Verification.
Pure exact int / fractions.Fraction arithmetic (zero float literals, python3 -B -O safe).
Read-only access to /working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/.
"""
from fractions import Fraction as F
from math import comb, isqrt
from pathlib import Path
import json

DELTA = F(3, 20)
HEAVY16 = [29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]
REF_DIR = Path("/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate")
OUT_DIR = Path("/working_dir/c_2d8918046f6c067a")
S_SCALE = 10**24


def need(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def fdiv(x: F) -> int:
    return x.numerator // x.denominator


def cdiv(x: F) -> int:
    return -(-x.numerator // x.denominator)


def isqrt_floor_frac(x: F) -> int:
    """Exact floor(sqrt(x)) for non-negative Fraction x."""
    need(x >= 0, f"negative sqrt input: {x}")
    if x == 0:
        return 0
    return isqrt(x.numerator // x.denominator)


def h_uncapped(y: F, d: F = DELTA) -> F:
    if y <= d:
        return F(0)
    return (y - d) / (1 - d)


def h_capped(y: F, d: F = DELTA) -> F:
    if y >= 1:
        return F(1)
    return h_uncapped(y, d)


def exact_A_and_B0(q: int, d: F = DELTA):
    """Exact optimal A (shallow) and B0 (deep) for both uncapped and capped h_delta."""
    # A = max_{2 <= s <= q} H(s,0)/binom(s,2)
    a_s = q * d
    k_s = fdiv(a_s) + 1
    need(k_s >= 2, f"delta*q < 1 for q={q}")
    s_star = min(q, max(k_s, fdiv(2 * a_s)))
    A = h_uncapped(F(s_star, q), d) / comb(s_star, 2)
    # Double check exact max over 2..q
    A_chk = max(h_uncapped(F(s, q), d) / comb(s, 2) for s in range(2, q + 1))
    need(A == A_chk, f"A mismatch for q={q}")

    # B0 = max_{2 <= n <= q^2} H(0,n)/binom(n,2)
    q2 = q * q
    a_n = q2 * d
    k_n = fdiv(a_n) + 1
    n_star = min(q2, max(k_n, fdiv(2 * a_n)))
    B0 = h_uncapped(F(n_star, q2), d) / comb(n_star, 2)
    # Verify local neighbors around n_star (and k_n)
    B0_chk = max(
        h_uncapped(F(n, q2), d) / comb(n, 2)
        for n in range(max(2, n_star - 3), min(q2, n_star + 3) + 1)
    )
    need(B0 == B0_chk, f"B0 mismatch for q={q}")
    return A, s_star, B0, n_star


def exact_C0(q: int, A: F, B0: F, d: F = DELTA, capped: bool = True):
    """Exact optimal C0 = max(0, max_{s>=1, n>=1} [H(s,n) - A*C(s,2) - B0*C(n,2)]/(s*n))."""
    q2 = q * q
    h_fn = h_capped if capped else h_uncapped
    best_C0 = F(0)
    best_sn = (0, 0)
    one_m_d = 1 - d
    b_slope = F(1, q2) / one_m_d

    # For s > q, h_capped is 1 and h_uncapped is linear; check s in 1..q first
    # Actually for uncapped, we can check up to S_check = max(q, cdiv(1/(q2*one_m_d*...)))
    s_limit = q
    if not capped:
        # Need to check s where b_slope/n - B0*(n-1)/2 + a_s/n > 0 for some n>=1
        # Wait: at n>=1, H(s,n) - A*C(s,2) <= (s/q - d)/(1-d) - A*s*(s-1)/2 + b_slope*n
        # That's negative once s is large; specifically check s <= q + 2 is already plenty since A*C(s,2) >> s/(q*(1-d))
        s_limit = max(q, cdiv(2 / (q * one_m_d * A)) + 2)

    for s in range(1, s_limit + 1):
        a_s = (F(s, q) - d) / one_m_d - A * comb(s, 2)
        n_act = max(1, fdiv(q2 * d - s * q) + 1)
        n_sat = q2 - s * q
        candidates = {1, n_act}
        if n_sat >= 1:
            candidates.add(n_sat)
            candidates.add(n_sat + 1)
        if capped:
            candidates.add(q2)
        # Critical point of a_s/n + b_slope - B0*(n-1)/2 when a_s < 0 is n = sqrt(-2*a_s / B0)
        if a_s < 0:
            rad = (-2 * a_s) / B0
            nf = isqrt_floor_frac(rad)
            for nc in (nf - 1, nf, nf + 1, nf + 2):
                if nc >= 1:
                    candidates.add(nc)
        for n in candidates:
            if n < 1:
                continue
            if capped and n > q2:
                continue
            y = F(s * q + n, q2)
            val = (h_fn(y, d) - A * comb(s, 2) - B0 * comb(n, 2)) / (s * n)
            if val > best_C0:
                best_C0 = val
                best_sn = (s, n)
    return best_C0, best_sn


def exact_D_geom(q: int, A: F, d: F = DELTA):
    """Exact geometry-only D_q from geometry/PROOF.md."""
    N = cdiv(4 / (q * (1 - d) * A)) + 1
    best = None
    for n in range(2, N + 1):
        for m in range(2, n + 1):
            val = (A * comb(n, 2) - h_uncapped(F(n * q - (m - 1), q * q), d)) / comb(m, 2)
            cand = (val, n, m)
            if best is None or cand < best:
                best = cand
    D, n0, m0 = best
    need(F(0) <= D <= A / 2, f"geom tail gate failed for q={q}")
    return D, n0, m0, N


def exact_D_unified(q: int, A: F, C0: F, B0: F, d: F = DELTA):
    """
    Exact minimum over ALL s >= 2, n >= 0 of:
      R_q(s, n) = [A*C(s,2) + C0*s*n + B0*C(n,2) - h_uncapped((s*q - (s-1) + n)/q^2)] / C(s,2)
    Uses exact concave-quadratic maximizer in n for each s, and exact tail cutoff S_tail.
    """
    q2 = q * q
    one_m_d = 1 - d
    b_slope = F(1, q2) / one_m_d

    need(C0 > 0 and B0 > 0, "C0 and B0 must be positive")
    # For s >= S_zero, b_slope - C0*s <= 0, so F_s(n) is strictly decreasing in n >= 0 => worst n = 0!
    S_zero = max(2, cdiv(b_slope / C0))
    # For s >= S_tail_A, R_q(s, 0) >= A - 2/(q*(1-d)*(s-1)) >= A/2
    S_tail_A = cdiv(4 / (q * one_m_d * A)) + 1
    S_tail = max(S_zero, S_tail_A)

    best = None
    for s in range(2, S_tail + 1):
        cs2 = comb(s, 2)
        # Activation threshold: s*q - (s-1) + n > q2*d
        n_act = max(0, fdiv(q2 * d - s * q + s - 1) + 1)
        # Continuous maximizer of F_s(n) = const + (b_slope - C0*s)*n - B0*n*(n-1)/2
        # F_s'(n) = b_slope - C0*s - B0*(n - 1/2) = 0 => n* = 1/2 + (b_slope - C0*s)/B0
        n_real = F(1, 2) + (b_slope - C0 * s) / B0
        nf = fdiv(n_real)
        candidates = {0, n_act, n_act + 1}
        for nc in (nf - 1, nf, nf + 1, nf + 2):
            if nc >= 0:
                candidates.add(nc)
        # Also test n=0..3 explicitly
        candidates.update((0, 1, 2, 3))
        for n in candidates:
            y = F(s * q - (s - 1) + n, q2)
            rhs = A * cs2 + C0 * s * n + B0 * comb(n, 2)
            lhs = h_uncapped(y, d)
            val = (rhs - lhs) / cs2
            cand = (val, s, n)
            if best is None or cand < best:
                best = cand

    D_uni, s0, n0 = best
    # Verify exact tail bound at s = S_tail, S_tail + 1, S_tail + 50
    for st in (S_tail, S_tail + 1, S_tail + 50):
        need(b_slope - C0 * st <= 0, f"S_zero failed at s={st}")
        lb = A - F(2, 1) / (q * one_m_d * (st - 1))
        need(lb >= A / 2, f"S_tail_A failed at s={st}")
        actual_n0 = (A * comb(st, 2) - h_uncapped(F(st * q - (st - 1), q2), d)) / comb(st, 2)
        need(actual_n0 >= lb >= A / 2, f"actual tail n=0 failed at s={st}")
    return D_uni, s0, n0, S_zero, S_tail


def solve_min_C0_for_target_D(q: int, A: F, D_target: F, B0: F, d: F = DELTA):
    """
    If D_uni < D_geom, compute the exact minimum C0 >= C0_fact such that
    for ALL s >= 2, n >= 0:
        h_uncapped((s*q - (s-1) + n)/q^2) <= (A - D_target)*C(s,2) + C0*s*n + B0*C(n,2)
    AND also verify the X=0 condition (which is automatic since C0 >= C0_fact).
    """
    q2 = q * q
    one_m_d = 1 - d
    C0_fact, _ = exact_C0(q, A, B0, d, capped=False)
    best_C0 = C0_fact
    best_sn = (0, 0)
    # Check if D_target is even feasible at n=0!
    # At n=0, we need D_target <= (A*C(s,2) - h_uncapped((s*q-(s-1))/q^2))/C(s,2)
    # which holds because D_target <= D_geom and D_geom checks m=n=s.
    S_max = cdiv(4 / (q * one_m_d * A)) + 2
    for s in range(2, S_max + 1):
        cs2 = comb(s, 2)
        n_act = max(1, fdiv(q2 * d - s * q + s - 1) + 1)
        a_s_t = (F(s * q - (s - 1), q2) - d) / one_m_d - (A - D_target) * cs2
        candidates = {1, n_act, n_act + 1, q2}
        if a_s_t < 0:
            rad = (-2 * a_s_t) / B0
            nf = isqrt_floor_frac(rad)
            for nc in (nf - 1, nf, nf + 1, nf + 2):
                if nc >= 1:
                    candidates.add(nc)
        for n in candidates:
            y = F(s * q - (s - 1) + n, q2)
            req = (h_uncapped(y, d) - (A - D_target) * cs2 - B0 * comb(n, 2)) / (s * n)
            if req > best_C0:
                best_C0 = req
                best_sn = (s, n)
    return best_C0, best_sn


def verify_exact_grid(q: int, A: F, D_q: F, C0: F, B0: F, S_tail: int, d: F = DELTA):
    """Exact Fraction grid verification over boundary cases, X=0, X=C(s,2), deep fractional rows, and tail."""
    q2 = q * q
    checks = 0
    worst_margin = None
    worst_case = None

    # 1. Integer (s, n) grid: s in 0..S_tail+5, X in {0, 1, comb(s,2)}, n in targeted boundary grid
    s_max = S_tail + 5
    for s in range(0, s_max + 1):
        cs2 = comb(s, 2)
        xs = [0]
        if s >= 2:
            xs.append(cs2)
            if cs2 > 1:
                xs.append(1)
        n_act0 = max(0, fdiv(q2 * d - s * q) + 1)
        n_actX = max(0, fdiv(q2 * d - s * q + s - 1) + 1)
        n_sat = max(0, q2 - s * q)
        ns = {0, 1, 2, 3, 5, 10, n_act0, n_act0 + 1, n_actX, n_actX + 1, n_sat, n_sat + 1, q2, q2 + 10}
        if s >= 1:
            n_real = F(1, 2) + (F(1, q2) / (1 - d) - C0 * s) / B0
            nf = max(0, fdiv(n_real))
            ns.update((nf, nf + 1))
        for X in xs:
            hunter = (s - 1) if X > 0 else 0
            for n in ns:
                y = F(s * q - hunter + n, q2)
                lhs = h_uncapped(y, d)
                rhs = A * cs2 - D_q * X + C0 * s * n + B0 * comb(n, 2)
                need(lhs <= rhs, f"FAIL q={q} s={s} X={X} n={n}: {lhs} > {rhs}")
                margin = rhs - lhs
                if worst_margin is None or margin < worst_margin:
                    worst_margin = margin
                    worst_case = {"s": s, "X": X, "n": n, "r": "0"}
                checks += 1

    # 2. Fractional deep row checks (v_j >= 2: weights q^(1-v_j) = 1/q, 1/q^2, 1/q^3)
    # Test non-grid r = T*q - floor(T*q) in (0, 1)
    test_deep_configs = [
        [F(1, q), F(1, q2)],
        [F(1, q)] * 5 + [F(1, q2)] * 3 + [F(1, q2 * q)],
        [F(1, q)] * 12 + [F(1, q2)] * (q - 1),
        [F(1, q2)] * (q * 2),
        [F(1, q)] * (q // 2) + [F(1, q2)] * (q // 2 + 1),
    ]
    for s in (0, 1, 2, 3, 5, 10, max(2, fdiv(q * d) + 1), max(2, fdiv(2 * q * d))):
        cs2 = comb(s, 2)
        for X in ([0] if s < 2 else [0, cs2]):
            hunter = (s - 1) if X > 0 else 0
            for weights in test_deep_configs:
                T = sum(weights, F(0))
                E2_D = (T * T - sum((w * w for w in weights), F(0))) / 2
                y = F(s, q) - F(hunter, q2) + T / q
                lhs = h_uncapped(y, d)
                rhs = A * cs2 - D_q * X + (C0 * q) * s * T + (B0 * q2) * E2_D
                need(lhs <= rhs, f"FAIL deep q={q} s={s} X={X}: {lhs} > {rhs}")
                checks += 1

    return checks, worst_margin, worst_case


def main():
    fact_ref = json.loads((REF_DIR / "redteam_w28" / "factorial" / "stratified_results.json").read_text())
    fact_by_q = {row["q"]: row for row in fact_ref["results"]}
    repriced_by_q = {row["q"]: row for row in fact_ref["repriced"]}

    print("=== W30-S6: UNIFIED SIMULTANEOUS D_q + MIXED-DEPTH FACTORIAL AUDIT (delta=3/20) ===")
    print(f"{'q':>2s} | {'A':>11s} | {'D_geom':>11s} | {'D_uni':>11s} | {'D_uni/D_g':>9s} | {'s0,n0':>7s} | {'S_z/S_t':>7s} | {'C_u/A':>7s} | {'B/A':>7s}")
    print("-" * 96)

    results = []
    total_checks = 0
    for q in HEAVY16:
        A, s_A, B0, n_B = exact_A_and_B0(q)
        C0_cap, sn_Ccap = exact_C0(q, A, B0, capped=True)
        C0_uncap, sn_Cuncap = exact_C0(q, A, B0, capped=False)
        C_w = q * C0_uncap
        B_w = q * q * B0

        # Exact parity check against redteam_w28/factorial/stratified_results.json
        ref = fact_by_q[q]
        need(A == F(ref["A"]), f"A parity fail q={q}")
        need(C_w == F(ref["C_weighted"]), f"C_weighted parity fail q={q}: {C_w} vs {ref['C_weighted']}")
        need(B_w == F(ref["B_weighted"]), f"B_weighted parity fail q={q}")
        need(C0_cap == C0_uncap, f"C0 capped != uncapped for q={q}: {C0_cap} vs {C0_uncap}")

        D_geom, n0_g, m0_g, N_g = exact_D_geom(q, A)
        D_uni, s0_u, n0_u, S_zero, S_tail = exact_D_unified(q, A, C0_uncap, B0)

        need(F(0) <= D_uni <= A / 2, f"D_uni out of [0, A/2] for q={q}: {D_uni}")
        need(C_w <= A and B_w <= A, f"C_w or B_w > A for q={q}")

        # Verify unified inequality on exact grid
        n_checks, worst_margin, worst_case = verify_exact_grid(q, A, D_uni, C0_uncap, B0, S_tail)
        total_checks += n_checks

        # If D_uni < D_geom, compute minimum C0 needed to preserve D_q = D_geom
        C0_for_Dgeom, sn_trade = solve_min_C0_for_target_D(q, A, D_geom, B0)
        C_for_Dgeom = q * C0_for_Dgeom

        d_ratio_bp = fdiv((D_uni / D_geom) * 10000)
        c_ratio_bp = fdiv((C_w / A) * 10000)
        b_ratio_bp = fdiv((B_w / A) * 10000)
        print(
            f"{q:2d} | {str(A):>11s} | {str(D_geom):>11s} | {str(D_uni):>11s} | "
            f"{d_ratio_bp:5d}/1e4 | {s0_u:2d},{n0_u:2d}  | {S_zero:3d}/{S_tail:3d} | "
            f"{c_ratio_bp:4d}/1e4 | {b_ratio_bp:4d}/1e4"
        )

        rec = {
            "q": q,
            "A": str(A),
            "s_A": s_A,
            "C_mix_weighted": str(C_w),
            "C_mix_over_A": str(C_w / A),
            "C_mix_ratio_bp": c_ratio_bp,
            "B_weighted": str(B_w),
            "B_over_A": str(B_w / A),
            "B_ratio_bp": b_ratio_bp,
            "C0_capped_equals_uncapped": (C0_cap == C0_uncap),
            "C0_maximizer_sn": list(sn_Cuncap),
            "B0_maximizer_n": n_B,
            "D_geom": str(D_geom),
            "D_geom_over_A": str(D_geom / A),
            "D_geom_witness_nm": [n0_g, m0_g],
            "N_geom": N_g,
            "D_uni": str(D_uni),
            "D_uni_over_A": str(D_uni / A),
            "D_uni_over_D_geom": str(D_uni / D_geom),
            "D_uni_over_D_geom_bp": d_ratio_bp,
            "D_uni_witness_sn": [s0_u, n0_u],
            "D_uni_exact_match_D_geom": (D_uni == D_geom),
            "S_zero": S_zero,
            "S_tail": S_tail,
            "tradeoff_keep_D_geom_C_mix": str(C_for_Dgeom),
            "tradeoff_keep_D_geom_C_over_A": str(C_for_Dgeom / A),
            "tradeoff_keep_D_geom_witness_sn": list(sn_trade),
            "grid_checks": n_checks,
            "worst_margin": str(worst_margin),
            "worst_case": worst_case,
        }
        if q in repriced_by_q:
            rep = repriced_by_q[q]
            V = int(rep["max_v"])
            E = int(rep["off_excess_S"])
            old_U = int(rep["old_upper_S"])
            # Factorial-only lambda (saved_S includes the common q^2/2 rescaling)
            lam_fact = min((A - C_w) / (V - 1), (A - B_w) / (V * V - 1))
            need(lam_fact == F(rep["discount"]), f"discount mismatch q={q}: {lam_fact} vs {rep['discount']}")
            saved_fact_S = fdiv(lam_fact * E * F(q * q, 2))
            need(abs(saved_fact_S - int(rep["saved_S"])) <= 1, f"fact repriced mismatch q={q}: {saved_fact_S} vs {rep['saved_S']}")
            # Tradeoff (D_q = D_geom) lambda
            lam_trade = min((A - C_for_Dgeom) / (V - 1), (A - B_w) / (V * V - 1))
            saved_trade_S = fdiv(lam_trade * E * F(q * q, 2))
            rec["repricing_q43_97"] = {
                "max_v": V,
                "off_excess_S": str(E),
                "old_upper_S": str(old_U),
                "lambda_fact_alone": str(lam_fact),
                "saved_fact_S": str(saved_fact_S),
                "lambda_uni_keep_D_geom": str(lam_trade),
                "saved_uni_fact_part_keep_D_geom_S": str(saved_trade_S),
            }
        results.append(rec)

    print(f"\nTOTAL EXACT GRID & DEEP CHECKS PASSED: {total_checks}")
    eq_count = sum(1 for r in results if r["D_uni_exact_match_D_geom"])
    print(f"STAGES WHERE D_uni == D_geom EXACTLY: {eq_count}/16")
    for r in results:
        if not r["D_uni_exact_match_D_geom"]:
            print(
                f"  q={r['q']}: D_uni={r['D_uni']} < D_geom={r['D_geom']} "
                f"(witness s={r['D_uni_witness_sn'][0]}, n={r['D_uni_witness_sn'][1]}), "
                f"keep D_geom => C_mix/A={fdiv(F(r['tradeoff_keep_D_geom_C_over_A'])*10000)}/1e4"
            )

    # Summarize q=43..97 repricing comparison (factorial-only part)
    sum_fact_S = sum(int(r["repricing_q43_97"]["saved_fact_S"]) for r in results if "repricing_q43_97" in r)
    sum_trade_S = sum(int(r["repricing_q43_97"]["saved_uni_fact_part_keep_D_geom_S"]) for r in results if "repricing_q43_97" in r)
    print(f"\nQ=43..97 FACTORIAL-PART REPRICING (S=10^24):")
    print(f"  factorial/ alone (D_q=0):           saved_S = {sum_fact_S}")
    print(f"  unified (D_q=D_geom, C_mix tuned):  saved_S = {sum_trade_S}")

    out = {
        "delta": str(DELTA),
        "heavy16_count": len(results),
        "total_exact_checks": total_checks,
        "stages_D_uni_eq_D_geom": eq_count,
        "q43_97_fact_alone_saved_S": str(sum_fact_S),
        "q43_97_uni_keep_D_geom_fact_part_saved_S": str(sum_trade_S),
        "results": results,
    }
    out_path = OUT_DIR / "w30_s6_unified_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved: {out_path}")


if __name__ == "__main__":
    main()
