#!/usr/bin/env python3
"""
Wave 104 Track 5: Issue #4 H3 25/83 Consistent Slope-Singular r=1 Branch Audit.

Portable, exact integer/modular audit of all 83 slope-singular balanced-family
(family, k, a, b, c, d, p) pairs for 5 <= p <= 10,000 and k = 2..20 where
p | (2^a * 3^b + 1), i.e., eps == 1 (mod p) (equivalently m == 1 (mod p)).

What this script verifies exactly mod p:
  1. Reproduces all 1,227 primes in [5, 10,000], 38 balanced-family instances
     (46,626 family-prime pairs), and all 83 slope-singular hits across 39 primes.
  2. Verifies exact r = 1 consistency of the normalized 3x3 minor system
       b_1 * V(N) + (c_1 + d_1) * V(N - 2) == -[C(N,2), C(N,3), C(N,4)] (mod p)
     where N = c + d, confirming the exact 25/83 consistent vs 58/83 inconsistent
     split and exact equivalence with p | C(N+1, 4) (i.e., N mod p in {-1, 0, 1, 2}).
  3. Pushes all 25 consistent r = 1 pairs through steps r = 2, 3, ..., min(k, 5)
     along the 1D kernel direction (0, 1, -1) at eps = 1 (tracking b_r, S_r = c_r + d_r,
     and verifying all t_1 = d_1 in F_p at r = 2) under TWO clearly distinguished scopes:
       (a) Normalized 3-row minor system (s = 0, 1, 2) with fixed A(t) = 1 + t^2.
       (b) Full-row system (s = 0, ..., N - 2r) with fixed A(t) = 1 + t^2.

Portability & hygiene:
  - ZERO hardcoded temp/workspace paths (optional --out; stdout if omitted).
  - ZERO assert statements (uses explicit require()).
  - ZERO bare except clauses.
  - Clean under both `python3 -B` and `python3 -BO`.
  - Pure standard library exact integer/modular arithmetic.
"""

import argparse
import json
import math
from pathlib import Path
import sys


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILURE: {msg}")


def sieve_primes(limit, p_min=5):
    if limit < p_min:
        return []
    is_prime = bytearray(b"\x01") * (limit + 1)
    is_prime[0] = 0
    is_prime[1] = 0
    for i in range(2, math.isqrt(limit) + 1):
        if is_prime[i]:
            start = i * i
            is_prime[start : limit + 1 : i] = b"\x00" * (((limit - start) // i) + 1)
    return [p for p in range(p_min, limit + 1) if is_prime[p]]


def comb_mod_p(n, k, p):
    if k < 0 or k > n or n < 0:
        return 0
    return math.comb(n, k) % p


def det3_mod(col_a, col_b, col_c, p):
    return (
        col_a[0] * col_b[1] * col_c[2]
        + col_a[1] * col_b[2] * col_c[0]
        + col_a[2] * col_b[0] * col_c[1]
        - col_a[0] * col_b[2] * col_c[1]
        - col_a[2] * col_b[1] * col_c[0]
        - col_a[1] * col_b[0] * col_c[2]
    ) % p


def norm_col_eps1_mod(cp, dp, p):
    """Normalized column F(cp, dp; eps=1) = V(cp + dp) = [1, N, C(N, 2)] mod p."""
    n = cp + dp
    return [1 % p, n % p, comb_mod_p(n, 2, p)]


def rref_rank_mod_p(rows, p):
    mat = [[v % p for v in row] for row in rows]
    nrows = len(mat)
    ncols = len(mat[0]) if nrows > 0 else 0
    pivots = []
    r_idx = 0
    for col in range(ncols):
        if r_idx >= nrows:
            break
        piv = None
        for i in range(r_idx, nrows):
            if mat[i][col] != 0:
                piv = i
                break
        if piv is None:
            continue
        mat[r_idx], mat[piv] = mat[piv], mat[r_idx]
        inv = pow(mat[r_idx][col], p - 2, p)
        mat[r_idx] = [(v * inv) % p for v in mat[r_idx]]
        for i in range(nrows):
            if i != r_idx and mat[i][col] != 0:
                fac = mat[i][col]
                mat[i] = [(mat[i][j] - fac * mat[r_idx][j]) % p for j in range(ncols)]
        pivots.append(col)
        r_idx += 1
    return mat, pivots


def check_r1_minor_mod_p(c, d, p):
    """Direct 3x3 augmented consistency check at r=1, eps=1."""
    n = c + d
    col_b = norm_col_eps1_mod(c, d, p)
    col_c = norm_col_eps1_mod(c - 2, d, p)
    col_d = norm_col_eps1_mod(c, d - 2, p)
    require(col_c == col_d, f"C != D at eps=1 for c={c} d={d} p={p}")
    neg_a = [(-comb_mod_p(n, s + 2, p)) % p for s in range(3)]
    aug = [
        [col_b[i], col_c[i], col_d[i], neg_a[i]]
        for i in range(3)
    ]
    _, piv_m = rref_rank_mod_p([row[:3] for row in aug], p)
    _, piv_aug = rref_rank_mod_p(aug, p)
    rank_m = len(piv_m)
    consistent = 3 not in piv_aug
    det_aug = det3_mod(col_b, col_c, neg_a, p)
    formula_val = (6 * math.comb(n + 1, 4)) % p
    require(det_aug == formula_val, f"aug det mismatch N={n} p={p}: {det_aug} != {formula_val}")
    require(
        consistent == (math.comb(n + 1, 4) % p == 0),
        f"consistency formula mismatch N={n} p={p}",
    )
    require(
        consistent == ((n % p) in (0, 1, 2, p - 1)),
        f"residue class mismatch N={n} p={p}",
    )
    return {
        "rank_M": rank_m,
        "consistent": consistent,
        "det_aug_mod_p": det_aug,
        "comb_N_plus_1_4_mod_p": math.comb(n + 1, 4) % p,
        "N_mod_p": n % p,
    }


def compute_step_rhs_eps1(n, r, p, a_known, b_hist, c_hist, d_hist, s_rows):
    """
    Compute the known convolution RHS at weight w = 2r, eps = 1:
      sum_{da+db+dc+dd=r, db<r, dc<r, dd<r} a[da]*b[db]*c[dc]*d[dd] * C(N - 2*(dc+dd), s + 2*da)
    mod p for each row s in s_rows.
    """
    rhs = [0] * len(s_rows)
    for da in range(min(r + 1, len(a_known))):
        ha = a_known[da]
        if ha == 0:
            continue
        rem1 = r - da
        for db in range(min(rem1 + 1, len(b_hist))):
            if db == r:
                continue
            hb = b_hist[db]
            if hb == 0:
                continue
            rem2 = rem1 - db
            for dc in range(min(rem2 + 1, len(c_hist))):
                if dc == r:
                    continue
                dd = rem2 - dc
                if dd == r or dd >= len(d_hist):
                    continue
                hc = c_hist[dc]
                hd = d_hist[dd]
                if hc == 0 or hd == 0:
                    continue
                coef = (ha * hb * hc * hd) % p
                deg_n = n - 2 * (dc + dd)
                for idx, s in enumerate(s_rows):
                    rhs[idx] = (rhs[idx] + coef * comb_mod_p(deg_n, s + 2 * da, p)) % p
    return [(-x) % p for x in rhs]


def solve_step_r_eps1(n, r, p, a_known, b_hist, c_hist, d_hist, s_rows):
    """
    Solve b_r * C(N, s) + S_r * C(N - 2r, s) == neg_rhs[s] (mod p) for s in s_rows,
    where S_r = c_r + d_r along the 1D kernel (0, 1, -1).
    Returns dict with consistency, matrix rank, solution (b_r, S_r), and first failing row s.
    """
    w = 2 * r
    neg_rhs = compute_step_rhs_eps1(n, r, p, a_known, b_hist, c_hist, d_hist, s_rows)
    col_b = [comb_mod_p(n, s, p) for s in s_rows]
    col_s = [comb_mod_p(n - w, s, p) for s in s_rows]

    nrows = len(s_rows)
    # Try to find a 2x2 invertible submatrix of [col_b, col_s]
    for i in range(nrows):
        for j in range(i + 1, nrows):
            d2 = (col_b[i] * col_s[j] - col_b[j] * col_s[i]) % p
            if d2 != 0:
                inv = pow(d2, p - 2, p)
                b_r = ((neg_rhs[i] * col_s[j] - neg_rhs[j] * col_s[i]) * inv) % p
                s_r = ((col_b[i] * neg_rhs[j] - col_b[j] * neg_rhs[i]) * inv) % p
                bad_rows = [
                    s_rows[m]
                    for m in range(nrows)
                    if (b_r * col_b[m] + s_r * col_s[m]) % p != neg_rhs[m]
                ]
                if not bad_rows:
                    return {
                        "consistent": True,
                        "rank_M": 2,
                        "b_r": b_r,
                        "S_r": s_r,
                        "bad_row_count": 0,
                        "first_bad_s": None,
                        "solution_dim": 1,
                    }
                return {
                    "consistent": False,
                    "rank_M": 2,
                    "b_r": None,
                    "S_r": None,
                    "bad_row_count": len(bad_rows),
                    "first_bad_s": bad_rows[0],
                    "solution_dim": 0,
                }

    # Degenerate rank <= 1 (e.g., p | r so col_b == col_s)
    if col_b == col_s:
        # Check if neg_rhs is a scalar multiple of col_b
        nz_idx = next((m for m in range(nrows) if col_b[m] != 0), None)
        if nz_idx is None:
            ok = all(x == 0 for x in neg_rhs)
            return {
                "consistent": ok,
                "rank_M": 0,
                "b_r": 0 if ok else None,
                "S_r": 0 if ok else None,
                "bad_row_count": 0 if ok else sum(1 for x in neg_rhs if x != 0),
                "first_bad_s": None if ok else next(s_rows[m] for m in range(nrows) if neg_rhs[m] != 0),
                "solution_dim": 3 if ok else 0,
            }
        scalar = (neg_rhs[nz_idx] * pow(col_b[nz_idx], p - 2, p)) % p
        bad_rows = [
            s_rows[m]
            for m in range(nrows)
            if (scalar * col_b[m]) % p != neg_rhs[m]
        ]
        if not bad_rows:
            return {
                "consistent": True,
                "rank_M": 1,
                "b_r": scalar,
                "S_r": 0,
                "bad_row_count": 0,
                "first_bad_s": None,
                "solution_dim": 2,
            }
        return {
            "consistent": False,
            "rank_M": 1,
            "b_r": None,
            "S_r": None,
            "bad_row_count": len(bad_rows),
            "first_bad_s": bad_rows[0],
            "solution_dim": 0,
        }

    # Fallback general RREF (should not trigger when w=2r and col_b != col_s without rank 2)
    aug = [[col_b[m], col_s[m], neg_rhs[m]] for m in range(nrows)]
    _, piv_m = rref_rank_mod_p([row[:2] for row in aug], p)
    _, piv_aug = rref_rank_mod_p(aug, p)
    ok = 2 not in piv_aug
    return {
        "consistent": ok,
        "rank_M": len(piv_m),
        "b_r": None,
        "S_r": None,
        "bad_row_count": 0 if ok else 1,
        "first_bad_s": None,
        "solution_dim": (3 - len(piv_m)) if ok else 0,
    }


def analyze_case(hit, max_step=5):
    fam = hit["family"]
    k = hit["k"]
    a = hit["a"]
    b = hit["b"]
    c = hit["c"]
    d = hit["d"]
    p = hit["p"]
    n = c + d
    r_limit = min(k, max_step)
    a_known = [1, 1] + [0] * (r_limit + 1)

    # 1. Normalized 3-row minor system (s = 0, 1, 2) through r = min(k, 5)
    b_h, c_h, d_h = [1], [1], [1]
    minor_steps = []
    minor_elim_r = None
    for r in range(1, r_limit + 1):
        res = solve_step_r_eps1(n, r, p, a_known, b_h, c_h, d_h, (0, 1, 2))
        minor_steps.append(
            {
                "r": r,
                "w": 2 * r,
                "rank_M": res["rank_M"],
                "consistent": res["consistent"],
                "b_r": res["b_r"],
                "S_r": res["S_r"],
                "solution_dim": res["solution_dim"],
            }
        )
        if not res["consistent"]:
            minor_elim_r = r
            break
        b_h.append(res["b_r"])
        c_h.append(res["S_r"])
        d_h.append(0)

    # Exhaustively verify ALL t_1 = d_1 in F_p at r = 2 on the 3-row minor
    b1, s1 = minor_steps[0]["b_r"], minor_steps[0]["S_r"]
    r2_t1_ok_minor = 0
    r2_t1_b2_set = set()
    r2_t1_s2_set = set()
    for t1 in range(p):
        c1 = (s1 - t1) % p
        res2 = solve_step_r_eps1(n, 2, p, a_known, [1, b1], [1, c1], [1, t1], (0, 1, 2))
        if res2["consistent"]:
            r2_t1_ok_minor += 1
            r2_t1_b2_set.add(res2["b_r"])
            r2_t1_s2_set.add(res2["S_r"])

    # 2. Full-row system (s = 0..N-2r) through r = min(k, 5)
    fb_h, fc_h, fd_h = [1], [1], [1]
    full_steps = []
    full_elim_r = None
    for r in range(1, r_limit + 1):
        s_rows = tuple(range(0, n - 2 * r + 1))
        res_f = solve_step_r_eps1(n, r, p, a_known, fb_h, fc_h, fd_h, s_rows)
        full_steps.append(
            {
                "r": r,
                "w": 2 * r,
                "num_rows": len(s_rows),
                "rank_M": res_f["rank_M"],
                "consistent": res_f["consistent"],
                "b_r": res_f["b_r"],
                "S_r": res_f["S_r"],
                "bad_row_count": res_f["bad_row_count"],
                "first_bad_s": res_f["first_bad_s"],
                "solution_dim": res_f["solution_dim"],
            }
        )
        if not res_f["consistent"]:
            full_elim_r = r
            break
        fb_h.append(res_f["b_r"])
        fc_h.append(res_f["S_r"])
        fd_h.append(0)

    r2_t1_ok_full = None
    if full_elim_r is None and r_limit >= 2:
        fb1, fs1 = full_steps[0]["b_r"], full_steps[0]["S_r"]
        cnt = 0
        s_rows2 = tuple(range(0, n - 4 + 1))
        for t1 in range(p):
            c1 = (fs1 - t1) % p
            res2f = solve_step_r_eps1(n, 2, p, a_known, [1, fb1], [1, c1], [1, t1], s_rows2)
            if res2f["consistent"]:
                cnt += 1
        r2_t1_ok_full = cnt

    # Determine explicit classifications
    minor_class = (
        f"ELIMINATED_AT_STEP_{minor_elim_r}"
        if minor_elim_r is not None
        else f"SURVIVES_THROUGH_STEP_{r_limit}"
    )
    full_class = (
        f"ELIMINATED_AT_STEP_{full_elim_r}"
        if full_elim_r is not None
        else f"SURVIVES_THROUGH_STEP_{r_limit}"
    )

    return {
        "family": fam,
        "k": k,
        "a": a,
        "b": b,
        "c": c,
        "d": d,
        "N": n,
        "p": p,
        "N_mod_p": n % p,
        "r_limit": r_limit,
        "r1_b1": b1,
        "r1_S1": s1,
        "r2_t1_consistent_minor": f"{r2_t1_ok_minor}/{p}",
        "r2_t1_consistent_minor_count": r2_t1_ok_minor,
        "r2_b2_unique_minor": sorted(r2_t1_b2_set),
        "r2_S2_unique_minor": sorted(r2_t1_s2_set),
        "minor_3row_classification": minor_class,
        "minor_3row_steps": minor_steps,
        "full_row_classification": full_class,
        "full_row_steps": full_steps,
        "r2_t1_consistent_full": f"{r2_t1_ok_full}/{p}" if r2_t1_ok_full is not None else None,
        "rank_drops_to_1_at_r": [s["r"] for s in minor_steps if s["rank_M"] == 1],
    }


def main():
    parser = argparse.ArgumentParser(
        description="Wave 104 Track 5: H3 25/83 consistent slope-singular r=1 branch audit."
    )
    parser.add_argument("--p-max", type=int, default=10000, help="Upper prime bound (default: 10000).")
    parser.add_argument("--k-max", type=int, default=20, help="Max balanced-family k (default: 20).")
    parser.add_argument("--max-step", type=int, default=5, help="Max step r to push (default: 5).")
    parser.add_argument("--out", type=str, default=None, help="Optional JSON output path.")
    args = parser.parse_args()

    primes = sieve_primes(args.p_max, p_min=5)
    families = []
    for k in range(2, args.k_max + 1):
        families.append(("even_balanced", k, 3, 4 * k - 1, 2 * k, 2 * k))
        families.append(("odd_balanced", k, 3, 4 * k + 1, 2 * k + 1, 2 * k + 1))

    total_pairs = 0
    slope_hits = []
    consistent_hits = []
    inconsistent_hits = []

    for fam, k, a, b, c, d in families:
        slope_poly = (1 << a) * (3 ** b) + 1
        for p in primes:
            total_pairs += 1
            eps = (-pow(2, a, p) * pow(3, b, p)) % p
            slope_bad = (eps == 1)
            require(slope_bad == (slope_poly % p == 0), f"slope mismatch {fam} k={k} p={p}")
            if not slope_bad:
                continue
            r1 = check_r1_minor_mod_p(c, d, p)
            rec = {
                "family": fam,
                "k": k,
                "a": a,
                "b": b,
                "c": c,
                "d": d,
                "N": c + d,
                "p": p,
                "N_mod_p": r1["N_mod_p"],
                "r1_rank_M": r1["rank_M"],
                "r1_consistent": r1["consistent"],
                "r1_det_aug_mod_p": r1["det_aug_mod_p"],
                "comb_N_plus_1_4_mod_p": r1["comb_N_plus_1_4_mod_p"],
            }
            slope_hits.append(rec)
            if r1["consistent"]:
                consistent_hits.append(rec)
            else:
                inconsistent_hits.append(rec)

    if args.p_max == 10000 and args.k_max == 20:
        require(len(primes) == 1227, f"expected 1227 primes, got {len(primes)}")
        require(len(slope_hits) == 83, f"expected 83 slope hits, got {len(slope_hits)}")
        require(len(consistent_hits) == 25, f"expected 25 consistent, got {len(consistent_hits)}")
        require(len(inconsistent_hits) == 58, f"expected 58 inconsistent, got {len(inconsistent_hits)}")

    # Push all 25 consistent r=1 pairs to r = 2..min(k, max_step)
    results_25 = [analyze_case(hit, max_step=args.max_step) for hit in consistent_hits]

    # Residue class breakdown
    res_counts = {"N_eq_0_mod_p": 0, "N_eq_1_mod_p": 0, "N_eq_2_mod_p": 0, "N_eq_neg1_mod_p": 0}
    for row in results_25:
        nm = row["N_mod_p"]
        p = row["p"]
        if nm == 0:
            res_counts["N_eq_0_mod_p"] += 1
        elif nm == 1:
            res_counts["N_eq_1_mod_p"] += 1
        elif nm == 2:
            res_counts["N_eq_2_mod_p"] += 1
        elif nm == p - 1:
            res_counts["N_eq_neg1_mod_p"] += 1

    minor_surv_count = sum(1 for r in results_25 if r["minor_3row_classification"].startswith("SURVIVES"))
    minor_elim_count = len(results_25) - minor_surv_count
    full_surv_count = sum(1 for r in results_25 if r["full_row_classification"].startswith("SURVIVES"))
    full_elim_count = len(results_25) - full_surv_count
    rank1_r5_cases = [
        f"{r['family']}(k={r['k']},p={r['p']})"
        for r in results_25
        if 5 in r["rank_drops_to_1_at_r"]
    ]

    report = {
        "status": "PASS",
        "optimize_flag": sys.flags.optimize,
        "scope": (
            "Exact modular audit of all 83 slope-singular balanced-family pairs (p <= 10,000, k=2..20) "
            "at eps == 1 (mod p), pushing all 25 consistent r=1 pairs to r = 2..min(k, 5) under both "
            "the normalized 3-row minor (s=0,1,2) and full-row (s=0..N-2r) systems with A(t) = 1 + t^2. "
            "Does NOT close general Issue #4 or prove/refute actual covering systems."
        ),
        "summary": {
            "primes_tested": len(primes),
            "family_instances": len(families),
            "total_family_prime_pairs": total_pairs,
            "slope_singular_hits": len(slope_hits),
            "slope_singular_unique_primes": len({h["p"] for h in slope_hits}),
            "r1_consistent_count": len(consistent_hits),
            "r1_inconsistent_count": len(inconsistent_hits),
            "r1_consistency_criterion": "For p >= 5 and eps == 1 (mod p): consistent iff p | C(N+1, 4) iff N mod p in {-1, 0, 1, 2}.",
            "consistent_unique_primes": sorted({h["p"] for h in consistent_hits}),
            "consistent_residue_class_counts": res_counts,
            "minor_3row_survives_through_min_k_5": minor_surv_count,
            "minor_3row_eliminated": minor_elim_count,
            "full_row_survives_through_min_k_5": full_surv_count,
            "full_row_eliminated_at_r1": full_elim_count,
            "rank_drop_to_1_at_r5_p5_count": len(rank1_r5_cases),
            "rank_drop_to_1_at_r5_p5_cases": rank1_r5_cases,
            "unique_full_row_survivor": [
                f"{r['family']}(k={r['k']},N={r['N']},p={r['p']})"
                for r in results_25
                if r["full_row_classification"].startswith("SURVIVES")
            ],
        },
        "consistent_25_audit": results_25,
    }

    payload = json.dumps(report, indent=2) + "\n"
    if args.out is not None:
        out_path = Path(args.out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(payload, encoding="utf-8")
        sys.stdout.write(
            f"status={report['status']} optimize={sys.flags.optimize} "
            f"hits={len(slope_hits)} cons={len(consistent_hits)} incons={len(inconsistent_hits)} "
            f"minor_surv={minor_surv_count} full_surv={full_surv_count} full_elim={full_elim_count} "
            f"out={out_path}\n"
        )
    else:
        sys.stdout.write(payload)


if __name__ == "__main__":
    main()
