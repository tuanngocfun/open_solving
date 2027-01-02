#!/usr/bin/env python3
"""
Wave 66 Issue #4:
  (A) Full 511-pair det(M1) / a,b mod q / 172 LIVE_LOW_RK1 audit (h1=0 bypass + projective h1!=0 W2)
  (B) Systematic v2 != 0 (up to W12 + W16/W18 follow-up) and v2 = 0 (up to W12)
      elimination for all 32 non-LIVE_LOW_RK1, non-LIVE_W6_SURV cases.

Pure exact arithmetic (zero float, zero bare assert, zero true-div '/').
Run with:
  python3 -B -O w66_issue4_live_audit_and_solver.py --h3-script <path/to/certify_beta11_h3_all_minors.py> --out-dir <out_dir>
"""

import argparse
import importlib.util
import json
import pathlib
import sys
import time
from collections import Counter


def load_h3_module(script_path: pathlib.Path):
    spec = importlib.util.spec_from_file_location("h3_mod", str(script_path))
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load H3 module from {script_path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def solve_active_fq(h3, mat, rhs, w: int, a: int, b: int, c: int, d: int, q: int):
    """Solve mat * x = rhs restricted to active slots t[j] >= w (matches 38c36fe w64_w6_survivor_replay.py)."""
    act = [j for j in range(4) if (a >= w, b >= w, c >= w, d >= w)[j]]
    if not act:
        if any(r % q != 0 for r in rhs):
            return False, None, None
        return True, [0, 0, 0, 0], []
    sub = [[row[j] for j in act] for row in mat]
    ok, x0_sub, basis_sub = h3.solve_fq(sub, rhs, q)
    if not ok:
        return False, None, None
    x0 = [0, 0, 0, 0]
    for pos, j in enumerate(act):
        x0[j] = x0_sub[pos]
    basis = []
    for bv in basis_sub:
        full = [0, 0, 0, 0]
        for pos, j in enumerate(act):
            full[j] = bv[pos]
        basis.append(full)
    return True, x0, basis


def enumerate_affine_solutions_fq(mat, rhs, w: int, a: int, b: int, c: int, d: int, q: int, cap: int, h3):
    """Return (status, solutions_list) where status in {'INCONSISTENT', 'OK', 'CAP'}."""
    ok, x0, basis = solve_active_fq(h3, mat, rhs, w, a, b, c, d, q)
    if not ok:
        return ("INCONSISTENT", [])
    k = len(basis)
    if k == 0:
        return ("OK", [tuple(x0)])
    total = 1
    for _ in range(k):
        total *= q
        if total > cap:
            return ("CAP", [])
    out = []
    n = len(x0)

    def rec(idx, cur):
        if idx == k:
            out.append(tuple(cur))
            return
        bvec = basis[idx]
        for coeff in range(q):
            nxt = [(cur[j] + coeff * bvec[j]) % q for j in range(n)]
            rec(idx + 1, nxt)

    rec(0, list(x0))
    return ("OK", out)


def solve_higher_w_v2_nonzero(h3, a, b, c, d, m, q, max_w: int, state_cap: int):
    """
    Exact BFS over projective v2 != 0 (normalized so first nonzero basis coeff is 1)
    and higher weights w = 3 .. max_w.
    """
    m2 = h3.build_mk_fq(a, b, c, d, 2, m, q)
    ok2, _, basis2 = solve_active_fq(h3, m2, [0] * len(m2), 2, a, b, c, d, q)
    if (not ok2) or not basis2:
        return ("ELIM_W2", 2, 0)

    k2 = len(basis2)
    # Count projective seeds before enumerating: (q^k2 - 1) // (q - 1)
    proj_cnt = 0
    pw = 1
    for _ in range(k2):
        proj_cnt += pw
        pw *= q
        if proj_cnt > state_cap:
            return ("CAP_W2", 2, proj_cnt)

    v2_seeds = []

    def gen_proj(idx, cur, seen_nz):
        if idx == k2:
            if seen_nz:
                v2_seeds.append(tuple(cur))
            return
        bvec = basis2[idx]
        if not seen_nz:
            gen_proj(idx + 1, cur, False)
            nxt = [(cur[j] + bvec[j]) % q for j in range(4)]
            gen_proj(idx + 1, nxt, True)
        else:
            for coeff in range(q):
                nxt = [(cur[j] + coeff * bvec[j]) % q for j in range(4)]
                gen_proj(idx + 1, nxt, True)

    gen_proj(0, [0, 0, 0, 0], False)
    if not v2_seeds:
        return ("ELIM_W2", 2, 0)

    states = [{0: (1, 1, 1, 1), 2: v2} for v2 in v2_seeds]
    for w in range(3, max_w + 1):
        mw = h3.build_mk_fq(a, b, c, d, w, m, q)
        next_states = []
        for st in states:
            rhs = h3.rhs_w_direct_oracle_fq(st, w, a, b, c, d, m, q)
            rem = state_cap - len(next_states)
            if rem <= 0:
                return (f"CAP_W{w}", w, len(next_states))
            status, sols = enumerate_affine_solutions_fq(mw, rhs, w, a, b, c, d, q, rem, h3)
            if status == "CAP":
                return (f"CAP_W{w}", w, state_cap)
            if status == "INCONSISTENT":
                continue
            for sv in sols:
                nst = dict(st)
                nst[w] = sv
                next_states.append(nst)
                if len(next_states) > state_cap:
                    return (f"CAP_W{w}", w, len(next_states))
        if not next_states:
            return (f"ELIM_W{w}", w, 0)
        states = next_states
    return (f"SURV_W{max_w}", max_w, len(states))


def solve_higher_w_v2_zero(h3, a, b, c, d, m, q, max_w: int, state_cap: int):
    """
    Exact BFS on v2 = 0 branch for weights w = 3 .. max_w.
    Checks whether only the trivial monomial solution (all h_w = 0 for w >= 2) survives.
    """
    states = [{0: (1, 1, 1, 1), 2: (0, 0, 0, 0)}]
    for w in range(3, max_w + 1):
        mw = h3.build_mk_fq(a, b, c, d, w, m, q)
        next_states = []
        for st in states:
            rhs = h3.rhs_w_direct_oracle_fq(st, w, a, b, c, d, m, q)
            rem = state_cap - len(next_states)
            if rem <= 0:
                return (f"CAP_W{w}", w, len(next_states))
            status, sols = enumerate_affine_solutions_fq(mw, rhs, w, a, b, c, d, q, rem, h3)
            if status == "CAP":
                return (f"CAP_W{w}", w, state_cap)
            if status == "INCONSISTENT":
                continue
            for sv in sols:
                nst = dict(st)
                nst[w] = sv
                next_states.append(nst)
                if len(next_states) > state_cap:
                    return (f"CAP_W{w}", w, len(next_states))
        states = next_states
        if not states:
            return (f"EMPTY_W{w}", w, 0)
    nonzero_cnt = 0
    for st in states:
        if any(any(x != 0 for x in vec) for deg, vec in st.items() if deg >= 2):
            nonzero_cnt += 1
    if nonzero_cnt == 0:
        return ("MONOMIAL_ONLY", max_w, len(states))
    return ("SURV_NONZERO", max_w, nonzero_cnt)


def check_h1_zero_bypass(h3, a, b, c, d, m, q):
    """Run W2..W4 elimination assuming h1 = 0 even when det(M1(c,d)) == 0."""
    m2 = h3.build_mk_fq(a, b, c, d, 2, m, q)
    ok2, _, basis2 = solve_active_fq(h3, m2, [0] * len(m2), 2, a, b, c, d, q)
    if (not ok2) or len(basis2) == 0:
        return "W2_ELIM"
    if len(basis2) > 1:
        return "LIVE_LOW_RK2"
    v2 = tuple(basis2[0])
    m4 = h3.build_mk_fq(a, b, c, d, 4, m, q)
    rhs4 = h3.rhs4_fq(v2, a, b, c, d, m, q)
    ok4, _, _ = solve_active_fq(h3, m4, rhs4, 4, a, b, c, d, q)
    if not ok4:
        return "W4_ELIM"
    return "LIVE_LOW_RK4"


def check_h1_nonzero_w2(h3, a, b, c, d, m, q):
    """
    For det(M1(c,d)) == 0 with a,b units mod q (so h1_a = h1_b = 0),
    test projective nonzero (0, 0, h1_c, h1_d) in ker(M1(c,d)) against W2.
    """
    if a % q == 0 or b % q == 0:
        return "AB_DIV_Q"
    m1_full = h3.build_mk_fq(a, b, c, d, 1, m, q)
    m1_cd = [[row[2], row[3]] for row in m1_full]
    ok1, _, basis1 = h3.solve_fq(m1_cd, [0] * len(m1_cd), q)
    if (not ok1) or not basis1:
        return "NO_H1_KER"
    k1 = len(basis1)
    if k1 == 1:
        h1_dirs = [(0, 0, basis1[0][0] % q, basis1[0][1] % q)]
    elif k1 == 2 and q <= 200:
        h1_dirs = [(0, 0, 0, 1)] + [(0, 0, 1, y) for y in range(q)]
    else:
        return f"LARGE_Q_KER_DIM{k1}"
    m2 = h3.build_mk_fq(a, b, c, d, 2, m, q)
    surv = 0
    for h1 in h1_dirs:
        rhs2 = h3.rhs_w_direct_oracle_fq({0: (1, 1, 1, 1), 1: h1}, 2, a, b, c, d, m, q)
        ok_w2, _, _ = solve_active_fq(h3, m2, rhs2, 2, a, b, c, d, q)
        if ok_w2:
            surv += 1
    if surv == 0:
        return "ALL_H1NZ_ELIM_W2"
    return f"SURV_H1NZ_W2({surv}/{len(h1_dirs)})"


def main() -> int:
    parser = argparse.ArgumentParser(description="Wave 66 Issue #4 LIVE_* audit and non-RK1 solver")
    parser.add_argument("--h3-script", type=pathlib.Path, required=True)
    parser.add_argument("--out-dir", type=pathlib.Path, required=True)
    parser.add_argument("--cache-json", type=pathlib.Path, default=None)
    parser.add_argument("--max-w", type=int, default=12)
    parser.add_argument("--followup-max-w", type=int, default=18)
    parser.add_argument("--state-cap", type=int, default=200000)
    args = parser.parse_args()

    t0 = time.monotonic()
    h3 = load_h3_module(args.h3_script)

    all_tested = []
    all_live = []
    total_unfac = 0
    if args.cache_json is not None and args.cache_json.exists():
        data = json.loads(args.cache_json.read_text(encoding="utf-8"))
        for idx, tup, qs, ms, st, dets in data["tested"]:
            all_tested.append((idx, tuple(tup), int(qs), int(ms), st, dets))
        for idx, tup, qs, ms, st, dets in data["live"]:
            all_live.append((idx, tuple(tup), int(qs), int(ms), st, dets))
        print(f"Loaded {len(all_tested)} tested, {len(all_live)} live from cache {args.cache_json.name}")
    else:
        rows = h3.enumerate_h3_outside_k0()
        print(f"Loaded {len(rows)} H3 rows from {args.h3_script.name}")
        for idx, ((a, b, c, d), fp, exp) in enumerate(rows, start=1):
            res = h3.analyze_h3_factor_z(a, b, c, d, fp, use_gnu_factor=True)
            total_unfac += len(res["unfactored"])
            for q, m, st, det in res["tested"]:
                all_tested.append((idx, (a, b, c, d), q, m, st, det))
            for q, m, st, det in res["live"]:
                all_live.append((idx, (a, b, c, d), q, m, st, det))

    live_counts = Counter(x[4] for x in all_live)
    print(f"BASELINE_CHECK: unfac={total_unfac} tested={len(all_tested)} live={len(all_live)}")
    print(f"LIVE_BREAKDOWN: {dict(sorted(live_counts.items()))}")

    # --- AUDIT A: All 511 pairs det(M1(c,d)) / a,b mod q + 172 LIVE_LOW_RK1 ---
    det_nz_ab_unit = 0
    boundary_ab_div_q = []
    boundary_prev_elim = []
    rk1_cases = []
    rk1_q_buckets = Counter()
    rk1_h1zero = Counter()
    rk1_h1nz = Counter()
    rk1_h1nz_elim_list = []

    for idx, tup, q, m, st, det in all_tested:
        a, b, c, d = tup
        m1 = h3.build_mk_fq(a, b, c, d, 1, m, q)
        det_cd = (m1[0][2] * m1[1][3] - m1[0][3] * m1[1][2]) % q
        ab_div = (a % q == 0) or (b % q == 0)
        if det_cd != 0:
            if not ab_div:
                det_nz_ab_unit += 1
            else:
                rec = {
                    "row": idx,
                    "tuple": list(tup),
                    "q": str(q),
                    "m": str(m),
                    "a_mod_q": a % q,
                    "b_mod_q": b % q,
                    "h3_status": st,
                }
                boundary_ab_div_q.append(rec)
                if st.startswith("W"):
                    boundary_prev_elim.append(rec)
        if st == "LIVE_LOW_RK1":
            if q in (5, 7):
                rk1_q_buckets["q_5_7"] += 1
            elif q == 11:
                rk1_q_buckets["q_11"] += 1
            elif q == 13:
                rk1_q_buckets["q_13"] += 1
            else:
                rk1_q_buckets["q_ge_17"] += 1
            byp = check_h1_zero_bypass(h3, a, b, c, d, m, q)
            rk1_h1zero[byp] += 1
            h1nz = check_h1_nonzero_w2(h3, a, b, c, d, m, q)
            if h1nz == "ALL_H1NZ_ELIM_W2":
                rk1_h1nz["ALL_H1NZ_ELIM_W2"] += 1
                rk1_h1nz_elim_list.append({"row": idx, "tuple": list(tup), "q": str(q), "m": str(m)})
            elif h1nz == "AB_DIV_Q":
                rk1_h1nz["AB_DIV_Q"] += 1
            else:
                rk1_h1nz["SURV_H1NZ_W2"] += 1
            rk1_cases.append({
                "row": idx,
                "tuple": list(tup),
                "q": str(q),
                "m": str(m),
                "a_mod_q": a % q,
                "b_mod_q": b % q,
                "h1_zero_bypass": byp,
                "h1_nonzero_w2": h1nz,
            })

    audit_obj = {
        "total_tested": len(all_tested),
        "total_live": len(all_live),
        "live_breakdown": dict(sorted(live_counts.items())),
        "det_m1_unit_total": det_nz_ab_unit + len(boundary_ab_div_q),
        "det_m1_unit_and_ab_unit": det_nz_ab_unit,
        "newly_flagged_ab_div_q_count": len(boundary_ab_div_q),
        "newly_flagged_prev_elim_count": len(boundary_prev_elim),
        "newly_flagged_ab_div_q_cases": boundary_ab_div_q,
        "live_low_rk1_count": len(rk1_cases),
        "live_low_rk1_q_buckets": dict(sorted(rk1_q_buckets.items())),
        "live_low_rk1_h1_zero_bypass": dict(sorted(rk1_h1zero.items())),
        "live_low_rk1_h1_nonzero_w2": dict(sorted(rk1_h1nz.items())),
        "live_low_rk1_h1_nonzero_elim_cases": rk1_h1nz_elim_list,
    }
    args.out_dir.mkdir(parents=True, exist_ok=True)
    (args.out_dir / "live_low_rk1_audit.json").write_text(json.dumps(audit_obj, indent=2) + "\n", encoding="utf-8")
    print(
        f"AUDIT_A: det_unit={audit_obj['det_m1_unit_total']} (ab_unit={det_nz_ab_unit}, "
        f"ab_div_q_flagged={len(boundary_ab_div_q)}, prev_elim_flagged={len(boundary_prev_elim)})"
    )
    print(f"AUDIT_A_RK1: count={len(rk1_cases)} q_buckets={dict(sorted(rk1_q_buckets.items()))} h1zero={dict(sorted(rk1_h1zero.items()))} h1nz={dict(sorted(rk1_h1nz.items()))}")

    # --- SOLVER B: 32 non-LIVE_LOW_RK1, non-LIVE_W6_SURV cases ---
    target_32 = [
        x for x in all_live
        if x[4] not in ("LIVE_LOW_RK1", "LIVE_W6_SURV")
    ]
    print(f"SOLVER_B: target_count={len(target_32)}")

    tsv_lines = [
        "row\ttuple\tq\tm\torig_status\tv2_nz_status\tv2_nz_w\tv2_nz_states\tv2_zero_status\tv2_zero_w\tv2_zero_cnt"
    ]
    nz_summary = Counter()
    nz_by_orig = Counter()
    z_summary = Counter()

    for idx, tup, q, m, st, _det in target_32:
        a, b, c, d = tup
        nz_st, nz_w, nz_cnt = solve_higher_w_v2_nonzero(h3, a, b, c, d, m, q, args.max_w, args.state_cap)
        if nz_st == f"SURV_W{args.max_w}" and args.followup_max_w > args.max_w:
            nz_st, nz_w, nz_cnt = solve_higher_w_v2_nonzero(h3, a, b, c, d, m, q, args.followup_max_w, args.state_cap)
        z_st, z_w, z_cnt = solve_higher_w_v2_zero(h3, a, b, c, d, m, q, args.max_w, args.state_cap)

        nz_summary[nz_st] += 1
        if nz_st.startswith("ELIM_"):
            nz_by_orig[f"{st}:ELIM"] += 1
        else:
            nz_by_orig[f"{st}:OPEN"] += 1
        z_summary[z_st if not z_st.startswith("CAP_") else "CAP"] += 1

        tsv_lines.append(
            f"{idx}\t{tup}\t{q}\t{m}\t{st}\t{nz_st}\t{nz_w}\t{nz_cnt}\t{z_st}\t{z_w}\t{z_cnt}"
        )

    (args.out_dir / "w66_non_rk1_results.tsv").write_text("\n".join(tsv_lines) + "\n", encoding="utf-8")
    elim_total = sum(v for k, v in nz_summary.items() if k.startswith("ELIM_"))
    elapsed_s = int(time.monotonic() - t0)
    print(f"SOLVER_B_V2_NZ: elim={elim_total}/{len(target_32)} breakdown={dict(sorted(nz_summary.items()))}")
    print(f"SOLVER_B_BY_ORIG: {dict(sorted(nz_by_orig.items()))}")
    print(f"SOLVER_B_V2_ZERO: {dict(sorted(z_summary.items()))}")
    print(f"DONE in {elapsed_s}s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
