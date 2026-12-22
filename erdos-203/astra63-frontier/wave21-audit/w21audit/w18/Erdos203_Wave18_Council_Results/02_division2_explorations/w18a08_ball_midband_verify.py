#!/usr/bin/env python3
"""Wave 18A-08 Task 2: Pure-integer complex ball DFT (B=10^40) spot-verification
of w17a02_midband_results.json for Mid-Band primes q in {101, 503, 1009, 2003}.

Zero numpy, zero complex128, zero float64, zero bare asserts in the ball certifier.
Separately runs w17a02's complex128 + L1 cushion formula ONLY to measure the exact
integer difference (c128_hi_S - ball_hi_S) and verify whether c128_hi_S >= ball_hi_S.
"""
from math import isqrt
from multiprocessing import Pool
from time import perf_counter
import hashlib
import json
import os
import sys

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
W17_DIR = "/working_dir/c_f1747e554a7d588a/wave17_pkg/03_cardinality_free_wave17"
W17A02_JSON = os.path.join(W17_DIR, "w17a02_midband_results.json")
sys.path.insert(0, W17_DIR)

import w17a01_heavy16_m385 as h16b

S = h16b.S      # 10^24
B = h16b.B      # 10^40
TARGET_QS = [101, 503, 1009, 2003]
M = 385
PRIMES_M = [5, 7, 11]


def check(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def primes_up_to(limit):
    b = bytearray(b"\x01") * (limit + 1)
    b[0] = b[1] = 0
    for p in range(2, isqrt(limit) + 1):
        if b[p]:
            b[p * p::p] = bytes((limit - p * p) // p + 1)
    return [i for i in range(2, limit + 1) if b[i]]


# Shared fork globals for ball worker
_G_B_FLAT = None
_G_B_RHO = None
_G_PRIOR_TABLES = None
_G_Q_TABLES = None
_G_ALL_ODD_PS = None
_G_TARGET_SET = None


def _eval_row_chunk(rows):
    """Pure-integer complex ball accumulation for a subset of rows i in [0..384], j >= i."""
    B_flat = _G_B_FLAT
    B_rho = _G_B_RHO
    prior_tables = _G_PRIOR_TABLES
    q_tables = _G_Q_TABLES
    all_odd_ps = _G_ALL_ODD_PS
    target_set = _G_TARGET_SET
    b_mul = h16b.b_mul
    b_add = h16b.b_add
    BALL_ONE = h16b.BALL_ONE
    BALL_ZERO = h16b.BALL_ZERO

    # Use symmetry: F_2d(r, x, y) == F_2d(r, y, x) and B_*(i, j) == B_*(j, i)
    # Accumulate (re, im, rad) sums directly for each target q.
    flat_acc = {q: BALL_ZERO for q in TARGET_QS}
    rho_acc = {q: BALL_ZERO for q in TARGET_QS}
    max_rad_mat = {q: 0 for q in TARGET_QS}

    # Pre-split odd primes into segments between target q's
    # segs = [(list_of_r_before_q, q), ...]
    segs = []
    cur = []
    for r in all_odd_ps:
        if r in target_set:
            segs.append((cur, r))
            cur = []
        cur.append(r)

    # Unpack prior tables per segment for tight inner loops
    seg_data = []
    for rlist, q in segs:
        tabs = [prior_tables[r] for r in rlist]
        qidx, qtab = q_tables[q]
        seg_data.append((q, tabs, qidx, qtab))

    for i in rows:
        bf_row = B_flat[i]
        br_row = B_rho[i]
        for j in range(i, M):
            w = 1 if i == j else 2
            prod = BALL_ONE
            for q, tabs, qidx, qtab in seg_data:
                for idx_r, tab_r in tabs:
                    f_val = tab_r[idx_r[i]][idx_r[j]]
                    prod = b_mul(prod, f_val)
                fq2 = qtab[qidx[i]][qidx[j]]
                mat = b_mul(prod, fq2)
                if mat[2] > max_rad_mat[q]:
                    max_rad_mat[q] = mat[2]
                tf = b_mul(bf_row[j], mat)
                tr = b_mul(br_row[j], mat)
                if w == 2:
                    tf = (tf[0] * 2, tf[1] * 2, tf[2] * 2)
                    tr = (tr[0] * 2, tr[1] * 2, tr[2] * 2)
                flat_acc[q] = b_add(flat_acc[q], tf)
                rho_acc[q] = b_add(rho_acc[q], tr)
    return flat_acc, rho_acc, max_rad_mat


def ball_interval_S(z):
    """Exact certified integer [lo_S, hi_S] for real part of ball z=(re, im, rad) at scale B -> S."""
    re, _, rad = z
    lo_B = re - rad
    hi_B = re + rad
    # lo_S = floor(lo_B * S / B), hi_S = ceil(hi_B * S / B)
    lo_S = (lo_B * S) // B
    hi_S = h16b.cdiv(hi_B * S, B)
    return lo_S, hi_S


def run_complex128_reference():
    """Run w17a02's exact complex128 + L1 cushion sweep ONLY for comparison."""
    import w17a02_midband_500_2000 as m17
    all_ps = primes_up_to(max(TARGET_QS))
    _, psi_f, c1_f, c2_f = m17.build_mod_basis(M)
    B_flat_f, B_rho_f = m17.build_Bmat_flat_and_rho(psi_f, c1_f, c2_f)
    out = m17.sweep_2d_wheel_hi_S(M, max(TARGET_QS), set(TARGET_QS), psi_f, B_flat_f, B_rho_f, all_ps)
    return out


def main():
    global _G_B_FLAT, _G_B_RHO, _G_PRIOR_TABLES, _G_Q_TABLES, _G_ALL_ODD_PS, _G_TARGET_SET
    t0 = perf_counter()
    print("=== Wave 18A-08 Task 2: Pure-Integer Complex Ball DFT (B=10^40) Mid-Band Spot-Audit ===")
    print(f"Target primes: {TARGET_QS}, M={M}, B={B}, S={S}")

    h16b.verify_constants()
    all_ps = primes_up_to(max(TARGET_QS))
    all_odd_ps = [r for r in all_ps if r >= 5 and r <= max(TARGET_QS)]
    target_set = set(TARGET_QS)

    t1 = perf_counter()
    psi, c1, c2 = h16b.build_mod_basis_ball(PRIMES_M)
    idx2, idx3, t2, t3 = h16b.precompute_23_blocks(psi)
    B_flat, B_rho = h16b.compute_B_matrices_ball(t2, t3, idx2, idx3, c1, c2, M)
    print(f"Built exact ball basis & B_flat/B_rho in {perf_counter() - t1:.2f}s")

    # Quick symmetry sanity check on B_flat/B_rho at sample entries
    for a, b in [(0, 1), (1, 17), (100, 200), (383, 384)]:
        check(B_flat[a][b][0] == B_flat[b][a][0] and B_flat[a][b][1] == B_flat[b][a][1],
              f"B_flat symmetry mismatch at ({a},{b})")
        check(B_rho[a][b][0] == B_rho[b][a][0] and B_rho[a][b][1] == B_rho[b][a][1],
              f"B_rho symmetry mismatch at ({a},{b})")

    t2_start = perf_counter()
    prior_tables = {}
    for r in all_odd_ps:
        if r < max(TARGET_QS):
            prior_tables[r] = h16b.build_local_2d_table(psi, r, is_q=False)
    q_tables = {q: h16b.build_local_2d_table(psi, q, is_q=True) for q in TARGET_QS}
    print(f"Built exact local 2D ball tables ({len(prior_tables)} prior, {len(q_tables)} q) in {perf_counter() - t2_start:.2f}s")

    _G_B_FLAT = B_flat
    _G_B_RHO = B_rho
    _G_PRIOR_TABLES = prior_tables
    _G_Q_TABLES = q_tables
    _G_ALL_ODD_PS = all_odd_ps
    _G_TARGET_SET = target_set

    # Interleave rows for balanced work across 2 processes (since inner loop is j in [i..384])
    row_chunks = [list(range(0, M, 2)), list(range(1, M, 2))]
    t3_start = perf_counter()
    with Pool(processes=2) as pool:
        parts = pool.map(_eval_row_chunk, row_chunks)
    ball_dt = perf_counter() - t3_start
    print(f"Pure-integer ball 2D DFT sweep finished in {ball_dt:.2f}s")

    flat_tot = {q: h16b.BALL_ZERO for q in TARGET_QS}
    rho_tot = {q: h16b.BALL_ZERO for q in TARGET_QS}
    max_rad_mat = {q: 0 for q in TARGET_QS}
    for fa, ra, mr in parts:
        for q in TARGET_QS:
            flat_tot[q] = h16b.b_add(flat_tot[q], fa[q])
            rho_tot[q] = h16b.b_add(rho_tot[q], ra[q])
            if mr[q] > max_rad_mat[q]:
                max_rad_mat[q] = mr[q]

    # Now load w17a02_midband_results.json and run complex128 reference for all 4 primes
    with open(W17A02_JSON) as f:
        w17_data = json.load(f)
    w17_rows = {}
    for sec in ("rows_500_2000", "rows_2000_10000"):
        for r in w17_data.get(sec, []):
            if r["q"] in target_set:
                w17_rows[r["q"]] = (sec, r)

    c128_ref = run_complex128_reference()

    results = {}
    print("\n=== BALL (B=10^40) vs COMPLEX128 + L1 CUSHION COMPARISON (scaled by S=10^24) ===")
    all_c128_sound = True
    for q in TARGET_QS:
        f_lo, f_hi = ball_interval_S(flat_tot[q])
        r_lo, r_hi = ball_interval_S(rho_tot[q])
        c_f_hi, c_r_hi = c128_ref[q]
        diff_f = c_f_hi - f_hi
        diff_r = c_r_hi - r_hi
        sound_f = (c_f_hi >= f_hi)
        sound_r = (c_r_hi >= r_hi)
        if not (sound_f and sound_r):
            all_c128_sound = False

        entry = {
            "q": q,
            "ball_B": str(B),
            "ball_flat_re_B": str(flat_tot[q][0]),
            "ball_flat_im_B": str(flat_tot[q][1]),
            "ball_flat_rad_B": str(flat_tot[q][2]),
            "ball_flat_lo_S": str(f_lo),
            "ball_flat_hi_S": str(f_hi),
            "ball_flat_width_S": f_hi - f_lo,
            "ball_rho_re_B": str(rho_tot[q][0]),
            "ball_rho_im_B": str(rho_tot[q][1]),
            "ball_rho_rad_B": str(rho_tot[q][2]),
            "ball_rho_lo_S": str(r_lo),
            "ball_rho_hi_S": str(r_hi),
            "ball_rho_width_S": r_hi - r_lo,
            "ball_max_mat_rad_B": str(max_rad_mat[q]),
            "c128_flat_hi_S": str(c_f_hi),
            "c128_rho_hi_S": str(c_r_hi),
            "diff_flat_c128_minus_ball_hi_S": diff_f,
            "diff_rho_c128_minus_ball_hi_S": diff_r,
            "c128_flat_geq_ball_hi": sound_f,
            "c128_rho_geq_ball_hi": sound_r,
            "in_w17a02_json": q in w17_rows,
        }
        if q in w17_rows:
            sec, row = w17_rows[q]
            j_f_hi = int(row["qw_flat_hi_S"])
            j_r_hi = int(row["qw_rho_hi_S"])
            entry["w17a02_section"] = sec
            entry["w17a02_json_flat_hi_S"] = str(j_f_hi)
            entry["w17a02_json_rho_hi_S"] = str(j_r_hi)
            entry["w17a02_json_matches_c128_ref"] = (j_f_hi == c_f_hi and j_r_hi == c_r_hi)
            entry["diff_flat_json_minus_ball_hi_S"] = j_f_hi - f_hi
            entry["diff_rho_json_minus_ball_hi_S"] = j_r_hi - r_hi
            entry["w17a02_json_flat_geq_ball_hi"] = (j_f_hi >= f_hi)
            entry["w17a02_json_rho_geq_ball_hi"] = (j_r_hi >= r_hi)

        results[str(q)] = entry
        print(
            f"q={q:>4}: "
            f"ball_flat=[{f_lo}, {f_hi}] (w={f_hi - f_lo})  c128_hi={c_f_hi}  diff={diff_f:+d} (sound={sound_f}) | "
            f"ball_rho=[{r_lo}, {r_hi}] (w={r_hi - r_lo})  c128_hi={c_r_hi}  diff={diff_r:+d} (sound={sound_r})"
        )
        if q in w17_rows:
            print(f"        w17a02 JSON match={entry['w17a02_json_matches_c128_ref']} "
                  f"json_diff_flat={entry['diff_flat_json_minus_ball_hi_S']:+d} "
                  f"json_diff_rho={entry['diff_rho_json_minus_ball_hi_S']:+d}")

    total_s = perf_counter() - t0
    out_json = os.path.join(OUT_DIR, "w18a08_ball_midband_results.json")
    payload = {
        "script": os.path.abspath(__file__),
        "M": M,
        "B": str(B),
        "S": str(S),
        "target_primes": TARGET_QS,
        "all_c128_sound_upper_bounds": all_c128_sound,
        "ball_sweep_s": round(ball_dt, 3),
        "total_s": round(total_s, 3),
        "primes": results,
    }
    with open(out_json, "w") as f:
        json.dump(payload, f, indent=2)
    print(f"\nAll c128 sound upper bounds: {all_c128_sound}")
    print(f"Total runtime: {total_s:.2f}s. Wrote {out_json}")


if __name__ == "__main__":
    main()
