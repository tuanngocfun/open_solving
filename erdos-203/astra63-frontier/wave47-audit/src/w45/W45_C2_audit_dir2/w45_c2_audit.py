#!/usr/bin/env python3
"""
WAVE 45 PHASE-2 INDEPENDENT CROSS-DOMAIN ADVERSARIAL COUNCIL W45-C2
Auditing Direction 2: W45-S5, W45-S6, W45-S7.
Guardrails:
  - python3 -B -O
  - exact integers / fractions.Fraction
  - zero bare asserts
  - RELEASE baselines untouched
  - Erdős Problem #203 remains OPEN
"""
import json
import math
import random
import subprocess
import sys
import time
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, "/working_dir/c_39460fd2459116fe")
sys.path.insert(0, "/working_dir/c_ee61fbcc1949cd77")
sys.path.insert(0, "/working_dir/c_ee61fbcc1949cd77/w38_ref/w38audit/out/factorfree")
import factorfree as ff
from w40_s4_joint import (
    norm,
    indep,
    canonical_single,
    core_parts,
    msf,
    get_extreme,
    subgroup_single,
    residual_min as py_residual_min,
    residual_max_pair as py_residual_max_pair,
)
from w41_s4_joint import (
    load_gcd,
    extract_factorfree_state,
    prepare_core_aware_buckets,
)

S5_V4 = "/working_dir/c_35faeb9658f2a18a/core_cmax_joint_v4"
S6_V4 = "/working_dir/c_f145c1efa7e1fa9c/core_cmax_joint_v4"
V3_BIN = "/working_dir/c_b76d92dfc7923259/core_cmax_joint_v3"

CORE_DEFS = {
    "C8_41_73": {5, 7, 11, 13, 19, 23, 31, 37, 41, 73},
    "C9_41_73_61": {5, 7, 11, 13, 19, 23, 31, 37, 41, 73, 61},
    "C9_41_73_17": {5, 7, 11, 13, 19, 23, 31, 37, 41, 73, 17},
}


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"AUDIT FAILURE: {msg}")


def divisors(n):
    out = []
    d = 1
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            if d * d != n:
                out.append(n // d)
        d += 1
    return sorted(out)


def run_cpp_raw(exe, payload, max_nodes=0, brute=0, timeout_s=60):
    t0 = time.monotonic()
    try:
        proc = subprocess.run(
            [exe, str(max_nodes), str(brute)],
            input=payload,
            capture_output=True,
            check=True,
            timeout=timeout_s,
        )
    except subprocess.TimeoutExpired:
        return None, time.monotonic() - t0, True
    dt = time.monotonic() - t0
    return proc.stdout.decode().strip().splitlines(), dt, False


def eval_joint_cell(L, G_path, core_name, cut, cpp_exe, timeout_s=60, shared_cache=None):
    t0 = time.monotonic()
    G = load_gcd(G_path, L)
    rows, prim = extract_factorfree_state(L, G, cut)
    core_primes = CORE_DEFS[core_name]
    core = tuple(r for r in rows if r[0] in core_primes)
    require(len(core) == len(core_primes), f"missing core primes for {core_name} at L={L}")
    parts = core_parts(core)
    cg = tuple(sorted(((c, math.lcm(*(e for _, e in c))) for c in parts), key=lambda t: -t[1]))
    c1, M1 = cg[0]
    c1_sorted = tuple(sorted(c1, key=lambda r: (r[1], r[0])))
    norms = [(p, e, *norm(p, e, e)) for p, e in c1_sorted]

    cset = set(core)
    rest = [r for r in rows if r not in cset]
    n_rest = len(rest)
    rest_sigs = [tuple(canonical_single(M, p, e) for _, M in cg) for p, e in rest]
    per_order, res_c1_sigs = prepare_core_aware_buckets(prim, cg, cut)

    q_list = [(0, (1, 0, 0), (1, 0, 0)), (1, (1, 0, 0), (1, 0, 0))]
    for s in rest_sigs:
        q_list.append((0, s[0], (1, 0, 0)))
    for s in res_c1_sigs:
        q_list.append((0, s, (1, 0, 0)))

    pair_keys = set()
    indep_pairs = []
    for i in range(n_rest):
        for j in range(i):
            if indep(rest[i], rest[j]):
                s1, s2 = rest_sigs[i][0], rest_sigs[j][0]
                if s2 < s1:
                    s1, s2 = s2, s1
                pair_keys.add((s1, s2))
                indep_pairs.append((i, j, s1, s2))
    for s1, s2 in pair_keys:
        q_list.append((1, s1, s2))

    cache = shared_cache if shared_cache is not None else {}
    uniq = []
    seen = set()
    for mode, s1, s2 in q_list:
        if s2 < s1:
            s1, s2 = s2, s1
        key = (mode, s1, s2)
        if key not in seen and key not in cache:
            seen.add(key)
            uniq.append(key)

    cpp_dt = 0.0
    if uniq:
        lines = [f"{M1} {len(norms)}"]
        for p, e, a, b in norms:
            lines.append(f"{p} {e} {a} {b}")
        lines.append(str(len(uniq)))
        for mode, s1, s2 in uniq:
            lines.append(f"{mode} {s1[0]} {s1[1]} {s1[2]} {s2[0]} {s2[1]} {s2[2]}")
        payload = "\n".join(lines).encode()

        out_lines, cpp_dt, timed_out = run_cpp_raw(cpp_exe, payload, max_nodes=0, brute=0, timeout_s=timeout_s)
        require(not timed_out, f"timeout for {core_name} L={L} cut={cut}")
        require(len(out_lines) == len(uniq), f"line count mismatch for {core_name} L={L} cut={cut}")

        for key, line in zip(uniq, out_lines):
            num_s, den_s, _, to_s = line.split()
            require(int(to_s) == 0, f"timed_out flag != 0 for {core_name} L={L} cut={cut}")
            cache[key] = F(int(num_s), int(den_s))

    def get(mode, s1, s2=(1, 0, 0)):
        if s2 < s1:
            s1, s2 = s2, s1
        return cache[(mode, s1, s2)]

    c_min_parts = [get(0, (1, 0, 0))]
    c_max_parts = [get(1, (1, 0, 0))]
    for c, M in cg[1:]:
        H0 = subgroup_single(M, (1, 0, 0))
        c_min_parts.append(get_extreme(c, H0, "min")[0])
        c_max_parts.append(get_extreme(c, H0, "max")[0])

    cv_min = F(1) - math.prod((F(1) - x for x in c_min_parts), start=F(1))
    cv_max = F(1) - math.prod((F(1) - x for x in c_max_parts), start=F(1))

    b_vals = []
    for i in range(n_rest):
        p_stay = F(1) - get(0, rest_sigs[i][0])
        for idx, (c, M) in enumerate(cg[1:], 1):
            p_stay *= (F(1) - py_residual_min(c, M, rest_sigs[i][idx]))
        b_vals.append(F(1) - p_stay)

    rest_cc_raw = sum((F(1, rest[i][1]) * (F(1) - b_vals[i]) for i in range(n_rest)), F(0))
    es_exact = []
    for i, j, s1, s2 in indep_pairs:
        exact_factor = F(1) - get(1, s1, s2)
        for idx, (c, M) in enumerate(cg[1:], 1):
            exact_factor *= (F(1) - py_residual_max_pair(c, M, rest_sigs[i][idx], rest_sigs[j][idx]))
        if exact_factor > 0:
            es_exact.append((exact_factor / (rest[i][1] * rest[j][1]), i, j))
    gain_exact, _ = msf(n_rest, es_exact)
    known_exact = cv_max + rest_cc_raw - gain_exact

    known_sorted = sorted(rows, key=lambda r: (r[1], r[0]))
    res_min = F(0)
    for e, (r0, kept_buckets) in per_order.items():
        raw = F(ff.capacity(r0, e, cut), e)
        r = r0
        ub_w38 = F(0)
        for p, f in known_sorted:
            good, r = ff.partition_independent(r, e, p, f)
            n = ff.capacity(good, e, cut)
            if n:
                ub_w38 += n * (F(1, e) - F(1, e * f))
            if r == 1:
                break
        n = ff.capacity(r, e, cut)
        if n:
            ub_w38 += n * F(1, e)
        ub_w38 = min(ub_w38, raw)

        ub_core = F(0)
        for sigs, cap in kept_buckets:
            p_stay = F(1) - get(0, sigs[0])
            for idx, (c, M) in enumerate(cg[1:], 1):
                p_stay *= (F(1) - py_residual_min(c, M, sigs[idx]))
            ub_core += cap * p_stay / e
        ub_core = min(ub_core, raw)
        res_min += min(ub_w38, ub_core)

    tot = known_exact + res_min
    margin = F(1) - tot
    return {
        "L": L,
        "core": core_name,
        "cut": cut,
        "M_parts": [M for _, M in cg],
        "timed_out": 0,
        "tot_joint_full": str(tot),
        "tot_joint_float": float(tot),
        "margin": str(margin),
        "margin_float": float(margin),
        "cpp_s": round(cpp_dt, 3),
        "total_s": round(time.monotonic() - t0, 3),
    }


def audit_s5():
    print("\n=== AUDIT 1: W45-S5 (core_cmax_joint_v4 HNF/CRT O(n)) ===")
    # 1A. Differential fuzz (20 instances across M in {6, 12, 20, 24, 36})
    rng = random.Random(45022026)
    m_schedule = [6, 12, 20, 24, 36, 6, 12, 20, 24, 36, 12, 24, 6, 20, 36, 12, 24, 20, 6, 36]
    total_q = 0
    mismatches = 0
    seen_g1g2_gt1 = False
    seen_ab0 = False
    seen_dup = False

    for idx, M in enumerate(m_schedule):
        divs = divisors(M)
        k = rng.randint(2, 4)
        primes = [5, 7, 11, 13, 17, 19]
        specs = []
        for j in range(k):
            e = rng.choice([d for d in divs if d >= 2])
            a = rng.randint(-e, e)
            b = rng.randint(-e, e)
            if a == 0 and b == 0:
                a = 1
            specs.append((primes[j], e, a, b))

        queries = []
        # Force a=0 or b=0 case on first pair
        g1 = rng.choice([d for d in divs if d >= 2])
        g2 = rng.choice([d for d in divs if d >= 2])
        if g1 * g2 > 1:
            seen_g1g2_gt1 = True
        if idx % 2 == 0:
            a1, b1 = 0, 1
            a2, b2 = 1, 0
            seen_ab0 = True
        else:
            a1, b1 = rng.randint(-g1, g1), rng.randint(-g1, g1)
            if a1 == 0 and b1 == 0:
                a1 = 1
            a2, b2 = rng.randint(-g2, g2), rng.randint(-g2, g2)
            if a2 == 0 and b2 == 0:
                b2 = 1
        queries.append((0, g1, a1, b1, g2, a2, b2))
        queries.append((1, g1, a1, b1, g2, a2, b2))
        # Random extra pair
        h1 = rng.choice(divs)
        h2 = rng.choice(divs)
        ha1 = rng.randint(-h1, h1) if h1 > 1 else 0
        hb1 = rng.randint(-h1, h1) if h1 > 1 else 0
        if h1 > 1 and ha1 == 0 and hb1 == 0:
            ha1 = 1
        ha2 = rng.randint(-h2, h2) if h2 > 1 else 0
        hb2 = rng.randint(-h2, h2) if h2 > 1 else 0
        if h2 > 1 and ha2 == 0 and hb2 == 0:
            hb2 = 1
        queries.append((0, h1, ha1, hb1, h2, ha2, hb2))
        queries.append((1, h1, ha1, hb1, h2, ha2, hb2))
        # Explicit duplicate subgroup cache-hit test
        queries.append(queries[0])
        queries.append(queries[1])
        seen_dup = True

        lines = [f"{M} {len(specs)}"]
        for p, e, a, b in specs:
            lines.append(f"{p} {e} {a} {b}")
        lines.append(str(len(queries)))
        for q in queries:
            lines.append(" ".join(str(x) for x in q))
        payload = "\n".join(lines).encode()

        out_v4, _, to4 = run_cpp_raw(S5_V4, payload, 0, 0, 30)
        out_b4, _, tob4 = run_cpp_raw(S5_V4, payload, 0, 1, 60)
        out_v3, _, to3 = run_cpp_raw(V3_BIN, payload, 0, 0, 30)
        require(not to4 and not tob4 and not to3, f"timeout in fuzz inst={idx}")
        for qi, (l4, lb4, l3) in enumerate(zip(out_v4, out_b4, out_v3)):
            n4, d4, _, f4 = map(int, l4.split())
            nb, db, _, fb = map(int, lb4.split())
            n3, d3, _, f3 = map(int, l3.split())
            require(f4 == 0 and fb == 0 and f3 == 0, f"timed_out flag in fuzz inst={idx} q={qi}")
            if (n4, d4) != (nb, db) or (n4, d4) != (n3, d3):
                mismatches += 1
                print(f"  MISMATCH inst={idx} q={qi}: v4={n4}/{d4} brute={nb}/{db} v3={n3}/{d3}")
            total_q += 1

    print(f"  Fuzz: {len(m_schedule)} instances, {total_q} queries, mismatches={mismatches}, g1*g2>1={seen_g1g2_gt1}, a=0/b=0={seen_ab0}, dup_cache={seen_dup}")
    require(mismatches == 0 and seen_g1g2_gt1 and seen_ab0 and seen_dup, "S5 fuzz failed")

    # 1B. Exact Fraction match on 1.470B C8_41_73 @ 1000 and C9_41_73_61 @ 1000
    G1470 = "/working_dir/c_2e4e004295f7472d/g_1470m.txt"
    c8 = eval_joint_cell(1470268800, G1470, "C8_41_73", 1000, S5_V4)
    c9 = eval_joint_cell(1470268800, G1470, "C9_41_73_61", 1000, S5_V4)
    exp_c8 = "227418406991/231567336000"
    exp_c9 = "169688801844563/173212367328000"
    print(f"  1.470B C8_41_73 @1000: {c8['tot_joint_full']} (match={c8['tot_joint_full']==exp_c8}, cpp={c8['cpp_s']}s)")
    print(f"  1.470B C9_41_73_61 @1000: {c9['tot_joint_full']} (match={c9['tot_joint_full']==exp_c9}, cpp={c9['cpp_s']}s)")
    require(c8["tot_joint_full"] == exp_c8, f"C8_41_73 mismatch: {c8['tot_joint_full']}")
    require(c9["tot_joint_full"] == exp_c9, f"C9_41_73_61 mismatch: {c9['tot_joint_full']}")

    return {
        "status": "PASS",
        "fuzz_instances": len(m_schedule),
        "fuzz_queries": total_q,
        "fuzz_mismatches": mismatches,
        "C8_41_73_1470m_1000": c8,
        "C9_41_73_61_1470m_1000": c9,
    }


def audit_s6():
    print("\n=== AUDIT 2: W45-S6 (G_{720} Full Benchmark Matrix) ===")
    mat = json.loads(Path("/working_dir/c_f145c1efa7e1fa9c/w45_s6_g720_matrix.json").read_text())
    core3 = json.loads(Path("/working_dir/c_f145c1efa7e1fa9c/w45_s6_g720_core3.json").read_text())

    # Collect cells from matrix JSON (handle list or dict layout)
    cells = []
    if isinstance(mat, dict) and "cells" in mat:
        cells = mat["cells"]
    elif isinstance(mat, dict) and "results" in mat:
        cells = mat["results"]
    elif isinstance(mat, list):
        cells = mat
    n_total = len(cells)
    n_ok = sum(1 for c in cells if c.get("timed_out", 1) == 0)
    n_to = sum(1 for c in cells if c.get("timed_out", 0) != 0)
    print(f"  Matrix cells: total={n_total}, completed(timed_out=0)={n_ok}, timed_out={n_to}")
    print(f"  core3 top-level keys: {list(core3.keys()) if isinstance(core3, dict) else type(core3).__name__}")
    require(n_total == 60 and n_ok == 30 and n_to == 30, f"Unexpected matrix cell counts: {n_total}/{n_ok}/{n_to}")

    # Index reported cells by (L, label, cut)
    rep = {(c["L"], c["label"], c["cut"]): c for c in cells}

    shared_cache = {}
    warm = eval_joint_cell(1470268800, "/working_dir/c_2e4e004295f7472d/g_1470m.txt", "C9_41_73_17", 1000, S6_V4, timeout_s=180, shared_cache=shared_cache)
    print(f"  Cache warm (1.470B C9_41_73_17 @1000): {warm['tot_joint_full']} (cpp={warm['cpp_s']}s, cached_keys={len(shared_cache)})")

    targets = [
        (2940537600, "/working_dir/c_2e4e004295f7472d/g_2940m.txt", 5000),
        (5881075200, "/working_dir/c_2e4e004295f7472d/g_5881m.txt", 5000),
        (8648640000, "/working_dir/c_60c2779fa0afe659/g_8648m.txt", 5000),
    ]
    recomputed = []
    for L, gp, cut in targets:
        rec = eval_joint_cell(L, gp, "C9_41_73_17", cut, S6_V4, timeout_s=120, shared_cache=shared_cache)
        ref = rep[(L, "C9_41_73_17", cut)]
        ref_tot = ref.get("tot_joint_full_str") or ref.get("tot_joint_full")
        ref_mar = ref.get("margin_str") or ref.get("margin")
        match = (rec["tot_joint_full"] == ref_tot and rec["margin"] == ref_mar and ref["timed_out"] == 0)
        c8_ref = rep[(L, "C8_41_73", cut)]
        c9_61_ref = rep[(L, "C9_41_73_61", cut)]
        c8_tot = F(c8_ref.get("tot_joint_full_str") or c8_ref.get("tot_joint_full"))
        c9_61_tot = F(c9_61_ref.get("tot_joint_full_str") or c9_61_ref.get("tot_joint_full"))
        cur_tot = F(rec["tot_joint_full"])
        strict_imp = (cur_tot < c8_tot and cur_tot < c9_61_tot)
        print(
            f"  L={L:,} @ cut={cut} C9_41_73_17: {rec['tot_joint_full']} "
            f"(float={rec['tot_joint_float']:.9f}, margin={rec['margin_float']:.9f}, "
            f"match={match}, strict_imp_vs_C8_and_C9_61={strict_imp}, cpp={rec['cpp_s']}s)"
        )
        require(match, f"S6 mismatch at L={L} cut={cut}: {rec['tot_joint_full']} vs {ref_tot}")
        require(strict_imp, f"S6 not strictly better at L={L} cut={cut}")
        recomputed.append({
            **rec,
            "matches_reported": match,
            "strict_improvement_vs_C8_41_73": bool(cur_tot < c8_tot),
            "strict_improvement_vs_C9_41_73_61": bool(cur_tot < c9_61_tot),
        })

    return {
        "status": "PASS",
        "matrix_total_cells": n_total,
        "matrix_completed": n_ok,
        "matrix_timed_out": n_to,
        "recomputed_C9_41_73_17": recomputed,
    }


def audit_s7():
    print("\n=== AUDIT 3: W45-S7 (12.972B / 8.821B factors & 8.648B v3 cert) ===")
    L_12972 = 12972960000
    f2_lines = []
    for pth in [
        Path("/working_dir/c_3a06cc978971b511/p_12972_f2_med.txt"),
        Path("/working_dir/c_3a06cc978971b511/p_12972_f2_d143.txt"),
    ]:
        for line in pth.read_text().splitlines():
            line = line.strip()
            if not line:
                continue
            parts = line.split("#")[0].strip().split()
            mode, L0_s, k_s, d_s, g_hex = parts
            f2_lines.append((mode, int(L0_s), int(k_s), int(d_s), int(g_hex, 16)))

    require(len(f2_lines) == 7, f"expected 7 F2 lines, got {len(f2_lines)}")
    bad_pow = 0
    bad_210 = 0
    bad_pair = 0
    g143_div_23167 = False
    for idx, (mode, L0, k, d, g) in enumerate(f2_lines):
        if g > 1:
            if pow(2, L_12972, g) != 1 or pow(3, L_12972, g) != 1:
                bad_pow += 1
            if math.gcd(g, 210) != 1:
                bad_210 += 1
        if d == 143:
            g143_div_23167 = (g % 23167 == 0)
        for jdx in range(idx):
            g_prev = f2_lines[jdx][4]
            if g > 1 and g_prev > 1 and math.gcd(g, g_prev) != 1:
                bad_pair += 1

    print(f"  12.972B F2 (7 factors): bad_pow={bad_pow}, bad_gcd210={bad_210}, bad_pairwise={bad_pair}, g143%23167==0: {g143_div_23167}")
    require(bad_pow == 0 and bad_210 == 0 and bad_pair == 0 and g143_div_23167, "S7 12.972B F2 check failed")

    # 8.821B F1 factors
    f1_path = Path("/working_dir/c_3a06cc978971b511/f1_8821_12m_19m.txt")
    f1_vals = []
    for line in f1_path.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        parts = line.split("#")[0].strip().split()
        f1_vals.append(int(parts[6], 16))
    all_one = (len(f1_vals) == 9 and all(v == 1 for v in f1_vals))
    print(f"  8.821B F1 (9 factors): count={len(f1_vals)}, all_trivial_1={all_one}")
    require(all_one, "S7 8.821B F1 check failed")

    # cert_8648m_v3.json consistency
    cert = json.loads(Path("/working_dir/c_3a06cc978971b511/cert_8648m_v3.json").read_text())
    c8_5k = cert["certifications"]["C8_41_73_cut5000"]
    exp_8648_c8_5k = "135540968347/142702560000"
    ok_cert = (
        cert["L"] == 8648640000
        and cert["gcd_G_6"] == 1
        and cert["pow2_eq_1"] is True
        and cert["pow3_eq_1"] is True
        and cert["G0_divides_G"] is True
        and cert["lte_50k"]["mismatches"] == 0
        and c8_5k["tot_joint_full"] == exp_8648_c8_5k
        and c8_5k["timed_out"] == 0
        and c8_5k["excluded"] is True
    )
    print(f"  cert_8648m_v3.json: C8_41_73@5000={c8_5k['tot_joint_full']} (match={ok_cert}, lte_50k_mismatches={cert['lte_50k']['mismatches']})")
    require(ok_cert, "S7 cert_8648m_v3.json check failed")

    return {
        "status": "PASS",
        "f2_12972m_count": len(f2_lines),
        "f2_12972m_bad_pow": bad_pow,
        "f2_12972m_bad_gcd210": bad_210,
        "f2_12972m_bad_pairwise": bad_pair,
        "g143_divisible_by_23167": g143_div_23167,
        "f1_8821m_count": len(f1_vals),
        "f1_8821m_all_1": all_one,
        "cert_8648m_v3_C8_41_73_cut5000": c8_5k["tot_joint_full"],
        "cert_8648m_v3_lte_50k_mismatches": cert["lte_50k"]["mismatches"],
    }


def main():
    t0 = time.monotonic()
    print("=================================================================")
    print("WAVE 45 PHASE-2 INDEPENDENT ADVERSARIAL COUNCIL W45-C2 AUDIT")
    print("Auditing Direction 2: W45-S5, W45-S6, W45-S7")
    print("=================================================================")
    r_s5 = audit_s5()
    r_s6 = audit_s6()
    r_s7 = audit_s7()
    overall = "PASS" if all(r["status"] == "PASS" for r in (r_s5, r_s6, r_s7)) else "NO-GO"
    out = {
        "council": "W45-C2",
        "auditing": ["W45-S5", "W45-S6", "W45-S7"],
        "verdict": overall,
        "erdos_problem_203_status": "OPEN",
        "elapsed_s": round(time.monotonic() - t0, 2),
        "W45_S5": r_s5,
        "W45_S6": r_s6,
        "W45_S7": r_s7,
    }
    Path("/working_dir/c_4eb26043542fcd24/w45_c2_audit.json").write_text(json.dumps(out, indent=2))
    print(f"\n=== OVERALL VERDICT: {overall} (elapsed {out['elapsed_s']}s) ===")
    print("Saved /working_dir/c_4eb26043542fcd24/w45_c2_audit.json")


if __name__ == "__main__":
    main()
