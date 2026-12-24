#!/usr/bin/env python3
"""
WAVE 46 PHASE-2 INDEPENDENT CROSS-DOMAIN ADVERSARIAL COUNCIL W46-C2
Auditing Direction 2: W46-S5, W46-S6, W46-S7.
Guardrails:
  - Erdős Problem #203 remains OPEN.
  - Run with: python3 -B -O w46_c2_audit.py
  - Exact integers / fractions.Fraction only.
  - Zero bare assert statements.
  - RELEASE baselines untouched.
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

CPP_V4 = "/working_dir/c_35faeb9658f2a18a/core_cmax_joint_v4"
CPP_V5_S5 = "/working_dir/c_68543661c436448b/core_cmax_joint_v5"
CPP_V5_S6 = "/working_dir/c_26255987acde55c6/core_cmax_joint_v5"

CORE_DEFS = {
    "C8_41_73": {5, 7, 11, 13, 19, 23, 31, 37, 41, 73},
    "C9_41_73_17": {5, 7, 11, 13, 19, 23, 31, 37, 41, 73, 17},
    "C10_41_73_17_97": {5, 7, 11, 13, 19, 23, 31, 37, 41, 73, 17, 97},
    "C10_41_73_61_17": {5, 7, 11, 13, 19, 23, 31, 37, 41, 73, 61, 17},
    "C11_41_73_61_17_97": {5, 7, 11, 13, 19, 23, 31, 37, 41, 73, 61, 17, 97},
    "C10_41_73_17_577": {5, 7, 11, 13, 19, 23, 31, 37, 41, 73, 17, 577},
}


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"W46-C2 AUDIT FAILURE: {msg}")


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


def run_cpp_raw(exe, payload, max_nodes=0, brute=0, timeout_s=120):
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
    return proc.stdout.decode().strip().splitlines(), time.monotonic() - t0, False


def fuzz_engine(target_exe, name, n_instances, m_choices, seed, include_root=True):
    rng = random.Random(seed)
    total_queries = 0
    mismatches = 0
    for idx in range(n_instances):
        M = rng.choice(m_choices)
        divs = divisors(M)
        k = rng.randint(2, 4)
        primes = [5, 7, 11, 13, 17, 19, 23, 29]
        specs = []
        for j in range(k):
            e = rng.choice([d for d in divs if d >= 2])
            a = rng.randint(-e, e)
            b = rng.randint(-e, e)
            if a == 0 and b == 0:
                a = 1
            specs.append((primes[j % len(primes)], e, a, b))

        queries = []
        if include_root:
            queries.append((0, 1, 0, 0, 1, 0, 0))
            queries.append((1, 1, 0, 0, 1, 0, 0))
        for _ in range(2):
            g1 = rng.choice(divs)
            a1 = rng.randint(-g1, g1) if g1 > 1 else 0
            b1 = rng.randint(-g1, g1) if g1 > 1 else 0
            if g1 > 1 and a1 == 0 and b1 == 0:
                a1 = 1
            g2 = rng.choice(divs)
            a2 = rng.randint(-g2, g2) if g2 > 1 else 0
            b2 = rng.randint(-g2, g2) if g2 > 1 else 0
            if g2 > 1 and a2 == 0 and b2 == 0:
                b2 = 1
            queries.append((0, g1, a1, b1, g2, a2, b2))
            queries.append((1, g1, a1, b1, g2, a2, b2))

        lines = [f"{M} {len(specs)}"]
        for p, e, a, b in specs:
            lines.append(f"{p} {e} {a} {b}")
        lines.append(str(len(queries)))
        for q in queries:
            lines.append(" ".join(str(x) for x in q))
        payload = "\n".join(lines).encode()

        out_t, _, to_t = run_cpp_raw(target_exe, payload, max_nodes=0, brute=0, timeout_s=30)
        out_b, _, to_b = run_cpp_raw(target_exe, payload, max_nodes=0, brute=1, timeout_s=60)
        out_v4, _, to_v4 = run_cpp_raw(CPP_V4, payload, max_nodes=0, brute=0, timeout_s=30)
        require(not to_t and not to_b and not to_v4, f"{name} fuzz timeout at instance {idx} (M={M})")
        require(len(out_t) == len(queries) and len(out_b) == len(queries) and len(out_v4) == len(queries),
                f"{name} fuzz line count mismatch at instance {idx}")

        for qi, (lt, lb, l4) in enumerate(zip(out_t, out_b, out_v4)):
            tn, td, _, tto = map(int, lt.split())
            bn, bd, _, bto = map(int, lb.split())
            v4n, v4d, _, v4to = map(int, l4.split())
            require(tto == 0 and bto == 0 and v4to == 0, f"{name} timed_out flag at {idx}/{qi}")
            if F(tn, td) != F(bn, bd) or F(tn, td) != F(v4n, v4d):
                mismatches += 1
                print(f"  MISMATCH {name} inst={idx} q={qi} M={M} query={queries[qi]}: "
                      f"target={tn}/{td} brute={bn}/{bd} v4={v4n}/{v4d}", flush=True)
            total_queries += 1

    print(f"  [{name}] fuzz: instances={n_instances}, queries={total_queries}, mismatches={mismatches}", flush=True)
    require(mismatches == 0, f"{name} had {mismatches} fuzz mismatches")
    return {"instances": n_instances, "queries": total_queries, "mismatches": mismatches, "m_choices": m_choices}


def compute_exact_cell(L, g_path, core_label, cut, cpp_exe, timeout_s=120):
    t0 = time.monotonic()
    G = load_gcd(g_path, L)
    rows, prim = extract_factorfree_state(L, G, cut)
    core_primes = CORE_DEFS[core_label]
    core = tuple(r for r in rows if r[0] in core_primes)
    require(len(core) == len(core_primes), f"Missing core primes for {core_label}")
    parts = core_parts(core)
    cg = tuple(sorted(((c, math.lcm(*(e for _, e in c))) for c in parts), key=lambda t: -t[1]))
    c1, M1 = cg[0]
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

    # Deduplicate
    unique_q = []
    seen = set()
    for mode, s1, s2 in q_list:
        if s2 < s1:
            s1, s2 = s2, s1
        key = (mode, s1, s2)
        if key not in seen:
            seen.add(key)
            unique_q.append(key)

    norms = [(p, e, *norm(p, e, e)) for p, e in sorted(c1, key=lambda r: (r[1], r[0]))]
    lines = [f"{M1} {len(norms)}"]
    for p, e, a, b in norms:
        lines.append(f"{p} {e} {a} {b}")
    lines.append(str(len(unique_q)))
    for mode, s1, s2 in unique_q:
        lines.append(f"{mode} {s1[0]} {s1[1]} {s1[2]} {s2[0]} {s2[1]} {s2[2]}")
    payload = "\n".join(lines).encode()
    out_lines, cpp_dt, to = run_cpp_raw(cpp_exe, payload, max_nodes=0, brute=0, timeout_s=timeout_s)
    require(not to, f"Timeout recomputing {core_label} L={L} cut={cut}")
    require(len(out_lines) == len(unique_q), f"Line count mismatch for {core_label}")
    cache = {}
    for key, line in zip(unique_q, out_lines):
        ns, ds, _, to_s = line.split()
        require(int(to_s) == 0, f"timed_out=1 for {core_label}")
        cache[key] = F(int(ns), int(ds))

    def get_c(mode, s1, s2=(1, 0, 0)):
        if s2 < s1:
            s1, s2 = s2, s1
        return cache[(mode, s1, s2)]

    c_min_parts = [get_c(0, (1, 0, 0))]
    c_max_parts = [get_c(1, (1, 0, 0))]
    for c, M in cg[1:]:
        H0 = subgroup_single(M, (1, 0, 0))
        c_min_parts.append(get_extreme(c, H0, "min")[0])
        c_max_parts.append(get_extreme(c, H0, "max")[0])
    cv_max = F(1) - math.prod((F(1) - x for x in c_max_parts), start=F(1))

    b_vals = []
    for i in range(n_rest):
        p_stay = F(1) - get_c(0, rest_sigs[i][0])
        for idx, (c, M) in enumerate(cg[1:], 1):
            p_stay *= (F(1) - py_residual_min(c, M, rest_sigs[i][idx]))
        b_vals.append(F(1) - p_stay)
    rest_cc_raw = sum((F(1, rest[i][1]) * (F(1) - b_vals[i]) for i in range(n_rest)), F(0))
    es_exact = []
    for i, j, s1, s2 in indep_pairs:
        ef = F(1) - get_c(1, s1, s2)
        for idx, (c, M) in enumerate(cg[1:], 1):
            ef *= (F(1) - py_residual_max_pair(c, M, rest_sigs[i][idx], rest_sigs[j][idx]))
        if ef > 0:
            es_exact.append((ef / (rest[i][1] * rest[j][1]), i, j))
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
            p_stay = F(1) - get_c(0, sigs[0])
            for idx, (c, M) in enumerate(cg[1:], 1):
                p_stay *= (F(1) - py_residual_min(c, M, sigs[idx]))
            ub_core += cap * p_stay / e
        ub_core = min(ub_core, raw)
        res_min += min(ub_w38, ub_core)

    tot = known_exact + res_min
    margin = F(1) - tot
    return {
        "core": core_label,
        "L": L,
        "cut": cut,
        "tot": str(tot),
        "margin": str(margin),
        "known_exact": str(known_exact),
        "res_min": str(res_min),
        "cpp_s": round(cpp_dt, 3),
        "total_s": round(time.monotonic() - t0, 3),
    }


def parse_3l(path):
    rows = []
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        toks = line.split("#", 1)[0].strip().split()
        rows.append({"mode": toks[0], "L0": int(toks[1]), "D": int(toks[2]), "d": int(toks[3]), "g": int(toks[4], 16), "g_hex": toks[4]})
    return rows


def parse_3l_81(path):
    rows = []
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        toks = line.split("#", 1)[0].strip().split()
        rows.append({"L": int(toks[0]), "M_other": int(toks[1]), "mode": toks[2], "a": int(toks[3]), "b": int(toks[4]), "m": int(toks[5]), "g": int(toks[6], 16), "g_hex": toks[6]})
    return rows


def main():
    t_start = time.perf_counter()
    print("=========================================================================")
    print("WAVE 46 PHASE-2 ADVERSARIAL AUDIT W46-C2 (Direction 2: S5, S6, S7)")
    print("=========================================================================")

    # 1. Audit W46-S5
    print("\n=== AUDIT 1: W46-S5 (core_cmax_joint_v5 H-translation & L1-tiled) ===", flush=True)
    s5_res = json.loads(Path("/working_dir/c_68543661c436448b/w46_s5_results.json").read_text())
    s5_fuzz = fuzz_engine(CPP_V5_S5, "W46-S5", n_instances=18, m_choices=[6, 12, 20, 24, 36], seed=46201)

    g_1470 = "/working_dir/c_2e4e004295f7472d/g_1470m.txt"
    c8_re = compute_exact_cell(1470268800, g_1470, "C8_41_73", 1000, CPP_V5_S5, timeout_s=60)
    require(c8_re["tot"] == "227418406991/231567336000", f"C8_41_73 mismatch: {c8_re['tot']}")
    print(f"  Exact match C8_41_73 @ 1000: {c8_re['tot']} (cpp={c8_re['cpp_s']}s)", flush=True)

    c9_re = compute_exact_cell(1470268800, g_1470, "C9_41_73_17", 1000, CPP_V5_S5, timeout_s=120)
    require(c9_re["tot"] == "987482180941/1018896278400", f"C9_41_73_17 mismatch: {c9_re['tot']}")
    print(f"  Exact match C9_41_73_17 @ 1000: {c9_re['tot']} (cpp={c9_re['cpp_s']}s)", flush=True)

    # 2. Audit W46-S6
    print("\n=== AUDIT 2: W46-S6 (G_{720} C10/C11 Engine & 50-Cell Matrix) ===", flush=True)
    s6_fuzz = fuzz_engine(CPP_V5_S6, "W46-S6", n_instances=22, m_choices=[12, 24, 36, 60], seed=46202)

    s6_mat = json.loads(Path("/working_dir/c_26255987acde55c6/w46_s6_g720_c10_c11_matrix.json").read_text())
    cells = s6_mat["results"]
    require(len(cells) == 50, f"Expected 50 cells, got {len(cells)}")
    for c in cells:
        require(c.get("timed_out", 1) == 0, f"Cell timed out: {c.get('label')} L={c.get('L')} cut={c.get('cut')}")
        tot = F(c["tot_joint_full_str"])
        mar = F(c["margin_str"])
        ke = F(c["known_exact_str"])
        rm = F(c["res_min_str"])
        require(tot + mar == F(1), f"tot + margin != 1 in {c['label']}")
        require(ke + rm == tot, f"known_exact + res_min != tot in {c['label']}")
    print(f"  Verified ALL 50/50 matrix cells: timed_out==0, tot+margin==1, known_exact+res_min==tot.", flush=True)

    # Lookup table from S6 matrix
    mat_map = {(c["label"], c["L"], c["cut"]): c for c in cells}
    recomp_targets = [
        ("C10_41_73_17_97", 1470268800, g_1470, 5000),
        ("C10_41_73_61_17", 1470268800, g_1470, 5000),
        ("C10_41_73_17_577", 1470268800, g_1470, 5000),
        ("C11_41_73_61_17_97", 8648640000, "/working_dir/c_60c2779fa0afe659/g_8648m.txt", 5000),
    ]
    s6_recomps = []
    for label, L_val, g_path, cut_val in recomp_targets:
        re = compute_exact_cell(L_val, g_path, label, cut_val, CPP_V5_S6, timeout_s=120)
        ref = mat_map[(label, L_val, cut_val)]
        require(re["tot"] == ref["tot_joint_full_str"], f"Mismatch on {label} L={L_val} cut={cut_val}: {re['tot']} vs {ref['tot_joint_full_str']}")
        c9_ref = mat_map[("C9_41_73_17", L_val, cut_val)]
        delta = F(c9_ref["tot_joint_full_str"]) - F(re["tot"])
        require(delta > 0, f"No strict improvement over C9_41_73_17 for {label} L={L_val} cut={cut_val}")
        print(f"  Exact match {label} L={L_val} cut={cut_val}: {re['tot']} (delta vs C9={float(delta):.6f}, cpp={re['cpp_s']}s)", flush=True)
        s6_recomps.append({**re, "delta_vs_C9_41_73_17": str(delta), "delta_float": float(delta)})

    # 3. Audit W46-S7
    print("\n=== AUDIT 3: W46-S7 (12.972B / 8.821B +26 New Cyclotomic Factors) ===", flush=True)
    s7_res = json.loads(Path("/working_dir/c_4faef3e35b0ac4c7/w46_s7_results.json").read_text())

    # 12.972B (L = 12,972,960,000)
    L_12 = 12972960000
    f2_w46 = parse_3l("/working_dir/c_4faef3e35b0ac4c7/p_12972_f2_w46.txt")
    f2_d182 = parse_3l("/working_dir/c_4faef3e35b0ac4c7/p_12972_f2_d182.txt")
    f2_d286 = parse_3l("/working_dir/c_4faef3e35b0ac4c7/p_12972_f2_d286.txt")
    f3_w46 = parse_3l("/working_dir/c_4faef3e35b0ac4c7/p_12972_f3_w46.txt")

    # Verify duplicate d=182 consistency
    d182_a = [r for r in f2_w46 if r["d"] == 182]
    require(len(d182_a) == 1 and len(f2_d182) == 1 and d182_a[0]["g"] == f2_d182[0]["g"], "d=182 consistency check failed")

    all_12_new = f2_w46 + f2_d286 + f3_w46
    require(len(all_12_new) == 17, f"Expected 17 new 12.972B factors, got {len(all_12_new)}")
    for r in all_12_new:
        g = r["g"]
        require(math.gcd(g, 210) == 1, f"12.972B gcd(g,210)!=1 at {r['mode']} d={r['d']}")
        require(g == 1 or (pow(2, L_12, g) == 1 and pow(3, L_12, g) == 1), f"12.972B pow!=1 at {r['mode']} d={r['d']}")
    bad_12 = sum(1 for i in range(len(all_12_new)) for j in range(i + 1, len(all_12_new))
                 if math.gcd(all_12_new[i]["g"], all_12_new[j]["g"]) != 1)
    require(bad_12 == 0, f"12.972B pairwise bad pairs={bad_12}")
    print(f"  Verified ALL 17/17 new 12.972B factors (5 F2 + 12 F3, d=182 dup consistent): gcd(g,210)=1, 2^L=3^L=1, pairwise bad=0.", flush=True)

    # 8.821B (L = 8,821,612,800)
    L_88 = 8821612800
    f1_88 = parse_3l_81("/working_dir/c_4faef3e35b0ac4c7/f1_8821_21m_28m.txt")
    f23_88 = parse_3l_81("/working_dir/c_4faef3e35b0ac4c7/f23_8821_31m_42m.txt")
    all_88_new = f1_88 + f23_88
    require(len(all_88_new) == 9, f"Expected 9 new 8.821B factors, got {len(all_88_new)}")
    for r in all_88_new:
        g = r["g"]
        require(math.gcd(g, 210) == 1, f"8.821B gcd(g,210)!=1 at {r['mode']} ({r['a']},{r['b']},{r['m']})")
        require(g == 1 or (pow(2, L_88, g) == 1 and pow(3, L_88, g) == 1), f"8.821B pow!=1")
    bad_88 = sum(1 for i in range(len(all_88_new)) for j in range(i + 1, len(all_88_new))
                 if math.gcd(all_88_new[i]["g"], all_88_new[j]["g"]) != 1)
    require(bad_88 == 0, f"8.821B pairwise bad pairs={bad_88}")
    print(f"  Verified ALL 9/9 new 8.821B factors (6 F1 + 3 F23): gcd(g,210)=1, 2^L=3^L=1, pairwise bad=0.", flush=True)

    # Honest PARTIAL reporting check
    require(s7_res["L_12972m_advance"]["overall_done"] == 64 and s7_res["L_12972m_advance"]["overall_needed"] == 96, "Bad 12.972B progress")
    require(s7_res["L_8821m_advance"]["overall_done"] == 147 and s7_res["L_8821m_advance"]["overall_needed"] == 180, "Bad 8.821B progress")
    feas = s7_res["new_L_gt_5e9_feasibility"]
    require(feas["conclusion"] == "NO_NEW_L_GT_5E9_FEASIBLE_WITHIN_10M_CHUNKS_250MBIT_CAP", "Unexpected feasibility conclusion")
    require(all(not c["feasible_in_10m_chunk_le_250Mbit"] for c in feas["candidates"]), "Unexpected feasible candidate")
    print(f"  Verified honest PARTIAL reporting: 12.972B=64/96, 8.821B=147/180, 0 invalid <1 bounds claimed.", flush=True)

    elapsed = time.perf_counter() - t_start
    result = {
        "auditor": "W46-C2 (Direction 3 specialist auditing Direction 2)",
        "verdict": "PASS",
        "erdos_203_status": "OPEN",
        "elapsed_seconds": round(elapsed, 2),
        "s5_audit": {
            "status": "PASS",
            "fuzz": s5_fuzz,
            "exact_checks": {
                "C8_41_73_1470m_cut1000": c8_re,
                "C9_41_73_17_1470m_cut1000": c9_re,
            },
        },
        "s6_audit": {
            "status": "PASS",
            "fuzz": s6_fuzz,
            "matrix_cells_verified": 50,
            "timed_out_cells": 0,
            "recomputed_cells": s6_recomps,
        },
        "s7_audit": {
            "status": "PASS",
            "new_factors_verified_12972m": 17,
            "new_factors_verified_8821m": 9,
            "total_new_factors_verified": 26,
            "pairwise_bad_12972m": bad_12,
            "pairwise_bad_8821m": bad_88,
            "d182_duplicate_consistent": True,
            "partial_reporting_honest": True,
            "progress_12972m": "64/96",
            "progress_8821m": "147/180",
        },
    }
    out_path = "/working_dir/c_6a39ed10f81dc67f/w46_c2_audit.json"
    with open(out_path, "w") as fp:
        json.dump(result, fp, indent=2)
    print(f"\n=== W46-C2 FINAL VERDICT: PASS ({elapsed:.2f}s) ===")
    print(f"Saved: {out_path}")


if __name__ == "__main__":
    main()
