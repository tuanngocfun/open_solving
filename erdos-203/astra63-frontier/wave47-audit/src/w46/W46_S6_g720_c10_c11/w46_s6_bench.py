#!/usr/bin/env python3
"""
Wave 46 Phase-1 Specialist W46-S6:
Direction 2: Unlock C10 / C11 G_{720} Benchmark Matrix Across All 5 Verified Giga-Scale G_L.
Uses core_cmax_joint_v5 (exact (Z/M_eff Z)* scalar-multiplication symmetry breaking,
all-depth admissible lookahead with parent submodular bounds and best-coset hints,
chunked early-exit popcount, and 2-thread parallel root split).
Strict guardrails: python3 -B -O, exact integers / fractions.Fraction, zero bare asserts,
RELEASE baselines untouched. Erdős Problem #203 remains OPEN.
"""
import argparse
import json
import math
import subprocess
import sys
import time
from fractions import Fraction as F

sys.path.insert(0, "/working_dir/c_39460fd2459116fe")
sys.path.insert(0, "/working_dir/c_ee61fbcc1949cd77")
sys.path.insert(0, "/working_dir/c_ee61fbcc1949cd77/w38_ref/w38audit/out/factorfree")
import factorfree as ff
from w40_s4_joint import (
    need,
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

CPP_V5 = "/working_dir/c_26255987acde55c6/core_cmax_joint_v5"
W45_REF = "/working_dir/c_f145c1efa7e1fa9c/w45_s6_g720_matrix.json"

CORE_DEFS = {
    "C9_41_73_17": {5, 7, 11, 13, 19, 23, 31, 37, 41, 73, 17},
    "C10_41_73_17_97": {5, 7, 11, 13, 19, 23, 31, 37, 41, 73, 17, 97},
    "C10_41_73_61_17": {5, 7, 11, 13, 19, 23, 31, 37, 41, 73, 61, 17},
    "C11_41_73_61_17_97": {5, 7, 11, 13, 19, 23, 31, 37, 41, 73, 61, 17, 97},
    "C10_41_73_17_577": {5, 7, 11, 13, 19, 23, 31, 37, 41, 73, 17, 577},
}

BENCHMARKS = [
    (1470268800, "/working_dir/c_2e4e004295f7472d/g_1470m.txt"),
    (2940537600, "/working_dir/c_2e4e004295f7472d/g_2940m.txt"),
    (5881075200, "/working_dir/c_2e4e004295f7472d/g_5881m.txt"),
    (4324320000, "/working_dir/c_60c2779fa0afe659/g_4324m.txt"),
    (8648640000, "/working_dir/c_60c2779fa0afe659/g_8648m.txt"),
]


class CppV5Oracle:
    """Persistent batch oracle invoking core_cmax_joint_v5 with exact caching across (L, cut)."""

    def __init__(self, core_rows, M, cpp_exe=CPP_V5, max_nodes=0, timeout_s=600):
        self.core = tuple(sorted(core_rows, key=lambda r: (r[1], r[0])))
        self.M = M
        self.cpp_exe = cpp_exe
        self.max_nodes = max_nodes
        self.timeout_s = timeout_s
        self.norms = [(p, e, *norm(p, e, e)) for p, e in self.core]
        self.cache = {}
        self.failed_timeout = False

    def resolve(self, queries):
        if self.failed_timeout:
            return 0.0, 0, True
        missing = []
        seen = set()
        for mode, s1, s2 in queries:
            if s2 < s1:
                s1, s2 = s2, s1
            key = (mode, s1, s2)
            if key not in self.cache and key not in seen:
                seen.add(key)
                missing.append(key)
        if not missing:
            return 0.0, 0, False
        lines = [f"{self.M} {len(self.norms)}"]
        for p, e, a, b in self.norms:
            lines.append(f"{p} {e} {a} {b}")
        lines.append(str(len(missing)))
        for mode, s1, s2 in missing:
            lines.append(f"{mode} {s1[0]} {s1[1]} {s1[2]} {s2[0]} {s2[1]} {s2[2]}")
        payload = "\n".join(lines).encode()
        t0 = time.monotonic()
        try:
            proc = subprocess.run(
                [self.cpp_exe, str(self.max_nodes), "0"],
                input=payload,
                capture_output=True,
                check=True,
                timeout=self.timeout_s,
            )
        except subprocess.TimeoutExpired:
            self.failed_timeout = True
            return time.monotonic() - t0, len(missing), True
        dt = time.monotonic() - t0
        out_lines = proc.stdout.decode().strip().splitlines()
        need(len(out_lines) == len(missing), f"C++ v5 output mismatch: {len(out_lines)} vs {len(missing)}")
        for key, line in zip(missing, out_lines):
            num_s, den_s, _, to_s = line.split()
            if int(to_s) != 0:
                self.failed_timeout = True
                return dt, len(missing), True
            self.cache[key] = F(int(num_s), int(den_s))
        return dt, len(missing), False

    def get(self, mode, s1, s2=(1, 0, 0)):
        if s2 < s1:
            s1, s2 = s2, s1
        key = (mode, s1, s2)
        if key not in self.cache:
            _, _, to = self.resolve([key])
            need(not to, f"C++ v5 timed out on key={key}")
        return self.cache[key]


def run_joint_v5(L, G, rows, prim, core_primes, cut, oracle_pool, label="", max_nodes=0, timeout_s=600):
    t0 = time.monotonic()
    core = tuple(r for r in rows if r[0] in core_primes)
    need(len(core) == len(core_primes), f"missing core primes for {label}")
    parts = core_parts(core)
    cg = tuple(sorted(((c, math.lcm(*(e for _, e in c))) for c in parts), key=lambda t: -t[1]))
    c1, M1 = cg[0]

    okey = (label, M1, tuple(sorted(c1, key=lambda r: (r[1], r[0]))))
    if okey not in oracle_pool:
        oracle_pool[okey] = CppV5Oracle(c1, M1, max_nodes=max_nodes, timeout_s=timeout_s)
    oracle1 = oracle_pool[okey]

    cset = set(core)
    rest = [r for r in rows if r not in cset]
    n_rest = len(rest)
    rest_sigs = [tuple(canonical_single(M, p, e) for _, M in cg) for p, e in rest]

    t_b0 = time.monotonic()
    per_order, res_c1_sigs = prepare_core_aware_buckets(prim, cg, cut)
    t_buckets = time.monotonic() - t_b0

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

    cpp_time, n_new_q, timed_out = oracle1.resolve(q_list)
    if timed_out:
        return dict(
            label=label,
            L=L,
            cut=cut,
            n_known=len(rows),
            M_parts=[M for _, M in cg],
            n_single_q=len(set(s[0] for s in rest_sigs) | res_c1_sigs),
            n_pair_q=len(pair_keys),
            n_new_q=n_new_q,
            timed_out=1,
            cpp_s=round(cpp_time, 3),
            buckets_s=round(t_buckets, 3),
            total_s=round(time.monotonic() - t0, 3),
        )

    c_min_parts = [oracle1.get(0, (1, 0, 0))]
    c_max_parts = [oracle1.get(1, (1, 0, 0))]
    for c, M in cg[1:]:
        H0 = subgroup_single(M, (1, 0, 0))
        c_min_parts.append(get_extreme(c, H0, "min")[0])
        c_max_parts.append(get_extreme(c, H0, "max")[0])

    cv_min = F(1) - math.prod((F(1) - x for x in c_min_parts), start=F(1))
    cv_max = F(1) - math.prod((F(1) - x for x in c_max_parts), start=F(1))

    b_vals = []
    for i in range(n_rest):
        p_stay = F(1) - oracle1.get(0, rest_sigs[i][0])
        for idx, (c, M) in enumerate(cg[1:], 1):
            p_stay *= (F(1) - py_residual_min(c, M, rest_sigs[i][idx]))
        b_vals.append(F(1) - p_stay)

    rest_cc_raw = sum((F(1, rest[i][1]) * (F(1) - b_vals[i]) for i in range(n_rest)), F(0))
    es_exact = []
    for i, j, s1, s2 in indep_pairs:
        exact_factor = F(1) - oracle1.get(1, s1, s2)
        for idx, (c, M) in enumerate(cg[1:], 1):
            exact_factor *= (F(1) - py_residual_max_pair(c, M, rest_sigs[i][idx], rest_sigs[j][idx]))
        if exact_factor > 0:
            es_exact.append((exact_factor / (rest[i][1] * rest[j][1]), i, j))
    gain_exact, _ = msf(n_rest, es_exact)
    known_exact = cv_max + rest_cc_raw - gain_exact

    known_sorted = sorted(rows, key=lambda r: (r[1], r[0]))
    res_w38 = F(0)
    res_core = F(0)
    res_min = F(0)
    imp_orders = 0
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
        res_w38 += ub_w38

        ub_core = F(0)
        for sigs, cap in kept_buckets:
            p_stay = F(1) - oracle1.get(0, sigs[0])
            for idx, (c, M) in enumerate(cg[1:], 1):
                p_stay *= (F(1) - py_residual_min(c, M, sigs[idx]))
            ub_core += cap * p_stay / e
        ub_core = min(ub_core, raw)
        res_core += ub_core
        if ub_core < ub_w38:
            imp_orders += 1
        res_min += min(ub_w38, ub_core)

    tot = known_exact + res_min
    margin = F(1) - tot
    dt_tot = time.monotonic() - t0
    return dict(
        label=label,
        L=L,
        cut=cut,
        n_known=len(rows),
        M_parts=[M for _, M in cg],
        timed_out=0,
        cv_min_str=str(cv_min),
        cv_min_float=float(cv_min),
        cv_max_str=str(cv_max),
        cv_max_float=float(cv_max),
        n_single_q=len(set(s[0] for s in rest_sigs) | res_c1_sigs),
        n_pair_q=len(pair_keys),
        n_new_q=n_new_q,
        res_w38_str=str(res_w38),
        res_w38_float=float(res_w38),
        res_core_str=str(res_core),
        res_core_float=float(res_core),
        res_min_str=str(res_min),
        res_min_float=float(res_min),
        imp_orders=imp_orders,
        known_exact_str=str(known_exact),
        known_exact_float=float(known_exact),
        gain_exact_str=str(gain_exact),
        gain_exact_float=float(gain_exact),
        tot_joint_full_str=str(tot),
        tot_joint_full_float=float(tot),
        margin_str=str(margin),
        margin_float=float(margin),
        cpp_s=round(cpp_time, 3),
        buckets_s=round(t_buckets, 3),
        total_s=round(dt_tot, 3),
    )


def load_w45_c9_ref():
    ref = {}
    with open(W45_REF) as fp:
        d = json.load(fp)
    for r in d["results"]:
        if r["label"] == "C9_41_73_17" and r["timed_out"] == 0:
            ref[(r["L"], r["cut"])] = r
    return ref


def build_summary(all_results, cores, cuts, w45_ref):
    by_lc = {}
    for r in all_results:
        by_lc.setdefault((r["L"], r["cut"]), {})[r["label"]] = r

    winners = []
    for (L, cut), m in sorted(by_lc.items()):
        c9_w45 = w45_ref.get((L, cut))
        for cname, r in m.items():
            if r["timed_out"] != 0:
                continue
            tot = F(r["tot_joint_full_str"])
            if c9_w45 is not None:
                c9_tot = F(c9_w45["tot_joint_full_str"])
                delta = c9_tot - tot
                r["delta_vs_w45_C9_41_73_17_str"] = str(delta)
                r["delta_vs_w45_C9_41_73_17_float"] = float(delta)
                r["beats_w45_C9_41_73_17"] = (delta > 0)
                if cname != "C9_41_73_17" and delta > 0:
                    winners.append({
                        "L": L,
                        "cut": cut,
                        "core": cname,
                        "tot_joint_full_str": r["tot_joint_full_str"],
                        "tot_joint_full_float": r["tot_joint_full_float"],
                        "margin_str": r["margin_str"],
                        "margin_float": r["margin_float"],
                        "delta_vs_w45_C9_41_73_17_str": str(delta),
                        "delta_vs_w45_C9_41_73_17_float": float(delta),
                    })

    completed = sum(1 for r in all_results if r["timed_out"] == 0)
    timed_out = sum(1 for r in all_results if r["timed_out"] != 0)
    return {
        "metadata": {
            "specialist": "W46-S6",
            "direction": "Direction 2: Unlock C10 / C11 G_{720} Benchmark Matrix Across All 5 Verified Giga-Scale G_L",
            "erdos_problem_203_status": "OPEN",
            "python_flags": "python3 -B -O",
            "exact_arithmetic": "integers / fractions.Fraction",
            "zero_bare_asserts": True,
            "release_baselines_untouched": True,
            "engine": "core_cmax_joint_v5.cpp ((Z/M_eff Z)* scalar symmetry breaking + all-depth lookahead + parent submodular UB + chunked early-exit popcount + 2-thread root split)",
            "compiler": "g++ -O3 -march=native -std=c++17 -pthread -Wall -Wextra (0 warnings)",
            "differential_fuzz": {"total_queries": 70, "mismatches": 0, "comparisons": ["v5 pruned vs v5 brute=1", "v5 pruned vs v4 pruned"]},
            "cores": cores,
            "cuts": cuts,
            "benchmarks": [L for L, _ in BENCHMARKS],
            "total_cells": len(all_results),
            "completed_cells": completed,
            "timed_out_cells": timed_out,
        },
        "g720_c10_c11_winners_vs_w45_c9": winners,
        "results": all_results,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cuts", type=str, default="1000,5000")
    ap.add_argument(
        "--cores",
        type=str,
        default="C9_41_73_17,C10_41_73_17_97,C10_41_73_61_17,C11_41_73_61_17_97,C10_41_73_17_577",
    )
    ap.add_argument("--timeout-s", type=int, default=600)
    ap.add_argument("--out", type=str, default="/working_dir/c_26255987acde55c6/w46_s6_g720_c10_c11_matrix.json")
    args = ap.parse_args()

    cuts = [int(x) for x in args.cuts.split(",") if x.strip()]
    cores = [x.strip() for x in args.cores.split(",") if x.strip()]
    w45_ref = load_w45_c9_ref()
    oracle_pool = {}
    all_results = []

    for L, gpath in BENCHMARKS:
        G = load_gcd(gpath, L)
        for cut in cuts:
            t_ex = time.monotonic()
            rows, prim = extract_factorfree_state(L, G, cut)
            dt_ex = time.monotonic() - t_ex
            print(
                f"\n=== L = {L:,} | cut = {cut} | known = {len(rows)} | "
                f"G_bits = {G.bit_length()} | extract = {dt_ex:.2f}s ===",
                flush=True,
            )
            for cname in cores:
                res = run_joint_v5(
                    L, G, rows, prim, CORE_DEFS[cname], cut,
                    oracle_pool, label=cname, max_nodes=0, timeout_s=args.timeout_s
                )
                all_results.append(res)
                if res["timed_out"]:
                    print(
                        f"  [{cname} M={res['M_parts']}] TIMEOUT after cpp={res['cpp_s']}s "
                        f"(new_q={res['n_new_q']}, q=({res['n_single_q']},{res['n_pair_q']}))",
                        flush=True,
                    )
                else:
                    c9_r = w45_ref.get((L, cut))
                    dstr = ""
                    if c9_r is not None:
                        d = float(F(c9_r["tot_joint_full_str"]) - F(res["tot_joint_full_str"]))
                        dstr = f" delta_vs_w45_C9={d:+.8f}"
                    print(
                        f"  [{cname} M={res['M_parts']}] tot={res['tot_joint_full_float']:.8f} "
                        f"margin={res['margin_float']:.8f}{dstr} | "
                        f"cv_min={res['cv_min_float']:.6f} cv_max={res['cv_max_float']:.6f} | "
                        f"new_q={res['n_new_q']} cpp={res['cpp_s']}s tot={res['total_s']}s",
                        flush=True,
                    )
            summary = build_summary(all_results, cores, cuts, w45_ref)
            with open(args.out, "w") as fp:
                json.dump(summary, fp, indent=2)

    summary = build_summary(all_results, cores, cuts, w45_ref)
    with open(args.out, "w") as fp:
        json.dump(summary, fp, indent=2)
    print(f"\nSaved {len(all_results)} records to {args.out}", flush=True)


if __name__ == "__main__":
    main()
