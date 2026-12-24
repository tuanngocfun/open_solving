#!/usr/bin/env python3
"""
Wave 46 Phase-1 Specialist W46-S5:
Direction 2: core_cmax_joint_v5.cpp — Exact iterative H-translation stabilizer chain,
L1-cache tiled batch gain evaluation, and bounded early-exit popcount.
Uses exact integers and fractions.Fraction, safe under python3 -B -O, zero bare asserts.
RELEASE baselines untouched. Erdos Problem #203 remains OPEN.
"""
import argparse
import json
import math
import random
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

CPP_V4 = "/working_dir/c_35faeb9658f2a18a/core_cmax_joint_v4"
CPP_V5 = "/working_dir/c_68543661c436448b/core_cmax_joint_v5"

CORE_DEFS = {
    "C8_41_73": {5, 7, 11, 13, 19, 23, 31, 37, 41, 73},
    "C9_41_73_61": {5, 7, 11, 13, 19, 23, 31, 37, 41, 73, 61},
    "C9_41_73_17": {5, 7, 11, 13, 19, 23, 31, 37, 41, 73, 17},
    "C10_41_73_17_97": {5, 7, 11, 13, 19, 23, 31, 37, 41, 73, 17, 97},
    "C10_41_73_61_17": {5, 7, 11, 13, 19, 23, 31, 37, 41, 73, 61, 17},
    "C11_41_73_61_17_97": {5, 7, 11, 13, 19, 23, 31, 37, 41, 73, 61, 17, 97},
}

L_TARGET = 1470268800
G_TARGET = "/working_dir/c_2e4e004295f7472d/g_1470m.txt"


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
    dt = time.monotonic() - t0
    lines = proc.stdout.decode().strip().splitlines()
    return lines, dt, False


def run_differential_fuzz(n_instances=36, seed=4605):
    rng = random.Random(seed)
    m_choices = [6, 8, 10, 12, 15, 18, 20, 24, 30, 36]
    total_queries = 0
    mismatches = 0

    for idx in range(n_instances):
        M = rng.choice(m_choices)
        divs = divisors(M)
        k = rng.randint(2, 5)
        specs = []
        primes = [5, 7, 11, 13, 17, 19, 23, 29]
        for j in range(k):
            e = rng.choice([d for d in divs if d >= 2])
            a = rng.randint(-e, e)
            b = rng.randint(-e, e)
            if a == 0 and b == 0:
                a = 1
            specs.append((primes[j % len(primes)], e, a, b))

        queries = []
        n_q_pairs = 2 if idx < 28 else 3
        for _ in range(n_q_pairs):
            g1 = rng.choice(divs)
            a1 = rng.randint(-g1, g1) if g1 > 1 else 0
            b1 = rng.randint(-g1, g1) if g1 > 1 else 0
            if g1 > 1 and a1 == 0 and b1 == 0:
                a1 = rng.choice([0, 1])
                b1 = 1 - a1
            g2 = rng.choice(divs)
            a2 = rng.randint(-g2, g2) if g2 > 1 else 0
            b2 = rng.randint(-g2, g2) if g2 > 1 else 0
            if g2 > 1 and a2 == 0 and b2 == 0:
                a2 = rng.choice([0, 1])
                b2 = 1 - a2
            queries.append((0, g1, a1, b1, g2, a2, b2))
            queries.append((1, g1, a1, b1, g2, a2, b2))
        # Explicitly duplicate first pair with same subgroup (cache hit test)
        queries.append(queries[0])
        queries.append(queries[1])

        lines = [f"{M} {len(specs)}"]
        for p, e, a, b in specs:
            lines.append(f"{p} {e} {a} {b}")
        lines.append(str(len(queries)))
        for q in queries:
            lines.append(" ".join(str(x) for x in q))
        payload = "\n".join(lines).encode()

        out_v5, _, to5 = run_cpp_raw(CPP_V5, payload, max_nodes=0, brute=0, timeout_s=30)
        out_v4, _, to4 = run_cpp_raw(CPP_V4, payload, max_nodes=0, brute=0, timeout_s=30)
        out_b5, _, tob5 = run_cpp_raw(CPP_V5, payload, max_nodes=0, brute=1, timeout_s=60)
        need(not to5 and not to4 and not tob5, f"fuzz timeout at instance {idx}")
        need(
            len(out_v5) == len(queries)
            and len(out_v4) == len(queries)
            and len(out_b5) == len(queries),
            f"fuzz line count mismatch at instance {idx}",
        )

        for qi, (l5, l4, lb5) in enumerate(zip(out_v5, out_v4, out_b5)):
            v5_num, v5_den, _, v5_to = map(int, l5.split())
            v4_num, v4_den, _, v4_to = map(int, l4.split())
            b5_num, b5_den, _, b5_to = map(int, lb5.split())
            need(v5_to == 0 and v4_to == 0 and b5_to == 0, f"fuzz timed_out flag at {idx}/{qi}")
            if (v5_num, v5_den) != (v4_num, v4_den) or (v5_num, v5_den) != (b5_num, b5_den):
                mismatches += 1
                print(
                    f"MISMATCH inst={idx} q={qi} M={M} specs={specs} query={queries[qi]}: "
                    f"v5={v5_num}/{v5_den} v4={v4_num}/{v4_den} brute={b5_num}/{b5_den}",
                    flush=True,
                )
            total_queries += 1

    return dict(
        instances=n_instances,
        queries=total_queries,
        modes=["min (0)", "max (1)"],
        comparisons=["v5 pruned vs v5 brute=1", "v5 pruned vs v4 pruned"],
        mismatches=mismatches,
        seed=seed,
    )


class CppOracle:
    def __init__(self, core_rows, M, cpp_exe, max_nodes=0, timeout_s=120):
        self.core = tuple(sorted(core_rows, key=lambda r: (r[1], r[0])))
        self.M = M
        self.cpp_exe = cpp_exe
        self.max_nodes = max_nodes
        self.timeout_s = timeout_s
        self.norms = [(p, e, *norm(p, e, e)) for p, e in self.core]
        self.cache = {}

    def resolve(self, queries):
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
            return 0.0, False
        lines = [f"{self.M} {len(self.norms)}"]
        for p, e, a, b in self.norms:
            lines.append(f"{p} {e} {a} {b}")
        lines.append(str(len(missing)))
        for mode, s1, s2 in missing:
            lines.append(f"{mode} {s1[0]} {s1[1]} {s1[2]} {s2[0]} {s2[1]} {s2[2]}")
        payload = "\n".join(lines).encode()
        out_lines, dt, to = run_cpp_raw(self.cpp_exe, payload, self.max_nodes, 0, self.timeout_s)
        if to:
            return dt, True
        need(len(out_lines) == len(missing), f"C++ output mismatch: {len(out_lines)} vs {len(missing)}")
        for key, line in zip(missing, out_lines):
            num_s, den_s, _, to_s = line.split()
            if int(to_s) != 0:
                return dt, True
            self.cache[key] = F(int(num_s), int(den_s))
        return dt, False

    def get(self, mode, s1, s2=(1, 0, 0)):
        if s2 < s1:
            s1, s2 = s2, s1
        key = (mode, s1, s2)
        if key not in self.cache:
            _, to = self.resolve([key])
            need(not to, f"C++ timed out on key={key}")
        return self.cache[key]


def run_core_bench(L, rows, prim, core_primes, cut, label, cpp_exe, timeout_s=120):
    t0 = time.monotonic()
    core = tuple(r for r in rows if r[0] in core_primes)
    need(len(core) == len(core_primes), f"missing core primes for {label}")
    parts = core_parts(core)
    cg = tuple(sorted(((c, math.lcm(*(e for _, e in c))) for c in parts), key=lambda t: -t[1]))
    c1, M1 = cg[0]
    oracle1 = CppOracle(c1, M1, cpp_exe=cpp_exe, max_nodes=0, timeout_s=timeout_s)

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

    cpp_time, timed_out = oracle1.resolve(q_list)
    if timed_out:
        return dict(
            label=label,
            engine=cpp_exe.split("/")[-1],
            L=L,
            cut=cut,
            n_known=len(rows),
            M_parts=[M for _, M in cg],
            n_single_q=len(set(s[0] for s in rest_sigs) | res_c1_sigs),
            n_pair_q=len(pair_keys),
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
    return dict(
        label=label,
        engine=cpp_exe.split("/")[-1],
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
        total_s=round(time.monotonic() - t0, 3),
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cut", type=int, default=1000)
    ap.add_argument("--timeout-v4", type=int, default=35)
    ap.add_argument("--timeout-v5", type=int, default=120)
    ap.add_argument("--fuzz-instances", type=int, default=36)
    ap.add_argument("--out", type=str, default="/working_dir/c_68543661c436448b/w46_s5_results.json")
    args = ap.parse_args()

    print("=== Step 1: Differential Fuzz Test (v5 vs v5 brute=1 vs v4) ===", flush=True)
    fuzz = run_differential_fuzz(n_instances=args.fuzz_instances)
    print(f"Fuzz complete: {fuzz['instances']} instances, {fuzz['queries']} queries, mismatches={fuzz['mismatches']}", flush=True)
    need(fuzz["mismatches"] == 0, "Differential fuzz failed!")

    print(f"\n=== Step 2: Benchmark L={L_TARGET:,} cut={args.cut} (v5 vs v4) ===", flush=True)
    G = load_gcd(G_TARGET, L_TARGET)
    rows, prim = extract_factorfree_state(L_TARGET, G, args.cut)
    print(f"Extracted known={len(rows)} G_bits={G.bit_length()}", flush=True)

    cores = [
        "C8_41_73",
        "C9_41_73_61",
        "C9_41_73_17",
        "C10_41_73_17_97",
        "C10_41_73_61_17",
        "C11_41_73_61_17_97",
    ]
    comparisons = []
    for cname in cores:
        r4 = run_core_bench(L_TARGET, rows, prim, CORE_DEFS[cname], args.cut, cname, CPP_V4, timeout_s=args.timeout_v4)
        r5 = run_core_bench(L_TARGET, rows, prim, CORE_DEFS[cname], args.cut, cname, CPP_V5, timeout_s=args.timeout_v5)
        speedup = None
        exact_match = None
        if not r4["timed_out"] and not r5["timed_out"]:
            speedup = round(r4["cpp_s"] / r5["cpp_s"], 2) if r5["cpp_s"] > 0 else None
            exact_match = (
                r4["tot_joint_full_str"] == r5["tot_joint_full_str"]
                and r4["cv_min_str"] == r5["cv_min_str"]
                and r4["cv_max_str"] == r5["cv_max_str"]
            )
            need(exact_match, f"Exact Fraction mismatch between v4 and v5 on {cname}")
        comparisons.append(dict(
            label=cname,
            M_parts=r5["M_parts"],
            v4=r4,
            v5=r5,
            speedup_cpp_x=speedup,
            exact_match=exact_match,
        ))
        s4 = f"TIMEOUT({r4['cpp_s']}s)" if r4["timed_out"] else f"{r4['cpp_s']}s tot={r4['tot_joint_full_float']:.6f}"
        s5 = f"TIMEOUT({r5['cpp_s']}s)" if r5["timed_out"] else f"{r5['cpp_s']}s tot={r5['tot_joint_full_float']:.6f}"
        sp = f"{speedup}x" if speedup is not None else ("RESOLVED_FROM_TIMEOUT" if r4["timed_out"] and not r5["timed_out"] else "N/A")
        print(f"  [{cname} M={r5['M_parts']}] v4={s4} | v5={s5} | speedup={sp}", flush=True)

    payload = dict(
        metadata=dict(
            specialist="W46-S5",
            direction="Direction 2: core_cmax_joint_v5.cpp exact iterative H-translation stabilizer chain + L1-cache tiled batch gains + early-exit popcount",
            erdos_problem_203_status="OPEN",
            python_flags="python3 -B -O",
            exact_arithmetic="integers / fractions.Fraction",
            zero_bare_asserts=True,
            release_baselines_untouched=True,
            compiler="g++ -O3 -march=native -std=c++17 -Wall -Wextra (0 warnings)",
        ),
        differential_fuzz=fuzz,
        benchmark_1470m_cut1000=comparisons,
    )
    with open(args.out, "w") as fp:
        json.dump(payload, fp, indent=2)
    print(f"\nSaved {args.out}", flush=True)


if __name__ == "__main__":
    main()
