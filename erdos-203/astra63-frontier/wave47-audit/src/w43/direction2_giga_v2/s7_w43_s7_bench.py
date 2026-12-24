#!/usr/bin/env python3
"""
Wave 43 Phase-1 Specialist W43-S7:
Uses upgraded core_cmax_joint_v2 (exact 1-step submodular lookahead pruning,
guaranteed timed_out == 0 check via need()) with W40-S4 zero-double-counting
Joint Theorem (Forest-on-C^c + Core-Aware factorfree).
Exact integers and fractions.Fraction, safe under python3 -B -O, zero bare asserts.
"""
import argparse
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

CPP_V2 = "/working_dir/c_39460fd2459116fe/core_cmax_joint_v2"


class CppV2Oracle:
    """Batch oracle invoking core_cmax_joint_v2 with strict timed_out == 0 enforcement."""

    def __init__(self, core_rows, M):
        self.core = tuple(sorted(core_rows, key=lambda r: (r[1], r[0])))
        self.M = M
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
            return 0.0
        lines = [f"{self.M} {len(self.norms)}"]
        for p, e, a, b in self.norms:
            lines.append(f"{p} {e} {a} {b}")
        lines.append(str(len(missing)))
        for mode, s1, s2 in missing:
            lines.append(f"{mode} {s1[0]} {s1[1]} {s1[2]} {s2[0]} {s2[1]} {s2[2]}")
        payload = "\n".join(lines).encode()
        t0 = time.monotonic()
        proc = subprocess.run([CPP_V2, "0", "0"], input=payload, capture_output=True, check=True)
        dt = time.monotonic() - t0
        out_lines = proc.stdout.decode().strip().splitlines()
        need(len(out_lines) == len(missing), f"C++ v2 output mismatch: {len(out_lines)} vs {len(missing)}")
        for key, line in zip(missing, out_lines):
            num_s, den_s, _, to_s = line.split()
            need(int(to_s) == 0, f"C++ v2 timed out on key={key}")
            self.cache[key] = F(int(num_s), int(den_s))
        return dt

    def get(self, mode, s1, s2=(1, 0, 0)):
        if s2 < s1:
            s1, s2 = s2, s1
        key = (mode, s1, s2)
        if key not in self.cache:
            self.resolve([key])
        return self.cache[key]


def run_joint_v2(L, G, rows, prim, core_primes, cut, label=""):
    t0 = time.monotonic()
    core = tuple(r for r in rows if r[0] in core_primes)
    need(len(core) == len(core_primes), f"missing core primes for {label}")
    parts = core_parts(core)
    cg = tuple(sorted(((c, math.lcm(*(e for _, e in c))) for c in parts), key=lambda t: -t[1]))
    c1, M1 = cg[0]
    oracle1 = CppV2Oracle(c1, M1)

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

    cpp_time = oracle1.resolve(q_list)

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

    dt_tot = time.monotonic() - t0
    return dict(
        label=label,
        L=L,
        cut=cut,
        n_known=len(rows),
        M_parts=[M for _, M in cg],
        cv_min=cv_min,
        cv_max=cv_max,
        n_single_q=len(set(s[0] for s in rest_sigs) | res_c1_sigs),
        n_pair_q=len(pair_keys),
        res_w38=res_w38,
        res_core=res_core,
        res_min=res_min,
        imp_orders=imp_orders,
        known_exact=known_exact,
        gain_exact=gain_exact,
        tot_joint_full=known_exact + res_min,
        cpp_s=round(cpp_time, 3),
        buckets_s=round(t_buckets, 3),
        total_s=round(dt_tot, 3),
    )


CORE_DEFS = {
    "C10": {5, 7, 11, 13, 19, 23, 31, 37, 61, 73},
    "C8_41_73": {5, 7, 11, 13, 19, 23, 31, 37, 41, 73},
    "C8_41_61": {5, 7, 11, 13, 19, 23, 31, 37, 41, 61},
    "C9_41_73_61": {5, 7, 11, 13, 19, 23, 31, 37, 41, 73, 61},
}

BENCHMARKS = [
    (1470268800, "/working_dir/c_2e4e004295f7472d/g_1470m.txt"),
    (2940537600, "/working_dir/c_2e4e004295f7472d/g_2940m.txt"),
    (4324320000, "/working_dir/c_60c2779fa0afe659/g_4324m.txt"),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cut", type=int, default=5000)
    ap.add_argument("--cores", type=str, default="C8_41_73")
    ap.add_argument("--only-L", type=int, default=0)
    args = ap.parse_args()

    cores = [x.strip() for x in args.cores.split(",") if x.strip()]
    targets = [b for b in BENCHMARKS if not args.only_L or b[0] == args.only_L]
    for L, gpath in targets:
        G = load_gcd(gpath, L)
        t_ex = time.monotonic()
        rows, prim = extract_factorfree_state(L, G, args.cut)
        dt_ex = time.monotonic() - t_ex
        print(f"\n=== L = {L:,} | cut = {args.cut} | known = {len(rows)} | G_bits = {G.bit_length()} | extract = {dt_ex:.2f}s ===", flush=True)
        for cname in cores:
            res = run_joint_v2(L, G, rows, prim, CORE_DEFS[cname], args.cut, label=cname)
            print(
                f"  [{cname} M={res['M_parts']}] cv_min={float(res['cv_min']):.6f} ({res['cv_min']}) | "
                f"cv_max={float(res['cv_max']):.6f} ({res['cv_max']})",
                flush=True,
            )
            print(
                f"    queries: single={res['n_single_q']}, pair={res['n_pair_q']} | "
                f"cpp_v2={res['cpp_s']}s, buckets={res['buckets_s']}s, total={res['total_s']}s",
                flush=True,
            )
            print(
                f"    Res W38={float(res['res_w38']):.6f} -> CoreAware={float(res['res_core']):.6f} (imp={res['imp_orders']}) | "
                f"known_exact={float(res['known_exact']):.6f} (gain={float(res['gain_exact']):.6f})",
                flush=True,
            )
            print(
                f"    TOTAL JOINT (FULL) = {float(res['tot_joint_full']):.6f} ({res['tot_joint_full']}) | "
                f"margin={float(F(1) - res['tot_joint_full']):.6f}",
                flush=True,
            )


if __name__ == "__main__":
    main()
