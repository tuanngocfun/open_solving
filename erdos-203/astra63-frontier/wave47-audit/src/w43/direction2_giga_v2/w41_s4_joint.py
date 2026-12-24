#!/usr/bin/env python3
"""
Wave 41 Phase-1 Specialist W41-S4:
C++ Bitset 8-Core M_1=180 + Core-Aware factorfree + Forest-on-C^c Joint Engine.
Strict exact integers and fractions.Fraction, safe under python3 -B -O, zero bare asserts.
"""
import argparse
import json
import math
import subprocess
import sys
import time
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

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
from w40_s4_core_ff import split_by_prime_power, combine_sigs

CPP_BIN = "/working_dir/c_39460fd2459116fe/core8_180_joint"


class CppCoreOracle:
    """Batch oracle invoking compiled C++ bitset branch-and-bound engine for C_1 on (Z/MZ)^2."""

    def __init__(self, core_rows, M):
        self.core = tuple(sorted(core_rows, key=lambda r: (r[1], r[0])))
        self.M = M
        self.norms = [(p, e, *norm(p, e, e)) for p, e in self.core]
        self.cache = {}  # (mode, sig1, sig2) -> Fraction

    def resolve(self, queries):
        """queries: iterable of (mode, sig1, sig2) where mode in {0, 1}, sig=(g,a,b)."""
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
        proc = subprocess.run([CPP_BIN], input=payload, capture_output=True, check=True)
        dt = time.monotonic() - t0
        out_lines = proc.stdout.decode().strip().splitlines()
        need(len(out_lines) == len(missing), f"C++ output count mismatch: {len(out_lines)} vs {len(missing)}")
        for key, line in zip(missing, out_lines):
            num_s, den_s, _ = line.split()
            self.cache[key] = F(int(num_s), int(den_s))
        return dt

    def get(self, mode, s1, s2=(1, 0, 0)):
        if s2 < s1:
            s1, s2 = s2, s1
        key = (mode, s1, s2)
        if key not in self.cache:
            self.resolve([key])
        return self.cache[key]


def load_gcd(path, target_L):
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if int(parts[0]) == target_L:
            return int(parts[1], 16)
    raise RuntimeError(f"L={target_L} not found in {path}")


def joint_order(p, L):
    e = L
    for q in ff.pf(e):
        while e % q == 0 and pow(2, e // q, p) == 1 and pow(3, e // q, p) == 1:
            e //= q
    return e


def extract_factorfree_state(L, G, cut):
    """Exact factorization-free extraction of known_rows (p <= cut) and primitive residual prim[e]."""
    ps = ff.sieve(cut)
    es = ff.divs(L)
    gs = {e: math.gcd(math.gcd(G, pow(2, e, G) - 1), pow(3, e, G) - 1) for e in es}
    need(gs[L] == G, f"G validation failed for L={L}")
    prim = {e: gs[e] for e in es}
    for e in es:
        for q in ff.pf(e):
            prim[e] = ff.strip(prim[e], gs[e // q])
    rows = []
    for p in ps:
        if G % p == 0:
            e = joint_order(p, L)
            rows.append((p, e))
            need(prim[e] % p == 0, f"known prime {p} missing from prim[{e}]")
            prim[e] = ff.strip(prim[e], p)
    rows.sort()
    return rows, prim


def prepare_core_aware_buckets(prim, cg, cut):
    """Split each nonempty primitive residual prim[e] into projective-normal CRT buckets for cg."""
    per_order = {}
    all_c1_sigs = set()
    for e, r0 in prim.items():
        if r0 == 1:
            continue
        buckets = [([], r0)]
        for c, M in cg:
            g_tot = math.gcd(M, e)
            pps = []
            x = g_tot
            for q in ff.pf(g_tot):
                qp = 1
                while x % q == 0:
                    x //= q
                    qp *= q
                pps.append((qp, q))
            if not pps:
                buckets = [(sigs + [(1, 0, 0)], bn) for sigs, bn in buckets]
            else:
                cur = [(sigs, [], bn) for sigs, bn in buckets]
                for qp, q in pps:
                    nxt = []
                    for sigs, sub_sigs, bn in cur:
                        for sub_sig, b_part in split_by_prime_power(bn, e, qp, q):
                            nxt.append((sigs, sub_sigs + [sub_sig], b_part))
                    cur = nxt
                buckets = [(sigs + [combine_sigs(sub_sigs)], bn) for sigs, sub_sigs, bn in cur]
        prod_check = 1
        kept = []
        for sigs, bn in buckets:
            need(bn > 1, "empty bucket")
            prod_check *= bn
            cap = ff.capacity(bn, e, cut)
            if cap > 0:
                kept.append((tuple(sigs), cap))
                all_c1_sigs.add(sigs[0])
        need(prod_check == r0, f"bucket product mismatch at e={e}")
        per_order[e] = (r0, kept)
    return per_order, all_c1_sigs


def run_joint_core(L, G, rows, prim, core_primes, cut, label="", skip_pairs=False):
    t0 = time.monotonic()
    core = tuple(r for r in rows if r[0] in core_primes)
    need(len(core) == len(core_primes), f"missing core primes for {label}")
    parts = core_parts(core)
    # Put largest modulus component first (C_1 with M_1=180 or 360)
    cg = tuple(sorted(((c, math.lcm(*(e for _, e in c))) for c in parts), key=lambda t: -t[1]))
    c1, M1 = cg[0]
    oracle1 = CppCoreOracle(c1, M1)

    cset = set(core)
    rest = [r for r in rows if r not in cset]
    n_rest = len(rest)

    # Canonical signatures of rest on all components
    rest_sigs = [tuple(canonical_single(M, p, e) for _, M in cg) for p, e in rest]

    # Prepare core-aware buckets for residual
    t_b0 = time.monotonic()
    per_order, res_c1_sigs = prepare_core_aware_buckets(prim, cg, cut)
    t_buckets = time.monotonic() - t_b0

    # Collect ALL C_1 queries for a single batched C++ call
    q_list = [(0, (1, 0, 0), (1, 0, 0)), (1, (1, 0, 0), (1, 0, 0))]
    for s in rest_sigs:
        q_list.append((0, s[0], (1, 0, 0)))
    for s in res_c1_sigs:
        q_list.append((0, s, (1, 0, 0)))

    pair_keys = set()
    indep_pairs = []
    if not skip_pairs:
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

    # Component full-torus min/max
    c_min_parts = [oracle1.get(0, (1, 0, 0))]
    c_max_parts = [oracle1.get(1, (1, 0, 0))]
    for c, M in cg[1:]:
        H0 = subgroup_single(M, (1, 0, 0))
        c_min_parts.append(get_extreme(c, H0, "min")[0])
        c_max_parts.append(get_extreme(c, H0, "max")[0])

    cv_min = F(1) - math.prod((F(1) - x for x in c_min_parts), start=F(1))
    cv_max = F(1) - math.prod((F(1) - x for x in c_max_parts), start=F(1))

    # Vertex bounds b(p) for rest
    b_vals = []
    for i in range(n_rest):
        p_stay = F(1) - oracle1.get(0, rest_sigs[i][0])
        for idx, (c, M) in enumerate(cg[1:], 1):
            p_stay *= (F(1) - py_residual_min(c, M, rest_sigs[i][idx]))
        b_vals.append(F(1) - p_stay)

    # Term 2a: W38 target_core (super-root)
    es_w38 = []
    r0_idx = n_rest
    for i, bi in enumerate(b_vals):
        if bi > 0:
            es_w38.append((bi / rest[i][1], i, r0_idx))
    for i in range(n_rest):
        for j in range(i):
            if indep(rest[i], rest[j]):
                es_w38.append((F(1, rest[i][1] * rest[j][1]), i, j))
    gain_w38, _ = msf(n_rest + 1, es_w38)
    raw_rest = sum((F(1, e) for _, e in rest), F(0))
    known_tc = cv_max + raw_rest - gain_w38

    # Term 2b: Exact Forest-on-C^c
    rest_cc_raw = sum((F(1, rest[i][1]) * (F(1) - b_vals[i]) for i in range(n_rest)), F(0))
    known_exact = None
    gain_exact = None
    if not skip_pairs:
        es_exact = []
        for i, j, s1, s2 in indep_pairs:
            exact_factor = F(1) - oracle1.get(1, s1, s2)
            for idx, (c, M) in enumerate(cg[1:], 1):
                exact_factor *= (F(1) - py_residual_max_pair(c, M, rest_sigs[i][idx], rest_sigs[j][idx]))
            if exact_factor > 0:
                es_exact.append((exact_factor / (rest[i][1] * rest[j][1]), i, j))
        gain_exact, _ = msf(n_rest, es_exact)
        known_exact = cv_max + rest_cc_raw - gain_exact

    # Term 3: Core-Aware factorfree residual
    known_sorted = sorted(rows, key=lambda r: (r[1], r[0]))
    res_w38 = F(0)
    res_core = F(0)
    res_min = F(0)
    improved_orders = 0
    for e, (r0, kept_buckets) in per_order.items():
        raw = F(ff.capacity(r0, e, cut), e)
        # W38 single-anchor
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

        # Core-aware exact
        ub_core = F(0)
        for sigs, cap in kept_buckets:
            p_stay = F(1) - oracle1.get(0, sigs[0])
            for idx, (c, M) in enumerate(cg[1:], 1):
                p_stay *= (F(1) - py_residual_min(c, M, sigs[idx]))
            ub_core += cap * p_stay / e
        ub_core = min(ub_core, raw)
        res_core += ub_core
        if ub_core < ub_w38:
            improved_orders += 1
        res_min += min(ub_w38, ub_core)

    dt_tot = time.monotonic() - t0
    out = {
        "label": label,
        "L": L,
        "cut": cut,
        "n_known": len(rows),
        "M_parts": [M for _, M in cg],
        "cv_min": cv_min,
        "cv_max": cv_max,
        "n_single_q": len(set(s[0] for s in rest_sigs) | res_c1_sigs),
        "n_pair_q": len(pair_keys),
        "res_w38": res_w38,
        "res_core": res_core,
        "res_min": res_min,
        "improved_orders": improved_orders,
        "known_tc": known_tc,
        "tot_tc_w38ff": known_tc + res_w38,
        "tot_tc_coreff": known_tc + res_min,
        "cpp_s": round(cpp_time, 3),
        "buckets_s": round(t_buckets, 3),
        "total_s": round(dt_tot, 3),
    }
    if not skip_pairs:
        out.update({
            "known_exact": known_exact,
            "gain_exact": gain_exact,
            "tot_joint_w38ff": known_exact + res_w38,
            "tot_joint_full": known_exact + res_min,
        })
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cuts", type=str, default="1000,5000")
    ap.add_argument("--only-L", type=int, default=0)
    ap.add_argument("--cores", type=str, default="C6,C8")
    args = ap.parse_args()

    cuts = [int(x) for x in args.cuts.split(",") if x.strip()]
    core_defs = {
        "C6": {5, 7, 11, 13, 19, 23},
        "C8": {5, 7, 11, 13, 19, 23, 31, 37},
        "C9_73": {5, 7, 11, 13, 19, 23, 31, 37, 73},
        "C9_61": {5, 7, 11, 13, 19, 23, 31, 37, 61},
        "C10": {5, 7, 11, 13, 19, 23, 31, 37, 73, 61},
    }
    active_cores = [x.strip() for x in args.cores.split(",") if x.strip()]

    benchmarks = [
        (7207200, "/working_dir/c_ee61fbcc1949cd77/gcds_w40.txt"),
        (147026880, "/working_dir/c_0e8738e55bd2767e/g_147m.txt"),
        (588107520, "/working_dir/c_0e8738e55bd2767e/g_giga1.txt"),
        (1081080000, "/working_dir/c_0e8738e55bd2767e/g_1081m.txt"),
    ]
    if args.only_L:
        benchmarks = [b for b in benchmarks if b[0] == args.only_L]

    for L, gpath in benchmarks:
        G = load_gcd(gpath, L)
        for cut in cuts:
            t_ex = time.monotonic()
            rows, prim = extract_factorfree_state(L, G, cut)
            dt_ex = time.monotonic() - t_ex
            print(f"\n==================== L = {L:,} | cut = {cut} | known = {len(rows)} | extract = {dt_ex:.2f}s ====================", flush=True)
            for cname in active_cores:
                cset = core_defs[cname]
                res = run_joint_core(L, G, rows, prim, cset, cut, label=cname)
                print(
                    f"  [{cname} M={res['M_parts']}] "
                    f"cv_min={float(res['cv_min']):.6f} ({res['cv_min']}) | "
                    f"cv_max={float(res['cv_max']):.6f} ({res['cv_max']})",
                    flush=True,
                )
                print(
                    f"    queries: single={res['n_single_q']}, pair={res['n_pair_q']} | "
                    f"cpp={res['cpp_s']}s, buckets={res['buckets_s']}s, total={res['total_s']}s",
                    flush=True,
                )
                print(
                    f"    Residual: W38={float(res['res_w38']):.6f} | "
                    f"CoreAware={float(res['res_core']):.6f} | "
                    f"min={float(res['res_min']):.6f} (imp_orders={res['improved_orders']})",
                    flush=True,
                )
                print(
                    f"    known_tc={float(res['known_tc']):.6f} | "
                    f"known_exact(Forest-on-C^c)={float(res['known_exact']):.6f} | "
                    f"gain_exact={float(res['gain_exact']):.6f}",
                    flush=True,
                )
                print(
                    f"    TOTAL tc+W38ff     = {float(res['tot_tc_w38ff']):.6f} ({res['tot_tc_w38ff']})",
                    flush=True,
                )
                print(
                    f"    TOTAL JOINT (FULL) = {float(res['tot_joint_full']):.6f} ({res['tot_joint_full']}) | "
                    f"margin={float(F(1) - res['tot_joint_full']):.6f}",
                    flush=True,
                )


if __name__ == "__main__":
    main()
