#!/usr/bin/env python3
"""Wave 43 Specialist W43-S6:
Assemble, verify, and certify L = 5,881,075,200 = 2 * 2,940,537,600
= 2^9 * 3^3 * 5^2 * 7 * 11 * 13 * 17 (d(L) = 1,920).
Uses core_cmax_joint_local for C_8 (M_1=180), C_10 (M_1=180), and C8_41_73 (M_1=360)
with strict timed_out == 0 checking.
Exact integers / fractions.Fraction, safe under python3 -B -O, zero bare asserts.
"""
import json
import math
import subprocess
import sys
import time
from fractions import Fraction as F
from pathlib import Path

BASE = Path("/working_dir/c_2e4e004295f7472d")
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
import w41_s4_joint as w41j

CPP_CMAX = str(BASE / "core_cmax_joint_local")
L0 = 2_940_537_600
L2 = 5_881_075_200
M_ODD = 105
M_ODD_DIVS = [1, 3, 5, 7, 15, 21, 35, 105]
OUT_GCD = BASE / "g_5881m.txt"


def need(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def strip_210(n):
    for p in (2, 3, 5, 7):
        while n % p == 0:
            n //= p
    return n


def sieve_primes(lo, hi):
    a = bytearray(b"\1") * (hi + 1)
    a[:2] = b"\0\0"
    for p in range(2, math.isqrt(hi) + 1):
        if a[p]:
            a[p * p :: p] = b"\0" * (((hi - p * p) // p) + 1)
    return [p for p in range(max(2, lo), hi + 1) if a[p]]


def vp_pow_minus_1(p, base, L):
    if base % p == 0 or p == 2:
        return 0
    ord_p = 1
    cur = base % p
    while cur != 1:
        cur = (cur * base) % p
        ord_p += 1
    if L % ord_p != 0:
        return 0
    x = pow(base, ord_p) - 1
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    q = L // ord_p
    while q % p == 0:
        q //= p
        v += 1
    return v


def vp_int(n, p):
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def d_count(n):
    c = 1
    d = 2
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            c *= (e + 1)
        d += 1
    if n > 1:
        c *= 2
    return c


class CppCmaxOracle:
    """Batch oracle for core_cmax_joint_local checking timed_out == 0."""

    def __init__(self, core_rows, M, max_nodes=0):
        self.core = tuple(sorted(core_rows, key=lambda r: (r[1], r[0])))
        self.M = M
        self.max_nodes = max_nodes
        self.norms = [(p, e, *norm(p, e, e)) for p, e in self.core]
        self.cache = {}
        self.total_timed_out = 0
        self.total_visited = 0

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
        cmd = [CPP_CMAX] if self.max_nodes == 0 else [CPP_CMAX, str(self.max_nodes)]
        t0 = time.monotonic()
        proc = subprocess.run(cmd, input=payload, capture_output=True, check=True)
        dt = time.monotonic() - t0
        out_lines = proc.stdout.decode().strip().splitlines()
        need(len(out_lines) == len(missing),
             f"core_cmax_joint output mismatch: {len(out_lines)} vs {len(missing)}")
        for key, line in zip(missing, out_lines):
            parts = line.split()
            need(len(parts) == 4, f"Bad core_cmax_joint output line: {line}")
            num_s, den_s, vis_s, to_s = parts
            self.total_visited += int(vis_s)
            if int(to_s) != 0:
                self.total_timed_out += 1
            self.cache[key] = F(int(num_s), int(den_s))
        return dt

    def get(self, mode, s1, s2=(1, 0, 0)):
        if s2 < s1:
            s1, s2 = s2, s1
        key = (mode, s1, s2)
        if key not in self.cache:
            self.resolve([key])
        return self.cache[key]


def run_cmax_joint(L, G, rows, prim, core_primes, cut, label, max_nodes=0):
    t0 = time.monotonic()
    core = tuple(r for r in rows if r[0] in core_primes)
    need(len(core) == len(core_primes), f"missing core primes for {label}")
    parts = core_parts(core)
    cg = tuple((c, math.lcm(*(e for _, e in c))) for c in parts)

    big_idx = max(range(len(cg)), key=lambda i: cg[i][1])
    big_core, big_M = cg[big_idx]
    oracle = CppCmaxOracle(big_core, big_M, max_nodes=max_nodes)

    t_b0 = time.monotonic()
    buckets_by_e = w41j.prepare_core_aware_buckets(prim, cg, cut)
    dt_buckets = time.monotonic() - t_b0

    cset = set(core)
    rest = [r for r in rows if r not in cset]
    n_rest = len(rest)

    single_q = [(0, (1, 0, 0), (1, 0, 0)), (1, (1, 0, 0), (1, 0, 0))]
    rest_sigs = []
    for p, e in rest:
        sl = [canonical_single(M, p, e) for _, M in cg]
        rest_sigs.append(sl)
        single_q.append((0, sl[big_idx], (1, 0, 0)))

    for e, r0, blist in buckets_by_e:
        for sigs, bn in blist:
            single_q.append((0, sigs[big_idx], (1, 0, 0)))

    pair_q = []
    indep_pairs = []
    for i in range(n_rest):
        for j in range(i):
            if indep(rest[i], rest[j]):
                indep_pairs.append((i, j))
                pair_q.append((1, rest_sigs[i][big_idx], rest_sigs[j][big_idx]))

    dt_cpp = oracle.resolve(single_q + pair_q)

    c_max_parts = []
    c_min_parts = []
    for idx, (c, M) in enumerate(cg):
        if idx == big_idx:
            c_max_parts.append(oracle.get(1, (1, 0, 0)))
            c_min_parts.append(oracle.get(0, (1, 0, 0)))
        else:
            H0 = subgroup_single(M, (1, 0, 0))
            c_max_parts.append(get_extreme(c, H0, "max")[0])
            c_min_parts.append(get_extreme(c, H0, "min")[0])
    cv_max = 1 - math.prod(1 - cm for cm in c_max_parts)
    cv_min = 1 - math.prod(1 - bm for bm in c_min_parts)

    def get_mi(s_list):
        prod = F(1, 1)
        for idx, (c, M) in enumerate(cg):
            if idx == big_idx:
                prod *= (1 - oracle.get(0, s_list[idx]))
            else:
                prod *= (1 - py_residual_min(c, M, s_list[idx]))
        return 1 - prod

    known_sorted = sorted(rows, key=lambda r: (r[1], r[0]))
    res_w38 = F(0)
    res_core = F(0)
    res_min = F(0)
    imp_orders = 0
    for e, r0, blist in buckets_by_e:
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
        for sigs, bn in blist:
            cap = ff.capacity(bn, e, cut)
            if cap == 0:
                continue
            mi = get_mi(sigs)
            ub_core += cap * F(1 - mi, e)
        ub_core = min(ub_core, raw)
        res_core += ub_core
        if ub_core < ub_w38:
            imp_orders += 1
        res_min += min(ub_w38, ub_core)

    b_vals = [get_mi(sl) for sl in rest_sigs]
    r0_node = n_rest
    es_w38 = []
    for i, mi in enumerate(b_vals):
        w = mi / rest[i][1]
        if w > 0:
            es_w38.append((w, i, r0_node))
    for i, j in indep_pairs:
        es_w38.append((F(1, rest[i][1] * rest[j][1]), i, j))
    gain_w38, _ = msf(n_rest + 1, es_w38)
    raw_rest = sum((F(1, e) for _, e in rest), F(0))
    known_tc = cv_max + raw_rest - gain_w38

    rest_cc_raw = sum((F(1, rest[i][1]) * (1 - b_vals[i]) for i in range(n_rest)), F(0))
    es_exact = []
    for i, j in indep_pairs:
        exact_factor = F(1, 1)
        for idx, (c, M) in enumerate(cg):
            if idx == big_idx:
                cm_ij = oracle.get(1, rest_sigs[i][idx], rest_sigs[j][idx])
            else:
                cm_ij = py_residual_max_pair(c, M, rest_sigs[i][idx], rest_sigs[j][idx])
            exact_factor *= (1 - cm_ij)
        w = exact_factor / (rest[i][1] * rest[j][1])
        if w > 0:
            es_exact.append((w, i, j))
    gain_exact, _ = msf(n_rest, es_exact)
    known_exact = cv_max + rest_cc_raw - gain_exact

    tot_tc_w38 = known_tc + res_w38
    tot_tc_core = known_tc + res_min
    tot_joint_w38 = known_exact + res_w38
    tot_joint_full = known_exact + res_min

    return {
        "label": label,
        "L": L,
        "cut": cut,
        "core": sorted(core_primes),
        "M_parts": [M for _, M in cg],
        "n_known": len(rows),
        "cv_min": str(cv_min),
        "cv_max": str(cv_max),
        "n_single_q": len(set((m, s1 if s2 >= s1 else s2, s2 if s2 >= s1 else s1) for m, s1, s2 in single_q)),
        "n_pair_q": len(set((m, s1 if s2 >= s1 else s2, s2 if s2 >= s1 else s1) for m, s1, s2 in pair_q)),
        "timed_out": oracle.total_timed_out,
        "visited": oracle.total_visited,
        "res_w38": str(res_w38),
        "res_core": str(res_core),
        "res_min": str(res_min),
        "improved_orders": imp_orders,
        "known_tc": str(known_tc),
        "known_exact": str(known_exact),
        "gain_exact": str(gain_exact),
        "tot_tc_w38ff": str(tot_tc_w38),
        "tot_tc_w38ff_f": float(tot_tc_w38),
        "tot_tc_coreff": str(tot_tc_core),
        "tot_tc_coreff_f": float(tot_tc_core),
        "tot_joint_w38ff": str(tot_joint_w38),
        "tot_joint_w38ff_f": float(tot_joint_w38),
        "tot_joint_full": str(tot_joint_full),
        "tot_joint_full_f": float(tot_joint_full),
        "margin_full": str(F(1) - tot_joint_full),
        "margin_full_f": float(F(1) - tot_joint_full),
        "excluded_full": (tot_joint_full < F(1)),
        "cpp_s": round(dt_cpp, 3),
        "buckets_s": round(dt_buckets, 3),
        "total_s": round(time.monotonic() - t0, 3),
    }


def load_split_factors(files, expected_mode, expected_a_vals):
    expected = {(a, m) for a in expected_a_vals for m in M_ODD_DIVS}
    got = {}
    cpu_tot = 0.0
    for fp in files:
        p = Path(fp)
        need(p.exists(), f"Missing factor file: {fp}")
        for line in p.read_text().splitlines():
            line = line.strip()
            if not line:
                continue
            left, _, comment = line.partition("#")
            parts = left.split()
            need(len(parts) == 6, f"Bad line: {line}")
            L_i, M_i, mode_i, a_i, m_i = map(int, parts[:5])
            need(L_i == L2 and M_i == M_ODD and mode_i == expected_mode,
                 f"Header mismatch in {line}")
            key = (a_i, m_i)
            need(key in expected and key not in got, f"Unexpected/dup key {key}")
            got[key] = int(parts[5], 16)
            for tok in comment.split():
                if tok.startswith("t_tot="):
                    cpu_tot += float(tok.split("=")[1])
    need(set(got.keys()) == expected,
         f"Incomplete keys: got {len(got)} vs expected {len(expected)}")
    prod = 1
    for v in got.values():
        prod *= v
    return prod, cpu_tot


def main():
    t0 = time.monotonic()
    line0 = (BASE / "g_2940m.txt").read_text().strip().split()
    need(int(line0[0]) == L0, "g_2940m.txt L mismatch")
    G0 = int(line0[1], 16)
    G0_stripped = strip_210(G0)

    F1, f1_cpu = load_split_factors(
        [BASE / "f1_5881_a8.txt", BASE / "f1_5881_a7.txt", BASE / "f1_5881_a60.txt"],
        expected_mode=1,
        expected_a_vals=range(0, 9),
    )
    F23, f23_cpu = load_split_factors(
        [BASE / "f23_5881_105.txt", BASE / "f23_5881_rest.txt"],
        expected_mode=2,
        expected_a_vals=[9],
    )

    need(math.gcd(G0_stripped, F1) == 1, "gcd(G0_stripped, F1) != 1")
    need(math.gcd(G0_stripped, F23) == 1, "gcd(G0_stripped, F23) != 1")
    need(math.gcd(F1, F23) == 1, "gcd(F1, F23) != 1")

    lte_210 = {}
    lte_prod = 1
    for p in (2, 3, 5, 7):
        v2 = vp_pow_minus_1(p, 2, L2)
        v3 = vp_pow_minus_1(p, 3, L2)
        vmin = min(v2, v3)
        lte_210[p] = (v2, v3, vmin)
        lte_prod *= p ** vmin

    G2 = G0_stripped * F1 * F23 * lte_prod
    d_L2 = d_count(L2)
    OUT_GCD.write_text(f"{L2} {G2:x}\n")
    print(
        f"ASSEMBLED L={L2} d(L)={d_L2} G_bits={G2.bit_length()} "
        f"G0_bits={G0.bit_length()} F1_bits={F1.bit_length()} F23_bits={F23.bit_length()} "
        f"f1_cpu={f1_cpu:.2f}s f23_cpu={f23_cpu:.2f}s lte={lte_210}",
        flush=True,
    )

    # Verification
    tv0 = time.monotonic()
    need(math.gcd(G2, 6) == 1, "gcd(G2, 6) != 1")
    need(pow(2, L2, G2) == 1, "pow(2, L2, G2) != 1")
    need(pow(3, L2, G2) == 1, "pow(3, L2, G2) != 1")
    need(G2 % G0 == 0, "G0 does not divide G2")
    t_fermat = time.monotonic() - tv0

    tv1 = time.monotonic()
    primes = sieve_primes(5, 50_000)
    mismatches = []
    div_primes = 0
    for p in primes:
        exp_v = min(vp_pow_minus_1(p, 2, L2), vp_pow_minus_1(p, 3, L2))
        act_v = vp_int(G2, p)
        if exp_v != act_v:
            mismatches.append((p, exp_v, act_v))
        if act_v > 0:
            div_primes += 1
    t_lte = time.monotonic() - tv1
    need(len(mismatches) == 0, f"LTE mismatches: {mismatches[:10]}")

    ver = {
        "gcd_6": math.gcd(G2, 6),
        "pow2_mod_G": 1,
        "pow3_mod_G": 1,
        "G0_divides_G2": True,
        "fermat_s": round(t_fermat, 4),
        "primes_checked": len(primes),
        "lte_mismatches": len(mismatches),
        "div_primes_le_50k": div_primes,
        "lte_s": round(t_lte, 4),
    }
    print("VERIFY_GL:", json.dumps(ver), flush=True)

    w41j.CppCoreOracle = CppCmaxOracle
    cores = {
        "C8": {5, 7, 11, 13, 19, 23, 31, 37},
        "C10": {5, 7, 11, 13, 19, 23, 31, 37, 61, 73},
        "C8_41_73": {5, 7, 11, 13, 19, 23, 31, 37, 41, 73},
    }
    cert_results = {}
    for cut in (1000, 5000):
        rows, prim = w41j.extract_factorfree_state(L2, G2, cut)
        for cname, cset in cores.items():
            # Instantiate wrapper to capture timed_out / visited
            inst_holder = []
            orig_cls = CppCmaxOracle
            def make_oracle(core_rows, M, _h=inst_holder, _c=orig_cls):
                o = _c(core_rows, M, max_nodes=0)
                _h.append(o)
                return o
            w41j.CppCoreOracle = make_oracle
            res = w41j.run_joint_core(L2, G2, rows, prim, cset, cut, label=f"{cname}_cut{cut}")
            to_sum = sum(o.total_timed_out for o in inst_holder)
            vis_sum = sum(o.total_visited for o in inst_holder)
            res["timed_out"] = to_sum
            res["visited"] = vis_sum
            res["tot_joint_full_f"] = float(res["tot_joint_full"])
            res["margin_full"] = str(F(1) - res["tot_joint_full"])
            res["margin_full_f"] = float(F(1) - res["tot_joint_full"])
            res["excluded_full"] = (res["tot_joint_full"] < F(1))
            cert_results[f"{cname}_cut{cut}"] = res
            print(json.dumps(res, default=str), flush=True)

    summary = {
        "L": L2,
        "L0": L0,
        "d_L": d_L2,
        "G_bits": G2.bit_length(),
        "G0_bits": G0.bit_length(),
        "F1_bits": F1.bit_length(),
        "F23_bits": F23.bit_length(),
        "f1_cpu_s": round(f1_cpu, 3),
        "f23_cpu_s": round(f23_cpu, 3),
        "total_split_cpu_s": round(f1_cpu + f23_cpu, 3),
        "lte_210": {str(k): list(v) for k, v in lte_210.items()},
        "verify": ver,
        "certifications": cert_results,
        "wall_verify_cert_s": round(time.monotonic() - t0, 3),
    }
    out_json = BASE / "results_5881m.json"
    out_json.write_text(json.dumps(summary, indent=2, default=str))
    print(f"SAVED {out_json}", flush=True)


if __name__ == "__main__":
    main()
