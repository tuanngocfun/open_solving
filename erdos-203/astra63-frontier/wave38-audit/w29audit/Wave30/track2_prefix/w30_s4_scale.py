"""W30-S4: Heavy-16 Upper (q=47..97) Transverse Geometry Scaling at 5M, 30M, and 100M.
Uses exact pure int/Fraction Python preprocessing + exact 256-bit C++17 pair kernel.
Zero float literals, python3 -B -O safe.
"""
from collections import defaultdict
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json
import subprocess
import sys
import time

S = 10**24
DELTA = F(3, 20)
GAP_Q97_NUM = 2803861176583532440473
UPPER_QS = [47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]
WORK_DIR = Path("/working_dir/c_d1536b5d2d7ea189")
KERNEL_BIN = WORK_DIR / "w30_s4_kernel"


def need(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def cdiv(x):
    return -(-x.numerator // x.denominator)


def fdiv(x):
    return x.numerator // x.denominator


def h_uncapped(y, d=DELTA):
    return max(F(0), (y - d) / (1 - d))


def coeff_dir(q, d=DELTA):
    a = q * d
    k = a.numerator // a.denominator + 1
    need(k >= 2, f"delta*q < 1 for q={q}")
    nstar = max(k, (2 * a).numerator // (2 * a).denominator)
    C = (nstar - a) / (q * (1 - d) * comb(nstar, 2))
    C_check = max(h_uncapped(F(s, q), d) / comb(s, 2) for s in range(2, q + 1))
    need(C == C_check, f"C mismatch for q={q}: {C} vs {C_check}")
    N = cdiv(4 / (q * (1 - d) * C)) + 1
    best = None
    for n in range(2, N + 1):
        for m in range(2, n + 1):
            val = (C * comb(n, 2) - h_uncapped(F(n * q - (m - 1), q * q), d)) / comb(m, 2)
            cand = (val, n, m)
            if best is None or cand < best:
                best = cand
    D, n0, m0 = best
    need(F(0) <= D <= C / 2, f"tail gate failed for q={q}: D={D}, C={C}")
    return C, D, n0, m0, N


def load_w28_refs(base_root):
    b = base_root / "wave28_bundle"
    refs = {}
    # w28b01: 47, 53
    d1 = json.loads((b / "w28b01_q43_47_53_modelb_100m_results.json").read_text())
    for q in (47, 53):
        r = d1["results"][str(q)]
        refs[q] = {
            30_000_000: {
                "n_gen": r["parity_30m_verified"]["stats"]["n_gen"],
                "n_adm": r["parity_30m_verified"]["stats"]["n_adm"],
                "n_bad": r["parity_30m_verified"]["stats"]["n_bad"],
                "n_surv": r["parity_30m_verified"]["stats"]["n_surv"],
                "off_mb_hi_S": r["parity_30m_verified"]["m2_decomposition"]["off_mb_hi_S"]["exact_S"],
            },
            100_000_000: {
                "n_gen": r["extended_100m"]["stats"]["n_gen"],
                "n_adm": r["extended_100m"]["stats"]["n_adm"],
                "n_bad": r["extended_100m"]["stats"]["n_bad"],
                "n_surv": r["extended_100m"]["stats"]["n_surv"],
                "off_mb_hi_S": r["extended_100m"]["m2_decomposition"]["off_mb_hi_S"]["exact_S"],
            },
        }
    # w28b02: 59, 61, 67
    d2 = json.loads((b / "w28b02_q59_61_67_modelb_100m_results.json").read_text())
    for q in (59, 61, 67):
        r = d2["results_by_q"][str(q)]
        refs[q] = {
            30_000_000: {
                "n_gen": r["parity_30M_verified"]["stats"]["n_gen"],
                "n_adm": r["parity_30M_verified"]["stats"]["n_adm"],
                "n_bad": r["parity_30M_verified"]["stats"]["n_bad"],
                "n_surv": r["parity_30M_verified"]["stats"]["n_surv"],
            },
            100_000_000: {
                "n_gen": r["extended_100M"]["stats"]["n_gen"],
                "n_adm": r["extended_100M"]["stats"]["n_adm"],
                "n_bad": r["extended_100M"]["stats"]["n_bad"],
                "n_surv": r["extended_100M"]["stats"]["n_surv"],
            },
        }
    # w28b03: 71, 73, 79
    d3 = json.loads((b / "w28b03_q71_73_79_modelb_100m_results.json").read_text())
    for q in (71, 73, 79):
        r = d3["results"][str(q)]
        refs[q] = {
            30_000_000: {
                "n_gen": r["stats_30M"]["n_gen"],
                "n_adm": r["stats_30M"]["n_adm"],
                "n_bad": r["stats_30M"]["n_bad"],
                "n_surv": r["stats_30M"]["n_surv"],
            },
            100_000_000: {
                "n_gen": r["stats_100M"]["n_gen"],
                "n_adm": r["stats_100M"]["n_adm"],
                "n_bad": r["stats_100M"]["n_bad"],
                "n_surv": r["stats_100M"]["n_surv"],
            },
        }
    # w28b04: 83, 89, 97
    d4 = json.loads((b / "w28b04_q83_89_97_modelb_100m_results.json").read_text())
    for q in (83, 89, 97):
        r = d4["results_by_q"][str(q)]
        refs[q] = {
            30_000_000: {
                "n_gen": r["verified_30M"]["stats"]["n_gen"],
                "n_adm": r["verified_30M"]["stats"]["n_adm"],
                "n_bad": r["verified_30M"]["stats"]["n_bad"],
                "n_surv": r["verified_30M"]["stats"]["n_surv"],
            },
            100_000_000: {
                "n_gen": r["extended_100M"]["stats"]["n_gen"],
                "n_adm": r["extended_100M"]["stats"]["n_adm"],
                "n_bad": r["extended_100M"]["stats"]["n_bad"],
                "n_surv": r["extended_100M"]["stats"]["n_surv"],
            },
        }
    return refs


def load_scope(base_root):
    for name in ("w17a01_heavy16_m385.py", "w15b03_heavy16.py", "w21a02_modelb_heavy16.py"):
        p = next(
            p
            for p in (base_root / "redteam_w28" / "prior_w21").rglob(name)
            if not ("staging" in str(p) or "pkgs" in str(p))
        )
        sys.path.insert(0, str(p.parent.resolve()))
    src_path = base_root / "wave28_bundle" / "w28b01_q43_47_53_modelb_100m.py"
    scope = {"__name__": "w30_s4_scale_host"}
    exec(compile(src_path.read_text(), "w28b01-host", "exec"), scope)
    return scope


def run_cpp_kernel(q, survivors, rho_map, scope, alpha_cache, h2_cache, h3_cache):
    aff = scope["aff"]
    mb = scope["mb"]
    v_p = scope["v_p"]
    D0_NUM = scope["D0_NUM"]
    D0_DEN = scope["D0_DEN"]
    rho_int = {k: (v.numerator, v.denominator) for k, v in rho_map.items()}
    r_pow_cache = {}

    def rpow(r, e):
        key = (r, e)
        val = r_pow_cache.get(key)
        if val is None:
            val = r**e
            r_pow_cache[key] = val
        return val

    def get_alpha_H(g2, g2p, g3, g3p):
        k2 = (g2, g2p) if g2 <= g2p else (g2p, g2)
        k3 = (g3, g3p) if g3 <= g3p else (g3p, g3)
        if k2 not in h2_cache:
            h2_cache[k2] = aff.kernel_points(16, k2[0], k2[1])
        if k3 not in h3_cache:
            h3_cache[k3] = aff.kernel_points(9, k3[0], k3[1])
        pts2 = h2_cache[k2]
        pts3 = h3_cache[k3]
        akey = (pts2, pts3)
        if akey not in alpha_cache:
            alpha_cache[akey] = aff.compute_exact_alpha_for_H(pts2, pts3)
        return len(pts2), len(pts3), alpha_cache[akey]

    by_grad = defaultdict(list)
    max_a = 0
    max_b = 0
    max_ng11 = 0
    for p, e, i, a, b, fac, odd_w in survivors:
        if a > max_a:
            max_a = a
        if b > max_b:
            max_b = b
        g2 = aff.normalize_grad(aff.get_gradient(p, e, 2, 4))
        g3 = aff.normalize_grad(aff.get_gradient(p, e, 3, 2))
        vq = v_p(e, q)
        d_odd_no_q = 1
        has_57 = 0
        n_ge11 = 0
        mask = 0
        odd_list = []
        for r, rv in fac:
            if r >= 5:
                rp = rpow(r, rv)
                d_odd_no_q *= rp
                if r == 5 or r == 7:
                    has_57 = 1
                else:
                    n_ge11 += 1
                need(r < 128, f"prime r={r} >= 128 exceeds u128 mask")
                mask |= 1 << r
                g_a, g_b, m_a = mb.get_direction_at_prime_power(p, e, r, rv)
                odd_list.append((r, rv, rp, g_a, g_b, m_a))
        if n_ge11 > max_ng11:
            max_ng11 = n_ge11
        if vq == 1:
            u_q, v_q, _ = mb.get_direction_at_prime_power(p, e, q, 1)
        else:
            u_q, v_q = 0, 0
        by_grad[(g2, g3)].append((a, b, has_57, n_ge11, vq, d_odd_no_q, u_q, v_q, mask, odd_list))

    need(1 + 2 * max_ng11 < 24, f"n_mb_d could reach {1 + 2 * max_ng11}")

    grad_keys = list(by_grad.keys())
    flat_items = []
    groups = []
    for gk in grad_keys:
        lst = by_grad[gk]
        groups.append((len(flat_items), len(lst)))
        flat_items.extend(lst)

    gpairs = []
    for idx1, gk1 in enumerate(grad_keys):
        g2, g3 = gk1
        for idx2 in range(idx1, len(grad_keys)):
            gk2 = grad_keys[idx2]
            g2p, g3p = gk2
            sz2, sz3, alpha_H = get_alpha_H(g2, g2p, g3, g3p)
            num_n = sz2 * sz3
            an_num_n = alpha_H.numerator * D0_NUM * num_n
            aff_base_den = alpha_H.denominator * D0_DEN * 20736
            gpairs.append((idx1, idx2, an_num_n, aff_base_den))

    lines = []
    lines.append(f"{q} {len(flat_items)} {len(groups)} {len(gpairs)} {max_a} {max_b} {S}")
    for aa in range(max_a + 1):
        ca = aa if aa < 4 else 4
        t2 = 1 << (aa - 4 if aa > 4 else 0)
        p2a = 1 << aa
        for bb in range(max_b + 1):
            cb = bb if bb < 2 else 2
            rn, rd = rho_int[(ca, cb)]
            den23 = p2a * (3**bb)
            tail_den = t2 * (3 ** (bb - 2 if bb > 2 else 0))
            need(rd * den23 < (1 << 128), "rd_den23 exceeds u128")
            lines.append(f"{rn} {rd * den23} {tail_den}")
    for a, b, has_57, n_ge11, vq, dodd, u_q, v_q, mask, odd_list in flat_items:
        lines.append(f"{a} {b} {has_57} {n_ge11} {vq} {dodd} {u_q} {v_q} {mask} {len(odd_list)}")
        for r, rv, rp, g_a, g_b, m_a in odd_list:
            lines.append(f"{r} {rv} {rp} {g_a} {g_b} {m_a}")
    for start, length in groups:
        lines.append(f"{start} {length}")
    for idx1, idx2, an_num_n, aff_base_den in gpairs:
        lines.append(f"{idx1} {idx2} {an_num_n} {aff_base_den}")

    payload = "\n".join(lines) + "\n"
    proc = subprocess.run([str(KERNEL_BIN)], input=payload, text=True, capture_output=True, check=True)
    parts = proc.stdout.strip().split()
    need(len(parts) == 3, f"unexpected kernel output: {proc.stdout!r}")
    return int(parts[0]), int(parts[1]), int(parts[2])


def run_cutoff_all(cutoff, scope, rho, w28_refs, alpha_cache, h2_cache, h3_cache, ref_5m=None):
    print(f"\n=== CUTOFF {cutoff:,} (11 primes q=47..97, restored Model B NO DP1) ===", flush=True)
    res = {}
    tot_saving_frac = F(0)
    tot_saving_floor_S = 0
    t_all = time.monotonic()

    for q in UPPER_QS:
        t0 = time.monotonic()
        data = scope["compute_head_modelb_mr"](q, 385, cutoff, 5000, rho)
        surv = data[-2]
        stats = data[-1]
        t_head = time.monotonic()
        if cutoff in (30_000_000, 100_000_000):
            ref = w28_refs[q][cutoff]
            need(stats["n_gen"] == ref["n_gen"], f"q={q} {cutoff} n_gen mismatch: {stats['n_gen']} vs {ref['n_gen']}")
            need(stats["n_adm"] == ref["n_adm"], f"q={q} {cutoff} n_adm mismatch: {stats['n_adm']} vs {ref['n_adm']}")
            need(stats["n_bad"] == ref["n_bad"], f"q={q} {cutoff} n_bad mismatch: {stats['n_bad']} vs {ref['n_bad']}")
            need(stats["n_surv"] == ref["n_surv"], f"q={q} {cutoff} n_surv mismatch: {stats['n_surv']} vs {ref['n_surv']}")
        off_mb, cross, xcount = run_cpp_kernel(q, surv, rho, scope, alpha_cache, h2_cache, h3_cache)
        need(0 <= cross <= off_mb, f"cross out of range for q={q}")
        if ref_5m is not None:
            r5 = ref_5m["results"][str(q)]
            need(str(off_mb) == r5["off_mb_hi_S"], f"5M off_mb mismatch q={q}: {off_mb} vs {r5['off_mb_hi_S']}")
            need(str(cross) == r5["cross_unit_hi_S"], f"5M cross mismatch q={q}: {cross} vs {r5['cross_unit_hi_S']}")
            need(xcount == r5["cross_unit_count_ordered"], f"5M xcount mismatch q={q}")
        if cutoff in (30_000_000, 100_000_000) and "off_mb_hi_S" in w28_refs[q][cutoff]:
            ref_off = w28_refs[q][cutoff]["off_mb_hi_S"]
            need(str(off_mb) == ref_off, f"q={q} {cutoff} off_mb_hi_S mismatch: {off_mb} vs {ref_off}")
        C, D, n0, m0, N = coeff_dir(q)
        saving_exact = F(q * q, 2 * S) * D * cross
        saving_floor_S = fdiv(saving_exact * S)
        share_bp = (cross * 10000) // off_mb if off_mb > 0 else 0
        elapsed_ms = int((time.monotonic() - t0) * 1000)
        head_ms = int((t_head - t0) * 1000)
        kern_ms = elapsed_ms - head_ms
        res[str(q)] = {
            "cutoff": cutoff,
            "n_gen": stats["n_gen"],
            "n_adm": stats["n_adm"],
            "n_bad": stats["n_bad"],
            "n_surv": stats["n_surv"],
            "census_parity_verified": cutoff in (30_000_000, 100_000_000),
            "off_mb_parity_verified": (cutoff in (30_000_000, 100_000_000) and "off_mb_hi_S" in w28_refs[q][cutoff]),
            "off_mb_hi_S": str(off_mb),
            "cross_unit_hi_S": str(cross),
            "cross_unit_count_ordered": xcount,
            "cross_share_bp": share_bp,
            "C": str(C),
            "D": str(D),
            "saving_exact_fraction": str(saving_exact),
            "saving_floor_S": str(saving_floor_S),
            "head_ms": head_ms,
            "kernel_ms": kern_ms,
            "elapsed_ms": elapsed_ms,
        }
        tot_saving_frac += saving_exact
        tot_saving_floor_S += saving_floor_S
        print(
            f"q={q:2d} gen={stats['n_gen']:5d} adm={stats['n_adm']:5d} bad={stats['n_bad']:5d} surv={stats['n_surv']:4d} "
            f"off_mb_S={off_mb} cross_S={cross} ({share_bp}/10000) xord={xcount} "
            f"save_S={saving_floor_S} head_ms={head_ms} kern_ms={kern_ms}",
            flush=True,
        )

    total_ms = int((time.monotonic() - t_all) * 1000)
    print(f"SUM {cutoff:,}: sum(floor_S)={tot_saving_floor_S} | floor_S(sum)={fdiv(tot_saving_frac * S)} | time_ms={total_ms}", flush=True)
    return {
        "cutoff": cutoff,
        "results": res,
        "s4_sum_floor_S": str(tot_saving_floor_S),
        "s4_exact_floor_S": str(fdiv(tot_saving_frac * S)),
        "s4_exact_fraction": str(tot_saving_frac),
        "total_runtime_ms": total_ms,
    }


def main():
    base_root = Path("/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate")
    scope = load_scope(base_root)
    rho_path = base_root / "redteam_w28" / "prior_w21" / "w17audit" / "deliver" / "rho_table.json"
    rho = {(v["A"], v["B"]): F(v["rho_exact"]) for v in json.loads(rho_path.read_text())["buckets"].values()}
    w28_refs = load_w28_refs(base_root)
    ref_5m = json.loads((WORK_DIR / "w30_s4_5m_results.json").read_text())

    alpha_cache, h2_cache, h3_cache = {}, {}, {}

    # 1. Exact bit-for-bit parity check of C++ kernel vs Python at 5M
    out_5m = run_cutoff_all(5_000_000, scope, rho, w28_refs, alpha_cache, h2_cache, h3_cache, ref_5m=ref_5m)
    print("EXACT 5M C++ VS PYTHON PARITY: PASS (11/11 primes)", flush=True)

    # 2. Scale to 30M with census + off_mb_hi_S parity verification
    out_30m = run_cutoff_all(30_000_000, scope, rho, w28_refs, alpha_cache, h2_cache, h3_cache)
    print("EXACT 30M CENSUS PARITY (11/11) + q=47,53 off_mb_hi_S PARITY: PASS", flush=True)

    # 3. Scale to 100M with census + off_mb_hi_S parity verification
    out_100m = run_cutoff_all(100_000_000, scope, rho, w28_refs, alpha_cache, h2_cache, h3_cache)
    print("EXACT 100M CENSUS PARITY (11/11) + q=47,53 off_mb_hi_S PARITY: PASS", flush=True)

    out = {
        "wave": "W30-S4",
        "delta": str(DELTA),
        "D_prior_5_7_and_ge11": "20/17",
        "model": "restored Model B (NO DP1), true row-support {5,7}",
        "gap_q97_S": str(GAP_Q97_NUM),
        "cutoff_5m": out_5m,
        "cutoff_30m": out_30m,
        "cutoff_100m": out_100m,
    }
    (WORK_DIR / "w30_s4_results.json").write_text(json.dumps(out, indent=2))
    print("\nSaved w30_s4_results.json", flush=True)


if __name__ == "__main__":
    main()
