#!/usr/bin/env python3
"""W30-S5 Trial Sieve 100M..200M Extension (q=29..97).

Pure integer / Fraction arithmetic ONLY. ZERO float literals. python3 -B -O safe.
Read-only over /working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/.
Extends redteam_w28/tail/tail_sieve.py identically to all 16 Heavy-16 primes q=29..97.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import comb, gcd
from pathlib import Path
import json
import sys
import time

BASE_INT = Path("/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate")
PRIOR_W21 = BASE_INT / "redteam_w28" / "prior_w21"
OUT_JSON = Path("/working_dir/c_1e6edb08e3b7f052/w30_s5_tail_sieve_ext.json")

sys.path.insert(
    0,
    str(
        (
            PRIOR_W21
            / "w17audit/w14w15/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
        ).resolve()
    ),
)
import w15b03_heavy16 as h  # noqa: E402

with open(PRIOR_W21 / "w17audit/deliver/rho_table.json", "r") as fp:
    RHO = {(x["A"], x["B"]): F(x["rho_exact"]) for x in json.load(fp)["buckets"].values()}

S = 10**24
D = F(20, 17)
INV_D = 1 / D
L = 100_000_000
U = 200_000_000
HEAVY_QS = (29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97)
ALL_TRIAL_PRIMES = (
    13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
    53, 59, 61, 67, 71, 73, 79, 83, 89, 97,
)
GAP_PRE_Q31_97_S = 2803861176583532440473


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def floor_frac(x):
    return x.numerator // x.denominator


def dec_S(x, places=12):
    sign = "-" if x < 0 else ""
    ax = -x if x < 0 else x
    scaled = (ax * (10**places) + S // 2) // S
    ip = scaled // (10**places)
    fp = scaled % (10**places)
    return f"{sign}{ip}.{fp:0{places}d}"


@lru_cache(None)
def f_kern(A, B):
    return RHO[min(A, 4), min(B, 2)] / (2**A * 3**B)


def is_prime(n):
    if n < 2:
        return False
    if n > 200_000_001:
        raise RuntimeError("MR range")
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for p in (2, 3, 5, 7, 11):
        t = pow(p, d, n)
        if t in (1, n - 1):
            continue
        for _ in range(s - 1):
            t = t * t % n
            if t == n - 1:
                break
        else:
            return False
    return True


@lru_cache(None)
def divfac(fac, is_c2):
    out = [(1, F(1))]
    for r, v in fac:
        if r < 5 or (not is_c2 and r in (5, 7)):
            continue
        scale = F(1) if r in (5, 7) else INV_D
        opts = [
            (r**j, scale * (r**j - r ** (j - 1)) if j > 1 else scale * r - 1)
            for j in range(1, v + 1)
        ]
        if any(x[1] <= 0 for x in opts):
            raise RuntimeError("nonpositive")
        out += [(d * p, hd * hp) for d, hd in out for p, hp in opts]
    return tuple(out)


def c2_exact(q):
    a = F(3 * q, 20)
    n = max(a.numerator // a.denominator + 1, (2 * a.numerator) // a.denominator)
    return (n - a) / (q * F(17, 20) * comb(n, 2))


def val(x):
    if isinstance(x, dict):
        return int(x["exact_S"])
    return int(x)


def get_field(d, *keys):
    for k in keys:
        if k in d:
            return val(d[k])
    raise KeyError(keys)


def load_tail_rem_and_omitted():
    heavy = {}
    for fn in (
        "w27c01_q29_modelb_100m_results.json",
        "w27c02_q31_modelb_100m_results.json",
        "w27c03_q37_41_modelb_100m_results.json",
    ):
        j = json.loads((BASE_INT / "wave27_bundle" / fn).read_text())
        if "extended_100M_modelb" in j:
            heavy[29] = (fn, j["extended_100M_modelb"])
        elif "extended_100M" in j:
            heavy[31] = (fn, j["extended_100M"])
        else:
            for q_s, r in j["results"].items():
                heavy[int(q_s)] = (fn, r)
    for fn in (
        "w28b01_q43_47_53_modelb_100m_results.json",
        "w28b02_q59_61_67_modelb_100m_results.json",
        "w28b03_q71_73_79_modelb_100m_results.json",
        "w28b04_q83_89_97_modelb_100m_results.json",
    ):
        j = json.loads((BASE_INT / "wave28_bundle" / fn).read_text())
        for q_s, r in j.get("results", j.get("results_by_q", {})).items():
            if "extended_100m" in r:
                heavy[int(q_s)] = (fn, r["extended_100m"])
            elif "extended_100M" in r:
                heavy[int(q_s)] = (fn, r["extended_100M"])
            else:
                heavy[int(q_s)] = (fn, r)
    require(tuple(sorted(heavy.keys())) == HEAVY_QS, "Heavy-16 inventory mismatch")

    om_rows = {
        r["q"]: r
        for r in (
            json.loads(line)
            for line in (BASE_INT / "redteam_w28/tail/omitted_correction.log")
            .read_text()
            .splitlines()
            if line.startswith("{")
        )
    }
    require(set(om_rows.keys()) == set(HEAVY_QS), "omitted_correction.log mismatch")

    tail_rem = {}
    tail_src = {}
    om_m2 = {}
    om_surv = {}
    for q in HEAVY_QS:
        fn, r = heavy[q]
        m = r.get("m2_decomposition") or r.get("m2_decomp_raw") or r.get("m2_decomposition_100M")
        tail_rem[q] = get_field(m, "tail_rem_S", "tail_rem", "tail_rem_e_gt_cutoff_plus_d2rem")
        tail_src[q] = fn
        om_m2[q] = int(om_rows[q]["gain_large_d_S"]) + int(om_rows[q]["gain_base_trunc_S"])
        om_surv[q] = int(om_rows[q]["surv"])
    return tail_rem, tail_src, om_m2, om_surv


def run_one(q):
    t0 = time.monotonic()
    RS = tuple(r for r in ALL_TRIAL_PRIMES if r != q)
    require(len(RS) == 19, f"q={q}: expected 19 extra trial divisors")

    m = [defaultdict(lambda: defaultdict(F)) for _ in (0, 1)]
    bad0 = [defaultdict(lambda: defaultdict(F)) for _ in (0, 1)]
    bad1 = [defaultdict(lambda: defaultdict(F)) for _ in (0, 1)]
    hd = [{}, {}]
    n_head = 0
    n_adm = 0
    n_bad = 0
    bad_cls = [0, 0]
    n_orders_head = 0
    n_orders_tail = 0

    for e, fac in h.smooth_orders(q, U):
        v = dict(fac)
        a = v.get(2, 0)
        b = v.get(3, 0)
        has57 = bool(v.get(5, 0) or v.get(7, 0))
        adm = 0
        badcount = 0
        if e <= L:
            n_orders_head += 1
            for i in h.branches(a, b):
                p = i * e + 1
                if gcd(p, 385) != 1:
                    continue
                if (
                    not is_prime(p)
                    or pow(2, e, p) != 1
                    or pow(3, e, p) != 1
                    or any(pow(2, e // r, p) == pow(3, e // r, p) == 1 for r, _ in fac + ((q, 1),))
                ):
                    continue
                adm += 1
                n_head += 1
        else:
            n_orders_tail += 1
            for i in h.branches(a, b):
                p = i * e + 1
                if gcd(p, 385) != 1:
                    continue
                adm += 1
                n_adm += 1
                if any(p % r == 0 for r in RS):
                    badcount += 1
        n_bad += badcount
        bad_cls[has57] += badcount
        if not adm:
            continue
        w = D ** sum(r >= 11 for r, _ in fac) / F(e // (2**a * 3**b))
        oo = tuple((r, k) for r, k in fac if r >= 5)
        for j in (0, 1):
            wj = w * (D if j == 0 and has57 else 1)
            for d, z in divfac(oo, j == 1):
                hd[j][d] = z
                m[j][d][a, b] += adm * wj
                if badcount:
                    (bad1 if has57 else bad0)[j][d][a, b] += badcount * wj

    accum = [F(0), F(0)]
    for j in (0, 1):
        bmap = bad0[j] if j == 0 else bad1[j]
        for d, delta in bmap.items():
            zz = F(0)
            md = m[j][d]
            b0d = bad0[j][d] if j == 1 else None
            for (a, b), x in delta.items():
                for (a2, b2), mv in md.items():
                    residual = 2 * mv - delta.get((a2, b2), 0)
                    if j == 1:
                        residual -= 2 * b0d.get((a2, b2), 0)
                    if residual < 0:
                        raise ArithmeticError(f"negative residual at q={q}, j={j}, d={d}")
                    zz += x * residual * f_kern(max(a, a2), max(b, b2))
            accum[j] += hd[j][d] * zz

    gain = accum[0] + D * accum[1]
    gain_S = floor_frac(gain * S)
    C2 = c2_exact(q)
    save_S = floor_frac(C2 * q * q * F(gain_S, 2))
    elapsed_ms = int((time.monotonic() - t0) * 1000)

    divfac.cache_clear()

    return {
        "q": q,
        "L": L,
        "U": U,
        "RS": list(RS),
        "n_orders_head": n_orders_head,
        "n_orders_tail": n_orders_tail,
        "genuine_head": n_head,
        "admitted_tail": n_adm,
        "bad_tail": n_bad,
        "B0": bad_cls[0],
        "B1": bad_cls[1],
        "divisor_counts": [len(m[0]), len(m[1])],
        "gain_M2_S": gain_S,
        "charge_save_S": save_S,
        "elapsed_ms": elapsed_ms,
    }


def main():
    t_start = time.monotonic()
    tail_rem, tail_src, om_m2, om_surv = load_tail_rem_and_omitted()

    rows = []
    sum_gain_16 = 0
    sum_save_16 = 0
    sum_gain_15 = 0
    sum_save_15 = 0
    sum_head_16 = 0
    sum_adm_16 = 0
    sum_bad_16 = 0
    sum_b0_16 = 0
    sum_b1_16 = 0

    print(
        f"{'q':>3} | {'head':>6} | {'adm':>6} | {'bad':>5} | {'B0':>5} | {'B1':>5} | "
        f"{'gain_M2_S':>24} | {'charge_save_S':>24} | {'rem_after_om+ts_S':>24} | {'ms':>5}",
        flush=True,
    )
    print("-" * 135, flush=True)

    for q in HEAVY_QS:
        row = run_one(q)
        require(row["B0"] + row["B1"] == row["bad_tail"], f"q={q}: B0+B1 != bad_tail")
        require(
            row["genuine_head"] == om_surv[q],
            f"q={q}: genuine_head {row['genuine_head']} != omitted_correction surv {om_surv[q]}",
        )
        rem_pre = tail_rem[q] - om_m2[q]
        rem_post = rem_pre - row["gain_M2_S"]
        require(rem_pre >= 0, f"q={q}: negative tail_rem after omitted")
        require(rem_post >= 0, f"q={q}: gain_M2_S exceeds remaining tail headroom")

        if q == 29:
            require(
                (row["genuine_head"], row["admitted_tail"], row["bad_tail"]) == (3238, 5641, 2018),
                "q=29 census mismatch",
            )
            require(
                (row["B0"], row["B1"]) == (316, 1702),
                "q=29 B0/B1 mismatch",
            )
            require(
                (row["gain_M2_S"], row["charge_save_S"])
                == (175454158253408382596, 390164341410152884407),
                "q=29 exact mismatch",
            )

        row["source_json"] = tail_src[q]
        row["tail_rem_orig_S"] = tail_rem[q]
        row["omitted_m2_total_S"] = om_m2[q]
        row["tail_rem_after_omitted_S"] = rem_pre
        row["tail_rem_after_omitted_and_ts_S"] = rem_post
        row["fits_tail_rem"] = True
        row["zero_overlap_with_e_le_100M"] = True
        rows.append(row)

        sum_gain_16 += row["gain_M2_S"]
        sum_save_16 += row["charge_save_S"]
        sum_head_16 += row["genuine_head"]
        sum_adm_16 += row["admitted_tail"]
        sum_bad_16 += row["bad_tail"]
        sum_b0_16 += row["B0"]
        sum_b1_16 += row["B1"]
        if q != 29:
            sum_gain_15 += row["gain_M2_S"]
            sum_save_15 += row["charge_save_S"]

        print(
            f"{q:>3} | {row['genuine_head']:>6} | {row['admitted_tail']:>6} | {row['bad_tail']:>5} | "
            f"{row['B0']:>5} | {row['B1']:>5} | {row['gain_M2_S']:>24} | "
            f"{row['charge_save_S']:>24} | {rem_post:>24} | {row['elapsed_ms']:>5}",
            flush=True,
        )

    gap_after_15_S = GAP_PRE_Q31_97_S - sum_save_15
    total_ms = int((time.monotonic() - t_start) * 1000)

    out = {
        "scale_S": S,
        "L": L,
        "U": U,
        "num_primes": len(HEAVY_QS),
        "disjointness_proof": (
            "New bad set consists strictly of wheel-admitted rows with 100M < e <= 200M "
            "divisible by at least one of the 19 primes in [13,97]\\{q}. "
            "Old omitted_correction covers strictly e <= 100M. "
            "Within the new tail bad set, B0 (no 5/7 factor) and B1 (has 5 or 7 factor) are disjoint; "
            "for j=1 residual subtracts 2*bad0 to remove pairs touching B0 before removing B1. "
            "q=29 reproduces redteam_w28/tail/tail_sieve.log identically."
        ),
        "totals_16": {
            "genuine_head_sum": sum_head_16,
            "admitted_tail_sum": sum_adm_16,
            "bad_tail_sum": sum_bad_16,
            "B0_sum": sum_b0_16,
            "B1_sum": sum_b1_16,
            "gain_M2_S": sum_gain_16,
            "charge_save_S": sum_save_16,
            "charge_save_dec": dec_S(sum_save_16, 12),
        },
        "totals_15_new_q31_97": {
            "gain_M2_S": sum_gain_15,
            "charge_save_S": sum_save_15,
            "charge_save_dec": dec_S(sum_save_15, 12),
        },
        "prefix_gap_q_le_97": {
            "gap_before_q31_97_S": GAP_PRE_Q31_97_S,
            "gap_before_q31_97_dec": dec_S(GAP_PRE_Q31_97_S, 12),
            "new_q31_97_save_S": sum_save_15,
            "gap_after_q31_97_S": gap_after_15_S,
            "gap_after_q31_97_dec": dec_S(gap_after_15_S, 12),
        },
        "total_elapsed_ms": total_ms,
        "rows": rows,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")

    print("-" * 135, flush=True)
    print(f"16-prime sum: head={sum_head_16}, adm={sum_adm_16}, bad={sum_bad_16}, B0={sum_b0_16}, B1={sum_b1_16}", flush=True)
    print(f"16-prime sum gain_M2_S     = {sum_gain_16} ({dec_S(sum_gain_16, 12)})", flush=True)
    print(f"16-prime sum charge_save_S = {sum_save_16} ({dec_S(sum_save_16, 12)})", flush=True)
    print(f"15-prime NEW (q=31..97) gain_M2_S     = {sum_gain_15} ({dec_S(sum_gain_15, 12)})", flush=True)
    print(f"15-prime NEW (q=31..97) charge_save_S = {sum_save_15} ({dec_S(sum_save_15, 12)})", flush=True)
    print(f"Gap q<=97 before q=31..97  = {GAP_PRE_Q31_97_S} ({dec_S(GAP_PRE_Q31_97_S, 12)})", flush=True)
    print(f"Gap q<=97 after  q=31..97  = {gap_after_15_S} ({dec_S(gap_after_15_S, 12)})", flush=True)
    print(f"ALL CHECKS PASSED in {total_ms} ms. Wrote {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
