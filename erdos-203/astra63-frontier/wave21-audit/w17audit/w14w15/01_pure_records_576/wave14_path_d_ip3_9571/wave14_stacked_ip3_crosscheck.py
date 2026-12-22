#!/usr/bin/env python3
"""
Wave 14A-05 Standalone Certifier: Stacked F(i_p <= 3) Super-Frontier (Path D).

Combines on pinned v9 model (commit a199917f681b88b694f44e266bd4d7fb02974ae7):
  - P = 500,000, H = 8,000,000, i_p <= 3
  - Deduplicated Sound Euler Tail Filter (k in {1, 2, 3}, single tightest e_min per p)
  - Idea B-Exact (pure-integer SPF tail factorization, zero float64)
  - Path D lock truncation (alpha = 20%, beta = 20, 42 freed anchors, strictly stronger
    than Path E beta=23 on idx=552: 9,676 vs 9,394)
  - W2 (p = 71, e = 35) conservative one-shot case split:
      min(Case 1: 71 not in S, Case 2: 71 in S with 35/34 on gcd(e, 35) > 1, +1 slot)
  - Full 576/576 sweep with Gate-1 W_grid >= 0, R_1 == 1, unaliased
    horizon < tail_only_w_last, zero bare asserts, and O(N^2) BF parity on
    top-10 worst phases at both N and N+1 (for both Case 1 and Case 2).

Scope: Distinct fixed primes in finite periodic covers in the pinned v9 model
(pure/noncube branch). Erdos Problem #203 remains OPEN.
"""
from __future__ import annotations

import hashlib
import heapq
import json
import multiprocessing as mp
import sys
import time
from fractions import Fraction as F
from itertools import accumulate
from math import gcd
from pathlib import Path
from typing import Dict, List, Tuple

RELEASE_ROOT = Path("/working_dir/c_05ebc1c45a6b7b9d/artifacts/wave12_release")
INPUTS = RELEASE_ROOT / "inputs"
sys.path[:0] = [
    str(RELEASE_ROOT / "src"),
    str(INPUTS / "dependencies/mod144"),
    str(INPUTS / "dependencies/verifiers"),
]

import strong_sorted_tail as sst
from wave11_gate_v3 import (
    fail_gate,
    iroot_ceil,
    validate_w_grid_gate1,
    verify_no_bare_asserts,
    verify_pinned_inputs,
)

S = sst.S
S2 = sst.S2
INDEX = 3
CUTOFF_P = 500_000
HORIZON_H = 8_000_000
ALPHA_PCT = 20
BETA = 20
W2_PRIME = 71
W2_ORDER = 35
HI_CAP_MAX = 16_000
OUT_DIR = Path(__file__).resolve().parent
OUT_LEDGER = OUT_DIR / "ledger_stacked_ip3_576.jsonl"


def smooth_23(e: int) -> bool:
    for q in (2, 3):
        while e % q == 0:
            e //= q
    return e == 1


def build_spf(limit: int) -> list[int]:
    spf = list(range(limit + 1))
    i = 2
    while i * i <= limit:
        if spf[i] == i:
            for j in range(i * i, limit + 1, i):
                if spf[j] == j:
                    spf[j] = i
        i += 1
    return spf


def verify_euler_filter_0fn(limit: int = 100_000) -> dict:
    primes = [p for p in sst.sieve_primes(limit) if p >= 5]
    genuine_ip3 = 0
    fn = 0
    for p in primes:
        true_e = sst.ord_pair_23(p)
        true_ip = (p - 1) // true_e
        e_min = None
        for k in (3, 2, 1):
            if (p - 1) % k == 0:
                cand = (p - 1) // k
                if pow(2, cand, p) == 1 and pow(3, cand, p) == 1:
                    e_min = cand
                    break
        if e_min is None:
            fail_gate(f"Euler filter rejected prime p={p}")
        if true_ip <= INDEX:
            genuine_ip3 += 1
            if e_min != true_e:
                fn += 1
    if fn != 0:
        fail_gate(f"Euler filter false negatives detected: FN={fn}")
    return {"primes_checked": len(primes), "genuine_ip_le_3": genuine_ip3, "false_negatives": fn}


def build_path_d_locks(fb):
    anchors_d: Dict[int, List[int]] = {}
    freed: List[Tuple[int, int]] = []
    for q, ps in fb.anchors.items():
        cap_q = max(1, (q * ALPHA_PCT) // 100) if q <= 100 else 10
        anchors_d[q] = ps[:cap_q]
        for p in ps[cap_q:]:
            freed.append((q, p))

    used_d = set(fb.A)
    for ps in anchors_d.values():
        used_d.update(ps)
    if len(freed) != 42:
        fail_gate(f"Path D freed-anchor count mismatch: expected 42, got {len(freed)}")
    if not used_d.issubset(fb.used):
        fail_gate("Path D introduced newly used/reassigned anchors")

    fl_d: Dict[int, F] = {
        q: F(q, q - len(ps) + 1 if len(ps) > 1 else q - 1)
        for q, ps in anchors_d.items()
    }
    for q, val in fb.fl.items():
        if q not in fl_d:
            fl_d[q] = val

    K = F(1)
    k_exceptions: List[int] = []
    for q, f in sorted(fl_d.items()):
        term = (f ** BETA) / q
        if term > 1:
            K *= term
            k_exceptions.append(q)
    return anchors_d, used_d, fl_d, freed, K, k_exceptions


def pricing_with_custom_locks(fb, anchors: dict, fl: dict, p_: int, e: int) -> F:
    v = F(1, e)
    qs = sst.factor_distinct(e)
    for q in qs:
        if q >= 5:
            v *= fl.get(q, F(q * q, q * q - 1))
    for q in qs:
        if len(anchors.get(q, [])) == 1:
            a = anchors[q][0]
            if fb.norm(p_, e, q) != fb.norm(a, fb.rows[a], q):
                v /= fl[q]
    return v


def lock_product_spf(
    e: int, spf: list[int], fl_num: dict[int, int], fl_den: dict[int, int]
) -> Tuple[int, int]:
    num, den = 1, 1
    x = e
    last_q = 0
    while x > 1:
        q = spf[x]
        x //= q
        if q != last_q:
            last_q = q
            if q >= 5:
                qn = fl_num.get(q)
                if qn is not None:
                    num *= qn
                    den *= fl_den[q]
                else:
                    num *= q * q
                    den *= q * q - 1
    return num, den


def sort_rational_bucket_exact(items: List[Tuple[int, int]]) -> List[Tuple[int, int]]:
    """Sort (num, den) pairs descending using integer scaling + exact cross-multiplication check."""
    scale_key = 10**30
    items.sort(key=lambda nd: (nd[0] * scale_key) // nd[1], reverse=True)
    # Exact tie/order repair via insertion pass using exact integer cross-multiplication
    for i in range(1, len(items)):
        n_cur, d_cur = items[i]
        j = i - 1
        if j >= 0 and items[j][0] * d_cur < n_cur * items[j][1]:
            while j >= 0 and items[j][0] * d_cur < n_cur * items[j][1]:
                items[j + 1] = items[j]
                j -= 1
            items[j + 1] = (n_cur, d_cur)
    # Post-condition check: non-increasing across entire bucket
    for i in range(len(items) - 1):
        if items[i][0] * items[i + 1][1] < items[i + 1][0] * items[i][1]:
            fail_gate(f"Bucket sort order violation at index {i}")
    return items


def top_k_tail_weights(
    buckets: Dict[int, List[Tuple[int, int]]],
    rg_num: Dict[int, int],
    rg_den: Dict[int, int],
    k_needed: int,
) -> List[int]:
    """
    Exact top-k tail weights across all 15 g-buckets via lazy K-way merge.
    Because each bucket is sorted by exact rational (pn / (pd * e_min)) descending
    and ceil(S * R_g * r) is monotone non-decreasing in r, the returned list is
    bit-for-bit identical to computing and sorting all 498,239 tail weights.
    """
    def gen_bucket(g: int):
        rn = S * rg_num[g]
        rd = rg_den[g]
        for pn, pd_e in buckets[g]:
            num = rn * pn
            den = rd * pd_e
            yield -((num + den - 1) // den)

    merged = heapq.merge(*(gen_bucket(g) for g in sst.DIVS_144 if buckets[g]))
    out: List[int] = []
    for neg_w in merged:
        out.append(-neg_w)
        if len(out) >= k_needed:
            break
    if len(out) < k_needed:
        fail_gate(f"Tail shorter than k_needed={k_needed} (got {len(out)})")
    return out


def solve_case(
    head: list,
    mh: dict,
    div: int,
    tm: List[int],
    horizon: int,
    is_case2: bool,
    verify_bf_at: List[int] | None = None,
) -> dict:
    hb: List[List[int]] = [[], [], []]
    for b, u, v, p, e in head:
        if p == W2_PRIME:
            continue
        wn = mh[u] * S * v.numerator
        wd = div * v.denominator
        if is_case2 and gcd(e, W2_ORDER) > 1:
            wn *= 35
            wd *= 34
        hb[b].append((wn + wd - 1) // wd)

    w0 = sorted(hb[0], reverse=True)
    w1 = sorted(hb[1], reverse=True)
    hi_cap = min(len(tm) - 1, HI_CAP_MAX)
    w2 = sorted(hb[2] + tm[: hi_cap + 1], reverse=True)
    a = sst.build_clipped_pref(w0, True)
    b_pref = sst.build_clipped_pref(w1, True)
    c = [0, *accumulate(w2[: hi_cap + 1])]

    lo, hi = 0, hi_cap
    while lo < hi:
        mid = (lo + hi + 1) // 2
        val, _ = sst.max_split_2ptr(a, b_pref, c, mid)
        if val < S2:
            lo = mid
        else:
            hi = mid - 1

    max_pass = lo
    val_n, pair_n = sst.max_split_2ptr(a, b_pref, c, max_pass)
    val_n1, pair_n1 = sst.max_split_2ptr(a, b_pref, c, max_pass + 1)
    if val_n >= S2 or val_n1 < S2:
        fail_gate(f"Invalid boundary at max_pass={max_pass}: val_n={val_n}, val_n1={val_n1}")
    tail_last = tm[max_pass + 1]
    if horizon >= tail_last:
        fail_gate(f"Tail closure failed: horizon={horizon} >= tail_only_w_last={tail_last}")
    split_n = [pair_n[0], pair_n[1], max_pass - pair_n[0] - pair_n[1]]
    split_n1 = [pair_n1[0], pair_n1[1], max_pass + 1 - pair_n1[0] - pair_n1[1]]
    if sum(split_n) != max_pass or sum(split_n1) != max_pass + 1:
        fail_gate("Split sum mismatch")

    bf_ok = False
    if verify_bf_at is not None:
        for nb in verify_bf_at:
            fv, fp = sst.max_split_2ptr(a, b_pref, c, nb)
            bv, bp = sst.brute_force_2d(a, b_pref, c, nb)
            if (fv, fp) != (bv, bp):
                fail_gate(f"BF parity mismatch at N={nb}: fast={(fv, fp)} != bf={(bv, bp)}")
        bf_ok = True

    return {
        "max_pass_res": max_pass,
        "val_N": val_n,
        "split_N": split_n,
        "val_N1": val_n1,
        "split_N1": split_n1,
        "horizon": horizon,
        "tail_only_w_last": tail_last,
        "bf_verified": bf_ok,
    }


def _worker_phase(idx: int) -> dict:
    entry = _G_BY_IDX[idx]
    div, mh = sst.compute_phase_hists(
        entry, _G_FB, _G_PRIOR, _G_LIFTED, _G_CHECKED_GRID, _G_SORTED_FORMS
    )
    rg = {g: max(F(u[0] * mh[u], div) for u in _G_FORMS[g]) for g in _G_FORMS}
    if rg[1] != 1:
        fail_gate(f"Phase {idx}: R_1 != 1 (got {rg[1]})")
    rg_num = {g: rg[g].numerator for g in rg}
    rg_den = {g: rg[g].denominator for g in rg}

    tm_c1 = top_k_tail_weights(_G_BUCKETS_C1, rg_num, rg_den, HI_CAP_MAX + 2)
    tm_c2 = top_k_tail_weights(_G_BUCKETS_C2, rg_num, rg_den, HI_CAP_MAX + 2)

    hor_c1 = max(_G_CAP(R, (HORIZON_H + INDEX - 1) // INDEX) for R in rg.values())
    hor_c2 = (hor_c1 * 35 + 33) // 34

    c1 = solve_case(_G_HEAD, mh, div, tm_c1, hor_c1, False, verify_bf_at=None)
    c2 = solve_case(_G_HEAD, mh, div, tm_c2, hor_c2, True, verify_bf_at=None)

    c1_N = c1["max_pass_res"]
    c2_N = c2["max_pass_res"] + 1
    if c1_N <= c2_N:
        binding = "case1_no71"
        max_pass = c1_N
        val_n, split_n, val_n1, split_n1 = c1["val_N"], c1["split_N"], c1["val_N1"], c1["split_N1"]
        hor, w_last = c1["horizon"], c1["tail_only_w_last"]
    else:
        binding = "case2_with71"
        max_pass = c2_N
        val_n, split_n, val_n1, split_n1 = c2["val_N"], c2["split_N"], c2["val_N1"], c2["split_N1"]
        hor, w_last = c2["horizon"], c2["tail_only_w_last"]

    return {
        "phase": idx,
        "max_pass_N": max_pass,
        "binding_branch": binding,
        "val_N": val_n,
        "split_N": split_n,
        "val_N1": val_n1,
        "split_N1": split_n1,
        "horizon": hor,
        "tail_only_w_last": w_last,
        "case1_max_pass_N": c1_N,
        "case1_val_N": c1["val_N"],
        "case1_val_N1": c1["val_N1"],
        "case1_horizon": c1["horizon"],
        "case1_tail_only_w_last": c1["tail_only_w_last"],
        "case2_residual_N": c2["max_pass_res"],
        "case2_max_pass_N": c2_N,
        "case2_val_N": c2["val_N"],
        "case2_val_N1": c2["val_N1"],
        "case2_horizon": c2["horizon"],
        "case2_tail_only_w_last": c2["tail_only_w_last"],
        "bf_verified": False,
    }


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    t0 = time.time()
    self_path = Path(__file__).resolve()
    violations = verify_no_bare_asserts([self_path])
    if violations:
        fail_gate(f"Bare assert violations found: {violations}")

    verify_pinned_inputs(INPUTS)
    euler_audit = verify_euler_filter_0fn(100_000)
    print(f"[GATE] Euler 0-FN check: {euler_audit}", flush=True)

    fb = sst.load_frontier_base(
        INPUTS / "dependencies/mod144",
        INPUTS / "dependencies/certificates/cert_cube_5091.json",
    )
    from noncube_lift import lifted, prior
    from noncube_occ_lib import build_grid_144

    def checked_grid(*args):
        result = build_grid_144(*args)
        validate_w_grid_gate1(result[0])
        return result

    doc = json.loads((INPUTS / "noncube_occ_2401_manifest.json").read_text())
    entries = doc["entries"]
    if len(entries) != 576 or {e["idx"] for e in entries} != set(range(576)):
        fail_gate("Manifest phase coverage check failed: expected 0..575")
    by_idx = {e["idx"]: e for e in entries}
    prior_obj = prior()

    anchors, used, fl, freed, K, k_exc = build_path_d_locks(fb)
    freed_set = {p for _, p in freed}
    fl_num = {q: v.numerator for q, v in fl.items()}
    fl_den = {q: v.denominator for q, v in fl.items()}

    def cap(R: F, e: int) -> int:
        num = (S * R.numerator) ** BETA * K.numerator
        den = (R.denominator ** BETA) * K.denominator * (e ** (BETA - 1))
        return iroot_ceil((num + den - 1) // den, BETA)

    print(f"[PREP] Sieving primes and SPF up to H={HORIZON_H}...", flush=True)
    t_s = time.time()
    spf = build_spf(HORIZON_H)
    primes_H = sst.sieve_primes(HORIZON_H)
    print(f"[PREP] Sieved {len(primes_H)} primes in {time.time() - t_s:.2f}s", flush=True)

    forms = {g: sorted({sst.r0(u) for u in fb.primitive_type(g)}) for g in sst.DIVS_144}
    all_forms = {u for grp in forms.values() for u in grp}
    head = []
    freed_ip_le_3 = 0
    freed_ip_gt_3 = 0
    buckets_c1: Dict[int, List[Tuple[int, int]]] = {g: [] for g in sst.DIVS_144}
    buckets_c2: Dict[int, List[Tuple[int, int]]] = {g: [] for g in sst.DIVS_144}
    tail_count = 0
    dedup_k3_count = 0

    t_t = time.time()
    for p in primes_H:
        if p <= CUTOFF_P:
            if p < 5 or p in (17, 37) or p in used:
                continue
            e = sst.ord_pair_23(p)
            ip = (p - 1) // e
            if p in freed_set:
                if ip <= INDEX:
                    freed_ip_le_3 += 1
                else:
                    freed_ip_gt_3 += 1
            if ip > INDEX:
                continue
            u = sst.r0(fb.profile(p, e))
            b = 0 if smooth_23(e) else (1 if gcd(e, 144) == 1 else 2)
            v = u[0] * pricing_with_custom_locks(fb, anchors, fl, p, e)
            head.append((b, u, v, p, e))
            all_forms.add(u)
        else:
            tail_count += 1
            e_min = None
            if (p - 1) % 3 == 0:
                cand = (p - 1) // 3
                if pow(2, cand, p) == 1 and pow(3, cand, p) == 1:
                    e_min = cand
                    dedup_k3_count += 1
            if e_min is None:
                e_min = (p - 1) // (2 if p % 24 in (1, 23) else 1)
            g = gcd(e_min, 144)
            pn, pd = lock_product_spf(e_min, spf, fl_num, fl_den)
            pd_e = pd * e_min
            buckets_c1[g].append((pn, pd_e))
            if gcd(e_min, W2_ORDER) > 1:
                buckets_c2[g].append((pn * 35, pd_e * 34))
            else:
                buckets_c2[g].append((pn, pd_e))

    del spf  # free memory before 576 sweep
    print(
        f"[PREP] Head={len(head)}, freed_split=(le3:{freed_ip_le_3}, gt3:{freed_ip_gt_3}), "
        f"Tail={tail_count} (k=3 dedup={dedup_k3_count}) in {time.time() - t_t:.2f}s",
        flush=True,
    )
    print("[PREP] Exact-sorting 15x2 rational g-buckets...", flush=True)
    t_b = time.time()
    for g in sst.DIVS_144:
        sort_rational_bucket_exact(buckets_c1[g])
        sort_rational_bucket_exact(buckets_c2[g])
    print(f"[PREP] Sorted all buckets with exact order check in {time.time() - t_b:.2f}s", flush=True)

    sorted_forms = sorted(all_forms)
    print(f"[PREP] Total unique forms in head+primitive_type: {len(sorted_forms)}", flush=True)

    # Share read-only state via fork globals across 2 worker processes
    global _G_BY_IDX, _G_FB, _G_PRIOR, _G_LIFTED, _G_CHECKED_GRID, _G_SORTED_FORMS
    global _G_FORMS, _G_BUCKETS_C1, _G_BUCKETS_C2, _G_CAP, _G_HEAD
    _G_BY_IDX = by_idx
    _G_FB = fb
    _G_PRIOR = prior_obj
    _G_LIFTED = lifted
    _G_CHECKED_GRID = checked_grid
    _G_SORTED_FORMS = sorted_forms
    _G_FORMS = forms
    _G_BUCKETS_C1 = buckets_c1
    _G_BUCKETS_C2 = buckets_c2
    _G_CAP = cap
    _G_HEAD = head

    rows = []
    t_sw = time.time()
    ctx = mp.get_context("fork")
    with ctx.Pool(processes=2) as pool:
        for done_cnt, rec in enumerate(pool.imap_unordered(_worker_phase, range(576), chunksize=4), 1):
            rows.append(rec)
            if done_cnt % 64 == 0:
                cur_min = min(r["max_pass_N"] for r in rows)
                print(f"[SWEEP] {done_cnt}/576 done in {time.time() - t_sw:.1f}s | cur_min={cur_min}", flush=True)

    rows.sort(key=lambda r: r["phase"])

    # Re-verify top-10 worst phases with exact O(N^2) BF parity on BOTH Case 1 and Case 2
    worst10 = sorted(rows, key=lambda r: (r["max_pass_N"], -r["val_N"]))[:10]
    by_row = {r["phase"]: r for r in rows}
    print("[BF] Running O(N^2) brute-force parity on top-10 worst phases (both branches, N and N+1)...", flush=True)
    t_bf = time.time()
    for w in worst10:
        idx = w["phase"]
        entry = by_idx[idx]
        div, mh = sst.compute_phase_hists(entry, fb, prior_obj, lifted, checked_grid, sorted_forms)
        rg = {g: max(F(u[0] * mh[u], div) for u in forms[g]) for g in forms}
        rg_num = {g: rg[g].numerator for g in rg}
        rg_den = {g: rg[g].denominator for g in rg}
        tm_c1 = top_k_tail_weights(buckets_c1, rg_num, rg_den, HI_CAP_MAX + 2)
        tm_c2 = top_k_tail_weights(buckets_c2, rg_num, rg_den, HI_CAP_MAX + 2)
        hor_c1 = max(cap(R, (HORIZON_H + INDEX - 1) // INDEX) for R in rg.values())
        hor_c2 = (hor_c1 * 35 + 33) // 34

        c1_chk = solve_case(
            head, mh, div, tm_c1, hor_c1, False,
            verify_bf_at=[w["case1_max_pass_N"], w["case1_max_pass_N"] + 1],
        )
        c2_chk = solve_case(
            head, mh, div, tm_c2, hor_c2, True,
            verify_bf_at=[w["case2_residual_N"], w["case2_residual_N"] + 1],
        )
        if c1_chk["val_N"] != w["case1_val_N"] or c2_chk["val_N"] != w["case2_val_N"]:
            fail_gate(f"Top-10 BF re-verification mismatch on phase {idx}")
        by_row[idx]["bf_verified"] = True
    print(f"[BF] 10/10 worst phases passed O(N^2) BF parity (both branches) in {time.time() - t_bf:.1f}s", flush=True)

    rows.sort(key=lambda r: r["phase"])
    with OUT_LEDGER.open("w", encoding="utf-8") as f:
        for r in rows:
            f.write(json.dumps(r, sort_keys=True) + "\n")

    gmin = worst10[0]
    script_sha = sha256_file(self_path)
    ledger_sha = sha256_file(OUT_LEDGER)
    print(
        f"\n[CERTIFIED 576/576] Wave 14A-05 Stacked i_p<=3 (Path D: alpha=20%, beta=20, P=500k, H=8M, B-Exact, W2)\n"
        f"  global_min max_pass_N = {gmin['max_pass_N']}  ==>  F(i_p <= 3) >= {gmin['max_pass_N'] + 1}\n"
        f"  gain over 7,027       = +{gmin['max_pass_N'] + 1 - 7027}\n"
        f"  binding phase         = {gmin['phase']} ({gmin['binding_branch']})\n"
        f"  val_N                 = {gmin['val_N']} / 10^18  split={gmin['split_N']}\n"
        f"  val_N+1               = {gmin['val_N1']} / 10^18  split={gmin['split_N1']}\n"
        f"  horizon < w_last      = {gmin['horizon']} < {gmin['tail_only_w_last']} (gap={gmin['tail_only_w_last'] - gmin['horizon']})\n"
        f"  K_exc                 = {k_exc} (K={float(K):.6f})\n"
        f"  script_path           = {self_path}\n"
        f"  script_sha256         = {script_sha}\n"
        f"  ledger_path           = {OUT_LEDGER}\n"
        f"  ledger_sha256         = {ledger_sha}\n"
        f"  total_time            = {time.time() - t0:.1f}s",
        flush=True,
    )
    print("\nTOP-10 WORST PHASES:")
    for rank, w in enumerate(worst10, 1):
        print(
            f"  #{rank:2d} idx={w['phase']:3d} | N={w['max_pass_N']} ({w['binding_branch']}) | "
            f"val_N={w['val_N']} | val_N+1={w['val_N1']} | "
            f"hor={w['horizon']} < w_last={w['tail_only_w_last']} (gap={w['tail_only_w_last']-w['horizon']}) | "
            f"split={w['split_N']} | c1={w['case1_max_pass_N']} c2={w['case2_max_pass_N']} | BF={w['bf_verified']}"
        )


if __name__ == "__main__":
    main()
