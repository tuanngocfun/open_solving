#!/usr/bin/env python3
"""
Wave 14A-03: Clean Standalone Producer & FULL 576/576 Certifier for
Stacked Path E + Idea B-Exact + W2 (p=71) on Erdős Problem #203
(pinned v9 model, commit a199917f681b88b694f44e266bd4d7fb02974ae7).

Codex 4ade17e / Wave 13A-B Compliance:
  - 100% pure-integer arithmetic (zero float/float64 in pricing, roots, caps,
    histogramming, prefix sums, or optimization).
  - Zero bare `assert` statements (all checks raise GateViolationError).
  - Verifies pinned manifest & all 10 transitive dependency SHA-256 hashes.
  - Verifies Gate-1 (W_grid.min() >= 0) before any np.where(W_grid > 0).
  - Verifies rg[1] == 1 for every phase.
  - Verifies exact Path E anchor saturation (1,068/1,068 groups, 61 freed,
    2,945 kept, 0 reassigned).
  - Verifies exact p=71 absence from all remaining head, tail, and anchor sets.
  - Verifies strict unaliased sieve closure: horizon < tail_only_w_last.
  - Supports incremental ablation on idx=552 with O(N^2) BF parity on every step.
  - Supports full 576/576 sweep with top-10 worst-phase O(N^2) BF parity at
    both max_pass_N and max_pass_N + 1.

Scope: Distinct fixed primes in finite periodic covers in the pinned v9 model
(pure/noncube branch). Erdős #203 remains OPEN.
"""
from __future__ import annotations

import argparse
import heapq
import json
import sys
import time
from collections import defaultdict
from fractions import Fraction as F
from itertools import accumulate
from math import gcd
from pathlib import Path
from typing import Dict, List, Optional, Tuple

DEFAULT_W12_RELEASE = Path("/working_dir/c_05ebc1c45a6b7b9d/artifacts/wave12_release")

# Path E anchor caps for odd primes q <= 100 (q > 100 stays at 10)
CAP_E: Dict[int, int] = {
    5: 1, 7: 1, 11: 2, 13: 2, 17: 1, 19: 3, 23: 4, 29: 5, 31: 5,
    37: 6, 41: 7, 43: 7, 47: 8, 53: 9, 59: 10, 61: 11, 67: 12,
    71: 13, 73: 13, 79: 14, 83: 15, 89: 15, 97: 17,
}

EXPECTED_ABLATION_552: Dict[str, int] = {
    "a_bexact_baseline": 12762,
    "b_bexact_path_d": 13773,
    "c_path_e_alone": 12209,
    "d_path_e_bexact": 14095,
    "e1_stacked_case1": 17140,
    "e2_stacked_case2_res": 15246,
    "e2_stacked_case2_eff": 15247,
}


class GateViolationError(RuntimeError):
    """Hard soundness gate failure (immune to python3 -O)."""


def fail_gate(msg: str) -> None:
    raise GateViolationError(f"GATE VIOLATION: {msg}")


def smooth_23(e: int) -> bool:
    for q in (2, 3):
        while e % q == 0:
            e //= q
    return e == 1


def build_lock_system(fb, mode: str):
    """Build and audit (anchors, used, fl, freed) with zero reassignment."""
    if mode == "baseline":
        anchors = dict(fb.anchors)
        used = set(fb.used)
        fl = dict(fb.fl)
        freed: List[Tuple[int, int]] = []
    elif mode == "path_d":
        anchors = {}
        freed = []
        for q, ps in fb.anchors.items():
            cap_q = max(1, (q * 20) // 100) if q <= 100 else 10
            anchors[q] = list(ps[:cap_q])
            for p in ps[cap_q:]:
                freed.append((q, p))
        used = set(fb.A)
        for ps in anchors.values():
            used.update(ps)
        if len(freed) != 42:
            fail_gate(f"Path D freed count {len(freed)} != 42")
        if not used.issubset(fb.used):
            fail_gate("Path D reassigned an anchor outside fb.used")
        fl = {
            q: F(q, q - len(ps) + 1 if len(ps) > 1 else q - 1)
            for q, ps in anchors.items()
        }
        for q, val in fb.fl.items():
            if q not in fl:
                fl[q] = val
    elif mode == "path_e":
        anchors = {}
        freed = []
        for q, ps in fb.anchors.items():
            if q <= 100 and q not in CAP_E:
                fail_gate(f"Missing CAP_E entry for q={q}")
            cap_q = CAP_E[q] if q <= 100 else 10
            anchors[q] = list(ps[:cap_q])
            for p in ps[cap_q:]:
                freed.append((q, p))
        used = set(fb.A)
        for ps in anchors.values():
            used.update(ps)
        kept_total = sum(len(ps) for ps in anchors.values())
        if len(anchors) != 1068:
            fail_gate(f"Path E anchor groups {len(anchors)} != 1068")
        if len(freed) != 61:
            fail_gate(f"Path E freed anchors {len(freed)} != 61")
        if kept_total != 2945:
            fail_gate(f"Path E kept anchors {kept_total} != 2945")
        if not used.issubset(fb.used):
            fail_gate("Path E introduced newly used/reassigned anchor")
        reassigned = used - fb.used
        if reassigned:
            fail_gate(f"Path E reassigned anchors: {sorted(reassigned)[:10]}")
        fl = {
            q: F(q, q - len(ps) + 1 if len(ps) > 1 else q - 1)
            for q, ps in anchors.items()
        }
        for q, val in fb.fl.items():
            if q not in fl:
                fl[q] = val
    else:
        fail_gate(f"Unsupported lock mode: {mode}")

    # Verify exact saturation of every group
    if len(anchors) != len(fb.anchors):
        fail_gate(f"Group count mismatch: {len(anchors)} != {len(fb.anchors)}")
    for q, ps in anchors.items():
        if len(ps) < 1:
            fail_gate(f"Empty anchor group for q={q}")
        if not set(ps).issubset(set(fb.anchors[q])):
            fail_gate(f"Anchor group q={q} contains non-subset element")
    return anchors, used, fl, freed


def pricing_with_custom_locks(fb, sst, anchors: dict, fl: dict, p_: int, e: int) -> F:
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


def build_exact_infl_ratio_buckets(sst, fl: dict, tail_e: List[int]) -> Tuple[Dict[Tuple[int, bool], List[Tuple[int, int, int]]], Dict[int, F]]:
    """
    Precompute exact odd-inflation ratio infl(e) / e as pure integer (num, den, e),
    grouped by (g = gcd(e, 144), hit35 = (gcd(e, 35) > 1)), sorted descending by
    num / den (exact integer cross-multiplication key via Fraction).
    """
    cache: Dict[int, F] = {}
    buckets: Dict[Tuple[int, bool], List[F]] = defaultdict(list)
    e_by_key: Dict[Tuple[int, bool], List[Tuple[F, int]]] = defaultdict(list)

    for e in tail_e:
        if e in cache:
            r = cache[e]
        else:
            infl = F(1)
            for q in sst.factor_distinct(e):
                if q >= 5:
                    infl *= fl.get(q, F(q * q, q * q - 1))
            r = infl / e
            cache[e] = r
        key = (gcd(e, 144), gcd(e, 35) > 1)
        e_by_key[key].append((r, e))

    out: Dict[Tuple[int, bool], List[Tuple[int, int, int]]] = {}
    for key, lst in e_by_key.items():
        lst.sort(key=lambda pair: pair[0], reverse=True)
        out[key] = [(r.numerator, r.denominator, e) for r, e in lst]
    return out, cache


def build_beta_tail_buckets(sst, tail_e: List[int]) -> Dict[Tuple[int, bool], List[int]]:
    """Group tail_e by (g = gcd(e, 144), hit35 = (gcd(e, 35) > 1)), sorted ascending in e."""
    groups: Dict[Tuple[int, bool], List[int]] = defaultdict(list)
    for e in tail_e:
        groups[(gcd(e, 144), gcd(e, 35) > 1)].append(e)
    for lst in groups.values():
        lst.sort()
    return dict(groups)


def top_k_exact_tail(
    rg: Dict[int, F],
    buckets: Dict[Tuple[int, bool], List[Tuple[int, int, int]]],
    k: int,
    w2_case2: bool,
    scale_s: int,
) -> List[int]:
    """
    Exact top-k descending list of ceil(S * R_g * (35/34 if case2 and hit35 else 1) * infl(e) / e)
    across ALL tail entries via exact lazy max-heap merge over pre-sorted (g, hit35) buckets.
    """
    heap: List[Tuple[int, int, int, int]] = []  # (-w, bucket_idx, pos, e)
    b_list: List[Tuple[int, int, List[Tuple[int, int, int]]]] = []
    for (g, hit35), items in buckets.items():
        if not items:
            continue
        R = rg[g]
        if w2_case2 and hit35:
            R = R * F(35, 34)
        rn, rd = scale_s * R.numerator, R.denominator
        bi = len(b_list)
        b_list.append((rn, rd, items))
        in_num, in_den, e0 = items[0]
        den = rd * in_den
        w0 = (rn * in_num + den - 1) // den
        heapq.heappush(heap, (-w0, bi, 0, e0))

    res: List[int] = []
    while heap and len(res) < k:
        neg_w, bi, pos, _ = heapq.heappop(heap)
        res.append(-neg_w)
        rn, rd, items = b_list[bi]
        npos = pos + 1
        if npos < len(items):
            in_num, in_den, en = items[npos]
            den = rd * in_den
            wn = (rn * in_num + den - 1) // den
            heapq.heappush(heap, (-wn, bi, npos, en))
    return res


def top_k_beta_tail(
    rg: Dict[int, F],
    buckets: Dict[Tuple[int, bool], List[int]],
    cap_beta_fn,
    k: int,
    w2_case2: bool,
) -> List[int]:
    """Exact top-k descending list for beta-power tail cap via lazy max-heap merge."""
    heap: List[Tuple[int, int, int]] = []  # (-w, bucket_idx, pos)
    b_list: List[Tuple[F, List[int]]] = []
    for (g, hit35), items in buckets.items():
        if not items:
            continue
        R = rg[g]
        if w2_case2 and hit35:
            R = R * F(35, 34)
        bi = len(b_list)
        b_list.append((R, items))
        w0 = cap_beta_fn(R, items[0])
        heapq.heappush(heap, (-w0, bi, 0))

    res: List[int] = []
    while heap and len(res) < k:
        neg_w, bi, pos = heapq.heappop(heap)
        res.append(-neg_w)
        R, items = b_list[bi]
        npos = pos + 1
        if npos < len(items):
            wn = cap_beta_fn(R, items[npos])
            heapq.heappush(heap, (-wn, bi, npos))
    return res


def prepare_model(
    fb,
    sst,
    iroot_ceil_fn,
    primes: List[int],
    tail_e: List[int],
    mode: str,
    beta: int,
    use_exact_tail: bool,
    w2_mode: str,
    cutoff: int = 500_000,
    H: int = 7_000_000,
    prebuilt_exact_buckets: Optional[Dict] = None,
    prebuilt_beta_buckets: Optional[Dict] = None,
):
    if w2_mode not in ("none", "case1", "case2"):
        fail_gate(f"Invalid w2_mode: {w2_mode}")
    anchors, used, fl, freed = build_lock_system(fb, mode)

    # Explicit p=71 absence check for W2 branches
    if w2_mode in ("case1", "case2"):
        if 71 in used:
            fail_gate("p=71 unexpectedly present in anchor used set")
        for q, ps in anchors.items():
            if 71 in ps:
                fail_gate(f"p=71 unexpectedly present in anchor group q={q}")

    K = F(1)
    k_exceptions: List[int] = []
    for q, f in sorted(fl.items()):
        term = f ** beta / q
        if term > 1:
            K *= term
            k_exceptions.append(q)

    S = sst.S

    def cap_beta(R: F, e: int) -> int:
        if R == 0:
            return 0
        numerator = (S * R.numerator) ** beta * K.numerator
        denominator = (R.denominator ** beta) * K.denominator * (e ** (beta - 1))
        return iroot_ceil_fn((numerator + denominator - 1) // denominator, beta)

    forms = {g: sorted({sst.r0(u) for u in fb.primitive_type(g)}) for g in sst.DIVS_144}
    all_forms = {u for grp in forms.values() for u in grp}
    head = []
    head_p_set = set()
    for p in primes:
        if p > cutoff:
            break
        if p < 5 or p in (17, 37) or p in used:
            continue
        if w2_mode in ("case1", "case2") and p == 71:
            continue
        e = sst.ord_pair_23(p)
        if (p - 1) // e > 2:
            continue
        u = sst.r0(fb.profile(p, e))
        b = 0 if smooth_23(e) else (1 if gcd(e, 144) == 1 else 2)
        v = u[0] * pricing_with_custom_locks(fb, sst, anchors, fl, p, e)
        if w2_mode == "case2" and gcd(e, 35) > 1:
            v *= F(35, 34)
        head.append((b, u, v))
        head_p_set.add(p)
        all_forms.add(u)

    if w2_mode in ("case1", "case2") and 71 in head_p_set:
        fail_gate("p=71 leaked into remaining head population")
    if w2_mode in ("case1", "case2"):
        min_tail_p = next(p for p in primes if p > cutoff)
        if min_tail_p <= 71:
            fail_gate(f"Tail minimum prime {min_tail_p} <= 71")

    exact_buckets = None
    beta_buckets = None
    if use_exact_tail:
        if prebuilt_exact_buckets is not None:
            exact_buckets = prebuilt_exact_buckets
        else:
            exact_buckets, _ = build_exact_infl_ratio_buckets(sst, fl, tail_e)
    else:
        if prebuilt_beta_buckets is not None:
            beta_buckets = prebuilt_beta_buckets
        else:
            beta_buckets = build_beta_tail_buckets(sst, tail_e)

    return {
        "mode": mode,
        "beta": beta,
        "use_exact_tail": use_exact_tail,
        "w2_mode": w2_mode,
        "cutoff": cutoff,
        "H": H,
        "K": K,
        "k_exceptions": k_exceptions,
        "cap_beta": cap_beta,
        "forms": forms,
        "all_forms": sorted(all_forms),
        "head": head,
        "head_count": len(head),
        "freed_count": len(freed),
        "kept_anchors": sum(len(ps) for ps in anchors.values()),
        "anchor_groups": len(anchors),
        "exact_buckets": exact_buckets,
        "beta_buckets": beta_buckets,
        "tail_len": len(tail_e),
    }


def evaluate_phase(
    entry: dict,
    model: dict,
    fb,
    sst,
    prior_obj,
    lifted_fn,
    checked_grid_fn,
    hi_cap: int = 19000,
    verify_bf: bool = False,
    precomputed_hists: Optional[Tuple[int, dict]] = None,
) -> dict:
    S = sst.S
    S2 = sst.S2
    H = model["H"]
    cap_beta = model["cap_beta"]
    forms = model["forms"]
    w2_mode = model["w2_mode"]
    w2_case2 = (w2_mode == "case2")

    if precomputed_hists is not None:
        div, mh = precomputed_hists
    else:
        div, mh = sst.compute_phase_hists(
            entry, fb, prior_obj, lifted_fn, checked_grid_fn, model["all_forms"]
        )

    rg = {g: max(F(u[0] * mh[u], div) for u in forms[g]) for g in forms}
    if rg[1] != 1:
        fail_gate(f"Phase {entry['idx']}: normalized R_1 != 1 (got {rg[1]})")

    mult_hor = F(35, 34) if w2_case2 else F(1)
    horizon = max(cap_beta(R * mult_hor, (H + 1) // 2) for R in rg.values())

    if model["tail_len"] <= hi_cap:
        fail_gate(f"Tail length {model['tail_len']} <= hi_cap {hi_cap}")

    if model["use_exact_tail"]:
        tm_top = top_k_exact_tail(rg, model["exact_buckets"], hi_cap + 1, w2_case2, S)
    else:
        tm_top = top_k_beta_tail(rg, model["beta_buckets"], cap_beta, hi_cap + 1, w2_case2)

    hb: List[List[int]] = [[], [], []]
    for b, u, v in model["head"]:
        hb[b].append(-(-(mh[u] * S * v.numerator) // (div * v.denominator)))
    w0 = sorted(hb[0], reverse=True)
    w1 = sorted(hb[1], reverse=True)
    w2 = sorted(hb[2] + tm_top, reverse=True)
    a = sst.build_clipped_pref(w0, True)
    b = sst.build_clipped_pref(w1, True)
    c = [0, *accumulate(w2[: hi_cap + 1])]

    lo, hi = 0, hi_cap
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if sst.max_split_2ptr(a, b, c, mid)[0] < S2:
            lo = mid
        else:
            hi = mid - 1

    max_pass = lo
    if max_pass >= hi_cap:
        fail_gate(f"Phase {entry['idx']}: max_pass hit hi_cap={hi_cap}; increase hi_cap")
    val_n, pair_n = sst.max_split_2ptr(a, b, c, max_pass)
    val_n1, pair_n1 = sst.max_split_2ptr(a, b, c, max_pass + 1)
    if val_n >= S2 or val_n1 < S2:
        fail_gate(f"Phase {entry['idx']}: invalid boundary at {max_pass}: val_n={val_n}, val_n1={val_n1}")

    tail_only_w_last = tm_top[max_pass + 1]
    if horizon >= tail_only_w_last:
        fail_gate(
            f"Phase {entry['idx']}: horizon={horizon} >= tail_only_w_last={tail_only_w_last}"
        )

    if verify_bf:
        bf_n = sst.brute_force_2d(a, b, c, max_pass)
        bf_n1 = sst.brute_force_2d(a, b, c, max_pass + 1)
        if (val_n, pair_n) != bf_n:
            fail_gate(f"Phase {entry['idx']}: O(N^2) BF mismatch at N={max_pass}: {(val_n, pair_n)} != {bf_n}")
        if (val_n1, pair_n1) != bf_n1:
            fail_gate(f"Phase {entry['idx']}: O(N^2) BF mismatch at N+1={max_pass + 1}: {(val_n1, pair_n1)} != {bf_n1}")

    slot_offset = 1 if w2_case2 else 0
    return {
        "phase": int(entry["idx"]),
        "residual_max_pass_N": max_pass,
        "max_pass_N": max_pass + slot_offset,
        "val_N": val_n,
        "split_N": [pair_n[0], pair_n[1], max_pass - pair_n[0] - pair_n[1]],
        "val_N1": val_n1,
        "split_N1": [pair_n1[0], pair_n1[1], max_pass + 1 - pair_n1[0] - pair_n1[1]],
        "horizon": horizon,
        "tail_only_w_last": tail_only_w_last,
        "horizon_gap": tail_only_w_last - horizon,
        "bf_verified": verify_bf,
    }


def load_env(w12_release: Path):
    inputs = w12_release / "inputs"
    src = w12_release / "src"
    mdir = inputs / "dependencies/mod144"
    vdir = inputs / "dependencies/verifiers"
    for p in (str(src), str(mdir), str(vdir)):
        if p not in sys.path:
            sys.path.insert(0, p)

    import strong_sorted_tail as sst
    from wave11_gate_v3 import iroot_ceil, validate_w_grid_gate1, verify_pinned_inputs

    verify_pinned_inputs(inputs)
    fb = sst.load_frontier_base(mdir, inputs / "dependencies/certificates/cert_cube_5091.json")
    from noncube_lift import lifted, prior
    from noncube_occ_lib import build_grid_144

    def checked_grid(*args):
        result = build_grid_144(*args)
        validate_w_grid_gate1(result[0])
        return result

    doc = json.loads((inputs / "noncube_occ_2401_manifest.json").read_text())
    entries = doc["entries"]
    if len(entries) != 576 or {e["idx"] for e in entries} != set(range(576)):
        fail_gate("Manifest phase coverage check failed: expected 0..575")

    return fb, sst, iroot_ceil, prior(), lifted, checked_grid, entries


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--w12-release", type=Path, default=DEFAULT_W12_RELEASE)
    ap.add_argument("--ablation-552", action="store_true", help="Run exact incremental ablation (a)-(e) on idx=552 with O(N^2) BF parity")
    ap.add_argument("--shard-start", type=int, default=0, help="Inclusive start phase index (0..575)")
    ap.add_argument("--shard-end", type=int, default=576, help="Exclusive end phase index (1..576)")
    ap.add_argument("--out", type=Path, help="Output JSONL path")
    ap.add_argument("--target-budget", type=int, default=15248, help="Optional target lower bound F(i_p<=2) >= target_budget")
    ap.add_argument("--skip-bf-top10", action="store_true", help="Skip top-10 BF inside shard (use when merging shards)")
    ap.add_argument("--verify-bf-list", type=str, default="", help="Comma-separated phase IDs to verify with O(N^2) BF parity")
    args = ap.parse_args()

    t0 = time.time()
    fb, sst, iroot_ceil, prior_obj, lifted_fn, checked_grid_fn, entries = load_env(args.w12_release)
    by_idx = {e["idx"]: e for e in entries}

    cutoff = 500_000
    H = 7_000_000
    primes = sst.sieve_primes(H)
    tail_e = [(p - 1) // (2 if p % 24 in (1, 23) else 1) for p in primes if p > cutoff]
    print(f"Loaded env & sieved {len(primes)} primes ({len(tail_e)} tail entries) in {time.time()-t0:.2f}s", flush=True)

    if args.ablation_552:
        entry552 = by_idx[552]
        steps = [
            ("a_bexact_baseline", "baseline", 16, True, "none"),
            ("b_bexact_path_d", "path_d", 20, True, "none"),
            ("c_path_e_alone", "path_e", 23, False, "none"),
            ("d_path_e_bexact", "path_e", 23, True, "none"),
            ("e1_stacked_case1", "path_e", 23, True, "case1"),
            ("e2_stacked_case2", "path_e", 23, True, "case2"),
        ]
        # Reuse Path E exact buckets across (d), (e1), (e2)
        pe_exact_buckets = None
        for name, mode, beta, use_ex, w2m in steps:
            ts = time.time()
            model = prepare_model(
                fb, sst, iroot_ceil, primes, tail_e,
                mode=mode, beta=beta, use_exact_tail=use_ex, w2_mode=w2m,
                cutoff=cutoff, H=H,
                prebuilt_exact_buckets=pe_exact_buckets if (mode == "path_e" and use_ex) else None,
            )
            if mode == "path_e" and use_ex and pe_exact_buckets is None:
                pe_exact_buckets = model["exact_buckets"]
            rec = evaluate_phase(
                entry552, model, fb, sst, prior_obj, lifted_fn, checked_grid_fn,
                hi_cap=30000, verify_bf=True
            )
            if name in EXPECTED_ABLATION_552 and rec["max_pass_N"] != EXPECTED_ABLATION_552[name]:
                fail_gate(f"Ablation {name} mismatch: got {rec['max_pass_N']}, expected {EXPECTED_ABLATION_552[name]}")
            if name == "e2_stacked_case2":
                if rec["residual_max_pass_N"] != EXPECTED_ABLATION_552["e2_stacked_case2_res"]:
                    fail_gate(f"e2 residual mismatch: {rec['residual_max_pass_N']}")
                if rec["max_pass_N"] != EXPECTED_ABLATION_552["e2_stacked_case2_eff"]:
                    fail_gate(f"e2 effective mismatch: {rec['max_pass_N']}")
            print(
                f"[ABLATION PASS] {name:20s} | res={rec['residual_max_pass_N']:5d} eff={rec['max_pass_N']:5d} "
                f"(cert>={rec['max_pass_N']+1:5d}) | val_N={rec['val_N']} split={rec['split_N']} | "
                f"hor={rec['horizon']} < w_last={rec['tail_only_w_last']} (gap={rec['horizon_gap']}) | "
                f"BF=EXACT | {time.time()-ts:.1f}s",
                flush=True,
            )
        return 0

    if not (0 <= args.shard_start < args.shard_end <= 576):
        fail_gate(f"Invalid shard range [{args.shard_start}, {args.shard_end})")

    # Build Path E lock system and exact buckets ONCE
    t_prep = time.time()
    m_case2 = prepare_model(
        fb, sst, iroot_ceil, primes, tail_e,
        mode="path_e", beta=23, use_exact_tail=True, w2_mode="case2",
        cutoff=cutoff, H=H,
    )
    m_case1 = prepare_model(
        fb, sst, iroot_ceil, primes, tail_e,
        mode="path_e", beta=23, use_exact_tail=True, w2_mode="case1",
        cutoff=cutoff, H=H,
        prebuilt_exact_buckets=m_case2["exact_buckets"],
    )
    if m_case1["all_forms"] != m_case2["all_forms"]:
        fail_gate("Case 1 and Case 2 form sets differ unexpectedly")
    print(
        f"Prepared Path E + B-Exact + W2 (p=71) | groups={m_case2['anchor_groups']} freed={m_case2['freed_count']} "
        f"kept={m_case2['kept_anchors']} K_exc={m_case2['k_exceptions']} head={m_case2['head_count']} "
        f"forms={len(m_case2['all_forms'])} | prep={time.time()-t_prep:.1f}s",
        flush=True,
    )

    if args.verify_bf_list:
        pids = [int(x.strip()) for x in args.verify_bf_list.split(",") if x.strip()]
        for pid in pids:
            ts = time.time()
            rec2 = evaluate_phase(
                by_idx[pid], m_case2, fb, sst, prior_obj, lifted_fn, checked_grid_fn,
                hi_cap=30000, verify_bf=True
            )
            print(
                f"[BF PASS] idx={pid:3d} | res={rec2['residual_max_pass_N']} eff={rec2['max_pass_N']} "
                f"(cert>={rec2['max_pass_N']+1}) | val_N={rec2['val_N']} split={rec2['split_N']} | "
                f"val_N1={rec2['val_N1']} split_N1={rec2['split_N1']} | "
                f"hor={rec2['horizon']} < w_last={rec2['tail_only_w_last']} (gap={rec2['horizon_gap']}) | {time.time()-ts:.1f}s",
                flush=True,
            )
        return 0

    rows = []
    min_eff = 10**9
    min_phase = -1
    min_gap = 10**9
    case1_dom_all = True
    for pos in range(args.shard_start, args.shard_end):
        entry = entries[pos]
        div, mh = sst.compute_phase_hists(
            entry, fb, prior_obj, lifted_fn, checked_grid_fn, m_case2["all_forms"]
        )
        r2 = evaluate_phase(
            entry, m_case2, fb, sst, prior_obj, lifted_fn, checked_grid_fn,
            hi_cap=30000, verify_bf=False, precomputed_hists=(div, mh),
        )
        r1 = evaluate_phase(
            entry, m_case1, fb, sst, prior_obj, lifted_fn, checked_grid_fn,
            hi_cap=30000, verify_bf=False, precomputed_hists=(div, mh),
        )
        if r1["max_pass_N"] <= r2["max_pass_N"]:
            case1_dom_all = False

        eff_min = min(r1["max_pass_N"], r2["max_pass_N"])
        binding_branch = "case2" if r2["max_pass_N"] <= r1["max_pass_N"] else "case1"
        row = {
            "phase": r2["phase"],
            "binding_branch": binding_branch,
            "max_pass_N": eff_min,
            "residual_max_pass_N": r2["residual_max_pass_N"],
            "case2_eff_N": r2["max_pass_N"],
            "case1_max_pass_N": r1["max_pass_N"],
            "case1_dominates_case2": r1["max_pass_N"] > r2["max_pass_N"],
            "val_N": r2["val_N"],
            "split_N": r2["split_N"],
            "val_N1": r2["val_N1"],
            "split_N1": r2["split_N1"],
            "horizon": r2["horizon"],
            "tail_only_w_last": r2["tail_only_w_last"],
            "horizon_gap": r2["horizon_gap"],
            "case1_horizon": r1["horizon"],
            "case1_tail_only_w_last": r1["tail_only_w_last"],
            "bf_verified": False,
        }
        if args.target_budget > 0 and (eff_min + 1) < args.target_budget:
            fail_gate(
                f"Phase {r2['phase']}: certified {eff_min+1} < target_budget {args.target_budget}"
            )
        rows.append(row)
        if eff_min < min_eff:
            min_eff = eff_min
            min_phase = r2["phase"]
        if r2["horizon_gap"] < min_gap:
            min_gap = r2["horizon_gap"]

        done = pos - args.shard_start + 1
        total = args.shard_end - args.shard_start
        if done % 32 == 0 or done == total:
            print(
                f"  shard [{args.shard_start},{args.shard_end}) {done}/{total} (idx={r2['phase']}) | "
                f"min_eff={min_eff} (idx={min_phase}) | min_hor_gap={min_gap} | "
                f"c1_dom={case1_dom_all} | {time.time()-t0:.1f}s",
                flush=True,
            )

    if not args.skip_bf_top10:
        worst10 = sorted(rows, key=lambda r: (r["max_pass_N"], -r["val_N"]))[:10]
        for w in worst10:
            chk = evaluate_phase(
                by_idx[w["phase"]], m_case2, fb, sst, prior_obj, lifted_fn, checked_grid_fn,
                hi_cap=30000, verify_bf=True
            )
            if chk["val_N"] != w["val_N"] or chk["val_N1"] != w["val_N1"]:
                fail_gate(f"Top-10 BF mismatch on phase {w['phase']}")
            w["bf_verified"] = True

    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with args.out.open("w", encoding="utf-8") as f:
            for r in sorted(rows, key=lambda x: x["phase"]):
                f.write(json.dumps(r) + "\n")
    print(
        f"[SHARD DONE] [{args.shard_start},{args.shard_end}) | rows={len(rows)} | min_eff={min_eff} "
        f"(cert>={min_eff+1}) at idx={min_phase} | min_hor_gap={min_gap} | "
        f"case1_strict_dom_all={case1_dom_all} | elapsed={time.time()-t0:.1f}s",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
