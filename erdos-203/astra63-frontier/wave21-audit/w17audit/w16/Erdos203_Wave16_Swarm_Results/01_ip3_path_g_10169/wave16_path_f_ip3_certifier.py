#!/usr/bin/env python3
"""
Wave 16B-02: Standalone Pure-Integer Producer & FULL 576/576 Strict Codex
Certifier for Path G (Path F CAP_F, beta = 17 ported to i_p <= 3)
+ Idea B-Exact (SPF sieve to H) + Deduplicated Sound Euler Tail Filter (k in {1,2,3})
+ W2 (p = 71, e = 35 conservative 35/34 case split)
on Erdos Problem #203 (pinned v9 model, commit a199917f681b88b694f44e266bd4d7fb02974ae7).

Compliance:
  - 100% pure-integer / exact Fraction arithmetic in pricing, roots, caps,
    histogramming, prefix sums, SPF factorization, and optimization.
  - Zero bare assert statements (all checks raise GateViolationError).
  - Verifies pinned manifest & all 10 transitive dependency SHA-256 hashes.
  - Verifies Gate-1 (W_grid.min() >= 0) before any np.where(W_grid > 0).
  - Verifies R_1 == 1 for every phase.
  - Verifies Deduplicated Sound Euler Tail Filter (k in {1, 2, 3}) has 0 FN
    across all 9,590 primes 5 <= p <= 100,000 (exact k_max == i_p for i_p <= 3).
  - Verifies exact Path F anchor saturation (1,068/1,068 groups, 36 freed,
    2,970 kept, 0 reassigned).
  - Verifies exact p = 71 absence from all anchor, used, head, and tail sets.
  - Verifies strict unaliased sieve closure (horizon < tail_only_w_last) using
    sound e_floor = (H + 1) // 3 on ALL 576/576 phases for BOTH Case 1 & Case 2.
  - Records BOTH Case 1 and Case 2 fields explicitly in every ledger row.
  - Runs O(N^2) BF parity on top-10 worst phases at both N and N+1 for
    BOTH Case 1 and Case 2.

Scope: Distinct fixed primes in finite periodic covers in the pinned v9 model
(pure/noncube branch). Erdos #203 remains OPEN.
"""
from __future__ import annotations

import argparse
import hashlib
import heapq
import json
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import accumulate
from math import gcd, isqrt
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

DEFAULT_W12_RELEASE = Path("/working_dir/c_05ebc1c45a6b7b9d/artifacts/wave12_release")

# Exact Path F anchor caps for odd primes q <= 100 (q > 100 uses min(len, 10))
CAP_F: Dict[int, int] = {
    5: 1, 7: 1, 11: 2, 13: 2, 17: 4, 19: 3, 23: 4, 29: 5, 31: 5,
    37: 7, 41: 7, 43: 10, 47: 10, 53: 6, 59: 12, 61: 12, 67: 16,
    71: 13, 73: 17, 79: 11, 83: 17, 89: 18, 97: 23,
}
BETA_F = 17
MAX_INDEX = 3


class GateViolationError(RuntimeError):
    """Hard soundness gate failure (immune to python3 -O)."""


def fail_gate(msg: str) -> None:
    raise GateViolationError(f"GATE VIOLATION: {msg}")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def smooth_23(e: int) -> bool:
    for q in (2, 3):
        while e % q == 0:
            e //= q
    return e == 1


def euler_filter_ip3_emin(p: int) -> Tuple[int, int]:
    """
    Deduplicated Sound Euler Tail Filter for k in {1, 2, 3}.
    Returns (k_max, e_min) where:
      k_max = max{k in {1,2,3} : k | (p-1), 2^((p-1)/k) == 3^((p-1)/k) == 1 mod p}
      e_min = (p - 1) // k_max.
    For any prime p with true index i_p in {1, 2, 3}, k_max == i_p and
    e_min == ord_pair_23(p) exactly.
    """
    pm1 = p - 1
    if pm1 % 3 == 0:
        t = pm1 // 3
        if pow(2, t, p) == 1 and pow(3, t, p) == 1:
            return 3, t
    if pm1 % 2 == 0:
        t = pm1 // 2
        if pow(2, t, p) == 1 and pow(3, t, p) == 1:
            return 2, t
    return 1, pm1


def verify_euler_filter_ip3_100k(primes: List[int], sst) -> Dict[str, int]:
    """Verify 0 FN across all 9,590 primes 5 <= p <= 100,000."""
    checked = 0
    ip_le3 = 0
    fn_count = 0
    k_counts: Counter = Counter()
    for p in primes:
        if p > 100_000:
            break
        if p < 5:
            continue
        checked += 1
        k_max, e_min = euler_filter_ip3_emin(p)
        k_counts[k_max] += 1
        e_true = sst.ord_pair_23(p)
        i_true = (p - 1) // e_true
        if i_true <= 3:
            ip_le3 += 1
            if k_max != i_true or e_min != e_true:
                fn_count += 1
                fail_gate(
                    f"Euler filter mismatch at p={p}: true (i={i_true}, e={e_true}) "
                    f"!= filter (k_max={k_max}, e_min={e_min})"
                )
    if checked != 9590:
        fail_gate(f"Expected 9,590 primes 5 <= p <= 100,000, got {checked}")
    if fn_count != 0:
        fail_gate(f"Euler filter false negatives: {fn_count}")
    return {
        "checked_primes": checked,
        "ip_le3_count": ip_le3,
        "fn_count": fn_count,
        "k1": k_counts[1],
        "k2": k_counts[2],
        "k3": k_counts[3],
    }


def build_spf_uint32(limit: int) -> np.ndarray:
    """Pure-integer smallest-prime-factor sieve up to `limit` using uint32."""
    if limit < 2:
        fail_gate(f"SPF limit too small: {limit}")
    spf = np.arange(limit + 1, dtype=np.uint32)
    spf[0] = 0
    spf[1] = 1
    rt = isqrt(limit)
    for p in range(2, rt + 1):
        if int(spf[p]) == p:
            spf[p * p : limit + 1 : p] = np.minimum(spf[p * p : limit + 1 : p], p)
    return spf


def factor_distinct_spf(n: int, spf: np.ndarray) -> List[int]:
    out: List[int] = []
    while n > 1:
        p = int(spf[n])
        if p <= 1:
            fail_gate(f"Corrupt SPF entry spf[{n}]={p}")
        out.append(p)
        while n % p == 0:
            n //= p
    return out


def primes_from_spf(spf: np.ndarray, limit: int) -> List[int]:
    idx = np.arange(2, limit + 1, dtype=np.uint32)
    mask = spf[2 : limit + 1] == idx
    return idx[mask].tolist()


def verify_spf_against_trial(spf: np.ndarray, sst, tail_e: List[int]) -> None:
    """Spot-check pure-integer SPF factorization against sst.factor_distinct."""
    for n in range(2, 501):
        if factor_distinct_spf(n, spf) != sst.factor_distinct(n):
            fail_gate(f"SPF mismatch at n={n}")
    if tail_e:
        step = max(1, len(tail_e) // 25)
        for e in tail_e[::step][:25]:
            if factor_distinct_spf(e, spf) != sst.factor_distinct(e):
                fail_gate(f"SPF mismatch on tail e={e}")


def build_path_f_lock_system(fb) -> Tuple[dict, set, dict, List[Tuple[int, int]]]:
    """Build and strictly audit Path F lock system (0 reassigned, 36 freed, 2,970 kept)."""
    anchors: Dict[int, List[int]] = {}
    freed: List[Tuple[int, int]] = []
    for q, ps in fb.anchors.items():
        if q <= 100:
            if q not in CAP_F:
                fail_gate(f"Missing CAP_F entry for q={q}")
            cap_q = CAP_F[q]
            if cap_q < 1 or cap_q > len(ps):
                fail_gate(f"Invalid CAP_F[{q}]={cap_q} (len={len(ps)})")
        else:
            cap_q = min(len(ps), 10)
        anchors[q] = list(ps[:cap_q])
        for p in ps[cap_q:]:
            freed.append((q, p))

    used = set(fb.A)
    for ps in anchors.values():
        used.update(ps)

    kept_total = sum(len(ps) for ps in anchors.values())
    if len(anchors) != 1068 or len(anchors) != len(fb.anchors):
        fail_gate(f"Path F anchor groups {len(anchors)} != 1068")
    if len(freed) != 36:
        fail_gate(f"Path F freed anchors {len(freed)} != 36")
    if kept_total != 2970:
        fail_gate(f"Path F kept anchors {kept_total} != 2970")
    if not used.issubset(fb.used):
        fail_gate("Path F introduced newly used/reassigned anchor")
    reassigned = used - fb.used
    if reassigned:
        fail_gate(f"Path F reassigned anchors: {sorted(reassigned)[:10]}")
    if 71 in used:
        fail_gate("p=71 unexpectedly present in anchor used set")

    for q, ps in anchors.items():
        if len(ps) < 1:
            fail_gate(f"Empty anchor group for q={q}")
        if not set(ps).issubset(set(fb.anchors[q])):
            fail_gate(f"Anchor group q={q} contains non-subset element")
        if 71 in ps:
            fail_gate(f"p=71 unexpectedly present in anchor group q={q}")

    fl = {
        q: F(q, q - len(ps) + 1 if len(ps) > 1 else q - 1)
        for q, ps in anchors.items()
    }
    for q, val in fb.fl.items():
        if q not in fl:
            fl[q] = val
    return anchors, used, fl, freed


def pricing_with_custom_locks(
    fb, spf: np.ndarray, anchors: dict, fl: dict, p_: int, e: int
) -> F:
    v = F(1, e)
    qs = factor_distinct_spf(e, spf)
    for q in qs:
        if q >= 5:
            v *= fl.get(q, F(q * q, q * q - 1))
    for q in qs:
        if len(anchors.get(q, [])) == 1:
            a = anchors[q][0]
            if fb.norm(p_, e, q) != fb.norm(a, fb.rows[a], q):
                v /= fl[q]
    return v


def build_exact_infl_ratio_buckets_spf(
    spf: np.ndarray, fl: dict, tail_e: List[int]
) -> Dict[Tuple[int, bool], List[Tuple[int, int, int]]]:
    """
    Precompute exact odd-inflation ratio infl(e) / e as pure integer (num, den, e),
    grouped by (g = gcd(e, 144), hit35 = (gcd(e, 35) > 1)), sorted descending by
    exact rational value.
    """
    fl_pairs: Dict[int, Tuple[int, int]] = {
        q: (val.numerator, val.denominator) for q, val in fl.items()
    }
    cache: Dict[int, Tuple[int, int]] = {}
    e_by_key: Dict[Tuple[int, bool], List[Tuple[F, int]]] = defaultdict(list)

    for e in tail_e:
        pair = cache.get(e)
        if pair is None:
            num = 1
            den = e
            n = e
            last = 0
            while n > 1:
                q = int(spf[n])
                if q != last:
                    last = q
                    if q >= 5:
                        fq = fl_pairs.get(q)
                        if fq is not None:
                            num *= fq[0]
                            den *= fq[1]
                        else:
                            num *= q * q
                            den *= q * q - 1
                n //= q
            g_red = gcd(num, den)
            pair = (num // g_red, den // g_red)
            cache[e] = pair
        key = (gcd(e, 144), gcd(e, 35) > 1)
        e_by_key[key].append((F(pair[0], pair[1]), e))

    out: Dict[Tuple[int, bool], List[Tuple[int, int, int]]] = {}
    for key, lst in e_by_key.items():
        lst.sort(key=lambda pair: pair[0], reverse=True)
        out[key] = [(r.numerator, r.denominator, e) for r, e in lst]
    return out


def top_k_exact_tail(
    rg: Dict[int, F],
    buckets: Dict[Tuple[int, bool], List[Tuple[int, int, int]]],
    k: int,
    w2_case2: bool,
    scale_s: int,
) -> List[int]:
    """
    Exact top-k descending list of
      ceil(S * R_g * (35/34 if case2 and hit35 else 1) * infl(e) / e)
    across ALL tail entries via exact lazy max-heap merge over pre-sorted (g, hit35) buckets.
    """
    heap: List[Tuple[int, int, int, int]] = []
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


def prepare_path_g_model(
    fb,
    sst,
    spf: np.ndarray,
    iroot_ceil_fn,
    primes: List[int],
    tail_e: List[int],
    w2_mode: str,
    cutoff: int,
    H: int,
    prebuilt_exact_buckets: Optional[Dict] = None,
) -> dict:
    if w2_mode not in ("case1", "case2"):
        fail_gate(f"Invalid w2_mode: {w2_mode}")
    anchors, used, fl, freed = build_path_f_lock_system(fb)

    K = F(1)
    k_exceptions: List[int] = []
    for q, f in sorted(fl.items()):
        term = f ** BETA_F / q
        if term > 1:
            K *= term
            k_exceptions.append(q)

    S = sst.S

    def cap_beta(R: F, e: int) -> int:
        if R == 0:
            return 0
        numerator = (S * R.numerator) ** BETA_F * K.numerator
        denominator = (R.denominator ** BETA_F) * K.denominator * (e ** (BETA_F - 1))
        return iroot_ceil_fn((numerator + denominator - 1) // denominator, BETA_F)

    forms = {g: sorted({sst.r0(u) for u in fb.primitive_type(g)}) for g in sst.DIVS_144}
    all_forms = {u for grp in forms.values() for u in grp}
    head = []
    head_p_set = set()
    head_by_ip: Counter = Counter()
    for p in primes:
        if p > cutoff:
            break
        if p < 5 or p in (17, 37) or p in used:
            continue
        if p == 71:
            continue
        e = sst.ord_pair_23(p)
        ip = (p - 1) // e
        if ip > MAX_INDEX:
            continue
        u = sst.r0(fb.profile(p, e))
        b = 0 if smooth_23(e) else (1 if gcd(e, 144) == 1 else 2)
        v = u[0] * pricing_with_custom_locks(fb, spf, anchors, fl, p, e)
        if w2_mode == "case2" and gcd(e, 35) > 1:
            v *= F(35, 34)
        head.append((b, u, v))
        head_p_set.add(p)
        head_by_ip[ip] += 1
        all_forms.add(u)

    if 71 in head_p_set:
        fail_gate("p=71 leaked into remaining head population")
    min_tail_p = next(p for p in primes if p > cutoff)
    if min_tail_p <= 71:
        fail_gate(f"Tail minimum prime {min_tail_p} <= 71")

    if prebuilt_exact_buckets is not None:
        exact_buckets = prebuilt_exact_buckets
    else:
        exact_buckets = build_exact_infl_ratio_buckets_spf(spf, fl, tail_e)

    return {
        "mode": "path_g_capf_ip3",
        "beta": BETA_F,
        "max_index": MAX_INDEX,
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
        "head_by_ip": dict(sorted(head_by_ip.items())),
        "freed_count": len(freed),
        "kept_anchors": sum(len(ps) for ps in anchors.values()),
        "anchor_groups": len(anchors),
        "exact_buckets": exact_buckets,
        "tail_len": len(tail_e),
        "min_tail_p": min_tail_p,
    }


def evaluate_phase(
    entry: dict,
    model: dict,
    fb,
    sst,
    prior_obj,
    lifted_fn,
    checked_grid_fn,
    hi_cap: int = 25000,
    verify_bf: bool = False,
    precomputed_hists: Optional[Tuple[int, dict]] = None,
) -> dict:
    S = sst.S
    S2 = sst.S2
    H = model["H"]
    cap_beta = model["cap_beta"]
    forms = model["forms"]
    w2_case2 = model["w2_mode"] == "case2"

    if precomputed_hists is not None:
        div, mh = precomputed_hists
    else:
        div, mh = sst.compute_phase_hists(
            entry, fb, prior_obj, lifted_fn, checked_grid_fn, model["all_forms"]
        )

    rg = {g: max(F(u[0] * mh[u], div) for u in forms[g]) for g in forms}
    if rg[1] != 1:
        fail_gate(f"Phase {entry['idx']}: normalized R_1 != 1 (got {rg[1]})")

    # Sound lower bound on e for any prime p > H with i_p <= 3
    e_floor = (H + 1) // MAX_INDEX
    mult_hor = F(35, 34) if w2_case2 else F(1)
    horizon = max(cap_beta(R * mult_hor, e_floor) for R in rg.values())

    if model["tail_len"] <= hi_cap:
        fail_gate(f"Tail length {model['tail_len']} <= hi_cap {hi_cap}")

    tm_top = top_k_exact_tail(rg, model["exact_buckets"], hi_cap + 1, w2_case2, S)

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
        fail_gate(
            f"Phase {entry['idx']}: invalid boundary at {max_pass}: val_n={val_n}, val_n1={val_n1}"
        )

    tail_only_w_last = tm_top[max_pass + 1]
    if horizon >= tail_only_w_last:
        fail_gate(
            f"Phase {entry['idx']} ({model['w2_mode']}): horizon={horizon} >= tail_only_w_last={tail_only_w_last}"
        )

    if verify_bf:
        bf_n = sst.brute_force_2d(a, b, c, max_pass)
        bf_n1 = sst.brute_force_2d(a, b, c, max_pass + 1)
        if (val_n, pair_n) != bf_n:
            fail_gate(
                f"Phase {entry['idx']} ({model['w2_mode']}): O(N^2) BF mismatch at N={max_pass}: {(val_n, pair_n)} != {bf_n}"
            )
        if (val_n1, pair_n1) != bf_n1:
            fail_gate(
                f"Phase {entry['idx']} ({model['w2_mode']}): O(N^2) BF mismatch at N+1={max_pass + 1}: {(val_n1, pair_n1)} != {bf_n1}"
            )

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
        "e_floor": e_floor,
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
    fb = sst.load_frontier_base(
        mdir, inputs / "dependencies/certificates/cert_cube_5091.json"
    )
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
    ap.add_argument("--cutoff", type=int, default=750_000)
    ap.add_argument("--horizon-H", type=int, default=10_000_000)
    ap.add_argument("--hi-cap", type=int, default=25000)
    ap.add_argument("--shard-start", type=int, default=0)
    ap.add_argument("--shard-end", type=int, default=576)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--target-budget", type=int, default=10000)
    ap.add_argument("--skip-bf-top10", action="store_true")
    ap.add_argument("--verify-bf-list", type=str, default="")
    ap.add_argument("--merge-shards", nargs="+", type=Path, default=None)
    args = ap.parse_args()

    t0 = time.time()
    cutoff = args.cutoff
    H = args.horizon_H
    hi_cap = args.hi_cap

    fb, sst, iroot_ceil, prior_obj, lifted_fn, checked_grid_fn, entries = load_env(
        args.w12_release
    )
    by_idx = {e["idx"]: e for e in entries}

    # Build pure-integer SPF sieve up to H
    t_sieve = time.time()
    spf = build_spf_uint32(H)
    primes = primes_from_spf(spf, H)

    # Verify Euler tail filter (k in {1, 2, 3}) has 0 FN on 5 <= p <= 100,000
    ef_stats = verify_euler_filter_ip3_100k(primes, sst)
    print(
        f"[EULER 100K PASS] checked={ef_stats['checked_primes']} ip<=3={ef_stats['ip_le3_count']} "
        f"FN={ef_stats['fn_count']} k_dist=(k1:{ef_stats['k1']}, k2:{ef_stats['k2']}, k3:{ef_stats['k3']})",
        flush=True,
    )

    tail_e: List[int] = []
    tail_k_counts: Counter = Counter()
    for p in primes:
        if p > cutoff:
            k_max, e_min = euler_filter_ip3_emin(p)
            tail_k_counts[k_max] += 1
            tail_e.append(e_min)

    verify_spf_against_trial(spf, sst, tail_e)
    print(
        f"Loaded env, verified manifest+10 deps, built & verified uint32 SPF sieve to {H:,}: "
        f"{len(primes):,} primes | tail ({cutoff:,}, {H:,}]: {len(tail_e):,} entries "
        f"k_dist=(k1:{tail_k_counts[1]}, k2:{tail_k_counts[2]}, k3:{tail_k_counts[3]}) "
        f"in {time.time()-t_sieve:.2f}s",
        flush=True,
    )

    t_prep = time.time()
    m_case2 = prepare_path_g_model(
        fb, sst, spf, iroot_ceil, primes, tail_e, w2_mode="case2", cutoff=cutoff, H=H
    )
    m_case1 = prepare_path_g_model(
        fb,
        sst,
        spf,
        iroot_ceil,
        primes,
        tail_e,
        w2_mode="case1",
        cutoff=cutoff,
        H=H,
        prebuilt_exact_buckets=m_case2["exact_buckets"],
    )
    if m_case1["all_forms"] != m_case2["all_forms"]:
        fail_gate("Case 1 and Case 2 form sets differ unexpectedly")
    print(
        f"Prepared Path G (CAP_F, beta={BETA_F}, i_p<={MAX_INDEX}) + B-Exact SPF + W2 (p=71) | "
        f"groups={m_case2['anchor_groups']}/1068 freed={m_case2['freed_count']} "
        f"kept={m_case2['kept_anchors']} reassigned=0 K_exc={m_case2['k_exceptions']} "
        f"K={m_case2['K']} head={m_case2['head_count']} {m_case2['head_by_ip']} "
        f"forms={len(m_case2['all_forms'])} min_tail_p={m_case2['min_tail_p']} | "
        f"prep={time.time()-t_prep:.1f}s",
        flush=True,
    )

    if args.verify_bf_list:
        pids = [int(x.strip()) for x in args.verify_bf_list.split(",") if x.strip()]
        for pid in pids:
            ts = time.time()
            entry = by_idx[pid]
            div, mh = sst.compute_phase_hists(
                entry, fb, prior_obj, lifted_fn, checked_grid_fn, m_case2["all_forms"]
            )
            r2 = evaluate_phase(
                entry, m_case2, fb, sst, prior_obj, lifted_fn, checked_grid_fn,
                hi_cap=hi_cap, verify_bf=True, precomputed_hists=(div, mh),
            )
            r1 = evaluate_phase(
                entry, m_case1, fb, sst, prior_obj, lifted_fn, checked_grid_fn,
                hi_cap=hi_cap, verify_bf=True, precomputed_hists=(div, mh),
            )
            print(
                f"[BF PASS] idx={pid:3d} | C2 res={r2['residual_max_pass_N']} eff={r2['max_pass_N']} "
                f"(cert>={r2['max_pass_N']+1}) val_N={r2['val_N']} val_N1={r2['val_N1']} "
                f"hor={r2['horizon']} < w_last={r2['tail_only_w_last']} (gap={r2['horizon_gap']}) | "
                f"C1 N={r1['max_pass_N']} (cert>={r1['max_pass_N']+1}) c1_dom={r1['max_pass_N'] > r2['max_pass_N']} | "
                f"{time.time()-ts:.1f}s",
                flush=True,
            )
        return 0

    if args.merge_shards:
        rows_by_phase: Dict[int, dict] = {}
        for sp in args.merge_shards:
            with sp.open("r", encoding="utf-8") as f:
                for line in f:
                    line = line.strip()
                    if not line:
                        continue
                    r = json.loads(line)
                    pid = int(r["phase"])
                    if pid in rows_by_phase:
                        fail_gate(f"Duplicate phase {pid} while merging {sp}")
                    rows_by_phase[pid] = r
        if set(rows_by_phase.keys()) != set(range(576)):
            fail_gate(f"Merged shard coverage != 0..575 (got {len(rows_by_phase)})")
        rows = [rows_by_phase[i] for i in range(576)]
    else:
        if not (0 <= args.shard_start < args.shard_end <= 576):
            fail_gate(f"Invalid shard range [{args.shard_start}, {args.shard_end})")
        rows = []
        min_eff = 10**9
        min_phase = -1
        min_gap_c2 = 10**9
        min_gap_c1 = 10**9
        case1_dom_all = True
        for pos in range(args.shard_start, args.shard_end):
            entry = entries[pos]
            div, mh = sst.compute_phase_hists(
                entry, fb, prior_obj, lifted_fn, checked_grid_fn, m_case2["all_forms"]
            )
            r2 = evaluate_phase(
                entry,
                m_case2,
                fb,
                sst,
                prior_obj,
                lifted_fn,
                checked_grid_fn,
                hi_cap=hi_cap,
                verify_bf=False,
                precomputed_hists=(div, mh),
            )
            r1 = evaluate_phase(
                entry,
                m_case1,
                fb,
                sst,
                prior_obj,
                lifted_fn,
                checked_grid_fn,
                hi_cap=hi_cap,
                verify_bf=False,
                precomputed_hists=(div, mh),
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
                "e_floor": r2["e_floor"],
                "tail_only_w_last": r2["tail_only_w_last"],
                "horizon_gap": r2["horizon_gap"],
                "case1_val_N": r1["val_N"],
                "case1_split_N": r1["split_N"],
                "case1_val_N1": r1["val_N1"],
                "case1_split_N1": r1["split_N1"],
                "case1_horizon": r1["horizon"],
                "case1_tail_only_w_last": r1["tail_only_w_last"],
                "case1_horizon_gap": r1["horizon_gap"],
                "bf_verified": False,
                "case2_bf_verified": False,
                "case1_bf_verified": False,
            }
            if args.target_budget > 0 and (eff_min + 1) < args.target_budget:
                fail_gate(
                    f"Phase {r2['phase']}: certified {eff_min + 1} < target_budget {args.target_budget}"
                )
            rows.append(row)
            if eff_min < min_eff:
                min_eff = eff_min
                min_phase = r2["phase"]
            if r2["horizon_gap"] < min_gap_c2:
                min_gap_c2 = r2["horizon_gap"]
            if r1["horizon_gap"] < min_gap_c1:
                min_gap_c1 = r1["horizon_gap"]

            done = pos - args.shard_start + 1
            total = args.shard_end - args.shard_start
            if done % 32 == 0 or done == total:
                print(
                    f"  shard [{args.shard_start},{args.shard_end}) {done}/{total} "
                    f"(idx={r2['phase']}) | min_eff={min_eff} (idx={min_phase}) | "
                    f"min_gap_c2={min_gap_c2} min_gap_c1={min_gap_c1} | "
                    f"c1_dom={case1_dom_all} | {time.time()-t0:.1f}s",
                    flush=True,
                )

    if not args.skip_bf_top10:
        worst10 = sorted(rows, key=lambda r: (r["max_pass_N"], -r["val_N"]))[:10]
        print("\nRunning O(N^2) BF parity on top-10 worst phases (BOTH Case 1 and Case 2)...", flush=True)
        for rank, w in enumerate(worst10, 1):
            ts = time.time()
            entry = by_idx[w["phase"]]
            div, mh = sst.compute_phase_hists(
                entry, fb, prior_obj, lifted_fn, checked_grid_fn, m_case2["all_forms"]
            )
            chk2 = evaluate_phase(
                entry, m_case2, fb, sst, prior_obj, lifted_fn, checked_grid_fn,
                hi_cap=hi_cap, verify_bf=True, precomputed_hists=(div, mh),
            )
            chk1 = evaluate_phase(
                entry, m_case1, fb, sst, prior_obj, lifted_fn, checked_grid_fn,
                hi_cap=hi_cap, verify_bf=True, precomputed_hists=(div, mh),
            )
            if (
                chk2["val_N"] != w["val_N"]
                or chk2["val_N1"] != w["val_N1"]
                or chk2["max_pass_N"] != w["case2_eff_N"]
            ):
                fail_gate(f"Top-10 Case 2 BF mismatch on phase {w['phase']}")
            if (
                chk1["val_N"] != w["case1_val_N"]
                or chk1["val_N1"] != w["case1_val_N1"]
                or chk1["max_pass_N"] != w["case1_max_pass_N"]
            ):
                fail_gate(f"Top-10 Case 1 BF mismatch on phase {w['phase']}")
            w["bf_verified"] = True
            w["case2_bf_verified"] = True
            w["case1_bf_verified"] = True
            print(
                f"  [BF #{rank:2d}] idx={w['phase']:3d} | C2 eff={chk2['max_pass_N']} (cert>={chk2['max_pass_N']+1}) "
                f"val_N={chk2['val_N']} val_N1={chk2['val_N1']} gap={chk2['horizon_gap']} | "
                f"C1 N={chk1['max_pass_N']} (cert>={chk1['max_pass_N']+1}) gap={chk1['horizon_gap']} | "
                f"{time.time()-ts:.1f}s",
                flush=True,
            )

    rows_sorted = sorted(rows, key=lambda x: x["phase"])
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8") as f:
        for r in rows_sorted:
            f.write(json.dumps(r) + "\n")

    min_row = min(rows_sorted, key=lambda r: (r["max_pass_N"], -r["val_N"]))
    min_gap_c2_all = min(r["horizon_gap"] for r in rows_sorted)
    min_gap_c1_all = min(r["case1_horizon_gap"] for r in rows_sorted)
    c1_dom_all = all(r["case1_dominates_case2"] for r in rows_sorted)
    out_sha = sha256_file(args.out)
    print(
        f"\n[DONE] rows={len(rows_sorted)} | min_eff={min_row['max_pass_N']} "
        f"(cert>={min_row['max_pass_N']+1}) at idx={min_row['phase']} | "
        f"min_gap_c2={min_gap_c2_all} min_gap_c1={min_gap_c1_all} | "
        f"case1_strict_dom_all={c1_dom_all} | sha256={out_sha} | elapsed={time.time()-t0:.1f}s",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
