#!/usr/bin/env python3
"""
Wave 14B-04: Standalone Producer & FULL 576/576 Certifier for
All-Integer i_p <= K Super-Frontier on Erdős Problem #203
(pinned v9 model, commit a199917f681b88b694f44e266bd4d7fb02974ae7).

Stacks:
  - Path E (beta = 23, CAP_E, 61 freed anchors, 2,945 kept, 1,068 groups, 0 reassigned)
  - Idea B-Exact (pure-integer SPF tail factorization on e_min = (p-1)//d_max)
  - W2 (p = 71, e = 35 conservative one-shot 35/34 case-split)
  - Deduplicated sound Euler tail filter (0 FN verified across p <= 100k up to K*)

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
  - Supports O(N^2) BF parity on top-10 worst phases at max_pass_N and max_pass_N + 1.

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
from math import gcd, isqrt
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

DEFAULT_W12_RELEASE = Path("/working_dir/c_05ebc1c45a6b7b9d/artifacts/wave12_release")

# Path E anchor caps for odd primes q <= 100 (q > 100 stays at 10)
CAP_E: Dict[int, int] = {
    5: 1, 7: 1, 11: 2, 13: 2, 17: 1, 19: 3, 23: 4, 29: 5, 31: 5,
    37: 6, 41: 7, 43: 7, 47: 8, 53: 9, 59: 10, 61: 11, 67: 12,
    71: 13, 73: 13, 79: 14, 83: 15, 89: 15, 97: 17,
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


def build_spf_table(limit: int) -> np.ndarray:
    """
    Pure-integer Smallest Prime Factor (SPF) table for 0 <= n <= limit.
    spf[n] == 0 means n is prime (for n >= 2); otherwise spf[n] is smallest prime factor of n.
    Uses descending odd-prime sieve overwrite so no inner mask allocation is needed.
    """
    spf = np.zeros(limit + 1, dtype=np.uint32)
    root = isqrt(limit)
    # Find odd primes up to root via simple bytearray sieve
    sieve = bytearray(b"\x01") * (root + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(root) + 1):
        if sieve[i]:
            sieve[i * i : root + 1 : i] = b"\x00" * ((root - i * i) // i + 1)
    odd_primes = [i for i in range(3, root + 1, 2) if sieve[i]]
    # Overwrite from largest odd prime down to 3 so smallest wins
    for p in reversed(odd_primes):
        spf[p * p : limit + 1 : 2 * p] = p
    # Even composites >= 4 always have smallest prime factor 2
    spf[4 : limit + 1 : 2] = 2
    return spf


def factor_distinct_spf(n: int, spf: np.ndarray) -> List[int]:
    """Return sorted distinct prime factors of n >= 1 using pure-integer SPF array."""
    out: List[int] = []
    while n > 1:
        p = int(spf[n])
        if p == 0:
            out.append(n)
            break
        out.append(p)
        while n % p == 0:
            n //= p
    return out


def build_path_e_lock_system(fb):
    """Build and audit Path E (anchors, used, fl, freed) with zero reassignment."""
    anchors: Dict[int, List[int]] = {}
    freed: List[Tuple[int, int]] = []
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

    # Explicit p=71 absence check for W2
    if 71 in used:
        fail_gate("p=71 unexpectedly present in anchor used set")
    for q, ps in anchors.items():
        if 71 in ps:
            fail_gate(f"p=71 unexpectedly present in anchor group q={q}")

    fl: Dict[int, F] = {
        q: F(q, q - len(ps) + 1 if len(ps) > 1 else q - 1)
        for q, ps in anchors.items()
    }
    for q, val in fb.fl.items():
        if q not in fl:
            fl[q] = val

    # Verify exact saturation of every group
    if len(anchors) != len(fb.anchors):
        fail_gate(f"Group count mismatch: {len(anchors)} != {len(fb.anchors)}")
    for q, ps in anchors.items():
        if len(ps) < 1:
            fail_gate(f"Empty anchor group for q={q}")
        if not set(ps).issubset(set(fb.anchors[q])):
            fail_gate(f"Anchor group q={q} contains non-subset element")
    return anchors, used, fl, freed


def pricing_with_custom_locks(fb, spf: np.ndarray, anchors: dict, fl: dict, p_: int, e: int) -> F:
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


def euler_dmax(p: int, K: int) -> int:
    """
    Deduplicated sound Euler filter:
    Returns d_max = max{d in 1..K : d | (p-1), 2^((p-1)/d) == 1 (mod p), 3^((p-1)/d) == 1 (mod p)}.
    Because the passing divisors d are exactly the divisors of i_p = (p-1)/ord_p(2,3),
    whenever i_p <= K we have d_max == i_p and (p-1)//d_max == ord_p(2,3) EXACTLY.
    """
    pm1 = p - 1
    qr24 = (p % 24 == 1 or p % 24 == 23)
    for d in range(K, 2, -1):
        if pm1 % d != 0:
            continue
        if (d & 1) == 0 and not qr24:
            continue
        e = pm1 // d
        if pow(2, e, p) == 1 and pow(3, e, p) == 1:
            return d
    return 2 if qr24 else 1


def euler_passing_divisors(p: int, K_max: int) -> List[int]:
    """Return sorted descending list of all d in 1..K_max passing the exact Euler condition."""
    pm1 = p - 1
    qr24 = (p % 24 == 1 or p % 24 == 23)
    ds: List[int] = []
    for d in range(K_max, 2, -1):
        if pm1 % d != 0:
            continue
        if (d & 1) == 0 and not qr24:
            continue
        e = pm1 // d
        if pow(2, e, p) == 1 and pow(3, e, p) == 1:
            ds.append(d)
    if qr24:
        ds.append(2)
    ds.append(1)
    return ds


def verify_euler_0_fn(sst, K_max: int, limit: int = 100_000) -> Tuple[int, int]:
    """Verify 0 false negatives for deduplicated Euler filter across all primes 5 <= p <= limit."""
    t0 = time.time()
    ps = sst.sieve_primes(limit)
    exact_hits = 0
    primes_checked = 0
    for p in ps:
        if p < 5:
            continue
        primes_checked += 1
        e_true = sst.ord_pair_23(p)
        ip_true = (p - 1) // e_true
        if ip_true <= K_max:
            dm = euler_dmax(p, K_max)
            e_min = (p - 1) // dm
            if dm != ip_true or e_min != e_true:
                fail_gate(f"Euler filter FN at p={p}, K={K_max}: ip_true={ip_true}, dm={dm}")
            exact_hits += 1
    print(
        f"[0-FN VERIFIED] p<={limit:,} | K_max={K_max} | primes={primes_checked} | "
        f"exact_hits={exact_hits} | FN=0 | {time.time()-t0:.2f}s",
        flush=True,
    )
    return primes_checked, exact_hits


def build_exact_infl_ratio_buckets_spf(
    spf: np.ndarray,
    fl: Dict[int, F],
    tail_e: List[int],
    fl_pair_cache: Optional[Dict[int, Tuple[int, int]]] = None,
    ratio_cache: Optional[Dict[int, Tuple[int, int]]] = None,
) -> Dict[Tuple[int, bool], List[Tuple[int, int, int]]]:
    """
    Idea B-Exact: compute exact odd-inflation ratio infl(e)/e as pure-integer (num, den, e),
    grouped by (g = gcd(e, 144), hit35 = (gcd(e, 35) > 1)), sorted descending by num/den.
    Uses pure-integer SPF factorization on e_min = (p-1)//d_max.
    """
    if fl_pair_cache is None:
        fl_pair_cache = {q: (f.numerator, f.denominator) for q, f in fl.items()}
    if ratio_cache is None:
        ratio_cache = {}

    e_by_key: Dict[Tuple[int, bool], List[Tuple[int, int, int]]] = defaultdict(list)

    for e in tail_e:
        rc = ratio_cache.get(e)
        if rc is None:
            num = 1
            den = e
            n = e
            while n > 1:
                q = int(spf[n])
                if q == 0:
                    q = n
                    n = 1
                else:
                    while n % q == 0:
                        n //= q
                if q >= 5:
                    pair = fl_pair_cache.get(q)
                    if pair is None:
                        num *= q * q
                        den *= (q * q - 1)
                    else:
                        num *= pair[0]
                        den *= pair[1]
            g_red = gcd(num, den)
            num //= g_red
            den //= g_red
            rc = (num, den)
            ratio_cache[e] = rc
        key = (gcd(e, 144), gcd(e, 35) > 1)
        e_by_key[key].append((rc[0], rc[1], e))

    out: Dict[Tuple[int, bool], List[Tuple[int, int, int]]] = {}
    for key, lst in e_by_key.items():
        # Exact pure-integer comparison using Fraction key (zero float)
        lst.sort(key=lambda t: F(t[0], t[1]), reverse=True)
        out[key] = lst
    return out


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


def prepare_model(
    fb,
    sst,
    spf: np.ndarray,
    iroot_ceil_fn,
    anchors: dict,
    used: set,
    fl: dict,
    freed: list,
    head_primes_all: List[Tuple[int, int, int, int, object, F]],
    tail_e: List[int],
    K_idx: int,
    beta: int,
    w2_mode: str,
    cutoff: int,
    H: int,
    exact_buckets: Dict[Tuple[int, bool], List[Tuple[int, int, int]]],
):
    if w2_mode not in ("none", "case1", "case2"):
        fail_gate(f"Invalid w2_mode: {w2_mode}")

    K_const = F(1)
    k_exceptions: List[int] = []
    for q, f in sorted(fl.items()):
        term = f ** beta / q
        if term > 1:
            K_const *= term
            k_exceptions.append(q)

    S = sst.S

    def cap_beta(R: F, e: int) -> int:
        if R == 0:
            return 0
        numerator = (S * R.numerator) ** beta * K_const.numerator
        denominator = (R.denominator ** beta) * K_const.denominator * (e ** (beta - 1))
        return iroot_ceil_fn((numerator + denominator - 1) // denominator, beta)

    forms = {g: sorted({sst.r0(u) for u in fb.primitive_type(g)}) for g in sst.DIVS_144}
    all_forms = {u for grp in forms.values() for u in grp}
    head = []
    for p, e, ip, b, u, v_base in head_primes_all:
        if ip > K_idx:
            continue
        if w2_mode in ("case1", "case2") and p == 71:
            continue
        v = v_base
        if w2_mode == "case2" and gcd(e, 35) > 1:
            v = v * F(35, 34)
        head.append((b, u, v))
        all_forms.add(u)

    return {
        "K_idx": K_idx,
        "beta": beta,
        "w2_mode": w2_mode,
        "cutoff": cutoff,
        "H": H,
        "K_const": K_const,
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
    hi_cap: int = 8000,
    verify_bf: bool = False,
    precomputed_hists: Optional[Tuple[int, dict]] = None,
    allow_unclosed_scan: bool = False,
) -> dict:
    S = sst.S
    S2 = sst.S2
    H = model["H"]
    K_idx = model["K_idx"]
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
    # For p > H and i_p <= K_idx: p - 1 >= H => e >= ceil(H / K_idx) = (H + K_idx - 1) // K_idx
    e_hor = (H + K_idx - 1) // K_idx
    horizon = max(cap_beta(R * mult_hor, e_hor) for R in rg.values())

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
        fail_gate(f"Phase {entry['idx']}: invalid boundary at {max_pass}: val_n={val_n}, val_n1={val_n1}")

    tail_only_w_last = tm_top[max_pass + 1]
    horizon_closed = horizon < tail_only_w_last
    if (not horizon_closed) and (not allow_unclosed_scan):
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
        "e_hor": e_hor,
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
    ap.add_argument("--cutoff", type=int, default=500_000)
    ap.add_argument("--H", type=int, default=15_000_000)
    ap.add_argument("--hi-cap", type=int, default=8000)
    ap.add_argument("--scan-k", type=str, default="", help="Comma-separated K values to scan on --phases")
    ap.add_argument("--phases", type=str, default="358,552", help="Comma-separated phase IDs for --scan-k")
    ap.add_argument("--K", type=int, default=0, help="Target K for full 576/576 certification")
    ap.add_argument("--shard-start", type=int, default=0)
    ap.add_argument("--shard-end", type=int, default=576)
    ap.add_argument("--target-budget", type=int, default=2400)
    ap.add_argument("--out", type=Path, help="Output JSONL path")
    ap.add_argument("--skip-bf-top10", action="store_true")
    ap.add_argument("--verify-euler-limit", type=int, default=100_000)
    args = ap.parse_args()

    t0 = time.time()
    fb, sst, iroot_ceil, prior_obj, lifted_fn, checked_grid_fn, entries = load_env(args.w12_release)
    by_idx = {e["idx"]: e for e in entries}
    anchors, used, fl, freed = build_path_e_lock_system(fb)
    print(
        f"Loaded env & audited Path E: groups={len(anchors)} freed={len(freed)} "
        f"kept={sum(len(ps) for ps in anchors.values())} | {time.time()-t0:.2f}s",
        flush=True,
    )

    cutoff = args.cutoff
    H = args.H
    if args.scan_k:
        k_list = [int(x.strip()) for x in args.scan_k.split(",") if x.strip()]
        k_max = max(k_list)
    elif args.K > 0:
        k_list = [args.K]
        k_max = args.K
    else:
        fail_gate("Specify either --scan-k or --K")

    # 1. Verify 0 FN for deduplicated Euler filter across p <= 100k
    verify_euler_0_fn(sst, k_max, limit=args.verify_euler_limit)

    # 2. Build pure-integer SPF table up to H
    ts = time.time()
    spf = build_spf_table(H)
    print(f"Built pure-integer SPF table up to H={H:,} in {time.time()-ts:.2f}s", flush=True)

    # 3. Sieve primes up to H
    ts = time.time()
    primes = sst.sieve_primes(H)
    print(f"Sieved {len(primes):,} primes up to H={H:,} in {time.time()-ts:.2f}s", flush=True)

    # 4. Precompute head primes up to cutoff (up to k_max)
    ts = time.time()
    head_primes_all = []
    head_p_set = set()
    for p in primes:
        if p > cutoff:
            break
        if p < 5 or p in (17, 37) or p in used:
            continue
        e = sst.ord_pair_23(p)
        ip = (p - 1) // e
        if ip > k_max:
            continue
        u = sst.r0(fb.profile(p, e))
        b = 0 if smooth_23(e) else (1 if gcd(e, 144) == 1 else 2)
        v_base = u[0] * pricing_with_custom_locks(fb, spf, anchors, fl, p, e)
        head_primes_all.append((p, e, ip, b, u, v_base))
        head_p_set.add(p)
    print(
        f"Precomputed {len(head_primes_all):,} head primes (p<={cutoff:,}, i_p<={k_max}) in {time.time()-ts:.2f}s",
        flush=True,
    )

    fl_pair_cache = {q: (f.numerator, f.denominator) for q, f in fl.items()}
    ratio_cache: Dict[int, Tuple[int, int]] = {}

    if args.scan_k:
        phase_ids = [int(x.strip()) for x in args.phases.split(",") if x.strip()]
        ts = time.time()
        # Single pass over tail primes storing (p, passing_ds) up to k_max
        tail_primes_ds: List[Tuple[int, List[int]]] = []
        for p in primes:
            if p <= cutoff:
                continue
            tail_primes_ds.append((p, euler_passing_divisors(p, k_max)))
        if tail_primes_ds and tail_primes_ds[0][0] <= 71:
            fail_gate(f"Tail minimum prime {tail_primes_ds[0][0]} <= 71")
        print(
            f"Precomputed Euler divisors for {len(tail_primes_ds):,} tail primes up to K_max={k_max} in {time.time()-ts:.2f}s",
            flush=True,
        )

        print(f"\n=== ALL-INTEGER i_p <= K SCAN (Path E + B-Exact + W2, P={cutoff:,}, H={H:,}) ===", flush=True)
        for K_idx in k_list:
            tk = time.time()
            tail_e = []
            for p, ds in tail_primes_ds:
                # ds is sorted descending; take largest d <= K_idx
                dm = 1
                for d in ds:
                    if d <= K_idx:
                        dm = d
                        break
                tail_e.append((p - 1) // dm)

            exact_buckets = build_exact_infl_ratio_buckets_spf(
                spf, fl, tail_e, fl_pair_cache=fl_pair_cache, ratio_cache=ratio_cache
            )
            m_case2 = prepare_model(
                fb, sst, spf, iroot_ceil, anchors, used, fl, freed,
                head_primes_all, tail_e, K_idx=K_idx, beta=23, w2_mode="case2",
                cutoff=cutoff, H=H, exact_buckets=exact_buckets,
            )
            m_case1 = prepare_model(
                fb, sst, spf, iroot_ceil, anchors, used, fl, freed,
                head_primes_all, tail_e, K_idx=K_idx, beta=23, w2_mode="case1",
                cutoff=cutoff, H=H, exact_buckets=exact_buckets,
            )
            line_parts = [f"K={K_idx:2d} (head={m_case2['head_count']:5d})"]
            for pid in phase_ids:
                div, mh = sst.compute_phase_hists(
                    by_idx[pid], fb, prior_obj, lifted_fn, checked_grid_fn, m_case2["all_forms"]
                )
                r2 = evaluate_phase(
                    by_idx[pid], m_case2, fb, sst, prior_obj, lifted_fn, checked_grid_fn,
                    hi_cap=args.hi_cap, verify_bf=False, precomputed_hists=(div, mh),
                    allow_unclosed_scan=True,
                )
                r1 = evaluate_phase(
                    by_idx[pid], m_case1, fb, sst, prior_obj, lifted_fn, checked_grid_fn,
                    hi_cap=args.hi_cap, verify_bf=False, precomputed_hists=(div, mh),
                    allow_unclosed_scan=True,
                )
                eff = min(r1["max_pass_N"], r2["max_pass_N"])
                tag = "CLOSED" if (r2["horizon_gap"] > 0 and r1["horizon_gap"] > 0) else "UNCLOSED"
                line_parts.append(
                    f"idx={pid}: eff={eff} (cert>={eff+1}, c2={r2['max_pass_N']}, c1={r1['max_pass_N']}, "
                    f"hor={r2['horizon']}<w_last={r2['tail_only_w_last']}, gap={r2['horizon_gap']}, {tag})"
                )
            print(" | ".join(line_parts) + f" | {time.time()-tk:.1f}s", flush=True)
        return 0

    # Full 576/576 certification mode for --K
    K_idx = args.K
    if not (0 <= args.shard_start < args.shard_end <= 576):
        fail_gate(f"Invalid shard range [{args.shard_start}, {args.shard_end})")

    ts = time.time()
    tail_e = [(p - 1) // euler_dmax(p, K_idx) for p in primes if p > cutoff]
    min_tail_p = next(p for p in primes if p > cutoff)
    if min_tail_p <= 71:
        fail_gate(f"Tail minimum prime {min_tail_p} <= 71")
    print(f"Built {len(tail_e):,} deduplicated Euler tail entries (K={K_idx}) in {time.time()-ts:.2f}s", flush=True)

    ts = time.time()
    exact_buckets = build_exact_infl_ratio_buckets_spf(
        spf, fl, tail_e, fl_pair_cache=fl_pair_cache, ratio_cache=ratio_cache
    )
    print(f"Built Idea B-Exact SPF ratio buckets in {time.time()-ts:.2f}s", flush=True)

    m_case2 = prepare_model(
        fb, sst, spf, iroot_ceil, anchors, used, fl, freed,
        head_primes_all, tail_e, K_idx=K_idx, beta=23, w2_mode="case2",
        cutoff=cutoff, H=H, exact_buckets=exact_buckets,
    )
    m_case1 = prepare_model(
        fb, sst, spf, iroot_ceil, anchors, used, fl, freed,
        head_primes_all, tail_e, K_idx=K_idx, beta=23, w2_mode="case1",
        cutoff=cutoff, H=H, exact_buckets=exact_buckets,
    )
    if m_case1["all_forms"] != m_case2["all_forms"]:
        fail_gate("Case 1 and Case 2 form sets differ unexpectedly")

    print(
        f"Prepared FULL SWEEP K={K_idx} | P={cutoff:,} H={H:,} | groups={m_case2['anchor_groups']} "
        f"freed={m_case2['freed_count']} kept={m_case2['kept_anchors']} K_exc={m_case2['k_exceptions']} "
        f"head={m_case2['head_count']} forms={len(m_case2['all_forms'])}",
        flush=True,
    )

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
            hi_cap=args.hi_cap, verify_bf=False, precomputed_hists=(div, mh),
        )
        r1 = evaluate_phase(
            entry, m_case1, fb, sst, prior_obj, lifted_fn, checked_grid_fn,
            hi_cap=args.hi_cap, verify_bf=False, precomputed_hists=(div, mh),
        )
        if r1["max_pass_N"] <= r2["max_pass_N"]:
            case1_dom_all = False

        eff_min = min(r1["max_pass_N"], r2["max_pass_N"])
        binding_branch = "case2" if r2["max_pass_N"] <= r1["max_pass_N"] else "case1"
        row = {
            "phase": r2["phase"],
            "K": K_idx,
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
            "e_hor": r2["e_hor"],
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
                f"  [{args.shard_start},{args.shard_end}) {done}/{total} (idx={r2['phase']}) | "
                f"min_eff={min_eff} (cert>={min_eff+1}, idx={min_phase}) | min_hor_gap={min_gap} | "
                f"c1_dom={case1_dom_all} | {time.time()-t0:.1f}s",
                flush=True,
            )

    if not args.skip_bf_top10:
        worst10 = sorted(rows, key=lambda r: (r["max_pass_N"], -r["val_N"]))[:10]
        print(f"Running O(N^2) BF parity on top-10 worst phases...", flush=True)
        for w in worst10:
            chk = evaluate_phase(
                by_idx[w["phase"]], m_case2, fb, sst, prior_obj, lifted_fn, checked_grid_fn,
                hi_cap=args.hi_cap, verify_bf=True
            )
            if chk["val_N"] != w["val_N"] or chk["val_N1"] != w["val_N1"]:
                fail_gate(f"Top-10 BF mismatch on phase {w['phase']}")
            w["bf_verified"] = True
        print("Top-10 O(N^2) BF parity: 10/10 EXACT MATCH", flush=True)

    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with args.out.open("w", encoding="utf-8") as f:
            for r in sorted(rows, key=lambda x: x["phase"]):
                f.write(json.dumps(r) + "\n")

    print(
        f"[COMPLETE] K={K_idx} | rows={len(rows)} | min_eff={min_eff} "
        f"(cert>={min_eff+1}) at idx={min_phase} | min_hor_gap={min_gap} | "
        f"case1_strict_dom_all={case1_dom_all} | elapsed={time.time()-t0:.1f}s",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
