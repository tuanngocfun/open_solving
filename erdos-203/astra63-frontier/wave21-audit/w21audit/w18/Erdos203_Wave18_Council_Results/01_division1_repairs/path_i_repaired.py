#!/usr/bin/env python3
"""
Wave 17B-02: Standalone Pure-Integer Producer & FULL 576/576 Strict Codex
Certifier for Path I (Path F CAP_F, beta = 17, P = 1,500,000, H = 15,000,000)
+ Pure-Sound i_p = 2, gcd(e, 144) == 1, strictly pairwise-coprime 5-anchor W2 stack:
  W2(71, e=35) + W2(2663, e=1331) + W2(11783, e=5891)
  + W2(15959, e=7979) + W2(16007, e=8003)
on Erdos Problem #203 at i_p <= 2 (pinned v9 model).

Soundness & Compliance:
  - 100% pure-integer arithmetic (zero bare asserts, zero float literals or float refs).
  - Immune to python3 -O (all checks raise GateViolationError).
  - Verifies pinned manifest & all 10 transitive dependency SHA-256 hashes.
  - Verifies Gate-1 (W_grid.min() >= 0) before any np.where(W_grid > 0).
  - Verifies exact Path F anchor saturation (1,068/1,068 groups, 36 freed,
    2,970 kept, 0 reassigned).
  - Explicitly forbids p=443, p=419, 17, 37, and verifies every W2 split prime is:
      * prime in [5, CUTOFF_P], not in (17, 37)
      * disjoint from fb.A, used, all anchor groups, head, and tail
      * i_p = (p - 1) // e == 2 and gcd(e, 144) == 1
      * strictly pairwise coprime orders gcd(e_i, e_j) == 1 for ALL i < j (all 10 pairs)
      * zero norm collisions with active anchors AND pairwise among the 5 stack primes
  - Majorizes ALL 2^5 = 32 exact one-shot case-split branches via ENV0 and ENV1
    on ALL 576/576 phases.
  - Verifies R_1 == 1 and strict conservative unaliased sieve closure
    (horizon < floor(tail_only_w_last * prod_{i>=1} (e_i - 1)/e_i)) on ALL 576/576 phases
    x both envelopes covering ALL 32 branches.
  - Runs O(N^2) BF parity on top-10 worst phases at both N and N+1 for BOTH
    ENV0 and ENV1 envelopes.
  - Uses fork-based multiprocessing (default 2 workers) sharing read-only precomputed data.

Scope: Distinct fixed primes in finite periodic covers in the pinned v9 model
(pure/noncube branch). Erdos #203 remains OPEN.
"""
from __future__ import annotations

import argparse
import hashlib
import heapq
import json
import multiprocessing as mp
import sys
import time
from collections import defaultdict
from fractions import Fraction as F
from itertools import accumulate, product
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
CUTOFF_P = 1_500_000
HORIZON_H = 15_000_000
DEFAULT_HI_CAP = 20_000
FALLBACK_HI_CAP = 30_000

# Strictly sound i_p=2, gcd(e,144)=1, strictly pairwise-coprime-order 5-anchor W2 stack
W2_SPECS: List[Tuple[int, int]] = [
    (71, 35),       # 35 = 5 * 7
    (2663, 1331),   # 1331 = 11^3
    (11783, 5891),  # 5891 = 43 * 137
    (15959, 7979),  # 7979 = 79 * 101
    (16007, 8003),  # 8003 = 53 * 151
]
FORBIDDEN_W2_PRIMES = {443, 419, 17, 37}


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


def verify_w2_specs(
    w2_specs: List[Tuple[int, int]],
    fb,
    sst,
    spf: np.ndarray,
    anchors: dict,
    used: set,
    cutoff: int,
) -> None:
    """Strictly verify all W2 split primes satisfy all soundness invariants."""
    seen_p = set()
    factors_by_p: Dict[int, List[int]] = {}
    for p, e_decl in w2_specs:
        if p in FORBIDDEN_W2_PRIMES:
            fail_gate(f"Forbidden W2 prime p={p}")
        if p in seen_p:
            fail_gate(f"Duplicate W2 prime p={p}")
        seen_p.add(p)
        if p < 5 or p > cutoff:
            fail_gate(f"W2 prime p={p} outside [5, {cutoff}]")
        if int(spf[p]) != p:
            fail_gate(f"W2 candidate p={p} is not prime")
        e = sst.ord_pair_23(p)
        if e != e_decl:
            fail_gate(f"W2 prime p={p}: declared e={e_decl} != actual e={e}")
        if (p - 1) // e != 2:
            fail_gate(f"W2 prime p={p}: i_p={(p - 1) // e} != 2")
        if gcd(e, 144) != 1:
            fail_gate(f"W2 prime p={p}: gcd(e={e}, 144) = {gcd(e, 144)} != 1")
        if p in fb.A:
            fail_gate(f"W2 prime p={p} collides with fb.A")
        if p in used:
            fail_gate(f"W2 prime p={p} collides with used set")
        for q, ps in anchors.items():
            if p in ps:
                fail_gate(f"W2 prime p={p} collides with anchor group q={q}")
        # Explicit norm-collision check against all active anchors for every q | e
        qs = factor_distinct_spf(e, spf)
        factors_by_p[p] = qs
        for q in qs:
            if q in anchors:
                np_q = fb.norm(p, e, q)
                for a in anchors[q]:
                    na_q = fb.norm(a, fb.rows[a], q)
                    if np_q == na_q:
                        fail_gate(
                            f"W2 prime p={p} norm collision with active anchor "
                            f"a={a} at q={q} (norm={np_q})"
                        )
    # Pairwise strict coprimality and pairwise norm-collision check across all pairs i < j
    pair_count = 0
    for i in range(len(w2_specs)):
        pi, ei = w2_specs[i]
        qi_set = set(factors_by_p[pi])
        for j in range(i + 1, len(w2_specs)):
            pj, ej = w2_specs[j]
            pair_count += 1
            g = gcd(ei, ej)
            if g != 1:
                fail_gate(
                    f"W2 orders not pairwise coprime: p={pi} (e={ei}) vs p={pj} (e={ej}), gcd={g}"
                )
            shared_q = qi_set & set(factors_by_p[pj])
            for q in sorted(shared_q):
                if fb.norm(pi, ei, q) == fb.norm(pj, ej, q):
                    fail_gate(
                        f"W2 pairwise norm collision: p={pi} vs p={pj} at q={q}"
                    )
            if shared_q:
                fail_gate(
                    f"W2 pairwise shared prime factor(s) {sorted(shared_q)}: p={pi} vs p={pj}"
                )
    print(
        f"[W2 AUDIT PASS] {len(w2_specs)} primes, {pair_count} pairs strictly coprime, "
        f"0 active-anchor norm collisions, 0 pairwise norm collisions, "
        f"factors={ {p: factors_by_p[p] for p, _ in w2_specs} }",
        flush=True,
    )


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

    for q, ps in anchors.items():
        if len(ps) < 1:
            fail_gate(f"Empty anchor group for q={q}")
        if not set(ps).issubset(set(fb.anchors[q])):
            fail_gate(f"Anchor group q={q} contains non-subset element")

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


def build_exact_buckets_stacked(
    spf: np.ndarray, fl: dict, tail_e: List[int], mods: List[int]
) -> Dict[Tuple[int, int], List[Tuple[int, int, int]]]:
    cache: Dict[int, F] = {}
    e_by_key: Dict[Tuple[int, int], List[Tuple[F, int]]] = defaultdict(list)
    for e in tail_e:
        r = cache.get(e)
        if r is None:
            infl = F(1)
            for q in factor_distinct_spf(e, spf):
                if q >= 5:
                    infl *= fl.get(q, F(q * q, q * q - 1))
            r = infl / e
            cache[e] = r
        mask = 0
        for i, m in enumerate(mods):
            if gcd(e, m) > 1:
                mask |= 1 << i
        e_by_key[(gcd(e, 144), mask)].append((r, e))

    out: Dict[Tuple[int, int], List[Tuple[int, int, int]]] = {}
    for key, lst in e_by_key.items():
        lst.sort(key=lambda pair: pair[0], reverse=True)
        out[key] = [(r.numerator, r.denominator, e) for r, e in lst]
    return out


def top_k_exact_tail_stacked(
    rg: Dict[int, F],
    buckets: Dict[Tuple[int, int], List[Tuple[int, int, int]]],
    k: int,
    branch: Tuple[int, ...],
    mods: List[int],
    scale_s: int,
) -> List[int]:
    heap: List[Tuple[int, int, int, int]] = []
    b_list: List[Tuple[int, int, List[Tuple[int, int, int]]]] = []
    mult_by_mask: Dict[int, F] = {}
    for (g, mask), items in buckets.items():
        if not items:
            continue
        mult = mult_by_mask.get(mask)
        if mult is None:
            mult = F(1)
            for i, active in enumerate(branch):
                if active and (mask & (1 << i)):
                    m = mods[i]
                    mult *= F(m, m - 1)
            mult_by_mask[mask] = mult
        R = rg[g] * mult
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


def branch_str(br: Tuple[int, ...]) -> str:
    return "".join(str(x) for x in br)


def prepare_model(
    fb,
    sst,
    spf: np.ndarray,
    iroot_ceil_fn,
    primes: List[int],
    tail_e: List[int],
    w2_specs: List[Tuple[int, int]],
    cutoff: int = CUTOFF_P,
    H: int = HORIZON_H,
) -> dict:
    anchors, used, fl, freed = build_path_f_lock_system(fb)
    verify_w2_specs(w2_specs, fb, sst, spf, anchors, used, cutoff)

    exclude_ps = {p for p, _ in w2_specs}
    mods = [m for _, m in w2_specs]
    # Separate physical order support from conditioning mass cap.
    cond_mods = []
    for p,e in w2_specs:
        mu = pricing_with_custom_locks(fb, spf, anchors, fl, p, e)
        if not (0 < mu < 1 and mu.numerator == 1):
            fail_gate(f"Unsupported W2 conditioning cap {p}: {mu}")
        cond_mods.append(mu.denominator)
    if cond_mods != [35,1210,4352,6348,6816]:
        fail_gate(f"Unexpected W2 conditioning denominators {cond_mods}")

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

    # Split head into static items (mask >> 1 == 0) and rest-mutable items (mask >> 1 != 0)
    # Also pre-track b_0=0 vs b_0=1 versions so inner branch loop only updates ~8k items max!
    head_p_set = set()
    head_entries: List[Tuple[int, tuple, int, int, int]] = []
    for p in primes:
        if p > cutoff:
            break
        if p < 5 or p in (17, 37) or p in used or p in exclude_ps:
            continue
        e = sst.ord_pair_23(p)
        if (p - 1) // e > 2:
            continue
        u = sst.r0(fb.profile(p, e))
        b = 0 if smooth_23(e) else (1 if gcd(e, 144) == 1 else 2)
        v = u[0] * pricing_with_custom_locks(fb, spf, anchors, fl, p, e)
        mask = 0
        for i, m in enumerate(mods):
            if gcd(e, m) > 1:
                mask |= 1 << i
        head_entries.append((b, u, v.numerator, v.denominator, mask))
        head_p_set.add(p)
        all_forms.add(u)

    leaked = exclude_ps & head_p_set
    if leaked:
        fail_gate(f"W2 split prime(s) leaked into head: {sorted(leaked)}")
    min_tail_p = next(p for p in primes if p > cutoff)
    for p in exclude_ps:
        if min_tail_p <= p:
            fail_gate(f"Tail minimum prime {min_tail_p} <= W2 split prime {p}")

    # Organize head for fast exact differential updates per branch:
    # static_head[b]: list of (u, vn, vd, hit0) where hit0 = (mask & 1)
    # dyn_head[b]:    list of (u, vn, vd, mask) where (mask >> 1) != 0
    static_head: List[List[Tuple[tuple, int, int, int]]] = [[], [], []]
    dyn_head: List[List[Tuple[tuple, int, int, int]]] = [[], [], []]
    for b, u, vn, vd, mask in head_entries:
        if (mask >> 1) == 0:
            static_head[b].append((u, vn, vd, mask & 1))
        else:
            dyn_head[b].append((u, vn, vd, mask))

    exact_buckets = build_exact_buckets_stacked(spf, fl, tail_e, mods)
    branches = list(product([0, 1], repeat=len(w2_specs)))

    # Precompute multiplier fractions for every (branch, mask)
    mult_table: Dict[Tuple[Tuple[int, ...], int], Tuple[int, int]] = {}
    mult_hor_by_br: Dict[Tuple[int, ...], F] = {}
    for br in branches:
        mh_f = F(1)
        for i, active in enumerate(br):
            if active:
                m = cond_mods[i]
                mh_f *= F(m, m - 1)
        mult_hor_by_br[br] = mh_f
        for mask in range(1 << len(w2_specs)):
            mv = F(1)
            for i, active in enumerate(br):
                if active and (mask & (1 << i)):
                    m = cond_mods[i]
                    mv *= F(m, m - 1)
            mult_table[(br, mask)] = (mv.numerator, mv.denominator)

    return {
        "mode": "path_i",
        "beta": BETA_F,
        "w2_specs": w2_specs,
        "mods": mods,
        "cond_mods": cond_mods,
        "branches": branches,
        "mult_table": mult_table,
        "mult_hor_by_br": mult_hor_by_br,
        "cutoff": cutoff,
        "H": H,
        "K": K,
        "k_exceptions": k_exceptions,
        "cap_beta": cap_beta,
        "forms": forms,
        "all_forms": sorted(all_forms),
        "static_head": static_head,
        "dyn_head": dyn_head,
        "head_count": len(head_entries),
        "freed_count": len(freed),
        "kept_anchors": sum(len(ps) for ps in anchors.values()),
        "anchor_groups": len(anchors),
        "exact_buckets": exact_buckets,
        "tail_len": len(tail_e),
        "min_tail_p": min_tail_p,
    }


def eval_phase_all_branches(
    entry: dict,
    model: dict,
    fb,
    sst,
    prior_obj,
    lifted_fn,
    checked_grid_fn,
    hi_cap: int = DEFAULT_HI_CAP,
    bf_envelopes: bool = False,
) -> dict:
    """
    Exact Sound Envelope Certification covering ALL 2^k = 16 branches:
      For each b0 in {0, 1}, evaluate ENV(b0):
        - Weights & horizon use branch (b0, 1, 1, ..., 1) (maximum multiplier over all 2^(k-1) branches).
        - Slot offset uses b0 (minimum slot offset over all 2^(k-1) branches).
      By exact pointwise monotonicity of every prime weight (m_i/(m_i-1) > 1), for EVERY branch
      br = (b0, b1, ..., b_{k-1}):
        1. max_pass_ENV(b0) <= max_pass_br, so eff_ENV(b0) = max_pass_ENV(b0) + b0 <= eff_br.
        2. horizon_br <= horizon_ENV(b0).
      We also verify strict unaliased sieve closure for ALL 2^(k-1) branches with that b0
      conservatively via floor(tail_only_w_last_ENV(b0) * prod_{i>=1} (m_i-1)/m_i) > horizon_ENV(b0).
      Note: for the 2^(k-1) branches with fixed b0, any prime with higher index offset than
      max_pass_ENV(b0)+1 only matters if its weight exceeds horizon; wait: strictly speaking,
      when br has fewer multipliers, the (max_pass_br+1)-th tail element of br satisfies
      w_br(p) <= w_ENV(b0)(p) <= horizon_br. And in the top-N tail bound, every prime p > H
      has w_br(p) <= horizon_ENV(b0) < floor(tail_only_w_last_ENV(b0) * mult_inv).
    """
    S = sst.S
    S2 = sst.S2
    H = model["H"]
    cap_beta = model["cap_beta"]
    forms = model["forms"]
    mods = model["mods"]
    cond_mods = model["cond_mods"]
    mult_table = model["mult_table"]
    mult_hor_by_br = model["mult_hor_by_br"]
    static_head = model["static_head"]
    dyn_head = model["dyn_head"]

    if model["tail_len"] <= hi_cap:
        fail_gate(f"Tail length {model['tail_len']} <= hi_cap {hi_cap}")

    div, mh = sst.compute_phase_hists(
        entry, fb, prior_obj, lifted_fn, checked_grid_fn, model["all_forms"]
    )
    rg = {g: max(F(u[0] * mh[u], div) for u in forms[g]) for g in forms}
    if rg[1] != 1:
        fail_gate(f"Phase {entry['idx']}: normalized R_1 != 1 (got {rg[1]})")

    w0_base = sorted(
        (
            (mh[u] * S * vn + div * vd - 1) // (div * vd)
            for u, vn, vd, _ in static_head[0]
        ),
        reverse=True,
    )
    if dyn_head[0]:
        fail_gate("Unexpected non-zero W2 mask inside smooth_23 b=0 head bucket")
    a_arr = sst.build_clipped_pref(w0_base, True)

    # Exact inverse of max rest-multiplier prod_{i>=1} (m_i - 1) / m_i
    inv_rest_num = 1
    inv_rest_den = 1
    for m in cond_mods[1:]:
        inv_rest_num *= (m - 1)
        inv_rest_den *= m

    env_results: Dict[int, dict] = {}
    bf_checked_strs: List[str] = []

    for b0 in (0, 1):
        br = (b0,) + (1,) * (len(mods) - 1)
        bstr = branch_str(br)
        mult_hor = mult_hor_by_br[br]
        horizon = max(cap_beta(R * mult_hor, (H + 1) // 2) for R in rg.values())

        cur_cap = hi_cap
        while True:
            tm_top = top_k_exact_tail_stacked(rg, model["exact_buckets"], cur_cap + 1, br, cond_mods, S)
            hb1: List[int] = []
            hb2: List[int] = []
            for b, dst in ((1, hb1), (2, hb2)):
                for u, vn, vd, hit0 in static_head[b]:
                    mn, md = mult_table[(br, hit0)]
                    num = mh[u] * S * vn * mn
                    den = div * vd * md
                    dst.append((num + den - 1) // den)
                for u, vn, vd, mask in dyn_head[b]:
                    mn, md = mult_table[(br, mask)]
                    num = mh[u] * S * vn * mn
                    den = div * vd * md
                    dst.append((num + den - 1) // den)

            w1 = sorted(hb1, reverse=True)
            w2 = sorted(hb2 + tm_top, reverse=True)
            b_arr = sst.build_clipped_pref(w1, True)
            c_arr = [0, *accumulate(w2[: cur_cap + 1])]

            lo, hi = 0, cur_cap
            while lo < hi:
                mid = (lo + hi + 1) // 2
                if sst.max_split_2ptr(a_arr, b_arr, c_arr, mid)[0] < S2:
                    lo = mid
                else:
                    hi = mid - 1
            max_pass = lo
            if max_pass < cur_cap:
                break
            if cur_cap >= FALLBACK_HI_CAP:
                fail_gate(f"Phase {entry['idx']} ENV({b0}): max_pass hit hi_cap={cur_cap}")
            cur_cap = FALLBACK_HI_CAP

        val_n, pair_n = sst.max_split_2ptr(a_arr, b_arr, c_arr, max_pass)
        val_n1, pair_n1 = sst.max_split_2ptr(a_arr, b_arr, c_arr, max_pass + 1)
        if val_n >= S2 or val_n1 < S2:
            fail_gate(
                f"Phase {entry['idx']} ENV({b0}): invalid boundary at {max_pass}: "
                f"val_n={val_n}, val_n1={val_n1}"
            )
        tail_only_w_last = tm_top[max_pass + 1]
        gap = tail_only_w_last - horizon
        # Conservative lower bound on tail_only_w_last across ALL 2^(k-1) sub-branches
        cons_w_last = (tail_only_w_last * inv_rest_num) // inv_rest_den
        cons_gap = cons_w_last - horizon
        if gap <= 0 or cons_gap <= 0:
            fail_gate(
                f"Phase {entry['idx']} ENV({b0}): horizon={horizon} >= "
                f"tail_only_w_last={tail_only_w_last} (cons_w_last={cons_w_last})"
            )

        if bf_envelopes:
            bf_n = sst.brute_force_2d(a_arr, b_arr, c_arr, max_pass)
            bf_n1 = sst.brute_force_2d(a_arr, b_arr, c_arr, max_pass + 1)
            if (val_n, pair_n) != bf_n:
                fail_gate(
                    f"Phase {entry['idx']} ENV({b0}): O(N^2) BF mismatch at N={max_pass}: "
                    f"{(val_n, pair_n)} != {bf_n}"
                )
            if (val_n1, pair_n1) != bf_n1:
                fail_gate(
                    f"Phase {entry['idx']} ENV({b0}): O(N^2) BF mismatch at N+1={max_pass + 1}: "
                    f"{(val_n1, pair_n1)} != {bf_n1}"
                )
            bf_checked_strs.append(f"ENV{b0}:{bstr}")

        eff_n = max_pass + b0
        env_results[b0] = {
            "eff_N": eff_n,
            "residual_max_pass_N": max_pass,
            "val_N": val_n,
            "split_N": [pair_n[0], pair_n[1], max_pass - pair_n[0] - pair_n[1]],
            "val_N1": val_n1,
            "split_N1": [pair_n1[0], pair_n1[1], max_pass + 1 - pair_n1[0] - pair_n1[1]],
            "horizon": horizon,
            "tail_only_w_last": tail_only_w_last,
            "horizon_gap": gap,
            "cons_w_last": cons_w_last,
            "cons_horizon_gap": cons_gap,
        }

    e0 = env_results[0]
    e1 = env_results[1]
    bind_b0 = 1 if e1["eff_N"] <= e0["eff_N"] else 0
    bind = env_results[bind_b0]
    min_gap = min(e0["cons_horizon_gap"], e1["cons_horizon_gap"])

    return {
        "phase": int(entry["idx"]),
        "binding_branch": f"ENV{bind_b0}",
        "max_pass_N": bind["eff_N"],
        "cert_LB": bind["eff_N"] + 1,
        "residual_max_pass_N": bind["residual_max_pass_N"],
        "case2_eff_N": e1["eff_N"],
        "case1_max_pass_N": e0["eff_N"],
        "case1_dominates_case2": e0["eff_N"] > e1["eff_N"],
        "val_N": bind["val_N"],
        "split_N": bind["split_N"],
        "val_N1": bind["val_N1"],
        "split_N1": bind["split_N1"],
        "horizon": bind["horizon"],
        "tail_only_w_last": bind["tail_only_w_last"],
        "horizon_gap": bind["horizon_gap"],
        "cons_horizon_gap": bind["cons_horizon_gap"],
        "case1_val_N": e0["val_N"],
        "case1_split_N": e0["split_N"],
        "case1_val_N1": e0["val_N1"],
        "case1_split_N1": e0["split_N1"],
        "case1_horizon": e0["horizon"],
        "case1_tail_only_w_last": e0["tail_only_w_last"],
        "case1_horizon_gap": e0["horizon_gap"],
        "case1_cons_horizon_gap": e0["cons_horizon_gap"],
        "min_horizon_gap_all_branches": min_gap,
        "branches_covered": len(model["branches"]),
        "bf_verified": False,
        "bf_branches_verified": bf_checked_strs,
    }


# Shared global state for fork workers
_G: dict = {}


def _worker_eval(pos: int) -> dict:
    return eval_phase_all_branches(
        _G["entries"][pos],
        _G["model"],
        _G["fb"],
        _G["sst"],
        _G["prior_obj"],
        _G["lifted_fn"],
        _G["checked_grid_fn"],
        hi_cap=DEFAULT_HI_CAP,
        bf_envelopes=False,
    )


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--w12-release", type=Path, default=DEFAULT_W12_RELEASE)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--target-budget", type=int, default=16500)
    ap.add_argument("--skip-bf-top10", action="store_true")
    args = ap.parse_args()

    t0 = time.time()
    fb, sst, iroot_ceil, prior_obj, lifted_fn, checked_grid_fn, entries = load_env(
        args.w12_release
    )
    by_idx = {e["idx"]: e for e in entries}

    t_sieve = time.time()
    spf = build_spf_uint32(HORIZON_H)
    primes = primes_from_spf(spf, HORIZON_H)
    tail_e = [
        (p - 1) // (2 if p % 24 in (1, 23) else 1) for p in primes if p > CUTOFF_P
    ]
    print(
        f"Loaded env, verified manifest+10 deps, SPF sieve to {HORIZON_H:,}: "
        f"{len(primes):,} primes ({len(tail_e):,} tail) in {time.time()-t_sieve:.2f}s",
        flush=True,
    )

    t_prep = time.time()
    model = prepare_model(
        fb, sst, spf, iroot_ceil, primes, tail_e, W2_SPECS, cutoff=CUTOFF_P, H=HORIZON_H
    )
    print(
        f"Prepared Path I (beta={BETA_F}, P={CUTOFF_P:,}, H={HORIZON_H:,}) + W2 {W2_SPECS} | "
        f"groups={model['anchor_groups']}/1068 freed={model['freed_count']} "
        f"kept={model['kept_anchors']} reassigned=0 K_exc={model['k_exceptions']} "
        f"head={model['head_count']} static_b1={len(model['static_head'][1])} "
        f"dyn_b1={len(model['dyn_head'][1])} static_b2={len(model['static_head'][2])} "
        f"dyn_b2={len(model['dyn_head'][2])} branches={len(model['branches'])} "
        f"forms={len(model['all_forms'])} min_tail_p={model['min_tail_p']} | "
        f"prep={time.time()-t_prep:.1f}s",
        flush=True,
    )

    _G["entries"] = entries
    _G["model"] = model
    _G["fb"] = fb
    _G["sst"] = sst
    _G["prior_obj"] = prior_obj
    _G["lifted_fn"] = lifted_fn
    _G["checked_grid_fn"] = checked_grid_fn

    rows: List[dict] = []
    min_eff = 10**18
    min_phase = -1
    min_gap_all = 10**18
    c1_dom_all = True
    bad_val = 0
    bad_hor = 0
    bad_c1_dom = 0

    t_run = time.time()
    if args.workers > 1:
        ctx = mp.get_context("fork")
        with ctx.Pool(processes=args.workers) as pool:
            for done, row in enumerate(pool.imap_unordered(_worker_eval, range(576), chunksize=4), 1):
                rows.append(row)
                if args.target_budget > 0 and row["cert_LB"] < args.target_budget:
                    fail_gate(f"Phase {row['phase']}: cert_LB={row['cert_LB']} < target {args.target_budget}")
                if row["val_N"] >= sst.S2 or row["val_N1"] < sst.S2:
                    bad_val += 1
                if row["min_horizon_gap_all_branches"] <= 0:
                    bad_hor += 1
                if not row["case1_dominates_case2"]:
                    bad_c1_dom += 1
                    c1_dom_all = False
                if row["max_pass_N"] < min_eff:
                    min_eff = row["max_pass_N"]
                    min_phase = row["phase"]
                if row["min_horizon_gap_all_branches"] < min_gap_all:
                    min_gap_all = row["min_horizon_gap_all_branches"]
                if done % 48 == 0 or done == 576:
                    print(
                        f"  progress {done}/576 | min_eff={min_eff} (cert>={min_eff+1}) "
                        f"idx={min_phase} | min_gap={min_gap_all} | "
                        f"bad_val={bad_val} bad_hor={bad_hor} bad_c1_dom={bad_c1_dom} | "
                        f"{time.time()-t_run:.1f}s",
                        flush=True,
                    )
    else:
        for pos in range(576):
            row = _worker_eval(pos)
            rows.append(row)
            if args.target_budget > 0 and row["cert_LB"] < args.target_budget:
                fail_gate(f"Phase {row['phase']}: cert_LB={row['cert_LB']} < target {args.target_budget}")
            if row["val_N"] >= sst.S2 or row["val_N1"] < sst.S2:
                bad_val += 1
            if row["min_horizon_gap_all_branches"] <= 0:
                bad_hor += 1
            if not row["case1_dominates_case2"]:
                bad_c1_dom += 1
                c1_dom_all = False
            if row["max_pass_N"] < min_eff:
                min_eff = row["max_pass_N"]
                min_phase = row["phase"]
            if row["min_horizon_gap_all_branches"] < min_gap_all:
                min_gap_all = row["min_horizon_gap_all_branches"]
            done = pos + 1
            if done % 48 == 0 or done == 576:
                print(
                    f"  progress {done}/576 | min_eff={min_eff} (cert>={min_eff+1}) "
                    f"idx={min_phase} | min_gap={min_gap_all} | "
                    f"bad_val={bad_val} bad_hor={bad_hor} bad_c1_dom={bad_c1_dom} | "
                    f"{time.time()-t_run:.1f}s",
                    flush=True,
                )

    if bad_val or bad_hor or bad_c1_dom:
        fail_gate(f"Aggregate checks failed: bad_val={bad_val} bad_hor={bad_hor} bad_c1_dom={bad_c1_dom}")

    if not args.skip_bf_top10:
        worst10 = sorted(rows, key=lambda r: (r["max_pass_N"], -r["val_N"]))[:10]
        print(
            "\nRunning O(N^2) BF parity on top-10 worst phases "
            "(BOTH majorizing envelopes ENV0 and ENV1 covering all 16 branches)...",
            flush=True,
        )
        for rank, w in enumerate(worst10, 1):
            ts = time.time()
            entry = by_idx[w["phase"]]
            chk = eval_phase_all_branches(
                entry, model, fb, sst, prior_obj, lifted_fn, checked_grid_fn,
                hi_cap=DEFAULT_HI_CAP, bf_envelopes=True,
            )
            if (
                chk["val_N"] != w["val_N"]
                or chk["val_N1"] != w["val_N1"]
                or chk["max_pass_N"] != w["max_pass_N"]
                or chk["case1_max_pass_N"] != w["case1_max_pass_N"]
                or chk["case2_eff_N"] != w["case2_eff_N"]
                or chk["binding_branch"] != w["binding_branch"]
            ):
                fail_gate(f"Top-10 BF parity mismatch on phase {w['phase']}")
            w["bf_verified"] = True
            w["bf_branches_verified"] = sorted(chk["bf_branches_verified"])
            print(
                f"  [BF #{rank:2d}] idx={w['phase']:3d} bind={w['binding_branch']} "
                f"eff={chk['max_pass_N']} (cert>={chk['cert_LB']}) "
                f"c1={chk['case1_max_pass_N']} c2={chk['case2_eff_N']} "
                f"cons_gap={chk['min_horizon_gap_all_branches']} "
                f"bf={w['bf_branches_verified']} | {time.time()-ts:.1f}s",
                flush=True,
            )

    rows_sorted = sorted(rows, key=lambda x: x["phase"])
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8") as f:
        for r in rows_sorted:
            f.write(json.dumps(r) + "\n")

    min_row = min(rows_sorted, key=lambda r: (r["max_pass_N"], -r["val_N"]))
    out_sha = sha256_file(args.out)
    self_sha = sha256_file(Path(__file__).resolve())
    print(
        f"\n[DONE] rows={len(rows_sorted)} | min_eff={min_row['max_pass_N']} "
        f"(cert>={min_row['cert_LB']}) at idx={min_row['phase']} bind={min_row['binding_branch']} | "
        f"c1_min={min(r['case1_max_pass_N'] for r in rows_sorted)} "
        f"c2_min={min(r['case2_eff_N'] for r in rows_sorted)} | "
        f"min_gap_all={min_gap_all} | bad_val={bad_val} bad_hor={bad_hor} bad_c1_dom={bad_c1_dom} | "
        f"c1_strict_dom_all={c1_dom_all} | ledger_sha256={out_sha} | "
        f"script_sha256={self_sha} | elapsed={time.time()-t0:.1f}s",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
