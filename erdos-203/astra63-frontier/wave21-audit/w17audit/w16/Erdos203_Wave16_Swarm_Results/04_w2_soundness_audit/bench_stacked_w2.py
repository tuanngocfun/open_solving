#!/usr/bin/env python3
"""
Wave 16B-03: Benchmark stacked W2 anchors across all 2^k case-split branches
on the top-10 tightest phases from Wave 15A Path F (P=750k, H=10M, i_p<=2).
Uses exact pure-integer Fraction arithmetic matching wave15_path_f_ip2_certifier.py.
"""
from __future__ import annotations

import heapq
import json
import sys
import time
from collections import defaultdict
from fractions import Fraction as F
from itertools import accumulate, product
from math import gcd
from pathlib import Path
from typing import Dict, List, Tuple

sys.path.insert(0, "/working_dir/c_9d44346f890c28fb/master/01_pure_records_576/wave15_path_f_ip2_16381")
import wave15_path_f_ip2_certifier as w15


def build_exact_buckets_stacked(
    spf, fl: dict, tail_e: List[int], mods: List[int]
) -> Dict[Tuple[int, int], List[Tuple[int, int, int]]]:
    """
    Group tail entries by (g = gcd(e, 144), mask), where bit i of mask is 1 iff gcd(e, mods[i]) > 1.
    Each bucket is sorted descending by exact infl(e)/e as (num, den, e).
    """
    cache: Dict[int, F] = {}
    e_by_key: Dict[Tuple[int, int], List[Tuple[F, int]]] = defaultdict(list)
    for e in tail_e:
        r = cache.get(e)
        if r is None:
            infl = F(1)
            for q in w15.factor_distinct_spf(e, spf):
                if q >= 5:
                    infl *= fl.get(q, F(q * q, q * q - 1))
            r = infl / e
            cache[e] = r
        mask = 0
        for i, m in enumerate(mods):
            if gcd(e, m) > 1:
                mask |= (1 << i)
        key = (gcd(e, 144), mask)
        e_by_key[key].append((r, e))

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
    # Precompute multiplier for each mask
    mult_by_mask: Dict[int, F] = {}
    for (g, mask), items in buckets.items():
        if not items:
            continue
        mult = mult_by_mask.get(mask)
        if mult is None:
            mult = F(1)
            for i, b in enumerate(branch):
                if b and (mask & (1 << i)):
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


def prepare_head_raw(fb, sst, spf, anchors, fl, primes, exclude_ps: set, cutoff: int):
    forms = {g: sorted({sst.r0(u) for u in fb.primitive_type(g)}) for g in sst.DIVS_144}
    all_forms = {u for grp in forms.values() for u in grp}
    head_raw = []
    used = set(fb.A)
    for ps in anchors.values():
        used.update(ps)
    for p in primes:
        if p > cutoff:
            break
        if p < 5 or p in (17, 37) or p in used or p in exclude_ps:
            continue
        e = sst.ord_pair_23(p)
        if (p - 1) // e > 2:
            continue
        u = sst.r0(fb.profile(p, e))
        b = 0 if w15.smooth_23(e) else (1 if gcd(e, 144) == 1 else 2)
        v = u[0] * w15.pricing_with_custom_locks(fb, spf, anchors, fl, p, e)
        head_raw.append((b, u, v, e))
        all_forms.add(u)
    return forms, sorted(all_forms), head_raw


def eval_branch(
    div, mh, forms, head_raw, buckets, branch, mods, sst, cap_beta, H, hi_cap=30000
):
    S = sst.S
    S2 = sst.S2
    rg = {g: max(F(u[0] * mh[u], div) for u in forms[g]) for g in forms}
    if rg[1] != 1:
        raise RuntimeError(f"R_1 != 1: {rg[1]}")

    mult_hor = F(1)
    for i, b in enumerate(branch):
        if b:
            m = mods[i]
            mult_hor *= F(m, m - 1)
    horizon = max(cap_beta(R * mult_hor, (H + 1) // 2) for R in rg.values())

    tm_top = top_k_exact_tail_stacked(rg, buckets, hi_cap + 1, branch, mods, S)
    hb: List[List[int]] = [[], [], []]
    for b, u, v, e in head_raw:
        mult = F(1)
        for i, active in enumerate(branch):
            if active and gcd(e, mods[i]) > 1:
                m = mods[i]
                mult *= F(m, m - 1)
        vv = v * mult
        hb[b].append(-(-(mh[u] * S * vv.numerator) // (div * vv.denominator)))

    w0 = sorted(hb[0], reverse=True)
    w1 = sorted(hb[1], reverse=True)
    w2 = sorted(hb[2] + tm_top, reverse=True)
    a = sst.build_clipped_pref(w0, True)
    b_arr = sst.build_clipped_pref(w1, True)
    c = [0, *accumulate(w2[: hi_cap + 1])]

    lo, hi = 0, hi_cap
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if sst.max_split_2ptr(a, b_arr, c, mid)[0] < S2:
            lo = mid
        else:
            hi = mid - 1
    max_pass = lo
    tail_only_w_last = tm_top[max_pass + 1]
    slot_offset = sum(branch)
    return max_pass + slot_offset, max_pass, horizon, tail_only_w_last, tail_only_w_last - horizon


def make_cap_beta(fl, sst, iroot_ceil):
    K = F(1)
    for q, f in sorted(fl.items()):
        term = f ** w15.BETA_F / q
        if term > 1:
            K *= term
    S = sst.S
    def cap_beta(R: F, e: int) -> int:
        if R == 0:
            return 0
        numerator = (S * R.numerator) ** w15.BETA_F * K.numerator
        denominator = (R.denominator ** w15.BETA_F) * K.denominator * (e ** (w15.BETA_F - 1))
        return iroot_ceil((numerator + denominator - 1) // denominator, w15.BETA_F)
    return cap_beta


def run_benchmark(name: str, w2_specs: List[Tuple[int, int]], target_idxs: List[int], fb, sst, spf, iroot_ceil, prior_obj, lifted_fn, checked_grid_fn, by_idx, primes, tail_e, anchors, fl):
    t0 = time.time()
    exclude_ps = {p for p, _ in w2_specs}
    mods = [m for _, m in w2_specs]
    print(f"\n=== BENCHMARK: {name} | specs={w2_specs} ===", flush=True)
    buckets = build_exact_buckets_stacked(spf, fl, tail_e, mods)
    forms, all_forms, head_raw = prepare_head_raw(fb, sst, spf, anchors, fl, primes, exclude_ps, w15.CUTOFF_P)
    cap_beta = make_cap_beta(fl, sst, iroot_ceil)
    branches = list(product([0, 1], repeat=len(w2_specs)))
    print(f"  Prep done in {time.time()-t0:.1f}s | head={len(head_raw)} | branches={len(branches)} | phases={len(target_idxs)}", flush=True)

    phase_mins = []
    for idx in target_idxs:
        entry = by_idx[idx]
        div, mh = sst.compute_phase_hists(entry, fb, prior_obj, lifted_fn, checked_grid_fn, all_forms)
        best_min = 10**9
        best_br = None
        all_br_eff = {}
        min_gap = 10**9
        for br in branches:
            eff_n, res_n, hor, twl, gap = eval_branch(div, mh, forms, head_raw, buckets, br, mods, sst, cap_beta, w15.HORIZON_H)
            all_br_eff[br] = eff_n
            if gap < min_gap:
                min_gap = gap
            if eff_n < best_min:
                best_min = eff_n
                best_br = br
        phase_mins.append((best_min, idx, best_br, min_gap, all_br_eff))
        print(f"  idx={idx:3d} | min_eff={best_min} (cert>={best_min+1}) | binding_br={best_br} | min_gap={min_gap} | all_1={all_br_eff[branches[-1]]} | all_0={all_br_eff[branches[0]]}", flush=True)

    phase_mins.sort()
    gmin = phase_mins[0]
    print(f"  -> GLOBAL MIN over {len(target_idxs)} phases: idx={gmin[1]} min_eff={gmin[0]} (cert>={gmin[0]+1}) binding_br={gmin[2]} min_gap={gmin[3]} | total={time.time()-t0:.1f}s", flush=True)
    return phase_mins


def main():
    fb, sst, iroot_ceil, prior_obj, lifted_fn, checked_grid_fn, entries = w15.load_env(w15.DEFAULT_W12_RELEASE)
    by_idx = {e["idx"]: e for e in entries}
    anchors, used, fl, freed = w15.build_path_f_lock_system(fb)

    t_sieve = time.time()
    spf = w15.build_spf_uint32(w15.HORIZON_H)
    primes = w15.primes_from_spf(spf, w15.HORIZON_H)
    tail_e = [(p - 1) // (2 if p % 24 in (1, 23) else 1) for p in primes if p > w15.CUTOFF_P]
    print(f"SPF sieve to {w15.HORIZON_H:,} ready in {time.time()-t_sieve:.2f}s ({len(tail_e):,} tail entries)", flush=True)

    # Top-10 tightest phases from Wave 15A 16,381 ledger
    top10 = [358, 13, 299, 23, 293, 552, 19, 295, 307, 505]

    # 1. Benchmark W2(71)+W2(443)+W2(419) on top-10 tightest phases (all 8 branches)
    res_track7 = run_benchmark(
        "Track 7: W2(71)+W2(443)+W2(419) [NOTE: 443,419 have i_p=1, gcd(e,2)=2; 443 collides w/ 137@17]",
        [(71, 35), (443, 221), (419, 209)],
        top10, fb, sst, spf, iroot_ceil, prior_obj, lifted_fn, checked_grid_fn, by_idx, primes, tail_e, anchors, fl
    )

    # Print full 8-branch table for idx=358
    for best_min, idx, best_br, min_gap, all_br_eff in res_track7:
        if idx == 358:
            print("\n  Full 8-branch breakdown for idx=358 (W2(71)+W2(443)+W2(419)):")
            for br, eff_n in sorted(all_br_eff.items()):
                print(f"    branch (71={br[0]}, 443={br[1]}, 419={br[2]}): eff_N={eff_n} (cert>={eff_n+1})")

    # 2. Benchmark purely sound (gcd(e,6)=1, i_p=2, 0 collisions) stacked W2 on idx=358!
    #    W2(71) [35=5*7] + W2(11783) [5891=43*137] + W2(15959) [7979=79*101] + W2(16007) [8003=53*151]
    res_sound_idx358 = run_benchmark(
        "Pure-Sound i_p=2 (gcd(e,6)=1, 0 collisions): W2(71)+W2(11783)+W2(15959)+W2(16007)",
        [(71, 35), (11783, 5891), (15959, 7979), (16007, 8003)],
        [358], fb, sst, spf, iroot_ceil, prior_obj, lifted_fn, checked_grid_fn, by_idx, primes, tail_e, anchors, fl
    )

    # 3. Also test W2(71) + W2(419) ONLY (dropping colliding p=443) on idx=358
    res_no443 = run_benchmark(
        "Without p=443: W2(71)+W2(419) [419 still has i_p=1, gcd(e,2)=2]",
        [(71, 35), (419, 209)],
        [358], fb, sst, spf, iroot_ceil, prior_obj, lifted_fn, checked_grid_fn, by_idx, primes, tail_e, anchors, fl
    )


if __name__ == "__main__":
    main()
