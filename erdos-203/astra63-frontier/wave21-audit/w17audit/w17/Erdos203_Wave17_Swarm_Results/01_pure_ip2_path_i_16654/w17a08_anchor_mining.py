#!/usr/bin/env python3
"""
Wave 17A-08: Pure i_p<=2 & i_p<=3 Sound W2/W3/W4 Anchor Mining.

Systematically mines and audits 100% formally SOUND W2 and W3/W4 anchors
for BOTH Pure i_p<=2 (beyond Path F cert >= 16,381) and Pure i_p<=3
(beyond Wave 16 Path G cert >= 10,169), using exact pure-integer / Fraction
arithmetic matching the pinned v9 model (wave12_release).

Formal soundness gates enforced for every candidate prime p:
  (a) Exact index check: e = ord_pair_23(p), i_p = (p-1)//e <= target,
      p prime, p >= 5, p not in {17, 37}.
  (b) Exact disjointness: p not in active Path F anchors, fixed base fb.A,
      or active W2 anchor set (e.g. {71}). (Also records whether p was in
      the 36 freed anchors from fb.used.)
  (c) Exact 2-adic/3-adic decoupling: gcd(e, 144) == 1 (explicitly reports
      gcd(e, 2), gcd(e, 3), gcd(e, 144) for failed candidates).
  (d) Exact residue non-collision: for every odd prime factor q | e,
      fb.norm(p, e, q) != fb.norm(a, fb.rows[a], q) for all active anchors
      a in anchors[q] AND (when checking against W2(71)) for q in {5, 7}
      against p=71 itself.

Note on conservative case-split multiplier:
  For an active candidate (p, e) with gcd(e, 144) == 1 and 0 anchor collisions,
  when p is present in the cover (branch b=1), it occupies 1 slot (slot_offset+1)
  and every other prime p' with gcd(e_{p'}, e) > 1 receives the conservative
  multiplier e/(e-1). When p is absent (branch b=0), slot_offset+0 and mult=1.
  This guarantees 100% soundness with zero unverified orbit assumptions.
"""
from __future__ import annotations

import hashlib
import heapq
import json
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import accumulate, product
from math import gcd
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

# Import Wave 16 certifier utilities (pure-integer SPF, Path F locks, Euler filter)
W16_DIR = Path("/working_dir/c_f1747e554a7d588a/wave16_pkg/01_ip3_path_g_10169")
if str(W16_DIR) not in sys.path:
    sys.path.insert(0, str(W16_DIR))
import wave16_path_f_ip3_certifier as w16

CUTOFF_P = 750_000
HORIZON_H = 10_000_000
SCAN_LIMIT = 200_000
BETA_F = 17
HI_CAP = 30000

IP2_TOP10 = [358, 13, 299, 23, 293, 552, 19, 295, 307, 505]
IP3_TOP10 = [358, 299, 293, 295, 307, 238, 477, 552, 327, 528]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check_candidate_soundness(
    p: int,
    target_ip: int,
    fb,
    sst,
    spf: np.ndarray,
    anchors: Dict[int, List[int]],
    active_used: set,
    anchor_norms: Dict[int, Dict[int, List[int]]],
    extra_w2_anchors: List[Tuple[int, int]],
) -> dict:
    """
    Formal 4-gate soundness check for candidate prime p:
      (a) exact i_p <= target_ip
      (b) disjoint from active anchors, fb.A, {17, 37}, extra_w2_anchors
      (c) gcd(e, 144) == 1
      (d) zero residue collisions with active anchors (and extra_w2_anchors)
    """
    is_prime = p >= 2 and int(spf[p]) == p
    if not is_prime:
        return {
            "p": p,
            "is_prime": False,
            "sound": False,
            "fail_reasons": ["NOT_PRIME"],
        }

    e = sst.ord_pair_23(p)
    ip = (p - 1) // e
    qs = w16.factor_distinct_spf(e, spf)
    g2 = gcd(e, 2)
    g3 = gcd(e, 3)
    g144 = gcd(e, 144)

    extra_ps = {ep for ep, _ in extra_w2_anchors}
    in_fb_a = p in fb.A
    in_active_used = p in active_used
    in_fb_used_total = p in fb.used
    in_17_37 = p in (17, 37)
    in_extra_w2 = p in extra_ps
    is_freed_from_fb = in_fb_used_total and (not in_active_used)

    # Which active anchor groups contain p
    anchor_groups_containing_p = [q for q, ps in anchors.items() if p in ps]

    # Gate (a)
    gate_a = (p >= 5) and (ip <= target_ip)
    # Gate (b)
    gate_b = not (in_fb_a or in_active_used or in_17_37 or in_extra_w2)
    # Gate (c)
    gate_c = g144 == 1

    # Gate (d): residue class collisions with active anchors AND extra_w2_anchors
    collisions = []
    for q in qs:
        if q >= 5 and q in anchor_norms:
            rp = fb.norm(p, e, q)
            for a, ra in anchor_norms[q].items():
                if rp == ra:
                    collisions.append({"q": int(q), "anchor_p": int(a), "norm": int(rp), "source": "path_f_anchor"})
        for ep, ee in extra_w2_anchors:
            if q >= 5 and ee % q == 0:
                rp = fb.norm(p, e, q)
                re = fb.norm(ep, ee, q)
                if rp == re:
                    collisions.append({"q": int(q), "anchor_p": int(ep), "norm": int(rp), "source": "extra_w2"})
    gate_d = len(collisions) == 0

    fail_reasons = []
    if not gate_a:
        fail_reasons.append(f"GATE_A_IP_{ip}_GT_{target_ip}")
    if not gate_b:
        if in_fb_a:
            fail_reasons.append("GATE_B_IN_FB_A")
        if in_active_used:
            fail_reasons.append("GATE_B_IN_ACTIVE_ANCHOR")
        if in_17_37:
            fail_reasons.append("GATE_B_IN_17_37")
        if in_extra_w2:
            fail_reasons.append("GATE_B_IS_ACTIVE_W2_71")
    if not gate_c:
        fail_reasons.append(f"GATE_C_GCD144_{g144}")
    if not gate_d:
        fail_reasons.append(f"GATE_D_COLLISION_{len(collisions)}")

    sound = gate_a and gate_b and gate_c and gate_d
    return {
        "p": int(p),
        "e": int(e),
        "i_p": int(ip),
        "factors": [int(q) for q in qs],
        "omega_e": len(qs),
        "gcd_e_2": int(g2),
        "gcd_e_3": int(g3),
        "gcd_e_144": int(g144),
        "gcd_e_35": int(gcd(e, 35)),
        "in_fb_a": in_fb_a,
        "in_active_used": in_active_used,
        "is_freed_from_fb": is_freed_from_fb,
        "in_extra_w2": in_extra_w2,
        "anchor_groups_containing_p": anchor_groups_containing_p,
        "collisions": collisions,
        "gate_a_ip": gate_a,
        "gate_b_disjoint": gate_b,
        "gate_c_gcd144": gate_c,
        "gate_d_no_collision": gate_d,
        "sound": sound,
        "fail_reasons": fail_reasons,
    }


def precompute_tail_arrays(
    spf: np.ndarray, fl: dict, tail_e: List[int]
) -> Tuple[np.ndarray, np.ndarray, List[Tuple[int, int, int, int, int]]]:
    """
    Precompute (g, hit35, r_num, r_den, e) ONCE for each tail entry,
    sorted by (g, hit35) and descending exact ratio infl(e)/e.
    Also return tail_e_np (int64) and e_to_base_info for fast dynamic re-bucketing.
    """
    fl_pairs = {q: (val.numerator, val.denominator) for q, val in fl.items()}
    cache: Dict[int, Tuple[int, int]] = {}
    entries_by_g_hit: Dict[Tuple[int, bool], List[Tuple[F, int, int, int]]] = defaultdict(list)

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
        entries_by_g_hit[key].append((F(pair[0], pair[1]), pair[0], pair[1], e))

    # Build sorted flat lists per (g, hit35)
    base_buckets: Dict[Tuple[int, bool], List[Tuple[int, int, int]]] = {}
    for key, lst in entries_by_g_hit.items():
        lst.sort(key=lambda x: x[0], reverse=True)
        base_buckets[key] = [(num, den, e) for _, num, den, e in lst]
    return base_buckets


def top_k_exact_tail_fast(
    rg: Dict[int, F],
    base_buckets: Dict[Tuple[int, bool], List[Tuple[int, int, int]]],
    k: int,
    scale_s: int,
    active_mods: List[int],
) -> List[int]:
    """
    Exact top-k descending tail weights for active_mods (all active W2/W3 anchors).
    Instead of pre-splitting 2^k buckets across 600k entries, each (g, hit35) bucket
    is ALREADY sorted descending by infl(e)/e!
    When active_mods = [35, m1, m2, ...]:
      - For any e, the multiplier is M(e) = prod_{m in active_mods, gcd(e, m) > 1} m/(m-1).
      - The max possible multiplier is M_max = prod_{m in active_mods} m/(m-1).
    To keep exact lazy heap merging super fast for 1 or 2 new anchors on top of W2(71),
    we use a specialized fast splitter when len(active_mods) <= 6, or exact per-element
    upper-bound lazy scan with multiplier buckets.
    """
    # Even simpler and 100% exact: for each (g, hit35) bucket, we only need
    # to maintain a pointer into items, and when popping we evaluate exact M(e).
    # Wait: M(e) can vary across items, so a naive pointer isn't monotone!
    # Instead, since base_buckets is sorted by infl(e)/e descending,
    # for each (g, hit35) bucket, M(e) is bounded above by M_max_for_hit35.
    # For small k (e.g. len(extra_mods) == 1), splitting into 2 sub-buckets is O(N) once!
    # Even better: use a single exact lazy merge over (g, hit35, mask) where
    # we only scan until mask is populated, OR use direct bucket splitting with integer gcd.
    # Wait: how fast is direct bucket splitting in Python for ~600k items? About 0.5-1.0s!
    # We'll use direct sub-bucketing in `build_buckets_for_extra` for exactness & speed.
    raise NotImplementedError


def split_buckets_for_mods(
    base_buckets: Dict[Tuple[int, bool], List[Tuple[int, int, int]]],
    extra_mods: List[int],
    include_71: bool = True,
) -> Dict[Tuple[int, int], List[Tuple[int, int, int]]]:
    """
    Split pre-sorted base_buckets[(g, hit35)] into buckets keyed by (g, mask),
    where bit 0 (if include_71) is hit35, and bit i+1 is (gcd(e, extra_mods[i]) > 1).
    Preserves exact descending infl(e)/e order inside every bucket without re-sorting!
    """
    out: Dict[Tuple[int, int], List[Tuple[int, int, int]]] = defaultdict(list)
    if not extra_mods:
        for (g, hit35), items in base_buckets.items():
            mask = 1 if (include_71 and hit35) else 0
            out[(g, mask)] = items
        return out

    # For 1 or 2 extra mods, check gcd directly (fast C-level math.gcd)
    n_extra = len(extra_mods)
    for (g, hit35), items in base_buckets.items():
        b0 = 1 if (include_71 and hit35) else 0
        if n_extra == 1:
            m1 = extra_mods[0]
            l_no = []
            l_yes = []
            for tup in items:
                if gcd(tup[2], m1) > 1:
                    l_yes.append(tup)
                else:
                    l_no.append(tup)
            if l_no:
                out[(g, b0)].extend(l_no)
            if l_yes:
                out[(g, b0 | 2)].extend(l_yes)
        else:
            for tup in items:
                e = tup[2]
                mask = b0
                for i, m in enumerate(extra_mods):
                    if gcd(e, m) > 1:
                        mask |= (1 << (i + 1))
                out[(g, mask)].append(tup)
    # Note: if include_71 is False, two (g, hit35) lists could merge into same (g, mask).
    # In our usage include_71 is True when merging into b0=1/0, so keys are disjoint!
    return out


def top_k_from_split_buckets(
    rg: Dict[int, F],
    split_buckets: Dict[Tuple[int, int], List[Tuple[int, int, int]]],
    k: int,
    scale_s: int,
    all_mods: List[int],
    branch: Tuple[int, ...],
) -> List[int]:
    """Exact lazy max-heap merge over split_buckets[(g, mask)]."""
    heap: List[Tuple[int, int, int]] = []
    b_list: List[Tuple[int, int, List[Tuple[int, int, int]]]] = []
    mult_by_mask: Dict[int, F] = {}

    for (g, mask), items in split_buckets.items():
        if not items:
            continue
        mult = mult_by_mask.get(mask)
        if mult is None:
            mult = F(1)
            for i, active in enumerate(branch):
                if active and (mask & (1 << i)):
                    m = all_mods[i]
                    mult *= F(m, m - 1)
            mult_by_mask[mask] = mult
        R = rg[g] * mult
        rn, rd = scale_s * R.numerator, R.denominator
        bi = len(b_list)
        b_list.append((rn, rd, items))
        in_num, in_den, _ = items[0]
        den = rd * in_den
        w0 = (rn * in_num + den - 1) // den
        heapq.heappush(heap, (-w0, bi, 0))

    res: List[int] = []
    while heap and len(res) < k:
        neg_w, bi, pos = heapq.heappop(heap)
        res.append(-neg_w)
        rn, rd, items = b_list[bi]
        npos = pos + 1
        if npos < len(items):
            in_num, in_den, _ = items[npos]
            den = rd * in_den
            wn = (rn * in_num + den - 1) // den
            heapq.heappush(heap, (-wn, bi, npos))
    return res


def prepare_head_raw(fb, sst, spf, anchors, fl, primes, max_index: int, cutoff: int, active_used: set):
    forms = {g: sorted({sst.r0(u) for u in fb.primitive_type(g)}) for g in sst.DIVS_144}
    all_forms = {u for grp in forms.values() for u in grp}
    head_raw = []
    for p in primes:
        if p > cutoff:
            break
        if p < 5 or p in (17, 37) or p in active_used:
            continue
        e = sst.ord_pair_23(p)
        ip = (p - 1) // e
        if ip > max_index:
            continue
        u = sst.r0(fb.profile(p, e))
        b = 0 if w16.smooth_23(e) else (1 if gcd(e, 144) == 1 else 2)
        v = u[0] * w16.pricing_with_custom_locks(fb, spf, anchors, fl, p, e)
        head_raw.append((p, b, u, v, e))
        all_forms.add(u)
    return forms, sorted(all_forms), head_raw


def make_cap_beta(fl, sst, iroot_ceil):
    K = F(1)
    for q, f in sorted(fl.items()):
        term = f ** BETA_F / q
        if term > 1:
            K *= term
    S = sst.S

    def cap_beta(R: F, e: int) -> int:
        if R == 0:
            return 0
        numerator = (S * R.numerator) ** BETA_F * K.numerator
        denominator = (R.denominator ** BETA_F) * K.denominator * (e ** (BETA_F - 1))
        return iroot_ceil((numerator + denominator - 1) // denominator, BETA_F)

    return cap_beta


def eval_branch(
    div,
    mh,
    forms,
    head_raw,
    split_buckets,
    exclude_ps: set,
    all_mods: List[int],
    branch: Tuple[int, ...],
    max_index: int,
    sst,
    cap_beta,
    hi_cap: int = HI_CAP,
) -> dict:
    S = sst.S
    S2 = sst.S2
    rg = {g: max(F(u[0] * mh[u], div) for u in forms[g]) for g in forms}
    if rg[1] != 1:
        w16.fail_gate(f"R_1 != 1: {rg[1]}")

    mult_hor = F(1)
    for i, active in enumerate(branch):
        if active:
            m = all_mods[i]
            mult_hor *= F(m, m - 1)
    e_floor = (HORIZON_H + 1) // max_index
    horizon = max(cap_beta(R * mult_hor, e_floor) for R in rg.values())

    tm_top = top_k_from_split_buckets(rg, split_buckets, hi_cap + 1, S, all_mods, branch)

    hb: List[List[int]] = [[], [], []]
    for p, b, u, v, e in head_raw:
        if p in exclude_ps:
            continue
        mult = F(1)
        for i, active in enumerate(branch):
            if active and gcd(e, all_mods[i]) > 1:
                m = all_mods[i]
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
    return {
        "eff_N": max_pass + slot_offset,
        "res_N": max_pass,
        "cert_N": max_pass + slot_offset + 1,
        "horizon": horizon,
        "tail_only_w_last": tail_only_w_last,
        "horizon_gap": tail_only_w_last - horizon,
    }


def eval_marginal_on_phase358_and_top10(
    label: str,
    max_index: int,
    base_cert: int,
    top10_idxs: List[int],
    head_raw,
    forms,
    phase_hists: Dict[int, Tuple[int, dict]],
    base_buckets,
    candidates: List[dict],
    sst,
    cap_beta,
    top_n_for_top10: int = 8,
    baseline_only_eval: Optional[dict] = None,
) -> dict:
    """
    Evaluate exact marginal ΔN of adding each candidate (p, e) on top of W2(71):
      - Step 1: exact all-4-branch check on phase 358 (binding phase)
      - Step 2: top `top_n_for_top10` candidates evaluated across all top-10 worst phases
    """
    print(f"\n=== [{label}] Evaluating {len(candidates)} clean candidates on phase 358 (base cert>={base_cert}) ===", flush=True)
    # Baseline W2(71) alone
    b71_buckets = split_buckets_for_mods(base_buckets, [], include_71=True)
    div358, mh358 = phase_hists[358]
    base_c2 = eval_branch(div358, mh358, forms, head_raw, b71_buckets, {71}, [35], (1,), max_index, sst, cap_beta)
    base_c1 = eval_branch(div358, mh358, forms, head_raw, b71_buckets, {71}, [35], (0,), max_index, sst, cap_beta)
    print(f"  Baseline W2(71) idx=358: C2 eff={base_c2['eff_N']} (cert>={base_c2['cert_N']}), C1 eff={base_c1['eff_N']} (gap={base_c2['horizon_gap']})", flush=True)

    # Precompute head prime weight & hit counts on phase 358 for fast heuristic reference
    rg358 = {g: max(F(u[0] * mh358[u], div358) for u in forms[g]) for g in forms}
    head_e_counts = Counter()
    head_p_weight = {}
    for p, b, u, v, e in head_raw:
        if p == 71:
            continue
        head_p_weight[p] = -(-(mh358[u] * sst.S * v.numerator) // (div358 * v.denominator))

    results_358 = []
    for i, cand in enumerate(candidates):
        p, e = cand["p"], cand["e"]
        sb = split_buckets_for_mods(base_buckets, [e], include_71=True)
        # All 4 branches: (71, p) in {(0,0), (0,1), (1,0), (1,1)}
        br_res = {}
        min_eff = 10**9
        binding_br = None
        for br in [(0, 0), (0, 1), (1, 0), (1, 1)]:
            r = eval_branch(div358, mh358, forms, head_raw, sb, {71, p}, [35, e], br, max_index, sst, cap_beta)
            br_res[f"{br[0]}{br[1]}"] = r
            if r["eff_N"] < min_eff:
                min_eff = r["eff_N"]
                binding_br = br
        delta_vs_base = min_eff - base_c2["eff_N"]
        results_358.append({
            "p": p,
            "e": e,
            "i_p": cand["i_p"],
            "factors": cand["factors"],
            "gcd_e_144": cand["gcd_e_144"],
            "gcd_e_35": cand["gcd_e_35"],
            "weight_358": head_p_weight.get(p, 0),
            "eff_N_358": min_eff,
            "cert_N_358": min_eff + 1,
            "delta_N_358": delta_vs_base,
            "binding_branch": list(binding_br),
            "branch_11_eff": br_res["11"]["eff_N"],
            "branch_10_eff": br_res["10"]["eff_N"],
            "branch_01_eff": br_res["01"]["eff_N"],
            "branch_00_eff": br_res["00"]["eff_N"],
            "min_horizon_gap_11": br_res["11"]["horizon_gap"],
        })
        if (i + 1) % 10 == 0 or delta_vs_base > 0:
            print(f"  [{i+1:2d}/{len(candidates)}] p={p:6d} e={e:6d} i_p={cand['i_p']} factors={cand['factors']} -> idx=358 eff={min_eff} (delta={delta_vs_base:+d}) br11={br_res['11']['eff_N']} br10={br_res['10']['eff_N']}", flush=True)

    # Sort by highest delta_N_358 (ties broken by smaller p)
    results_358.sort(key=lambda r: (-r["delta_N_358"], r["p"]))

    # Also compute exact baseline across top-10 worst phases
    base_top10 = {}
    for pid in top10_idxs:
        div, mh = phase_hists[pid]
        r = eval_branch(div, mh, forms, head_raw, b71_buckets, {71}, [35], (1,), max_index, sst, cap_beta)
        base_top10[pid] = r["eff_N"]

    # Evaluate top_n_for_top10 candidates across ALL top-10 worst phases
    top10_evals = []
    for cand_r in results_358[:top_n_for_top10]:
        p, e = cand_r["p"], cand_r["e"]
        sb = split_buckets_for_mods(base_buckets, [e], include_71=True)
        phase_effs = {}
        phase_deltas = {}
        gmin = 10**9
        gmin_phase = -1
        for pid in top10_idxs:
            div, mh = phase_hists[pid]
            r11 = eval_branch(div, mh, forms, head_raw, sb, {71, p}, [35, e], (1, 1), max_index, sst, cap_beta)
            r10 = eval_branch(div, mh, forms, head_raw, sb, {71, p}, [35, e], (1, 0), max_index, sst, cap_beta)
            eff = min(r11["eff_N"], r10["eff_N"])
            phase_effs[str(pid)] = eff
            phase_deltas[str(pid)] = eff - base_top10[pid]
            if eff < gmin:
                gmin = eff
                gmin_phase = pid
        base_gmin = min(base_top10.values())
        entry = {
            "p": p,
            "e": e,
            "i_p": cand_r["i_p"],
            "factors": cand_r["factors"],
            "delta_N_358": cand_r["delta_N_358"],
            "top10_min_eff_N": gmin,
            "top10_min_cert_N": gmin + 1,
            "top10_min_phase": gmin_phase,
            "top10_global_delta": gmin - base_gmin,
            "top10_phase_effs": phase_effs,
            "top10_phase_deltas": phase_deltas,
        }
        top10_evals.append(entry)
        print(f"  [TOP10] p={p:6d} e={e:6d} i_p={cand_r['i_p']} -> top10 min_eff={gmin} (cert>={gmin+1}, global_delta={gmin-base_gmin:+d}, min_phase={gmin_phase})", flush=True)

    return {
        "baseline_358": base_c2,
        "baseline_358_case1": base_c1,
        "baseline_top10": {str(k): v for k, v in base_top10.items()},
        "baseline_top10_min": min(base_top10.values()),
        "candidates_358_ranked": results_358,
        "top10_evaluations": top10_evals,
    }


def eval_greedy_stacking(
    label: str,
    max_index: int,
    head_raw,
    forms,
    div358,
    mh358,
    base_buckets,
    top_candidates: List[dict],
    sst,
    cap_beta,
    max_stack: int = 8,
) -> List[dict]:
    """
    Stack top positive-delta clean sound anchors on top of W2(71) on phase 358.
    Evaluates the binding all-active branch (1, 1, ..., 1) AND checks if any
    single-drop branch (flipping one bit to 0) is smaller (for k <= 6).
    """
    print(f"\n=== [{label}] Greedy Sound Stacking Curve on idx=358 ===", flush=True)
    b71_buckets = split_buckets_for_mods(base_buckets, [], include_71=True)
    base_r = eval_branch(div358, mh358, forms, head_raw, b71_buckets, {71}, [35], (1,), max_index, sst, cap_beta)
    base_eff = base_r["eff_N"]
    curve = [{
        "k_total_anchors": 1,
        "k_extra_anchors": 0,
        "anchors": [{"p": 71, "e": 35}],
        "all_1_eff_N": base_eff,
        "all_1_cert_N": base_eff + 1,
        "delta_vs_w2_71": 0,
        "marginal_step_delta": 0,
        "branch_count_2k": 2,
        "min_horizon_gap": base_r["horizon_gap"],
    }]
    print(f"  k=1 (W2(71) only): eff={base_eff} (cert>={base_eff+1}) branches=2 gap={base_r['horizon_gap']}", flush=True)

    stacked = []
    prev_eff = base_eff
    for cand in top_candidates:
        if len(stacked) >= max_stack:
            break
        if cand["delta_N_358"] <= 0:
            continue
        stacked.append(cand)
        extra_ps = [c["p"] for c in stacked]
        extra_mods = [c["e"] for c in stacked]
        all_mods = [35] + extra_mods
        exclude_ps = {71} | set(extra_ps)
        branch_all1 = tuple([1] * len(all_mods))
        sb = split_buckets_for_mods(base_buckets, extra_mods, include_71=True)
        r = eval_branch(div358, mh358, forms, head_raw, sb, exclude_ps, all_mods, branch_all1, max_index, sst, cap_beta)
        eff = r["eff_N"]
        step_delta = eff - prev_eff
        prev_eff = eff

        # Also check single-bit-0 neighbors (sanity check that all-1 is binding)
        min_neighbor_eff = eff
        if len(all_mods) <= 6:
            for flip_idx in range(len(all_mods)):
                br_n = list(branch_all1)
                br_n[flip_idx] = 0
                rn = eval_branch(div358, mh358, forms, head_raw, sb, exclude_ps, all_mods, tuple(br_n), max_index, sst, cap_beta)
                if rn["eff_N"] < min_neighbor_eff:
                    min_neighbor_eff = rn["eff_N"]

        row = {
            "k_total_anchors": len(all_mods),
            "k_extra_anchors": len(stacked),
            "anchors": [{"p": 71, "e": 35}] + [{"p": c["p"], "e": c["e"], "i_p": c["i_p"]} for c in stacked],
            "all_1_eff_N": eff,
            "all_1_cert_N": eff + 1,
            "delta_vs_w2_71": eff - base_eff,
            "marginal_step_delta": step_delta,
            "branch_count_2k": 1 << len(all_mods),
            "min_horizon_gap": r["horizon_gap"],
            "all_1_is_binding_vs_1flip": min_neighbor_eff >= eff,
        }
        curve.append(row)
        print(f"  k={len(all_mods)} (+p={cand['p']}, e={cand['e']}): all_1_eff={eff} (cert>={eff+1}, total_delta={eff-base_eff:+d}, step={step_delta:+d}) branches=2^{len(all_mods)}={1<<len(all_mods)} gap={r['horizon_gap']}", flush=True)
    return curve


def main():
    t0 = time.time()
    out_json = Path("/working_dir/c_e637f95bf5c92dbe/w17a08_anchor_mining_results.json")

    print("Loading wave12_release environment & Path F lock system...", flush=True)
    fb, sst, iroot_ceil, prior_obj, lifted_fn, checked_grid_fn, entries = w16.load_env(w16.DEFAULT_W12_RELEASE)
    by_idx = {e["idx"]: e for e in entries}
    anchors, active_used, fl, freed = w16.build_path_f_lock_system(fb)

    # Precompute anchor norm maps for fast collision checking
    anchor_norms: Dict[int, Dict[int, int]] = {}
    for q, ps in anchors.items():
        anchor_norms[q] = {a: fb.norm(a, fb.rows[a], q) for a in ps}

    print(f"Building uint32 SPF sieve up to H={HORIZON_H:,}...", flush=True)
    t_s = time.time()
    spf = w16.build_spf_uint32(HORIZON_H)
    primes = w16.primes_from_spf(spf, HORIZON_H)
    print(f"SPF ready in {time.time()-t_s:.2f}s ({len(primes):,} primes)", flush=True)

    # 1. Audit notable primes & scan all primes <= SCAN_LIMIT
    print(f"\nScanning all primes 5 <= p <= {SCAN_LIMIT:,} for formal soundness gates (a)-(d)...", flush=True)
    notable_ps = [71, 191, 239, 311, 419, 443, 1151, 1303, 11783, 15959, 16007]
    notable_audit_ip2 = [
        check_candidate_soundness(p, 2, fb, sst, spf, anchors, active_used, anchor_norms, [(71, 35)])
        for p in notable_ps
    ]
    notable_audit_ip3 = [
        check_candidate_soundness(p, 3, fb, sst, spf, anchors, active_used, anchor_norms, [(71, 35)])
        for p in notable_ps
    ]
    # Also audit p=71 itself WITHOUT extra_w2_anchors=[71]
    p71_self_ip2 = check_candidate_soundness(71, 2, fb, sst, spf, anchors, active_used, anchor_norms, [])
    p71_self_ip3 = check_candidate_soundness(71, 3, fb, sst, spf, anchors, active_used, anchor_norms, [])

    scan_stats = {
        "scan_limit": SCAN_LIMIT,
        "total_primes_5_to_limit": 0,
        "ip_eq_1": 0,
        "ip_eq_2": 0,
        "ip_eq_3": 0,
        "ip_eq_2_gcd144_1": 0,
        "ip_eq_3_gcd144_1": 0,
        "ip_eq_2_clean_sound_excl_71": 0,
        "ip_eq_3_clean_sound_excl_71": 0,
        "ip_eq_2_in_active_used": 0,
        "ip_eq_3_in_active_used": 0,
        "ip_eq_2_collision_only": 0,
        "ip_eq_3_collision_only": 0,
    }
    clean_ip2: List[dict] = []
    clean_ip3_only: List[dict] = []
    fail_examples_small_odd_ip2: List[dict] = []
    fail_examples_small_odd_ip3: List[dict] = []

    for p in primes:
        if p > SCAN_LIMIT:
            break
        if p < 5:
            continue
        scan_stats["total_primes_5_to_limit"] += 1
        e = sst.ord_pair_23(p)
        ip = (p - 1) // e
        if ip == 1:
            scan_stats["ip_eq_1"] += 1
        elif ip == 2:
            scan_stats["ip_eq_2"] += 1
        elif ip == 3:
            scan_stats["ip_eq_3"] += 1
        else:
            continue

        if ip in (2, 3):
            res = check_candidate_soundness(p, 3, fb, sst, spf, anchors, active_used, anchor_norms, [(71, 35)])
            if ip == 2:
                if res["gcd_e_144"] == 1:
                    scan_stats["ip_eq_2_gcd144_1"] += 1
                if res["in_active_used"]:
                    scan_stats["ip_eq_2_in_active_used"] += 1
                if res["sound"]:
                    scan_stats["ip_eq_2_clean_sound_excl_71"] += 1
                    clean_ip2.append(res)
                elif res["gcd_e_144"] == 1 and res["gate_b_disjoint"] and not res["gate_d_no_collision"]:
                    scan_stats["ip_eq_2_collision_only"] += 1
                    if len(fail_examples_small_odd_ip2) < 15:
                        fail_examples_small_odd_ip2.append(res)
                elif res["gcd_e_144"] == 1 and not res["gate_b_disjoint"] and len(fail_examples_small_odd_ip2) < 15:
                    fail_examples_small_odd_ip2.append(res)
            else:  # ip == 3
                if res["gcd_e_144"] == 1:
                    scan_stats["ip_eq_3_gcd144_1"] += 1
                if res["in_active_used"]:
                    scan_stats["ip_eq_3_in_active_used"] += 1
                if res["sound"]:
                    scan_stats["ip_eq_3_clean_sound_excl_71"] += 1
                    clean_ip3_only.append(res)
                elif res["gcd_e_144"] == 1 and res["gate_b_disjoint"] and not res["gate_d_no_collision"]:
                    scan_stats["ip_eq_3_collision_only"] += 1
                    if len(fail_examples_small_odd_ip3) < 15:
                        fail_examples_small_odd_ip3.append(res)
                elif res["gcd_e_144"] == 1 and not res["gate_b_disjoint"] and len(fail_examples_small_odd_ip3) < 15:
                    fail_examples_small_odd_ip3.append(res)

    print("Scan stats:", json.dumps(scan_stats, indent=2), flush=True)
    print(f"Smallest 10 clean sound i_p=2 (excl 71): {[(c['p'], c['e'], c['factors']) for c in clean_ip2[:10]]}", flush=True)
    print(f"Smallest 10 clean sound i_p=3 (excl 71): {[(c['p'], c['e'], c['factors']) for c in clean_ip3_only[:10]]}", flush=True)

    # 2. Precompute exact tail buckets ONCE for i_p<=2 and i_p<=3
    print("\nPrecomputing exact tail arrays (P=750k, H=10M)...", flush=True)
    t_b = time.time()
    tail_e_ip2 = [(p - 1) // (2 if p % 24 in (1, 23) else 1) for p in primes if p > CUTOFF_P]
    tail_e_ip3 = [w16.euler_filter_ip3_emin(p)[1] for p in primes if p > CUTOFF_P]
    base_buckets_ip2 = precompute_tail_arrays(spf, fl, tail_e_ip2)
    base_buckets_ip3 = precompute_tail_arrays(spf, fl, tail_e_ip3)
    print(f"Base buckets built in {time.time()-t_b:.2f}s", flush=True)

    cap_beta = make_cap_beta(fl, sst, iroot_ceil)

    # 3. Prepare heads & phase histograms for BOTH i_p<=2 and i_p<=3
    forms_ip2, all_forms_ip2, head_raw_ip2 = prepare_head_raw(fb, sst, spf, anchors, fl, primes, 2, CUTOFF_P, active_used)
    forms_ip3, all_forms_ip3, head_raw_ip3 = prepare_head_raw(fb, sst, spf, anchors, fl, primes, 3, CUTOFF_P, active_used)

    print("Computing phase histograms for top-10 worst phases of i_p<=2 and i_p<=3...", flush=True)
    phase_hists_ip2 = {}
    for pid in IP2_TOP10:
        phase_hists_ip2[pid] = sst.compute_phase_hists(by_idx[pid], fb, prior_obj, lifted_fn, checked_grid_fn, all_forms_ip2)
    phase_hists_ip3 = {}
    for pid in IP3_TOP10:
        phase_hists_ip3[pid] = sst.compute_phase_hists(by_idx[pid], fb, prior_obj, lifted_fn, checked_grid_fn, all_forms_ip3)

    # 4. Select candidate pool to evaluate exactly:
    #    - For i_p<=2: smallest 25 clean sound i_p=2 primes by p (which minimizes e and maximizes weight!)
    #      + check if any prime with small prime factor q | e exists in clean_ip2[:100].
    cands_ip2 = clean_ip2[:25]
    #    - For i_p<=3: smallest 15 clean sound i_p=2 primes + smallest 15 clean sound i_p=3 primes
    #      (Wait: remember i_p=3 primes ALWAYS have 3 | (p-1), so if gcd(e, 3) == 1 then p == 4, 7 mod 9.
    #       Let's include ALL clean_ip3_only up to 15 and top 15 clean_ip2!)
    cands_ip3 = sorted(clean_ip2[:15] + clean_ip3_only[:15], key=lambda c: c["p"])

    # Also specifically check any clean candidate with omega(e) == 1 or 2 and smallest e
    eval_ip2 = eval_marginal_on_phase358_and_top10(
        "Pure i_p<=2 (Path F)",
        2,
        16381,
        IP2_TOP10,
        head_raw_ip2,
        forms_ip2,
        phase_hists_ip2,
        base_buckets_ip2,
        cands_ip2,
        sst,
        cap_beta,
        top_n_for_top10=8,
    )

    eval_ip3 = eval_marginal_on_phase358_and_top10(
        "Pure i_p<=3 (Path G)",
        3,
        10169,
        IP3_TOP10,
        head_raw_ip3,
        forms_ip3,
        phase_hists_ip3,
        base_buckets_ip3,
        cands_ip3,
        sst,
        cap_beta,
        top_n_for_top10=8,
    )

    # 5. Greedy sound multi-anchor stacking curve on phase 358
    stack_ip2 = eval_greedy_stacking(
        "Pure i_p<=2 (Path F)",
        2,
        head_raw_ip2,
        forms_ip2,
        phase_hists_ip2[358][0],
        phase_hists_ip2[358][1],
        base_buckets_ip2,
        eval_ip2["candidates_358_ranked"],
        sst,
        cap_beta,
        max_stack=8,
    )
    stack_ip3 = eval_greedy_stacking(
        "Pure i_p<=3 (Path G)",
        3,
        head_raw_ip3,
        forms_ip3,
        phase_hists_ip3[358][0],
        phase_hists_ip3[358][1],
        base_buckets_ip3,
        eval_ip3["candidates_358_ranked"],
        sst,
        cap_beta,
        max_stack=8,
    )

    # 6. Check explicitly: can ANY single clean odd-order anchor or small stack beat 16,600+ / 10,300+?
    best_single_ip2 = eval_ip2["top10_evaluations"][0] if eval_ip2["top10_evaluations"] else None
    best_single_ip3 = eval_ip3["top10_evaluations"][0] if eval_ip3["top10_evaluations"] else None

    results = {
        "meta": {
            "wave": "17A-08",
            "cutoff_P": CUTOFF_P,
            "horizon_H": HORIZON_H,
            "scan_limit": SCAN_LIMIT,
            "beta": BETA_F,
            "path_f_kept_anchors": sum(len(ps) for ps in anchors.values()),
            "path_f_anchor_groups": len(anchors),
            "path_f_freed_anchors": len(freed),
            "runtime_seconds": round(time.time() - t0, 2),
        },
        "scan_stats": scan_stats,
        "p71_self_audit": {"ip2": p71_self_ip2, "ip3": p71_self_ip3},
        "notable_primes_audit_ip2": notable_audit_ip2,
        "notable_primes_audit_ip3": notable_audit_ip3,
        "fail_examples_small_odd_ip2": fail_examples_small_odd_ip2[:10],
        "fail_examples_small_odd_ip3": fail_examples_small_odd_ip3[:10],
        "smallest_clean_ip2_top25": clean_ip2[:25],
        "smallest_clean_ip3_only_top25": clean_ip3_only[:25],
        "ip2_evaluation": eval_ip2,
        "ip3_evaluation": eval_ip3,
        "ip2_stacking_curve_358": stack_ip2,
        "ip3_stacking_curve_358": stack_ip3,
        "summary_verdict": {
            "ip2_baseline_cert": 16381,
            "ip2_best_single_extra_top10_cert": best_single_ip2["top10_min_cert_N"] if best_single_ip2 else None,
            "ip2_max_stack_358_cert": max(r["all_1_cert_N"] for r in stack_ip2),
            "ip2_reaches_16600_cleanly": max(r["all_1_cert_N"] for r in stack_ip2) >= 16600,
            "ip3_baseline_cert": 10169,
            "ip3_best_single_extra_top10_cert": best_single_ip3["top10_min_cert_N"] if best_single_ip3 else None,
            "ip3_max_stack_358_cert": max(r["all_1_cert_N"] for r in stack_ip3),
            "ip3_reaches_10300_cleanly": max(r["all_1_cert_N"] for r in stack_ip3) >= 10300,
        },
    }

    out_json.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"\nSaved results to {out_json} (SHA-256: {sha256_file(out_json)})", flush=True)
    print(f"Script SHA-256: {sha256_file(Path(__file__))}", flush=True)
    print(f"Total runtime: {time.time() - t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
