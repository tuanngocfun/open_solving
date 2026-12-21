#!/usr/bin/env python3
"""
Wave-12 Unified Certifier (Erdos Problem #203, pinned v9 model).

Inherits the exact slice-weighted R_g (R_1 == 1) reconstruction protocol from
src/reconstruct.py (Codex independent audit), adds Path D (alpha=0.20, beta=20,
42 freed anchors audited), enforces zero bare asserts, unaliased tail-only
horizon closure, Gate-1 W validation, and O(N^2) brute-force parity.

Scope: Distinct fixed primes in finite periodic covers in the pinned v9 model
(pure/noncube branch). Does NOT claim an unrestricted resolution of Erdos #203.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from fractions import Fraction as F
from itertools import accumulate
from math import gcd
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import strong_sorted_tail as sst
from wave11_gate_v3 import (
    iroot_ceil,
    validate_w_grid_gate1,
    verify_pinned_inputs,
)

ROOT = Path(__file__).resolve().parents[1]
INPUTS = ROOT / "inputs"
S = sst.S
S2 = sst.S2

PRESETS: Dict[str, dict] = {
    "ip2_500k": {
        "index": 2,
        "cutoff": 500_000,
        "H": 7_000_000,
        "beta": 16,
        "alpha_pct": 24,
        "expected_552": {
            "N": 10668,
            "val_N": 999995354014921788,
            "val_N1": 1000010672014921788,
            "split_N": [18, 910, 9740],
            "split_N1": [18, 910, 9741],
        },
    },
    "ip3_400k": {
        "index": 3,
        "cutoff": 400_000,
        "H": 8_000_000,
        "beta": 16,
        "alpha_pct": 24,
        "expected_552": {
            "N": 7026,
            "val_N": 999983157370231022,
            "val_N1": 1000006142370231022,
            "split_N": [17, 431, 6578],
            "split_N1": [17, 431, 6579],
        },
    },
    "path_d_500k": {
        "index": 2,
        "cutoff": 500_000,
        "H": 7_000_000,
        "beta": 20,
        "alpha_pct": 20,
        "expected_552": {
            "N": 11780,
            "val_N": 999997835104334199,
            "val_N1": 1000011093104334199,
            "split_N": [19, 1053, 10708],
            "split_N1": [19, 1053, 10709],
        },
    },
}


def smooth_23(e: int) -> bool:
    for q in (2, 3):
        while e % q == 0:
            e //= q
    return e == 1


def build_lock_system(fb, alpha_pct: int):
    """Build (anchors, used, fl) for alpha_pct (24 = baseline v9, 20 = Path D)."""
    if alpha_pct == 24:
        return fb.anchors, fb.used, fb.fl, []

    if alpha_pct != 20:
        raise RuntimeError(f"Unsupported alpha_pct={alpha_pct}")

    # Truncate each prime q <= 100 to max(1, q*20//100) without reassigning any anchor
    anchors_d: Dict[int, List[int]] = {}
    freed: List[Tuple[int, int]] = []
    for q, ps in fb.anchors.items():
        cap_q = max(1, (q * 20) // 100) if q <= 100 else 10
        kept = ps[:cap_q]
        dropped = ps[cap_q:]
        anchors_d[q] = kept
        for p in dropped:
            freed.append((q, p))

    used_d = set(fb.A)
    for ps in anchors_d.values():
        used_d.update(ps)

    if len(freed) != 42:
        raise RuntimeError(f"Path D freed-anchor count mismatch: expected 42, got {len(freed)}")
    if not used_d.issubset(fb.used):
        raise RuntimeError("Path D introduced newly used/reassigned anchors")
    freed_set = {p for _, p in freed}
    if len(freed_set) != len(freed) or freed_set != set(fb.used) - used_d:
        raise RuntimeError("Path D released-prime list does not match the physical set difference")
    for q, ps in anchors_d.items():
        if not ps or not any((p - 1) % (q * q) != 0 for p in ps):
            raise RuntimeError(f"Path D lost a saturated anchor at q={q}")
        if any(fb.rows[p] % q or fb.rows[p] % (q * q) == 0 for p in ps):
            raise RuntimeError(f"Path D invalid anchor order at q={q}")

    fl_d: Dict[int, F] = {
        q: F(q, q - len(ps) + 1 if len(ps) > 1 else q - 1)
        for q, ps in anchors_d.items()
    }
    for q, val in fb.fl.items():
        if q not in fl_d:
            fl_d[q] = val

    return anchors_d, used_d, fl_d, freed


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


def prepare_preset(preset_name: str, fb):
    cfg = PRESETS[preset_name]
    index = cfg["index"]
    cutoff = cfg["cutoff"]
    H = cfg["H"]
    beta = cfg["beta"]
    alpha_pct = cfg["alpha_pct"]

    anchors, used, fl, freed = build_lock_system(fb, alpha_pct)

    K = F(1)
    k_exceptions = []
    for q, f in sorted(fl.items()):
        term = f ** beta / q
        if term > 1:
            K *= term
            k_exceptions.append(q)

    def cap(R: F, e: int) -> int:
        numerator = (S * R.numerator) ** beta * K.numerator
        denominator = (R.denominator ** beta) * K.denominator * (e ** (beta - 1))
        return iroot_ceil((numerator + denominator - 1) // denominator, beta)

    forms = {g: sorted({sst.r0(u) for u in fb.primitive_type(g)}) for g in sst.DIVS_144}
    all_forms = {u for group in forms.values() for u in group}
    head = []
    tail = []
    freed_set = {p for _, p in freed}
    freed_ip_le_2 = 0
    freed_ip_gt_2 = 0

    for p in sst.sieve_primes(H):
        if p <= cutoff:
            if p < 5 or p in (17, 37) or p in used:
                continue
            e = sst.ord_pair_23(p)
            ip = (p - 1) // e
            if p in freed_set:
                if ip <= index:
                    freed_ip_le_2 += 1
                else:
                    freed_ip_gt_2 += 1
            if ip > index:
                continue
            u = sst.r0(fb.profile(p, e))
            b = 0 if smooth_23(e) else (1 if gcd(e, 144) == 1 else 2)
            head.append((b, u, u[0] * pricing_with_custom_locks(fb, anchors, fl, p, e)))
            all_forms.add(u)
        else:
            tail.append((p - 1) // (2 if p % 24 in (1, 23) else 1))
            if index == 3 and (p - 1) % 3 == 0:
                e = (p - 1) // 3
                if pow(2, e, p) == 1 and pow(3, e, p) == 1:
                    tail.append(e)

    if alpha_pct == 20:
        if (freed_ip_le_2, freed_ip_gt_2) != (27, 15):
            raise RuntimeError(
                f"Path D freed-anchor split mismatch: expected (27, 15), got ({freed_ip_le_2}, {freed_ip_gt_2})"
            )

    return {
        "cfg": cfg,
        "K": K,
        "k_exceptions": k_exceptions,
        "cap": cap,
        "forms": forms,
        "all_forms": sorted(all_forms),
        "head": head,
        "tail": tail,
        "freed_audit": (len(freed), freed_ip_le_2, freed_ip_gt_2),
    }


def evaluate_phase(
    entry: dict,
    prep: dict,
    fb,
    prior_obj,
    lifted_fn,
    checked_grid_fn,
    budgets: Optional[List[int]] = None,
    verify_bf: bool = True,
) -> dict:
    cfg = prep["cfg"]
    cap = prep["cap"]
    forms = prep["forms"]
    H = cfg["H"]
    index = cfg["index"]

    div, mh = sst.compute_phase_hists(
        entry, fb, prior_obj, lifted_fn, checked_grid_fn, prep["all_forms"]
    )
    rg = {g: max(F(u[0] * mh[u], div) for u in forms[g]) for g in forms}
    if rg[1] != 1:
        raise RuntimeError(f"Phase {entry['idx']}: normalized R_1 must equal 1, got {rg[1]}")

    tm = sorted((cap(rg[gcd(e, 144)], e) for e in prep["tail"]), reverse=True)
    horizon = max(cap(R, (H + index - 1) // index) for R in rg.values())

    head_buckets: List[List[int]] = [[], [], []]
    for b, u, v in prep["head"]:
        head_buckets[b].append(-(-(mh[u] * S * v.numerator) // (div * v.denominator)))

    w0 = sorted(head_buckets[0], reverse=True)
    w1 = sorted(head_buckets[1], reverse=True)
    # Build unaliased tail-only list and combined bucket 2
    if budgets is not None:
        max_b = max(budgets)
        if len(tm) <= max_b:
            raise RuntimeError(f"Phase {entry['idx']}: tail shorter than max budget {max_b}")
        tail_only_w_last = tm[max_b]
        if horizon >= tail_only_w_last:
            raise RuntimeError(
                f"Phase {entry['idx']}: tail closure failed (horizon={horizon} >= tail_only_w_last={tail_only_w_last})"
            )
        w2 = sorted(head_buckets[2] + tm[: max_b + 1], reverse=True)
        a = sst.build_clipped_pref(w0, True)
        b = sst.build_clipped_pref(w1, True)
        c = [0, *accumulate(w2[: max_b + 1])]

        results = []
        for n in budgets:
            val, pair = sst.max_split_2ptr(a, b, c, n)
            if verify_bf:
                bf_val, bf_pair = sst.brute_force_2d(a, b, c, n)
                if (val, pair) != (bf_val, bf_pair):
                    raise RuntimeError(
                        f"Phase {entry['idx']} N={n}: fast/BF mismatch {(val, pair)} != {(bf_val, bf_pair)}"
                    )
            results.append(
                {
                    "phase": entry["idx"],
                    "budget": n,
                    "numerator": val,
                    "split": [pair[0], pair[1], n - pair[0] - pair[1]],
                    "passed": val < S2,
                    "horizon": horizon,
                    "tail_only_w_last": tm[n],
                    "bf_verified": verify_bf,
                }
            )
        return {"phase": entry["idx"], "results": results}

    # Exact max_pass_N binary search for --all-576
    hi_cap = min(len(tm) - 1, 20000)
    w2 = sorted(head_buckets[2] + tm[: hi_cap + 1], reverse=True)
    a = sst.build_clipped_pref(w0, True)
    b = sst.build_clipped_pref(w1, True)
    c = [0, *accumulate(w2[: hi_cap + 1])]

    lo, hi = 0, hi_cap
    while lo < hi:
        mid = (lo + hi + 1) // 2
        val, _ = sst.max_split_2ptr(a, b, c, mid)
        if val < S2:
            lo = mid
        else:
            hi = mid - 1

    max_pass = lo
    if max_pass == hi_cap:
        raise RuntimeError(f"Phase {entry['idx']}: search cap reached; N+1 not certified")
    val_n, pair_n = sst.max_split_2ptr(a, b, c, max_pass)
    val_n1, pair_n1 = sst.max_split_2ptr(a, b, c, max_pass + 1)
    if val_n >= S2 or val_n1 < S2:
        raise RuntimeError(f"Phase {entry['idx']}: invalid boundary at {max_pass}")
    tail_last = tm[max_pass + 1]
    if horizon >= tail_last:
        raise RuntimeError(
            f"Phase {entry['idx']}: horizon={horizon} >= tail_only_w_last={tail_last}"
        )
    if verify_bf:
        if (val_n, pair_n) != sst.brute_force_2d(a, b, c, max_pass):
            raise RuntimeError(f"Phase {entry['idx']}: BF mismatch at N={max_pass}")
        if (val_n1, pair_n1) != sst.brute_force_2d(a, b, c, max_pass + 1):
            raise RuntimeError(f"Phase {entry['idx']}: BF mismatch at N={max_pass + 1}")

    return {
        "phase": entry["idx"],
        "max_pass_N": max_pass,
        "val_N": val_n,
        "split_N": [pair_n[0], pair_n[1], max_pass - pair_n[0] - pair_n[1]],
        "val_N1": val_n1,
        "split_N1": [pair_n1[0], pair_n1[1], max_pass + 1 - pair_n1[0] - pair_n1[1]],
        "horizon": horizon,
        "tail_only_w_last": tail_last,
        "bf_verified": verify_bf,
    }


def load_env():
    verify_pinned_inputs(INPUTS)
    mdir = INPUTS / "dependencies/mod144"
    sys.path[:0] = [str(mdir), str(INPUTS / "dependencies/verifiers")]
    fb = sst.load_frontier_base(mdir, INPUTS / "dependencies/certificates/cert_cube_5091.json")
    from noncube_lift import lifted, prior
    from noncube_occ_lib import build_grid_144

    def checked_grid(*args):
        result = build_grid_144(*args)
        validate_w_grid_gate1(result[0])
        return result

    doc = json.loads((INPUTS / "noncube_occ_2401_manifest.json").read_text())
    entries = doc["entries"]
    if len(entries) != 576 or {e["idx"] for e in entries} != set(range(576)):
        raise RuntimeError("Manifest phase coverage check failed: expected 0..575")
    return fb, prior(), lifted, checked_grid, entries


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-bindings", action="store_true", help="Verify exact idx=552 witnesses for ip2_500k, ip3_400k, path_d_500k with O(N^2) BF parity")
    parser.add_argument("--preset", choices=sorted(PRESETS), help="Preset to run")
    parser.add_argument("--phase", type=int, default=552, help="Single phase index (0..575)")
    parser.add_argument("--all-576", action="store_true", help="Run full 576/576 sweep for --preset")
    parser.add_argument("--out", type=Path, help="Optional JSONL output path for --all-576")
    args = parser.parse_args()

    fb, prior_obj, lifted_fn, checked_grid_fn, entries = load_env()
    by_idx = {e["idx"]: e for e in entries}

    if args.verify_bindings:
        for name in ("ip2_500k", "ip3_400k", "path_d_500k"):
            t0 = time.time()
            prep = prepare_preset(name, fb)
            exp = PRESETS[name]["expected_552"]
            N = exp["N"]
            out = evaluate_phase(
                by_idx[552], prep, fb, prior_obj, lifted_fn, checked_grid_fn,
                budgets=[N, N + 1], verify_bf=True
            )
            r0, r1 = out["results"]
            if r0["numerator"] != exp["val_N"] or r0["split"] != exp["split_N"] or not r0["passed"]:
                raise RuntimeError(f"{name} N={N} witness mismatch: {r0}")
            if r1["numerator"] != exp["val_N1"] or r1["split"] != exp["split_N1"] or r1["passed"]:
                raise RuntimeError(f"{name} N+1={N+1} witness mismatch: {r1}")
            dt = time.time() - t0
            print(
                f"[PASS] {name} idx=552 | N={N} val={r0['numerator']} split={r0['split']} | "
                f"N+1={N+1} val={r1['numerator']} | hor={r0['horizon']} < w_last={r1['tail_only_w_last']} | "
                f"BF=EXACT | K_exc={prep['k_exceptions']} | {dt:.1f}s"
            )
        return

    if not args.preset:
        parser.error("Specify either --verify-bindings or --preset <name>")

    prep = prepare_preset(args.preset, fb)
    if args.all_576:
        rows = []
        t0 = time.time()
        for entry in entries:
            rec = evaluate_phase(
                entry, prep, fb, prior_obj, lifted_fn, checked_grid_fn,
                budgets=None, verify_bf=False
            )
            rows.append(rec)
        exp = PRESETS[args.preset]["expected_552"]
        if min(r["max_pass_N"] for r in rows) < exp["N"]:
            raise RuntimeError("Some phase does not reach the advertised budget")
        binding = next(r for r in rows if r["phase"] == 552)
        for key in ("val_N", "val_N1", "split_N", "split_N1"):
            if binding[key] != exp[key]:
                raise RuntimeError(f"Phase 552 witness differs in {key}")
        if binding["max_pass_N"] != exp["N"]:
            raise RuntimeError("Phase 552 differs from advertised budget")
        # Re-verify top-10 worst phases with O(N^2) BF parity
        worst10 = sorted(rows, key=lambda r: (r["max_pass_N"], -r["val_N"]))[:10]
        for w in worst10:
            chk = evaluate_phase(
                by_idx[w["phase"]], prep, fb, prior_obj, lifted_fn, checked_grid_fn,
                budgets=[w["max_pass_N"], w["max_pass_N"] + 1], verify_bf=True
            )
            low, high = chk["results"]
            if ((low["numerator"], low["split"], high["numerator"], high["split"], high["horizon"])
                    != (w["val_N"], w["split_N"], w["val_N1"], w["split_N1"], w["horizon"])):
                raise RuntimeError(f"Top-10 BF verification failed on phase {w['phase']}")
            w["bf_verified"] = True
        if args.out:
            args.out.parent.mkdir(parents=True, exist_ok=True)
            with args.out.open("w") as f:
                for r in rows:
                    f.write(json.dumps(r) + "\n")
        gmin = worst10[0]
        print(
            f"[PASS 576/576] {args.preset} | global_min={gmin['max_pass_N']} (certified >= {gmin['max_pass_N']+1}) "
            f"at idx={gmin['phase']} val={gmin['val_N']} split={gmin['split_N']} | top10_BF=10/10 | {time.time()-t0:.1f}s"
        )
    else:
        rec = evaluate_phase(
            by_idx[args.phase], prep, fb, prior_obj, lifted_fn, checked_grid_fn,
            budgets=None, verify_bf=True
        )
        print(json.dumps(rec))


if __name__ == "__main__":
    main()
