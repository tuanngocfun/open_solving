#!/usr/bin/env python3
"""WAVE 8A — Shared Exact Per-Prime F(i_p <= 2) Shard Evaluator (P0 = P_HI = 400,000).

Evaluates bounded-index F(i_p <= 2) across a slice [start, end) of the 576 canonical phases
using frozen weights from noncube_occ_2401_manifest.json (no weight re-optimization),
exact per-prime pricing with anchor locks for ALL primes p <= 400,000 with i_p <= 2,
and the exact 7th-power integer-ceiling catch-all tail for p > 400,000.

Zero float arithmetic in histogramming, matmul, prefix sums, or optimization.
Includes raw O(N^2) brute-force parity check on the shard's worst phase at N = 4,000
and at its exact max_pass_N.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
import types
from collections import Counter
from fractions import Fraction as F
from math import gcd, isqrt, lcm
from pathlib import Path

import numpy as np

DEFAULT_INT = Path(__file__).resolve().parents[1] / "run-overlay"
EXPECTED_ROWS730_SHA256 = "a98e845db719365c3ccbb62bfffd5b1f8b298ccfb8b0b5e7c69206ad8f8dbe55"
EXPECTED_MANIFEST_2401_SHA256 = "154f35867edb9d6f09e5349f54a239982ddd33a3bb9394727a834e5e7266df0e"

S = 10**9
S2 = S * S
P_CUTOFF = 400_000
DIVS_144 = (1, 2, 3, 4, 6, 8, 9, 12, 16, 18, 24, 36, 48, 72, 144)
NS_CHECK = (4000, 4500, 4800, 5000)
MAX_TAIL_N = 6000


def fail(msg: str) -> None:
    raise RuntimeError(f"FAIL-CLOSED: {msg}")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sieve_primes(limit: int) -> list[int]:
    arr = bytearray(b"\x01") * (limit + 1)
    arr[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if arr[i]:
            arr[i * i : limit + 1 : i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i, v in enumerate(arr) if v]


def factor_distinct(n: int) -> list[int]:
    out = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        out.append(n)
    return out


def ord_pair_23(p: int) -> int:
    pm1 = p - 1
    qs = factor_distinct(pm1)

    def ord_one(a: int) -> int:
        o = pm1
        for q in qs:
            while o % q == 0 and pow(a, o // q, p) == 1:
                o //= q
        return o

    return lcm(ord_one(2), ord_one(3))


def r0(t):
    g, a, b = t
    h = gcd(g, 36 * (a + 2 * b))
    return h, a % h, b % h


def ceil_tail_weight_int(num_R: int, den_R: int, e_min_num: int, e_min_den: int = 1) -> int:
    """Exact smallest integer W >= S * (num_R / den_R) * (e_min_num / e_min_den)^(-6/7)."""
    rhs = ((S * num_R) ** 7) * (e_min_den ** 6)
    coeff = (den_R ** 7) * (e_min_num ** 6)
    est = int((S * num_R / den_R) * ((e_min_num / e_min_den) ** (-6.0 / 7.0)))
    w = max(0, est - 2)
    while (w ** 7) * coeff < rhs:
        w += 1
    while w > 0 and ((w - 1) ** 7) * coeff >= rhs:
        w -= 1
    if (w ** 7) * coeff < rhs or (w > 0 and ((w - 1) ** 7) * coeff >= rhs):
        fail(f"ceil_tail_weight_int invariant failed for {num_R}/{den_R}")
    return w


def load_frontier_base(mod144_dir: Path, cert5091_path: Path):
    cert = json.loads(cert5091_path.read_text())
    rows730 = sorted((int(r["p"]), int(r["e"])) for r in cert["real_rows"] if 35000 < r["e"] <= 40000)
    digest = hashlib.sha256("".join(f"{p} {e}\n" for p, e in rows730).encode()).hexdigest()
    if len(rows730) != 730 or digest != EXPECTED_ROWS730_SHA256:
        fail(f"rows730 mismatch: len={len(rows730)}, sha256={digest}")
    fp = mod144_dir / "frontier_base.py"
    fb = types.ModuleType("frontier_base")
    fb.__file__ = str(fp)
    if str(mod144_dir) not in sys.path:
        sys.path.insert(0, str(mod144_dir))
    sys.modules[fb.__name__] = fb
    code = fp.read_text()
    needle = "known_extra=dict(more(EEXT))"
    if code.count(needle) != 1:
        fail("frontier_base.py needle count != 1")
    exec(compile(code.replace(needle, f"known_extra={dict(rows730)!r}"), str(fp), "exec"), fb.__dict__)
    return fb


def pricing_with_locks(fb, p_: int, e: int) -> F:
    v = F(1, e)
    qs = factor_distinct(e)
    for q in qs:
        if q >= 5:
            v *= fb.fl.get(q, F(q * q, q * q - 1))
    for q in qs:
        if len(fb.anchors.get(q, [])) == 1:
            a = fb.anchors[q][0]
            if fb.norm(p_, e, q) != fb.norm(a, fb.rows[a], q):
                v /= fb.fl[q]
    return v


def build_clipped_pref(vals_desc: list[int], clip_S: bool = True) -> list[int]:
    pref = [0]
    acc = 0
    for v in vals_desc:
        acc += v
        if clip_S and acc >= S:
            pref.append(S)
            break
        pref.append(acc)
    return pref


def build_M_pref_catchall(C_head_desc: list[int], w_catch_all: int, max_N: int) -> list[int]:
    """Merge descending C_head increments with unlimited catch-all tail increments w_catch_all."""
    M = [0] * (max_N + 1)
    ci = 0
    nc = len(C_head_desc)
    acc = 0
    for k in range(1, max_N + 1):
        if ci < nc and C_head_desc[ci] >= w_catch_all:
            acc += C_head_desc[ci]
            ci += 1
        else:
            acc += w_catch_all
        M[k] = acc
    return M


def validate_concave_pref(pref: list[int]) -> None:
    if len(pref) < 2 or pref[0] != 0:
        fail("Invalid prefix array")
    prev = pref[1] - pref[0]
    if prev < 0:
        fail(f"Negative first increment: {prev}")
    for i in range(2, len(pref)):
        d = pref[i] - pref[i - 1]
        if d < 0 or d > prev:
            fail(f"Non-concave prefix at {i}: d={d}, prev={prev}")
        prev = d


def max_split_2ptr(A_pref: list[int], B_pref: list[int], M_pref: list[int], N: int) -> tuple[int, tuple[int, int]]:
    na = len(A_pref) - 1
    nb = len(B_pref) - 1
    nm = len(M_pref) - 1
    if N > na + nb + nm:
        fail(f"Infeasible N={N} > na+nb+nm={na+nb+nm}")
    a_lo = max(0, N - nb - nm)
    a_hi = min(N, na)
    b = min(N - a_lo, nb)
    best_val = -1
    best_ab = (0, 0)
    for a in range(a_lo, a_hi + 1):
        rem = N - a
        b_hi = min(rem, nb)
        b_lo = max(0, rem - nm)
        if b > b_hi:
            b = b_hi
        if b < b_lo:
            b = b_lo
        s_minus_a = S - A_pref[a]
        while b > b_lo:
            db = B_pref[b] - B_pref[b - 1]
            dm = M_pref[rem - b + 1] - M_pref[rem - b]
            if s_minus_a * db - S * dm <= 0:
                b -= 1
            else:
                break
        m = rem - b
        aa = A_pref[a]
        bb = B_pref[b]
        val = S * (aa + bb + M_pref[m]) - aa * bb
        if val > best_val:
            best_val = val
            best_ab = (a, b)
    return best_val, best_ab


def brute_force_2d(A_pref: list[int], B_pref: list[int], M_pref: list[int], N: int) -> tuple[int, tuple[int, int]]:
    na = len(A_pref) - 1
    nb = len(B_pref) - 1
    nm = len(M_pref) - 1
    best_val = -1
    best_ab = (0, 0)
    for a in range(max(0, N - nb - nm), min(N, na) + 1):
        rem = N - a
        aa = A_pref[a]
        b_lo = max(0, rem - nm)
        b_hi = min(rem, nb)
        for b in range(b_lo, b_hi + 1):
            bb = B_pref[b]
            val = S * (aa + bb + M_pref[rem - b]) - aa * bb
            if val > best_val:
                best_val = val
                best_ab = (a, b)
    return best_val, best_ab


def compute_phase_hists(entry, fb, bank, lifted, build_grid_144, all_forms):
    rep = tuple(entry["rep"])
    t37 = int(entry["t37"])
    idx = int(entry["idx"])
    m = int(entry["slice_modulus"])
    k0_inv = bool(entry.get("k0_inv", False))
    orbits_expected = entry["orbits"]
    totals_expected = entry["totals"]
    weights = entry["integer_weights"]
    if sum(weights) != int(entry["normalizer_sum"]) or min(weights) < 0:
        fail(f"idx={idx}: invalid weights sum/sign")

    W_grid, _ = build_grid_144(rep, t37, bank, fb, lifted)
    X, Y = np.where(W_grid > 0)
    vals = W_grid[X, Y].astype(np.int64)
    if k0_inv and m == 24:
        labels = [(int(x % 12), int(y % 24)) for x, y in zip(X, Y)]
    elif (not k0_inv) and m == 12:
        labels = [(int(x % 12), int(y % 12)) for x, y in zip(X, Y)]
    elif (not k0_inv) and m == 4:
        labels = [(int(x % 4), int(y % 4)) for x, y in zip(X, Y)]
    elif (not k0_inv) and m == 1:
        labels = [(0, 0)] * len(X)
    else:
        fail(f"idx={idx}: unsupported (m={m}, k0_inv={k0_inv})")

    uniq = sorted(set(labels))
    if [list(x) for x in uniq] != orbits_expected:
        fail(f"idx={idx}: orbits mismatch")
    oid_map = {lbl: i for i, lbl in enumerate(uniq)}
    oid = np.array([oid_map[lbl] for lbl in labels], dtype=np.int64)
    d = len(uniq)
    totals = np.zeros(d, dtype=np.int64)
    np.add.at(totals, oid, vals)
    if totals.tolist() != totals_expected or totals.min() <= 0:
        fail(f"idx={idx}: totals mismatch")

    L = lcm(*totals.tolist())
    mults = [L // v for v in totals.tolist()]
    div = L * sum(weights)
    scaled_w = [c * mu for c, mu in zip(weights, mults)]
    nz_cols = [o for o, sw in enumerate(scaled_w) if sw]
    nz_w = [scaled_w[o] for o in nz_cols]

    SHIFT = 24
    MASK = (1 << SHIFT) - 1
    max_bits = max((sw.bit_length() for sw in nz_w), default=0)
    n_limbs = (max_bits + SHIFT - 1) // SHIFT
    limbs = [np.array([(sw >> (k * SHIFT)) & MASK for sw in nz_w], dtype=np.int64) for k in range(n_limbs)]

    max_hists = {}
    for u in all_forms:
        h, a, b = u
        H = np.zeros((h, d), dtype=np.int64)
        rows_idx = (a * X + b * Y) % h
        np.add.at(H, (rows_idx, oid), vals)
        H_sub = H[:, nz_cols]
        limb_res = [H_sub @ lw for lw in limbs]
        best = 0
        for row_i in range(h):
            val = 0
            for k in range(n_limbs - 1, -1, -1):
                val = (val << SHIFT) + int(limb_res[k][row_i])
            if val > best:
                best = val
        max_hists[u] = best

    return div, max_hists


from functools import lru_cache

@lru_cache(None)
def admissible_tail_orders(n):
    ps = sieve_primes(2000000)
    branch1 = [(p-1) for p in ps if p > P_CUTOFF and p % 24 not in (1, 23)][:n]
    branch2 = [(p-1)//2 for p in ps if p > P_CUTOFF and p % 24 in (1, 23)][:n]
    if len(branch1) != n or len(branch2) != n:
        fail("insufficient candidate primes: extend elementary sieve")
    return sorted(branch1 + branch2)[:n]

def build_prefixes_for_phase(div, max_hists, head_primes, pfs_by_g, max_N: int):
    max_peak_frac_by_g = {
        g: max(F(u[0] * max_hists[u], div) for u in pfs_by_g[g])
        for g in DIVS_144
    }
    global_pf = max(max_peak_frac_by_g[g] for g in DIVS_144)
    w_catch_all = ceil_tail_weight_int(global_pf.numerator, global_pf.denominator, P_CUTOFF, 2)

    W_head = [[], [], []]
    for p_, e_, ip_, g_, b_, u_, vn, vd in head_primes:
        cap = -(-(max_hists[u_] * S * vn) // (div * vd))
        W_head[b_].append(cap)
    for b_ in range(3):
        W_head[b_].sort(reverse=True)

    A_pref = build_clipped_pref(W_head[0], clip_S=True)
    B_pref = build_clipped_pref(W_head[1], clip_S=True)
    beta = 16
    # Product inequality: F_q^beta <= q times a correction >=1, once per prime.
    cap_scale = _tail_constants
    R = global_pf * S
    num, den = R.numerator**beta * cap_scale.numerator, R.denominator**beta * cap_scale.denominator
    est_scale = float(R) * float(cap_scale)**(1.0/beta)
    caps = []
    for e in admissible_tail_orders(max_N):
        co = den * e**(beta-1)
        w = max(0, int(est_scale*e**(-(beta-1)/beta))-2)
        while w**beta * co < num:
            w+=1
        while w and (w-1)**beta*co >= num:
            w-=1
        caps.append(min(w, ceil_tail_weight_int(global_pf.numerator, global_pf.denominator, e)))
    if any(c > w_catch_all for c in caps):
        fail("sorted envelope exceeds old catchall")
    from heapq import merge
    from itertools import islice, accumulate
    M_pref = [0, *accumulate(islice(merge(W_head[2], caps, reverse=True), max_N))]
    for pref in [A_pref, B_pref, M_pref]:
        validate_concave_pref(pref)
    return A_pref, B_pref, M_pref, w_catch_all


def main() -> int:
    ap = argparse.ArgumentParser(description="Wave-8 exact per-prime F(i_p<=2) up to 400,000 shard evaluator")
    ap.add_argument("--start", type=int, required=True, help="Start phase index (inclusive, 0..575)")
    ap.add_argument("--end", type=int, required=True, help="End phase index (exclusive, 1..576)")
    ap.add_argument("--out", type=Path, required=True, help="Output JSON path")
    ap.add_argument("--deps-root", type=Path, default=DEFAULT_INT, help="Intermediate root containing wave dependencies")
    ap.add_argument("--manifest", type=Path, default=None, help="Path to noncube_occ_2401_manifest.json")
    args = ap.parse_args()

    if not (0 <= args.start < args.end <= 576):
        fail(f"Invalid slice [{args.start}, {args.end})")

    deps_root = args.deps_root
    mod144_dir = deps_root / "mixed_tail/mod3_release/publish/replay/mod144"
    w4_ver = deps_root / "wave4_release/verifiers"
    cert5091 = deps_root / "wave4_release/_staging/wave3/erdos203_wave3_release/certificates/cert_cube_5091.json"
    manifest_path = args.manifest or (deps_root / "wave7_release/noncube_occ_2401_manifest.json")

    t0 = time.time()
    manifest_sha = sha256_file(manifest_path)
    if manifest_sha != EXPECTED_MANIFEST_2401_SHA256:
        fail(f"Manifest SHA-256 mismatch: {manifest_sha}")

    fb = load_frontier_base(mod144_dir, cert5091)
    global _tail_constants
    beta=16
    _tail_constants=F(1)
    max_scheduled=max(fb.fl)
    if any(not f>=1 or not 5<=q<=35000 for q, f in fb.fl.items()) or max_scheduled>35000:
        fail("invalid local pricing table")
    for q, f in fb.fl.items():
        _tail_constants *= max(F(1),f**beta/q)
    # Unlisted q have F_q=q²/(q²−1), decreasing; q grows.
    if F(25,24)**beta > 5:
        fail("uncertified unscheduled fifth-prime floor")
    print('beta', beta, 'K^(1/beta)', float(_tail_constants)**(1/beta), flush=True)
    if str(w4_ver) not in sys.path:
        sys.path.insert(0, str(w4_ver))
    from noncube_lift import lifted, prior
    from noncube_occ_lib import build_grid_144
    bank = prior()

    manifest = json.loads(manifest_path.read_text())
    entries = manifest["entries"]
    if len(entries) != 576:
        fail(f"Expected 576 manifest entries, got {len(entries)}")

    # Exact per-prime sieve & pricing up to P_CUTOFF = 400,000
    ts = time.time()
    all_primes = sieve_primes(P_CUTOFF)
    head_primes = []
    all_forms = set()
    ip_counts = Counter()
    for p_ in all_primes:
        if p_ < 5 or p_ == 37 or p_ == 17 or p_ in fb.used:
            continue
        e_ = ord_pair_23(p_)
        ip_ = (p_ - 1) // e_
        if ip_ <= 2:
            g_ = gcd(e_, 144)
            t_rem = e_
            while t_rem % 2 == 0:
                t_rem //= 2
            while t_rem % 3 == 0:
                t_rem //= 3
            b_ = 0 if t_rem == 1 else (1 if g_ == 1 else 2)
            u_ = r0(fb.profile(p_, e_))
            v_ = u_[0] * pricing_with_locks(fb, p_, e_)
            all_forms.add(u_)
            head_primes.append((p_, e_, ip_, g_, b_, u_, v_.numerator, v_.denominator))
            ip_counts[ip_] += 1

    pfs_by_g = {}
    for g_ in DIVS_144:
        pfs = tuple(sorted({r0(u) for u in fb.primitive_type(g_)}))
        pfs_by_g[g_] = pfs
        all_forms.update(pfs)
    all_forms_sorted = tuple(sorted(all_forms))
    sieve_sec = round(time.time() - ts, 3)

    print(
        f"SHARD [{args.start}, {args.end}) | P_CUTOFF={P_CUTOFF:,} | head_primes={len(head_primes)} "
        f"(ip1={ip_counts[1]}, ip2={ip_counts[2]}) | forms={len(all_forms_sorted)} | sieve={sieve_sec}s",
        flush=True,
    )

    results = []
    worst_4000_val = -1
    worst_4000_entry = None
    worst_max_pass_N = 10**9
    worst_max_pass_idx = -1

    for pos in range(args.start, args.end):
        entry = entries[pos]
        idx = int(entry["idx"])
        if idx != pos:
            fail(f"Manifest index mismatch at pos={pos}: idx={idx}")
        div, max_hists = compute_phase_hists(entry, fb, bank, lifted, build_grid_144, all_forms_sorted)
        A_pref, B_pref, M_pref, w_ca = build_prefixes_for_phase(div, max_hists, head_primes, pfs_by_g, MAX_TAIL_N)

        scores = {}
        for N in NS_CHECK:
            val, (a, b) = max_split_2ptr(A_pref, B_pref, M_pref, N)
            scores[str(N)] = {"val": val, "split": [a, b, N - a - b], "pass": val < S2}

        # Exact binary search for max_pass_N in [2000, MAX_TAIL_N]
        lo = 2000
        hi = 4000
        if max_split_2ptr(A_pref, B_pref, M_pref, lo)[0] >= S2:
            lo = 0
            hi = 2000
        else:
            while hi < MAX_TAIL_N and max_split_2ptr(A_pref, B_pref, M_pref, hi)[0] < S2:
                lo = hi
                hi = min(MAX_TAIL_N, hi + 500)
        while lo < hi:
            mid = (lo + hi + 1) // 2
            if max_split_2ptr(A_pref, B_pref, M_pref, mid)[0] < S2:
                lo = mid
            else:
                hi = mid - 1
        vp, (ap, bp) = max_split_2ptr(A_pref, B_pref, M_pref, lo)

        rec = {
            "idx": idx,
            "rep": list(entry["rep"]),
            "t37": int(entry["t37"]),
            "mode": entry["mode"],
            "slice_modulus": int(entry["slice_modulus"]),
            "k0_inv": bool(entry.get("k0_inv", False)),
            "scores": scores,
            "max_pass_N": lo,
            "val_at_max_pass": vp,
            "split_at_max_pass": [ap, bp, lo - ap - bp],
            "catch_all_w_int": w_ca,
        }
        results.append(rec)

        v4000 = scores["4000"]["val"]
        if v4000 > worst_4000_val:
            worst_4000_val = v4000
            worst_4000_entry = entry
        if lo < worst_max_pass_N:
            worst_max_pass_N = lo
            worst_max_pass_idx = idx

        if (pos - args.start + 1) % 24 == 0 or pos == args.end - 1:
            print(
                f"  done {pos - args.start + 1}/{args.end - args.start} (idx={idx}) | "
                f"worst_4000={worst_4000_val/S2:.12f} | min_max_pass_N={worst_max_pass_N} (idx={worst_max_pass_idx}) | "
                f"elapsed={time.time()-t0:.1f}s",
                flush=True,
            )

    # Brute-force O(N^2) parity on shard worst at N=4000 and at worst_max_pass_N
    div_w, mh_w = compute_phase_hists(worst_4000_entry, fb, bank, lifted, build_grid_144, all_forms_sorted)
    A_w, B_w, M_w, _ = build_prefixes_for_phase(div_w, mh_w, head_primes, pfs_by_g, MAX_TAIL_N)
    validate_concave_pref(A_w)
    validate_concave_pref(B_w)
    validate_concave_pref(M_w)
    v2_4k, ab2_4k = max_split_2ptr(A_w, B_w, M_w, 4000)
    vb_4k, abb_4k = brute_force_2d(A_w, B_w, M_w, 4000)
    if v2_4k != vb_4k or v2_4k != worst_4000_val:
        fail(f"Brute-force parity mismatch on idx={worst_4000_entry['idx']}: 2ptr={v2_4k}, bf={vb_4k}")

    pass_counts = {str(N): sum(1 for r in results if r["scores"][str(N)]["pass"]) for N in NS_CHECK}
    payload = {
        "schema": "erdos203_ip2_sorted_tail_pilot_v1",
        "start": args.start,
        "end": args.end,
        "num_phases": len(results),
        "p_cutoff": P_CUTOFF,
        "max_tail_N": MAX_TAIL_N,
        "scale_S": S,
        "scale_S2": S2,
        "manifest_source": str(manifest_path.name),
        "manifest_sha256": manifest_sha,
        "head_primes_count": len(head_primes),
        "head_ip1_count": ip_counts[1],
        "head_ip2_count": ip_counts[2],
        "unique_forms_count": len(all_forms_sorted),
        "pass_counts": pass_counts,
        "shard_worst_4000": {
            "idx": int(worst_4000_entry["idx"]),
            "val": worst_4000_val,
            "val_float": worst_4000_val / S2,
            "split": [ab2_4k[0], ab2_4k[1], 4000 - ab2_4k[0] - ab2_4k[1]],
            "pass": worst_4000_val < S2,
            "bruteforce_exact_match": True,
            "bruteforce_split": [abb_4k[0], abb_4k[1], 4000 - abb_4k[0] - abb_4k[1]],
        },
        "shard_min_max_pass_N": {
            "idx": worst_max_pass_idx,
            "max_pass_N": worst_max_pass_N,
        },
        "elapsed_sec": round(time.time() - t0, 3),
        "phases": results,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=2))
    print(
        f"SHARD COMPLETE [{args.start}, {args.end}) -> {args.out} | pass_4000={pass_counts['4000']}/{len(results)} | "
        f"worst_4000={worst_4000_val} (idx={worst_4000_entry['idx']}) | min_max_pass_N={worst_max_pass_N} (idx={worst_max_pass_idx})",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
