#!/usr/bin/env python3
"""WAVE 7A — Hardened Fail-Closed Zero-Solver Noncube Verifier (W7-7).

Addresses every audit finding in Erdos203_Wave6_Independent_Audit.md §5:
- Rejects `python -O` (exits 2 if not __debug__).
- Portable `--deps-root` resolving census, odd_tails, cert_cube_5091, mod144, noncube_occ_lib.
- Optional `--check-deps-sha256` against pinned SHA-256 digests.
- Strict JSON parsing rejecting duplicate keys (`object_pairs_hook`) and NaN/Infinity (`parse_constant`).
- Exact integer histograms (`np.add.at` on int64; zero float64 `np.bincount`) with `< 2**53` guard.
- Strict canonical 576-key completeness check `(g2, g3, g5, g7, g11, t37)` on full-manifest runs.
- Fail-closed nonzero exit on ANY failure:
  * recomputed >= 10^18 (including exact equality == 10^18)
  * claimed != recomputed (`worst_num`, `worst_num_1e18`, `worst_k`, `worst_split`, `n_pass_k`)
  * wrong N_tot, LB, S, S2, or k count (!= 50)
  * invalid weights (non-int, bool, negative, zero sum, length mismatch, normalizer mismatch)
  * brute-force O(N^2) value mismatch on top-K worst phases.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
import types
from fractions import Fraction as F
from functools import lru_cache
from itertools import accumulate, product
from math import lcm
from pathlib import Path

if not __debug__:
    sys.stderr.write("ERROR: Optimized Python (-O / -OO) is forbidden for hardened verification.\n")
    sys.exit(2)

import numpy as np

DEFAULT_DEPS_ROOT = Path(__file__).resolve().parents[1] / "dependencies"
S = 10**9
S2 = S * S
N_TOT_EXPECTED = 2400
K_COUNT_EXPECTED = 50  # k = 0..49
MAX_SAFE_INT_53 = 1 << 53
EXPECTED_ROWS730_SHA256 = "a98e845db719365c3ccbb62bfffd5b1f8b298ccfb8b0b5e7c69206ad8f8dbe55"

PINNED_DEPS_SHA256 = {
    "cert_cube_5091": "40b3f765443254ced0c6d7c28a38afd84dafc2d15e14ecac77ef0d092bfe3d9b",
    "census_mixed100k": "db7fd064a9f430ee853ab66242934f7b45dfcddc578e9e95317e8be3d500c828",
    "odd_tails": "e551b609b036dc8de67423cc76b75ae133d09800ccc3b0ee35f1f83f5946a0a0",
    "noncube_occ_lib": "bc4dce4bd662981715139c1caf92fcd3e9e4a9fd63bb7abfc2dd863d4dbc6f11",
    "frontier_base": "f22ab269027a551b3f5ab0893c39c5cb09d7dcf5a6ab5d1b98bab9a2b020f83f",
    "noncube_lift": "feee838d9b2bf9e784ca593f080541b01cd73e2763bc743a921e7c17e5d207e0",
}


class VerificationError(RuntimeError):
    """Fail-closed verification error."""


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_json_strict(path: Path):
    """Parse JSON strictly rejecting duplicate keys and NaN/Infinity constants."""
    def no_dups(pairs):
        obj = {}
        for k, v in pairs:
            if k in obj:
                raise VerificationError(f"Duplicate JSON key {k!r} in {path}")
            obj[k] = v
        return obj

    def no_nan(token):
        raise VerificationError(f"Non-standard JSON constant {token!r} (NaN/Infinity rejected) in {path}")

    raw = path.read_bytes()
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise VerificationError(f"Invalid UTF-8 in {path}: {exc}") from exc
    try:
        data = json.loads(text, object_pairs_hook=no_dups, parse_constant=no_nan)
    except json.JSONDecodeError as exc:
        raise VerificationError(f"Invalid JSON in {path}: {exc}") from exc
    return raw, data


def is_strict_int(x) -> bool:
    return isinstance(x, int) and not isinstance(x, bool)


def resolve_deps(deps_root: Path) -> dict[str, Path]:
    """Resolve dependency paths relative to deps_root (portable layout)."""
    candidates = {
        "cert_cube_5091": [
            deps_root / "wave4_release/_staging/wave3/erdos203_wave3_release/certificates/cert_cube_5091.json",
            deps_root / "w3input/erdos203_wave3_release/certificates/cert_cube_5091.json",
            deps_root / "certificates/cert_cube_5091.json",
        ],
        "census_mixed100k": [
            deps_root / "wave2_producer_bundle/censuses/census_mixed100k.json",
            deps_root / "w3input/erdos203_wave3_release/census/census_mixed100k.json",
            deps_root / "census/census_mixed100k.json",
        ],
        "odd_tails": [
            deps_root / "wave2_producer_bundle/censuses/odd_tails_mixed100k_M50_Q97_H600000.json",
            deps_root / "w3input/erdos203_wave3_release/census/odd_tails_mixed100k_M50_Q97_H600000.json",
            deps_root / "census/odd_tails_mixed100k_M50_Q97_H600000.json",
        ],
        "noncube_occ_lib": [
            deps_root / "wave4_release/verifiers/noncube_occ_lib.py",
            deps_root / "w4input/erdos203_wave4_master_release/verifiers/noncube_occ_lib.py",
            deps_root / "verifiers/noncube_occ_lib.py",
        ],
        "frontier_base": [
            deps_root / "mixed_tail/mod3_release/publish/replay/mod144/frontier_base.py",
            deps_root / "mod3_release/publish/replay/mod144/frontier_base.py",
            deps_root / "mod144/frontier_base.py",
        ],
        "noncube_lift": [
            deps_root / "mixed_tail/mod3_release/publish/replay/mod144/noncube_lift.py",
            deps_root / "mod3_release/publish/replay/mod144/noncube_lift.py",
            deps_root / "mod144/noncube_lift.py",
        ],
    }
    resolved = {}
    for name, paths in candidates.items():
        found = next((p for p in paths if p.is_file()), None)
        if found is None:
            raise VerificationError(f"Could not resolve dependency {name!r} under deps_root={deps_root}")
        resolved[name] = found
        got = sha256_file(found)
        exp = PINNED_DEPS_SHA256[name]
        if got != exp:
            raise VerificationError(f"SHA-256 mismatch for {name} ({found}): got {got}, expected {exp}")
    resolved['tail144'] = (resolved['frontier_base'].parent / 'tail144.py').resolve()
    if sha256_file(resolved['tail144']) != '0a827dfc236d1604d2c79087f1d5b8b4ed08d4f8e90a2679f30de53efed67776':
        raise VerificationError("SHA-256 mismatch for tail144")
    resolved['verify144'] = (resolved['frontier_base'].parent / 'verify144.py').resolve()
    if sha256_file(resolved['verify144']) != 'aa7f7445eed3de08c247c5e19576516620ebb6428428b4578d2d1559a4571811':
        raise VerificationError("SHA-256 mismatch for verify144")
    resolved['pool'] = (resolved['frontier_base'].parent / '../mod36/order35000_pool.txt').resolve()
    if sha256_file(resolved['pool']) != 'ce8a60108021e25ecae8a43ca11ac14851ee047398803b5147898d3ad7d96f5e':
        raise VerificationError("SHA-256 mismatch for pool")
    resolved['smooth'] = (resolved['frontier_base'].parent / '../mod36/smooth53_mod36.json').resolve()
    if sha256_file(resolved['smooth']) != '25f2a836e002365121146ba2ebfc7fa738afd14e1e5384784345f53fd2d62824':
        raise VerificationError("SHA-256 mismatch for smooth")
    return resolved


def load_frontier_base(deps: dict[str, Path]):
    _, cert = load_json_strict(deps["cert_cube_5091"])
    rows730 = sorted((int(r["p"]), int(r["e"])) for r in cert["real_rows"] if 35000 < r["e"] <= 40000)
    if len(rows730) != 730:
        raise VerificationError(f"Expected 730 rows in 35001..40000, got {len(rows730)}")
    digest = hashlib.sha256("".join(f"{p} {e}\n" for p, e in rows730).encode()).hexdigest()
    if digest != EXPECTED_ROWS730_SHA256:
        raise VerificationError(f"rows730 SHA-256 mismatch: {digest} != {EXPECTED_ROWS730_SHA256}")

    fp = deps["frontier_base"]
    fb = types.ModuleType("frontier_base")
    fb.__file__ = str(fp)
    mod_dir = str(fp.parent)
    sys.path.insert(0, mod_dir)
    sys.modules["frontier_base"] = fb
    code = fp.read_text()
    needle = "known_extra=dict(more(EEXT))"
    if code.count(needle) != 1:
        raise VerificationError(f"Unexpected frontier_base.py template (needle count != 1) at {fp}")
    exec(compile(code.replace(needle, f"known_extra={dict(rows730)!r}"), str(fp), "exec"), fb.__dict__)
    return fb


def brute_force_max_split(A_pref: list[int], B_pref: list[int], C_pref: list[int], N_b: int, scale: int):
    """Raw O(N^2) exhaustive enumeration using clipped A/B score."""
    acl = [x if x <= scale else scale for x in A_pref]
    bcl = [x if x <= scale else scale for x in B_pref]
    best_val = -1
    best_sp = None
    for a in range(N_b + 1):
        rem_a = N_b - a
        term_a = acl[a]
        for b in range(rem_a + 1):
            c = rem_a - b
            term_b = bcl[b]
            val = scale * (term_a + term_b + C_pref[c]) - term_a * term_b
            if val > best_val:
                best_val = val
                best_sp = [a, b, c]
    return best_val, best_sp


def build_pricing_context(fb, deps: dict[str, Path], k_count: int):
    ver_dir = str(deps["noncube_occ_lib"].parent)
    sys.path.insert(0, ver_dir)
    from noncube_lift import lifted, prior
    from noncube_occ_lib import build_grid_144, max_split_linear, projected

    bank = prior()
    _, C = load_json_strict(deps["census_mixed100k"])
    _, T = load_json_strict(deps["odd_tails"])
    extra_pairs = tuple(map(tuple, C["extra"]))

    @lru_cache(None)
    def occ(small, M=k_count):
        ret = [F(1)] * M
        for q in small:
            kq = len(fb.anchors[q])
            vals = [F(q * q, q * q - 1), F(q, q - 1)] + [
                F(q * (q - 1), (q - 1) * (q - j + 1) - 1) if j < kq else fb.fl[q]
                for j in range(2, min(kq, M - 1) + 1)
            ]
            ret = [max(ret[k - j] * c for j, c in enumerate(vals[: k + 1])) for k in range(M)]
        return tuple(ret)

    def pricing(e, parts):
        b = F(1, e)
        small = []
        for q in parts:
            if q in fb.anchors and len(fb.anchors[q]) >= 2 and q <= 97:
                small.append(q)
            elif q >= 5:
                b *= fb.fl.get(q, F(q * q, q * q - 1))
        return b, tuple(small)

    raw_finite = []
    for p, e, grp, _, _, _ in fb.finite_profiles(extra_pairs):
        if p == 37:
            continue
        fac_e = fb.fac(e)
        b_coeff, small = pricing(e, tuple(fac_e))
        u = projected(fb.profile(p, e))
        base = u[0] * b_coeff
        for q in fac_e:
            if len(fb.anchors.get(q, [])) == 1:
                a_p = fb.anchors[q][0]
                if fb.norm(p, e, q) != fb.norm(a_p, fb.rows[a_p], q):
                    base /= fb.fl[q]
        raw_finite.append((grp, u, base, occ(small, k_count)))

    raw_tails = []
    for b, g, caps in T:
        if len(caps) < k_count:
            raise VerificationError(f"odd_tails entry has {len(caps)} levels < required {k_count}")
        us = sorted(set(map(projected, fb.primitive_type(g))))
        c_tuple = tuple(F(int(caps[k][0]), int(caps[k][1])) for k in range(k_count))
        for u in us:
            raw_tails.append((int(b), u, c_tuple))

    all_forms = sorted({u for _, u, _, _ in raw_finite} | {u for _, u, _ in raw_tails})

    rows_by_k = []
    tails_by_k = []
    b_pref_by_k = []
    for k in range(k_count):
        N_b = N_TOT_EXPECTED - k
        rg = [[], [], []]
        for grp, u, base, oc in raw_finite:
            rg[grp].append((u, base * oc[k]))
        tg = [[], [], []]
        for grp, u, ct in raw_tails:
            tg[grp].append((u, ct[k] * u[0]))
        rows_by_k.append(rg)
        tails_by_k.append(tg)
        b_far = max(c for _, c in tg[1])
        b_list = [c for _, c in rg[1]] + [b_far] * N_b
        b_top = sorted(b_list, reverse=True)[:N_b]
        b_pref_by_k.append([0, *accumulate(-(-(c.numerator * S) // c.denominator) for c in b_top)])

    return {
        "bank": bank,
        "lifted": lifted,
        "build_grid_144": build_grid_144,
        "max_split_linear": max_split_linear,
        "all_forms": all_forms,
        "rows_by_k": rows_by_k,
        "tails_by_k": tails_by_k,
        "b_pref_by_k": b_pref_by_k,
    }


def compute_phase_hists_int64(rep, t37, m, k0_inv, fb, ctx):
    """Exact int64 histogram construction via np.add.at with explicit < 2^53 guard."""
    W_grid, _ = ctx["build_grid_144"](rep, t37, ctx["bank"], fb, ctx["lifted"])
    if np.any(W_grid < 0):
        raise VerificationError("Negative mass in reconstructed grid")
    X, Y = np.where(W_grid > 0)
    vals = np.asarray(W_grid[X, Y], dtype=np.int64)
    if np.any(vals < 0):
        raise VerificationError(f"Negative grid mass for rep={rep}, t37={t37}")
    total_mass = sum(int(v) for v in vals.tolist())
    if total_mass <= 0 or total_mass >= MAX_SAFE_INT_53:
        raise VerificationError(f"Grid total mass {total_mass} outside safe int range (0, 2^53)")

    if k0_inv and m == 24:
        labels = [(int(x % 12), int(y % 24)) for x, y in zip(X.tolist(), Y.tolist())]
    elif (not k0_inv) and m == 12:
        labels = [(int(x % 12), int(y % 12)) for x, y in zip(X.tolist(), Y.tolist())]
    elif (not k0_inv) and m == 4:
        labels = [(int(x % 4), int(y % 4)) for x, y in zip(X.tolist(), Y.tolist())]
    elif (not k0_inv) and m == 1:
        labels = [(0, 0)] * len(X)
    else:
        raise VerificationError(f"Unsupported (slice_modulus={m}, k0_inv={k0_inv})")

    uniq = sorted(set(labels))
    oid_map = {lbl: i for i, lbl in enumerate(uniq)}
    oid = np.array([oid_map[lbl] for lbl in labels], dtype=np.int64)
    d = len(uniq)

    totals = np.zeros(d, dtype=np.int64)
    np.add.at(totals, oid, vals)
    if np.any(totals <= 0):
        raise VerificationError(f"Zero/negative orbit total reconstructed for rep={rep}, t37={t37}")

    raw_hists = {}
    X_i64 = np.asarray(X, dtype=np.int64)
    Y_i64 = np.asarray(Y, dtype=np.int64)
    for u in ctx["all_forms"]:
        h, a, b = u
        tags = (a * X_i64 + b * Y_i64) % h + h * oid
        H = np.zeros(d * h, dtype=np.int64)
        np.add.at(H, tags, vals)
        raw_hists[u] = H.reshape(d, h).T
    return uniq, [int(t) for t in totals.tolist()], d, raw_hists


def compute_max_num(raw_hists, totals, w_int):
    L_lcm = lcm(*totals)
    mults = [L_lcm // t for t in totals]
    w_sum = sum(w_int)
    denom_global = L_lcm * w_sum
    scaled_w = [w_int[o] * mults[o] for o in range(len(totals))]
    max_num = {}
    for u, H in raw_hists.items():
        best = 0
        for row in H.tolist():
            v = 0
            for o, c in enumerate(row):
                if c:
                    v += c * scaled_w[o]
            if v > best:
                best = v
        max_num[u] = best
    return max_num, denom_global


def build_pref_for_group(grp_idx, k, max_num, denom_global, ctx):
    N_b = N_TOT_EXPECTED - k
    rg = ctx["rows_by_k"][k]
    tg = ctx["tails_by_k"][k]
    far_int = 0
    for u, c in tg[grp_idx]:
        num = max_num[u] * c.numerator * S
        den = denom_global * c.denominator
        v = -(-num // den)
        if v > far_int:
            far_int = v
    vals_int = []
    for u, c in rg[grp_idx]:
        num = max_num[u] * c.numerator * S
        den = denom_global * c.denominator
        v = -(-num // den)
        if v > far_int:
            vals_int.append(v)
    vals_int.sort(reverse=True)
    if len(vals_int) >= N_b:
        top = vals_int[:N_b]
    else:
        top = vals_int + [far_int] * (N_b - len(vals_int))
    return [0, *accumulate(top)]


def verify_entry(entry: dict, fb, ctx: dict, brute_check_k: int | None = None):
    required_keys = ["idx", "rep", "t37", "mode", "slice_modulus", "k0_inv", "dim", "orbits", "totals", "integer_weights", "normalizer_sum"]
    for k in required_keys:
        if k not in entry:
            raise VerificationError(f"Entry missing required field {k!r}")

    idx = entry["idx"]
    if not is_strict_int(idx):
        raise VerificationError(f"Non-integer idx={idx!r}")
    rep = entry["rep"]
    t37 = entry["t37"]
    mode = entry["mode"]
    m = entry["slice_modulus"]
    k0_inv = entry["k0_inv"]
    w_int = entry["integer_weights"]
    norm_sum = entry["normalizer_sum"]

    if not (isinstance(rep, list) and len(rep) == 5 and all(is_strict_int(v) for v in rep)):
        raise VerificationError(f"idx={idx}: invalid rep={rep!r}")
    if not (is_strict_int(t37) and 0 <= t37 < 12):
        raise VerificationError(f"idx={idx}: invalid t37={t37!r}")

    if mode == "k0_mod24":
        if not (m == 24 and k0_inv is True):
            raise VerificationError(f"idx={idx}: bad (m={m}, k0_inv={k0_inv}) for mode=k0_mod24")
    elif mode == "reused_m12":
        if not (m == 12 and k0_inv is False):
            raise VerificationError(f"idx={idx}: bad (m={m}, k0_inv={k0_inv}) for mode=reused_m12")
    elif mode == "reused_m4":
        if not (m == 4 and k0_inv is False):
            raise VerificationError(f"idx={idx}: bad (m={m}, k0_inv={k0_inv}) for mode=reused_m4")
    elif mode == "reused_m1":
        if not (m == 1 and k0_inv is False):
            raise VerificationError(f"idx={idx}: bad (m={m}, k0_inv={k0_inv}) for mode=reused_m1")
    else:
        raise VerificationError(f"idx={idx}: unknown mode={mode!r}")

    if not (isinstance(w_int, list) and len(w_int) > 0 and all(is_strict_int(x) and x >= 0 for x in w_int)):
        raise VerificationError(f"idx={idx}: invalid integer_weights (must be nonempty list of non-negative ints)")
    w_sum = sum(w_int)
    if not (is_strict_int(norm_sum) and norm_sum > 0):
        raise VerificationError(f"idx={idx}: invalid normalizer_sum={norm_sum!r}")
    if w_sum <= 0 or w_sum != norm_sum:
        raise VerificationError(f"idx={idx}: sum(integer_weights)={w_sum} != normalizer_sum={norm_sum} (or <= 0)")

    uniq, totals, d, raw_hists = compute_phase_hists_int64(rep, t37, m, k0_inv, fb, ctx)
    if len(w_int) != d:
        raise VerificationError(f"idx={idx}: len(integer_weights)={len(w_int)} != reconstructed dim={d}")
    if not is_strict_int(entry["dim"]) or entry["dim"] != d:
        raise VerificationError(f"idx={idx}: stored dim={entry['dim']!r} != reconstructed dim={d}")
    stored_orbits = [tuple(int(z) for z in o) for o in entry["orbits"]]
    if stored_orbits != uniq:
        raise VerificationError(f"idx={idx}: stored orbits mismatch vs W_grid reconstruction")
    if [int(t) for t in entry["totals"]] != totals:
        raise VerificationError(f"idx={idx}: stored totals mismatch vs W_grid reconstruction")

    max_num, denom_global = compute_max_num(raw_hists, totals, w_int)
    worst_num = -1
    worst_k = -1
    worst_split = None
    n_pass_k = 0
    fail_ks = []
    prefs_cache = {}

    for k in range(K_COUNT_EXPECTED):
        N_b = N_TOT_EXPECTED - k
        A_pref = build_pref_for_group(0, k, max_num, denom_global, ctx)
        C_pref = build_pref_for_group(2, k, max_num, denom_global, ctx)
        B_pref = ctx["b_pref_by_k"][k]
        val, sp = ctx["max_split_linear"]((A_pref, B_pref, C_pref), N_b, S)
        if not (0 <= val < S2):
            fail_ks.append((k, int(val), list(sp)))
        else:
            n_pass_k += 1
        if val > worst_num:
            worst_num = int(val)
            worst_k = k
            worst_split = list(sp)
        if brute_check_k is not None and k == brute_check_k:
            prefs_cache[k] = (A_pref, B_pref, C_pref, N_b, int(val))

    discrepancies = []
    if "worst_num" in entry and entry["worst_num"] != worst_num:
        discrepancies.append(f"worst_num claimed={entry['worst_num']} != recomputed={worst_num}")
    if "worst_num_1e18" in entry and entry["worst_num_1e18"] != worst_num:
        discrepancies.append(f"worst_num_1e18 claimed={entry['worst_num_1e18']} != recomputed={worst_num}")
    if "worst_k" in entry and entry["worst_k"] != worst_k:
        discrepancies.append(f"worst_k claimed={entry['worst_k']} != recomputed={worst_k}")
    if "worst_split" in entry and list(entry["worst_split"]) != worst_split:
        discrepancies.append(f"worst_split claimed={entry['worst_split']} != recomputed={worst_split}")
    if "n_pass_k" in entry and entry["n_pass_k"] != n_pass_k:
        discrepancies.append(f"n_pass_k claimed={entry['n_pass_k']} != recomputed={n_pass_k}")

    return {
        "idx": idx,
        "rep": rep,
        "t37": t37,
        "mode": mode,
        "slice_modulus": m,
        "k0_inv": k0_inv,
        "dim": d,
        "normalizer_sum": w_sum,
        "n_pass_k": n_pass_k,
        "fail_ks": fail_ks,
        "worst_num": worst_num,
        "worst_k": worst_k,
        "worst_split": worst_split,
        "margin": S2 - worst_num,
        "discrepancies": discrepancies,
        "_prefs_cache": prefs_cache,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--deps-root", type=Path, default=DEFAULT_DEPS_ROOT)
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--end", type=int, default=None, help="Exclusive end index in manifest entries (default: all)")
    ap.add_argument("--brute-top-k", type=int, default=5)
    ap.add_argument("--expected-n-tot", type=int, default=None, help="Optional expected N_tot (default: read manifest N_tot > 0 and assert LB == N_tot + 1)")
    ap.add_argument("--out-report", type=Path, default=None)
    args = ap.parse_args()

    t0 = time.perf_counter()
    report = {
        "schema": "erdos203.wave7.noncube_hardened_verifier_report.v1",
        "status": "FAIL",
        "manifest": str(args.manifest),
        "deps_root": str(args.deps_root),
        "errors": [],
        "start": args.start,
        "end": args.end,
        "brute_top_k": args.brute_top_k,
        "check_deps_sha256": True,
        "per_phase": [],
        "brute_checks": [],
    }

    def finalize_and_exit(code: int):
        report["elapsed_s"] = round(time.perf_counter() - t0, 3)
        if args.out_report is not None:
            args.out_report.parent.mkdir(parents=True, exist_ok=True)
            args.out_report.write_text(json.dumps(report, indent=2) + "\n")
        if code != 0:
            for e in report["errors"]:
                print(f"FAIL: {e}", file=sys.stderr)
        sys.exit(code)

    try:
        deps = resolve_deps(args.deps_root)
        raw, data = load_json_strict(args.manifest)
        report["manifest_sha256"] = hashlib.sha256(raw).hexdigest()

        # Validate top-level metadata strictly
        if not isinstance(data, dict):
            raise VerificationError("Manifest root must be a JSON object")
        global N_TOT_EXPECTED
        n_tot_man = data.get("N_tot")
        if not (is_strict_int(n_tot_man) and n_tot_man > 0):
            raise VerificationError(f"Manifest N_tot={n_tot_man!r} must be a positive integer")
        N_TOT_EXPECTED = args.expected_n_tot if args.expected_n_tot is not None else n_tot_man
        for field, expected in [("N_tot", N_TOT_EXPECTED), ("LB", N_TOT_EXPECTED + 1), ("S", S), ("S2", S2)]:
            if field not in data or not is_strict_int(data[field]) or data[field] != expected:
                raise VerificationError(f"Manifest {field}={data.get(field)!r} != expected {expected}")

        k_range = data.get("k_range_direct")
        if k_range != [0, K_COUNT_EXPECTED - 1]:
            raise VerificationError(f"Manifest k_range={k_range!r} != [0, {K_COUNT_EXPECTED - 1}]")

        entries = data.get("entries")
        if not isinstance(entries, list) or len(entries) == 0:
            raise VerificationError("Manifest entries must be a nonempty list")

        fb = load_frontier_base(deps)
        is_full_run = args.start == 0 and (args.end is None or args.end >= len(entries))
        # Every shard must bind the full canonical manifest.
        if len(entries) != 576:
            raise VerificationError(f"Full manifest completeness check failed: got {len(entries)} entries, expected 576")
        canonical_keys = list(product([list(r) for r in fb.orbit_reps(False)], range(12)))
        got_keys = [(list(e["rep"]), int(e["t37"])) for e in entries]
        if len({(tuple(r), t) for r, t in got_keys}) != 576:
            raise VerificationError("Duplicate canonical (rep, t37) keys in manifest")
        if got_keys != canonical_keys:
            raise VerificationError("Canonical 576-key sequence mismatch vs product(orbit_reps(False), range(12))")
        idxs = [e["idx"] for e in entries]
        if not all(is_strict_int(i) for i in idxs):
            raise VerificationError("Phase indices must be strict integers")
        if idxs != list(range(576)):
            raise VerificationError("Manifest idx sequence is not exactly 0..575")
        report["canonical_576_check"] = "PASS"

        slice_end = len(entries) if args.end is None else args.end
        if slice_end > len(entries):
            raise VerificationError(f"Slice end {slice_end} exceeds manifest length {len(entries)}")
        if args.start < 0 or args.start >= slice_end:
            raise VerificationError(f"Invalid slice range [{args.start}, {slice_end})")
        selected = entries[args.start:slice_end]

        ctx = build_pricing_context(fb, deps, K_COUNT_EXPECTED)

        results = []
        failed_phases = []
        discrepant_phases = []
        for entry in selected:
            res = verify_entry(entry, fb, ctx)
            prefs_cache = res.pop("_prefs_cache", None)
            results.append(res)
            if res["fail_ks"] or res["n_pass_k"] != K_COUNT_EXPECTED:
                failed_phases.append((res["idx"], res["fail_ks"]))
            if res["discrepancies"]:
                discrepant_phases.append((res["idx"], res["discrepancies"]))

        report["phases_checked"] = len(results)
        report["cases_checked"] = len(results) * K_COUNT_EXPECTED
        report["cases_pass"] = sum(r["n_pass_k"] for r in results)
        report["per_phase"] = results

        if failed_phases:
            for idx, fks in failed_phases:
                report["errors"].append(f"Phase idx={idx} failed strict < 10^18 check at k={fks[:3]}")
        if discrepant_phases:
            for idx, ds in discrepant_phases:
                report["errors"].append(f"Phase idx={idx} claimed!=recomputed: {'; '.join(ds)}")

        # Check top-level claimed worst_num_1e18 / worst_num if full run
        worst_res = max(results, key=lambda r: r["worst_num"])
        report["global_worst"] = {
            "idx": worst_res["idx"],
            "rep": worst_res["rep"],
            "t37": worst_res["t37"],
            "mode": worst_res["mode"],
            "worst_k": worst_res["worst_k"],
            "worst_num": worst_res["worst_num"],
            "worst_split": worst_res["worst_split"],
            "margin": worst_res["margin"],
        }
        if is_full_run:
            for top_k in ("worst_num", "worst_num_1e18"):
                if top_k in data and data[top_k] != worst_res["worst_num"]:
                    report["errors"].append(
                        f"Top-level {top_k} claimed={data[top_k]} != recomputed={worst_res['worst_num']}"
                    )

        # Brute-force O(N^2) parity on top-K worst phases (clipped A/B score, value comparison)
        bf_k = min(max(0, args.brute_top_k), len(results))
        top_worst = sorted(results, key=lambda r: r["worst_num"], reverse=True)[:bf_k]
        entry_by_idx = {e["idx"]: e for e in selected}
        for r in top_worst:
            e = entry_by_idx[r["idx"]]
            uniq, totals, d, raw_hists = compute_phase_hists_int64(
                e["rep"], e["t37"], e["slice_modulus"], e["k0_inv"], fb, ctx
            )
            max_num, denom_global = compute_max_num(raw_hists, totals, e["integer_weights"])
            k = r["worst_k"]
            N_b = N_TOT_EXPECTED - k
            A_pref = build_pref_for_group(0, k, max_num, denom_global, ctx)
            C_pref = build_pref_for_group(2, k, max_num, denom_global, ctx)
            B_pref = ctx["b_pref_by_k"][k]
            bf_val, bf_sp = brute_force_max_split(A_pref, B_pref, C_pref, N_b, S)
            ok = (bf_val == r["worst_num"]) and (bf_val < S2)
            report["brute_checks"].append({
                "idx": r["idx"],
                "k": k,
                "linear_val": r["worst_num"],
                "bf_val": int(bf_val),
                "bf_split": bf_sp,
                "match": ok,
            })
            if not ok:
                report["errors"].append(
                    f"Brute-force mismatch/fail on idx={r['idx']}, k={k}: bf={bf_val} vs linear={r['worst_num']}"
                )

        if report["errors"]:
            report["status"] = "FAIL"
            finalize_and_exit(1)

        report["status"] = "PASS"
        print(
            f"PASS [{args.start}:{slice_end}] phases={len(results)} cases={len(results)*K_COUNT_EXPECTED} "
            f"worst={worst_res['worst_num']}/{S2} (idx={worst_res['idx']}, k={worst_res['worst_k']}, "
            f"split={worst_res['worst_split']}) bf_top_k={bf_k}/{bf_k} "
            f"canonical_576={report['canonical_576_check']} deps_sha256=True"
        )
        finalize_and_exit(0)
    except VerificationError as exc:
        report["errors"].append(str(exc))
        finalize_and_exit(1)
    except Exception as exc:
        report["errors"].append(f"Unhandled exception: {type(exc).__name__}: {exc}")
        finalize_and_exit(1)


if __name__ == "__main__":
    main()
