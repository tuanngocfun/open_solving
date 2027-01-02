#!/usr/bin/env python3
"""Wave 78 Track 6: Independent Verification of M6 Exact DP Optimality & width-1024 Tail Bounds.

Strict requirements:
- Honors ERDOS_REPO_DIR (defaults to /tmp/repo_w78)
- Fail-closed (explicit checks, non-zero exit on error)
- AST 0/0/0: 0 float literals, 0 assert statements, 0 ast.Div operators
- Emits EXACTLY ONE JSON object line on stdout
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import gcd, isqrt, lcm
from pathlib import Path
import json
import os
import re
import sys
import time


def require(cond, msg, errors):
    if not cond:
        errors.append(str(msg))
        return False
    return True


def prime_factors(n):
    fs = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            fs.append(d)
            while n % d == 0:
                n = n // d
        d += 1
    if n > 1:
        fs.append(n)
    return fs


def is_prime(p):
    if p < 2:
        return False
    if p % 2 == 0:
        return p == 2
    d = 3
    while d * d <= p:
        if p % d == 0:
            return False
        d += 2
    return True


def parity_cap_unfiltered(e, g):
    step = lcm(e, 2)
    n = 0
    v = 1
    while v * (1 + (n + 1) * step) <= g:
        n += 1
        v = v * (1 + n * step)
    if not (v <= g < v * (1 + (n + 1) * step)):
        raise ValueError(f"parity_cap bracket failed for e={e}")
    return n


def exact_prim_and_cap(e):
    g = gcd((1 << e) - 1, 3 ** e - 1)
    for r in prime_factors(e):
        if g == 1:
            break
        sub = gcd(g, gcd((1 << (e // r)) - 1, 3 ** (e // r) - 1))
        while sub > 1:
            g = g // sub
            sub = gcd(g, sub)
    step = lcm(e, 2)
    j = 1
    c = 0
    prod = 1
    while prod * (1 + step * j) <= g:
        cand = 1 + step * j
        if is_prime(cand):
            prod = prod * cand
            c += 1
        j += 1
    if not (prod <= g < prod * (1 + step * j)):
        raise ValueError(f"exact_prim_and_cap bracket failed for e={e}")
    return c, (1 if g > 1 else 0)


def max_cofactor_defects(ks):
    result = {}
    primes = set()
    for k in ks:
        for p in prime_factors(k):
            primes.add(p)
    for r in sorted(primes):
        power = r
        while any(k % (power * r) == 0 for k in ks):
            power = power * r
        ct = sum(1 for k in ks if k % power == 0)
        if ct < r:
            result[str(r)] = [power, ct, r]
    return result


def frac_mass(ks):
    return sum((Fraction(1, k) for k in ks), Fraction(0, 1))


def verify_m6_dp(errors):
    K = 769
    cut = 67
    atoms = (7, 11, 47)
    target = Fraction(12, 1)

    # 1. Independently verify parity capacities at q=13, Q=169, k=59..66
    expected_caps = {59: 0, 60: 8, 61: 0, 62: 0, 63: 0, 64: 2, 65: 0, 66: 3}
    caps = {}
    for k in range(59, 67):
        e = 169 * k
        g = gcd((1 << e) - 1, 3 ** e - 1)
        caps[k] = parity_cap_unfiltered(e, g)
    caps_ok = require(caps == expected_caps, f"M6 caps mismatch: {caps}", errors)

    # 2. Build all 7 nonempty masks of required atoms (7, 11, 47)
    opts = []
    for mask in range(1, 8):
        bs = tuple(1 if (mask & (1 << i)) else 0 for i in range(3))
        d = 1
        for r, b in zip(atoms, bs):
            if b:
                d = lcm(d, r)
        k = ((cut + d - 1) // d) * d
        cost = Fraction(1, cut) - Fraction(1, k)
        opts.append((bs, cost, k))
    masks_ok = require(len(opts) == 7, f"expected 7 nonempty masks, got {len(opts)}", errors)

    # 3. Exact memoized DP over required deficit vectors (r7, r11, r47)
    @lru_cache(None)
    def min_penalty(state):
        if not any(state):
            return Fraction(0, 1), ()
        choices = []
        for bs, cost, k in opts:
            next_state = tuple(max(0, a - b) for a, b in zip(state, bs))
            if next_state == state:
                continue
            rest, path = min_penalty(next_state)
            choices.append((rest + cost, (k,) + path))
        return min(choices)

    # 4. Enumerate ALL 864 low-slot multiplicity choices: 2*2*2*9*3*4 = 864
    best = None
    all_forced = None
    count = 0
    all_within_K = True
    all_mass_identity = True

    for n2, n42, n47, n60, n64, n66 in product(
        range(2), range(2), range(2), range(9), range(3), range(4)
    ):
        low = [2] * n2 + [42] * n42 + [47] * n47 + [60] * n60 + [64] * n64 + [66] * n66
        req = (
            max(0, 7 - n42) if n42 > 0 else 0,
            max(0, 11 - n66) if n66 > 0 else 0,
            max(0, 47 - n47) if n47 > 0 else 0,
        )
        penalty, upgrades = min_penalty(req)
        if len(low) + len(upgrades) > K:
            all_within_K = False
            continue
        ks = low + list(upgrades) + [cut] * (K - len(low) - len(upgrades))
        upper = frac_mass(low) + Fraction(K - len(low), cut) - penalty
        if upper != frac_mass(ks):
            all_mass_identity = False
        rec = (upper, (n2, n42, n47, n60, n64, n66), Counter(ks), max_cofactor_defects(ks))
        if best is None or upper > best[0]:
            best = rec
        if (n2, n42, n47, n60, n64, n66) == (1, 1, 1, 8, 2, 3):
            all_forced = rec
        count += 1

    count_ok = require(count == 864, f"expected 864 low-slot choices, got {count}", errors)
    within_ok = require(all_within_K, "some relaxation exceeded K=769 slots", errors)
    ident_ok = require(all_mass_identity, "mass identity failed on some low choice", errors)

    exp_allow = Fraction(899209, 75040)
    exp_allow_margin = Fraction(1271, 75040)
    exp_allow_witness = {2: 1, 42: 1, 60: 8, 64: 2, 67: 751, 70: 6}

    exp_forced = Fraction(457060349, 38795680)
    exp_forced_margin = Fraction(8487811, 38795680)
    exp_forced_witness = {2: 1, 42: 1, 47: 1, 60: 8, 64: 2, 66: 3, 67: 699, 77: 8, 94: 46}

    allow_ok = (
        best is not None
        and best[0] == exp_allow
        and (target - best[0]) == exp_allow_margin
        and best[0] < target
        and dict(best[2]) == exp_allow_witness
        and best[3] == {}
        and sum(best[2].values()) == K
    )
    require(allow_ok, f"M6 allow-drop mismatch: {best}", errors)

    forced_ok = (
        all_forced is not None
        and all_forced[0] == exp_forced
        and (target - all_forced[0]) == exp_forced_margin
        and all_forced[0] < target
        and dict(all_forced[2]) == exp_forced_witness
        and all_forced[3] == {}
        and sum(all_forced[2].values()) == K
    )
    require(forced_ok, f"M6 forced all-cap mismatch: {all_forced}", errors)

    order_ok = require(
        all_forced is not None and best is not None and all_forced[0] < best[0] < target,
        "M6 ordering forced < allow_drop < 12 failed",
        errors,
    )

    return {
        "caps_ok": caps_ok,
        "masks_ok": masks_ok,
        "count_ok": count_ok,
        "within_K_ok": within_ok,
        "mass_identity_ok": ident_ok,
        "allow_drop_ok": allow_ok,
        "forced_all_cap_ok": forced_ok,
        "order_ok": order_ok,
        "low_choices_checked": count,
        "allow_drop_mass": f"{best[0].numerator}/{best[0].denominator}" if best else "",
        "allow_drop_margin": f"{(target - best[0]).numerator}/{(target - best[0]).denominator}" if best else "",
        "forced_mass": f"{all_forced[0].numerator}/{all_forced[0].denominator}" if all_forced else "",
        "forced_margin": f"{(target - all_forced[0]).numerator}/{(target - all_forced[0]).denominator}" if all_forced else "",
    }


def parse_wide_bounds_log(path):
    # Parses lines like:
    # q 5 width 1024 K 3297 deficit 525.../684... cap 204 primitive>1 189
    pat = re.compile(
        r"^q\s+(\d+)\s+width\s+(\d+)\s+K\s+(\d+)\s+deficit\s+(\d+)/(\d+)\s+cap\s+(\d+)\s+primitive>1\s+(\d+)$"
    )
    out = {}
    for line in path.read_text().splitlines():
        m = pat.match(line.strip())
        if m:
            q = int(m.group(1))
            w = int(m.group(2))
            K = int(m.group(3))
            gap = Fraction(int(m.group(4)), int(m.group(5)))
            cap = int(m.group(6))
            prim = int(m.group(7))
            out[(w, q)] = {"K": K, "gap": gap, "cap": cap, "prim": prim}
    return out


def verify_w1024(repo_dir, errors):
    tail_dir = repo_dir.joinpath(
        "erdos-203", "astra63-frontier", "waves48-63-audit-notes", "wave77", "review", "tail"
    )
    tsv_path = tail_dir.joinpath("capacity-1024.tsv")
    orig_path = tail_dir.joinpath("original.log")
    wide_log_path = tail_dir.joinpath("wide-bounds.log")

    require(tsv_path.is_file(), f"missing {tsv_path}", errors)
    require(orig_path.is_file(), f"missing {orig_path}", errors)
    require(wide_log_path.is_file(), f"missing {wide_log_path}", errors)
    if not (tsv_path.is_file() and orig_path.is_file() and wide_log_path.is_file()):
        return {"ok": False}

    qs = (5, 7, 11, 13, 17, 19)
    ts = (13, 18, 25, 59, 42, 41)
    low = {5: [], 7: [], 11: [], 13: [2, 42, 47], 17: [11, 24], 19: []}
    expected_w1024 = {5: 3297, 7: 5431, 11: 9941, 13: 12096, 17: 16559, 19: 18752}

    data = {}
    row_valid = True
    for line in tsv_path.read_text().splitlines():
        parts = line.split()
        if len(parts) != 4:
            row_valid = False
            continue
        q, k, c, nz = (int(x) for x in parts)
        if (q, k) in data or c < 0 or nz not in (0, 1) or (nz == 0 and c != 0):
            row_valid = False
        data[(q, k)] = (c, nz)

    expected_universe = {(q, k) for q, t in zip(qs, ts) for k in range(t, t + 1024)}
    universe_ok = require(
        row_valid and len(data) == 6144 and set(data.keys()) == expected_universe,
        f"capacity-1024.tsv universe invalid: len={len(data)} valid={row_valid}",
        errors,
    )

    orig = json.loads(orig_path.read_text())
    wide_log = parse_wide_bounds_log(wide_log_path)

    w256_ok = True
    w512_ok = True
    w1024_ok = True
    w1024_bounds = {}
    w1024_margins = {}
    w1024_stats = {}

    for w in (256, 512, 1024):
        for q, t in zip(qs, ts):
            caps = [data[(q, k)][0] for k in range(t, t + w)]
            prims = [data[(q, k)][1] for k in range(t, t + w)]
            weights = low[q] + [k for k, c in enumerate(caps, t) for _ in range(c)]
            s = sum((Fraction(1, k) for k in weights), Fraction(0, 1))
            T = Fraction(q - 1, 1)
            if not (s < T):
                errors.append(f"finite slots sufficient at q={q} w={w}")
                if w == 256:
                    w256_ok = False
                elif w == 512:
                    w512_ok = False
                else:
                    w1024_ok = False
                continue
            r = (T - s) * (t + w)
            n = (r.numerator + r.denominator - 1) // r.denominator
            K = len(weights) + n
            gap = T - s - Fraction(n - 1, t + w)
            strict_ok = Fraction(0, 1) < gap <= Fraction(1, t + w)
            cap_sum = sum(caps)
            prim_sum = sum(prims)

            if w <= 512:
                match_orig = (
                    K == orig[f"w{w}_gp_prime_bounds"][str(q)]
                    and gap == Fraction(orig[f"w{w}_gp_prime_margins"][str(q)])
                    and cap_sum == orig["w512_stats"][str(q)][f"total_cap_{w}"]
                    and prim_sum == orig["w512_stats"][str(q)][f"prim_gt1_{w}"]
                )
                wl = wide_log.get((w, q))
                match_wl = (
                    wl is not None
                    and K == wl["K"]
                    and gap == wl["gap"]
                    and cap_sum == wl["cap"]
                    and prim_sum == wl["prim"]
                )
                if not (strict_ok and match_orig and match_wl):
                    if w == 256:
                        w256_ok = False
                    else:
                        w512_ok = False
                    errors.append(f"w{w} mismatch at q={q}")
            else:
                wl = wide_log.get((w, q))
                match_wl = (
                    wl is not None
                    and K == wl["K"]
                    and K == expected_w1024[q]
                    and gap == wl["gap"]
                    and cap_sum == wl["cap"]
                    and prim_sum == wl["prim"]
                )
                if not (strict_ok and match_wl):
                    w1024_ok = False
                    errors.append(f"w1024 mismatch at q={q}")
                w1024_bounds[str(q)] = K
                w1024_margins[str(q)] = f"{gap.numerator}/{gap.denominator}"
                w1024_stats[str(q)] = {"cap": cap_sum, "prim_gt1": prim_sum}

    # Direct exact arithmetic spot-check of boundary / positive-capacity rows in capacity-1024.tsv
    # Check small-e boundary rows directly via exact full-power GCD (fast, < 5s)
    spot_pairs = []
    for q, t in ((5, 13), (7, 18), (11, 25)):
        # first 3 rows from t
        for k in range(t, t + 3):
            spot_pairs.append((q, k))
    # First positive-capacity row for each q where e <= 25000
    for q, t in zip(qs, ts):
        for k in range(t, t + 1024):
            if data[(q, k)][0] > 0:
                if q * q * k <= 25000:
                    spot_pairs.append((q, k))
                break
    # Deduplicate preserving order
    seen = set()
    unique_spots = []
    for pair in spot_pairs:
        if pair not in seen:
            seen.add(pair)
            unique_spots.append(pair)

    spot_ok = True
    spot_checked = 0
    for q, k in unique_spots:
        e = q * q * k
        c, nz = exact_prim_and_cap(e)
        if (c, nz) != data[(q, k)]:
            spot_ok = False
            errors.append(f"spot mismatch q={q} k={k}: got {(c, nz)} vs tsv {data[(q, k)]}")
        spot_checked += 1

    require(spot_ok and spot_checked > 0, f"spot check failed ({spot_checked} checked)", errors)

    return {
        "row_universe_ok": universe_ok,
        "w256_match_ok": w256_ok,
        "w512_match_ok": w512_ok,
        "w1024_match_ok": w1024_ok,
        "boundary_spot_ok": spot_ok,
        "boundary_spot_count": spot_checked,
        "rows_verified": len(data),
        "w1024_bounds": w1024_bounds,
        "w1024_margins": w1024_margins,
        "w1024_stats": w1024_stats,
    }


def main():
    t0 = time.monotonic_ns()
    errors = []
    repo_dir = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w78"))

    m6 = verify_m6_dp(errors)
    w1024 = verify_w1024(repo_dir, errors)

    checks = {
        "m6_parity_caps_exact": m6.get("caps_ok", False),
        "m6_dp_all_864_low_choices": m6.get("count_ok", False),
        "m6_dp_7_nonempty_masks": m6.get("masks_ok", False),
        "m6_dp_within_K769": m6.get("within_K_ok", False),
        "m6_dp_mass_identity": m6.get("mass_identity_ok", False),
        "m6_allow_drop_899209_75040_lt_12": m6.get("allow_drop_ok", False),
        "m6_forced_all_cap_457060349_38795680": m6.get("forced_all_cap_ok", False),
        "m6_margin_ordering": m6.get("order_ok", False),
        "w1024_row_universe_6144": w1024.get("row_universe_ok", False),
        "w1024_reproduces_w256_exact": w1024.get("w256_match_ok", False),
        "w1024_reproduces_w512_exact": w1024.get("w512_match_ok", False),
        "w1024_bounds_and_margins_exact": w1024.get("w1024_match_ok", False),
        "w1024_boundary_rows_recomputed_exact": w1024.get("boundary_spot_ok", False),
    }

    all_pass = len(errors) == 0 and all(checks.values())
    elapsed_ms = (time.monotonic_ns() - t0) // 1000000

    out = {
        "track": "T06",
        "status": "PASS" if all_pass else "FAIL",
        "skipped": [],
        "errors": errors,
        "checks": checks,
        "repo_dir": str(repo_dir),
        "elapsed_ms": elapsed_ms,
        "m6_summary": {
            "low_choices_checked": m6.get("low_choices_checked", 0),
            "allow_drop_mass": m6.get("allow_drop_mass", ""),
            "allow_drop_margin": m6.get("allow_drop_margin", ""),
            "forced_mass": m6.get("forced_mass", ""),
            "forced_margin": m6.get("forced_margin", ""),
        },
        "w1024_summary": {
            "rows_verified": w1024.get("rows_verified", 0),
            "boundary_spot_count": w1024.get("boundary_spot_count", 0),
            "bounds": w1024.get("w1024_bounds", {}),
            "margins": w1024.get("w1024_margins", {}),
            "stats": w1024.get("w1024_stats", {}),
        },
    }
    print(json.dumps(out, sort_keys=True))
    sys.exit(0 if all_pass else 1)


if __name__ == "__main__":
    main()
