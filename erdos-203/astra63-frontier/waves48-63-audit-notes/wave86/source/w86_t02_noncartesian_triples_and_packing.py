#!/usr/bin/env python3
"""W86-D2 Track T02: Non-Cartesian full-pair triples and exact bitmask DP packing.

Strict AST 0/0/0: 0 float literals, 0 assert, 0 ast.Div, 0 CRLF/CR.
Known-only screen (p <= 22,000,000): NOT a full exclusion proof without full GCD + residuals.
"""
import argparse
import hashlib
import itertools
import json
import math
import subprocess
import tempfile
import time
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

EXPECTED_CENSUS_SHA256 = "fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d"
COUNCIL_PROMOTED = {10339560, 10173240, 10852380, 10137600}


def need(cond, msg):
    if not cond:
        raise ValueError(msg)


@lru_cache(None)
def prime_factors_unique(n):
    out = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        out.append(n)
    return tuple(out)


@lru_cache(None)
def factor_dict(n):
    out = {}
    d = 2
    while d * d <= n:
        if n % d == 0:
            k = 0
            while n % d == 0:
                n //= d
                k += 1
            out[d] = k
        d += 1
    if n > 1:
        out[n] = 1
    return out


def isprime(n):
    return n >= 2 and all(n % d != 0 for d in range(2, math.isqrt(n) + 1))


@lru_cache(None)
def joint_order(p):
    need(isprime(p), "composite prime candidate")
    vals = []
    for base in (2, 3):
        d = p - 1
        for f in prime_factors_unique(d):
            while d % f == 0 and pow(base, d // f, p) == 1:
                d //= f
        vals.append(d)
    return math.lcm(*vals)


@lru_cache(None)
def character_mod_ell(p, e, ell):
    """Nonzero coordinates (x, y) in F_ell^2 of (2^(e/ell), 3^(e/ell)) in order-ell subgroup."""
    a = pow(2, e // ell, p)
    b = pow(3, e // ell, p)
    t = a if a != 1 else b
    need(t != 1 and pow(t, ell, p) == 1, "nonprimitive order-ell element")
    cur = 1
    x = None
    y = None
    for i in range(ell):
        if cur == a:
            x = i
        if cur == b:
            y = i
        if x is not None and y is not None:
            break
        cur = (cur * t) % p
    need(x is not None and y is not None, "character coordinates missing")
    return x, y


@lru_cache(None)
def full_pair(p, e, q, f):
    """True iff Z^2 -> H_p x H_q is surjective (n_pq = e*f)."""
    g = math.gcd(e, f)
    if g == 1:
        return True
    for ell in prime_factors_unique(g):
        a, b = character_mod_ell(p, e, ell)
        c, d = character_mod_ell(q, f, ell)
        if (a * d - b * c) % ell == 0:
            return False
    return True


def exact_full_pair_triple_image_size(p1, e1, p2, e2, p3, e3):
    """Exact simultaneous image size n_ijk = |G_ijk| via ell-primary finite Abelian lattice/SNF.

    Requires all three pairs to be full Cartesian.
    On each ell-primary component Z/ell^{v1} x Z/ell^{v2} x Z/ell^{v3} with v1 >= v2 >= v3:
      - Pair (1, 2) surjects onto Z/ell^{v1} x Z/ell^{v2}, so its kernel is annihilated mod ell^{v3}
        since v2 >= v3. Therefore the image order on the ell-primary component is exactly ell^{v1 + v2}.
    Cross-checked directly against the primary-valuation product (e1*e2*e3) // gcd(e1,e2,e3)
    and verified by full torus + all-offset brute-force enumeration in selftests.
    """
    need(full_pair(p1, e1, p2, e2), "pair (1,2) not full Cartesian")
    need(full_pair(p1, e1, p3, e3), "pair (1,3) not full Cartesian")
    need(full_pair(p2, e2, p3, e3), "pair (2,3) not full Cartesian")

    f1 = factor_dict(e1)
    f2 = factor_dict(e2)
    f3 = factor_dict(e3)
    all_ells = set(f1) | set(f2) | set(f3)
    img_size = 1
    for ell in sorted(all_ells):
        vs = sorted((f1.get(ell, 0), f2.get(ell, 0), f3.get(ell, 0)), reverse=True)
        img_size *= ell ** (vs[0] + vs[1])

    formula_size = (e1 * e2 * e3) // math.gcd(e1, e2, e3)
    need(img_size == formula_size, "SNF image size mismatch with triple formula")
    return img_size


@lru_cache(None)
def block_is_full_cartesian(items):
    """Exact criterion for Z^2 -> prod_{p in items} H_p to be surjective."""
    rows = defaultdict(list)
    for p, e in items:
        for ell in prime_factors_unique(e):
            rows[ell].append(character_mod_ell(p, e, ell))
    for ell, lst in rows.items():
        if len(lst) > 2:
            return False
        if len(lst) == 2:
            (a, b), (c, d) = lst
            if (a * d - b * c) % ell == 0:
                return False
    return True


def cartesian_saving(items):
    """Exact saving for full Cartesian block: sum(1/e_p) - (1 - prod(1 - 1/e_p))."""
    return sum((F(1, e) for _, e in items), F(0)) - F(1) + math.prod(F(e - 1, e) for _, e in items)


def triple_ie_saving(e1, e2, e3, n_ijk):
    """Offset-uniform inclusion-exclusion saving for full-pair triple."""
    return F(1, e1 * e2) + F(1, e1 * e3) + F(1, e2 * e3) - F(1, n_ijk)


def triple_ie_union_ub(e1, e2, e3, n_ijk):
    """Offset-uniform inclusion-exclusion upper bound on union density."""
    return F(1, e1) + F(1, e2) + F(1, e3) - triple_ie_saving(e1, e2, e3, n_ijk)


def brute_force_triple_all_offsets(ps):
    """Complete enumeration of (Z/LZ)^2 and every target tuple in H_1 x H_2 x H_3."""
    es = tuple(joint_order(p) for p in ps)
    L = math.lcm(*es)
    p2 = [[pow(2, x, p) for x in range(L)] for p in ps]
    p3 = [[pow(3, y, p) for y in range(L)] for p in ps]
    # Subgroup elements for each prime
    subs = [sorted({(p2[i][x] * p3[i][y]) % ps[i] for x in range(L) for y in range(L)}) for i in range(3)]
    for i in range(3):
        need(len(subs[i]) == es[i], "subgroup order mismatch in brute force")

    # Map each prime's value to bitmask index over torus points (or count directly by image G_ijk)
    # Using the simultaneous image G_ijk with equal fibers is exact and fast:
    image = set()
    for x in range(L):
        row0 = p2[0][x]
        row1 = p2[1][x]
        row2 = p2[2][x]
        for y in range(L):
            image.add(((row0 * p3[0][y]) % ps[0], (row1 * p3[1][y]) % ps[1], (row2 * p3[2][y]) % ps[2]))
    n_img = len(image)

    # Verify pairwise projections are surjective onto subs[a] x subs[b]
    for a, b in ((0, 1), (0, 2), (1, 2)):
        pair_img = {(t[a], t[b]) for t in image}
        need(len(pair_img) == es[a] * es[b], "pair projection not surjective in selftest")

    # Complete enumeration of all target tuples (t0, t1, t2) in H_0 x H_1 x H_2
    # Since image is a subgroup of H_0 x H_1 x H_2 with equal fibers, the union size on
    # (Z/LZ)^2 normalized by L^2 equals |{g in image : g[0]==t0 or g[1]==t1 or g[2]==t2}| / |image|.
    img_list = list(image)
    max_union_cnt = 0
    for t0 in subs[0]:
        hit0 = [g for g in img_list if g[0] == t0]
        c0 = len(hit0)
        for t1 in subs[1]:
            c01 = sum(1 for g in hit0 if g[1] == t1)
            hit1 = sum(1 for g in img_list if g[1] == t1)
            for t2 in subs[2]:
                c2 = sum(1 for g in img_list if g[2] == t2)
                c02 = sum(1 for g in hit0 if g[2] == t2)
                c12 = sum(1 for g in img_list if g[1] == t1 and g[2] == t2)
                c012 = sum(1 for g in hit0 if g[1] == t1 and g[2] == t2)
                u = c0 + hit1 + c2 - c01 - c02 - c12 + c012
                if u > max_union_cnt:
                    max_union_cnt = u

    max_union = F(max_union_cnt, n_img)
    additive = F(1, es[0]) + F(1, es[1]) + F(1, es[2])
    min_saving = additive - max_union
    return es, L, n_img, max_union, min_saving


def selftest_triples():
    """Verify formula against complete torus + all-offset enumeration on 4 small triples."""
    test_triples = [
        (5, 7, 11),   # e=(4,6,10), non-Cartesian full-pair, g3=2, n=120 vs 240, union 53/120, saving 3/40
        (5, 7, 13),   # e=(4,6,12), non-Cartesian full-pair, g3=2, n=144 vs 288
        (5, 13, 17),  # e=(4,12,16), non-Cartesian full-pair, g3=4, n=192 vs 768
        (5, 7, 23),   # e=(4,6,11), Cartesian full-pair, g3=1, n=264 vs 264
    ]
    rows = []
    for ps in test_triples:
        es, L, bf_n, bf_union, bf_saving = brute_force_triple_all_offsets(ps)
        snf_n = exact_full_pair_triple_image_size(ps[0], es[0], ps[1], es[1], ps[2], es[2])
        form_union = triple_ie_union_ub(es[0], es[1], es[2], snf_n)
        form_saving = triple_ie_saving(es[0], es[1], es[2], snf_n)
        prod_e = es[0] * es[1] * es[2]
        need(bf_n == snf_n, f"image size mismatch for {ps}")
        need(bf_union == form_union, f"max union mismatch for {ps}: {bf_union} vs {form_union}")
        need(bf_saving == form_saving, f"saving mismatch for {ps}: {bf_saving} vs {form_saving}")
        is_cart = block_is_full_cartesian(tuple(zip(ps, es)))
        need(is_cart == (snf_n == prod_e), f"cartesian flag mismatch for {ps}")
        if ps == (5, 7, 11):
            need(es == (4, 6, 10), "order mismatch for (5,7,11)")
            need(snf_n == 120 and prod_e == 240, "n_ijk mismatch for (5,7,11)")
            need(bf_union == F(53, 120) and bf_saving == F(3, 40), "exact values mismatch for (5,7,11)")
        rows.append({
            "primes": list(ps),
            "orders": list(es),
            "torus_L": L,
            "is_full_cartesian": is_cart,
            "product_e": prod_e,
            "image_size_n": snf_n,
            "brute_force_max_union": str(bf_union),
            "formula_union_ub": str(form_union),
            "brute_force_min_saving": str(bf_saving),
            "formula_saving": str(form_saving),
        })
    return rows


def load_census_and_baselines(repo):
    base = repo.joinpath("erdos-203/astra63-frontier/waves48-63-audit-notes")
    shards = {}
    for s in (17, 18, 19):
        p = base.joinpath(f"wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs/s{s}_ge100.txt")
        for x in p.read_text().split():
            L = int(x)
            need(L not in shards, "duplicate L")
            shards[L] = s
    need(len(shards) == 557, "expected 557 public GE100 targets")

    with tempfile.TemporaryDirectory() as td:
        exe = Path(td).joinpath("census")
        cpp = base.joinpath("wave84/review/ge100/ge100_census.cpp")
        subprocess.run(["g++", "-O2", "-std=c++17", str(cpp), "-o", str(exe)], check=True)
        data = subprocess.check_output([str(exe), "22000000", *map(str, sorted(shards))])
    digest = hashlib.sha256(data).hexdigest()
    need(digest == EXPECTED_CENSUS_SHA256, f"census sha256 mismatch: {digest}")

    rows = defaultdict(dict)
    for ln in data.splitlines():
        L, p, e = map(int, ln.split())
        need(p not in rows[L] and L % e == 0, "invalid census record")
        rows[L][p] = e
    occ = sum(len(v) for v in rows.values())
    need(occ == 49240, f"expected 49240 occurrences, got {occ}")

    w84 = json.loads(base.joinpath("wave84/review/ge100/independent.json").read_text())
    w85 = json.loads(base.joinpath("wave85/review/ge100/independent.json").read_text())
    prior25 = {r["L"] for r in w84["certified_rows"]} | {r["L"] for r in w84["promoted"]}
    w85_t01 = {r["L"] for r in w85["rows"]}
    need(len(prior25) == 25, "expected 25 prior W82-W84 exclusions")
    need(len(w85_t01) == 10, "expected 10 W85 T01 exclusions")
    baseline39 = prior25 | w85_t01 | COUNCIL_PROMOTED
    need(len(baseline39) == 39 and baseline39 <= set(shards), "expected 39 distinct baseline exclusions")

    return rows, shards, baseline39, digest, occ


def build_blocks(top, include_noncart_triples=False):
    n = len(top)
    blocks = []
    # Cache pairwise fullness on top-16
    pair_ok = [[False] * n for _ in range(n)]
    for i, j in itertools.combinations(range(n), 2):
        if full_pair(top[i][0], top[i][1], top[j][0], top[j][1]):
            pair_ok[i][j] = True
            pair_ok[j][i] = True
            e1, e2 = top[i][1], top[j][1]
            blocks.append(((1 << i) | (1 << j), F(1, e1 * e2), (i, j), "pair", e1 * e2))

    # Triples
    cart_triple_count = 0
    noncart_triple_count = 0
    for i, j, k in itertools.combinations(range(n), 3):
        if not (pair_ok[i][j] and pair_ok[i][k] and pair_ok[j][k]):
            continue
        p1, e1 = top[i]
        p2, e2 = top[j]
        p3, e3 = top[k]
        g3 = math.gcd(e1, e2, e3)
        mask = (1 << i) | (1 << j) | (1 << k)
        if g3 == 1:
            s = cartesian_saving((top[i], top[j], top[k]))
            blocks.append((mask, s, (i, j, k), "cart_triple", e1 * e2 * e3))
            cart_triple_count += 1
        elif include_noncart_triples:
            n_ijk = (e1 * e2 * e3) // g3
            s = triple_ie_saving(e1, e2, e3, n_ijk)
            if s > 0:
                blocks.append((mask, s, (i, j, k), "noncart_fullpair_triple", n_ijk))
                noncart_triple_count += 1

    # Full Cartesian quads
    quad_count = 0
    for i, j, k, l in itertools.combinations(range(n), 4):
        if not (
            pair_ok[i][j]
            and pair_ok[i][k]
            and pair_ok[i][l]
            and pair_ok[j][k]
            and pair_ok[j][l]
            and pair_ok[k][l]
        ):
            continue
        if (
            math.gcd(top[i][1], top[j][1], top[k][1]) == 1
            and math.gcd(top[i][1], top[j][1], top[l][1]) == 1
            and math.gcd(top[i][1], top[k][1], top[l][1]) == 1
            and math.gcd(top[j][1], top[k][1], top[l][1]) == 1
        ):
            s = cartesian_saving((top[i], top[j], top[k], top[l]))
            mask = (1 << i) | (1 << j) | (1 << k) | (1 << l)
            prod_e = top[i][1] * top[j][1] * top[k][1] * top[l][1]
            blocks.append((mask, s, (i, j, k, l), "cart_quad", prod_e))
            quad_count += 1

    return blocks, cart_triple_count, noncart_triple_count, quad_count


def greedy_pairs(top):
    n = len(top)
    edges = []
    for i, j in itertools.combinations(range(n), 2):
        if full_pair(top[i][0], top[i][1], top[j][0], top[j][1]):
            edges.append((F(1, top[i][1] * top[j][1]), i, j))
    edges.sort(key=lambda x: (-x[0], x[1], x[2]))
    used = 0
    total = F(0)
    for w, i, j in edges:
        m = (1 << i) | (1 << j)
        if not (used & m):
            used |= m
            total += w
    return total


def exact_pack(top, blocks):
    """Exact integer bitmask DP hypergraph packing on top-16."""
    if not blocks:
        return F(0), []
    # Deduplicate by mask keeping max saving
    best_by_mask = {}
    for m, w, ids, kind, img_n in blocks:
        if m not in best_by_mask or w > best_by_mask[m][0]:
            best_by_mask[m] = (w, ids, kind, img_n)

    scale = math.lcm(*(w.denominator for w, _, _, _ in best_by_mask.values()))
    by_first = [[] for _ in top]
    for m, (w, ids, kind, img_n) in best_by_mask.items():
        by_first[ids[0]].append((m, int(w * scale), ids, kind, img_n, w))

    # Sort each bucket descending by weight for better pruning/cache locality
    for lst in by_first:
        lst.sort(key=lambda x: (-x[1], x[0]))

    memo = {0: 0}
    pick = {}

    def rec(mask):
        val = memo.get(mask)
        if val is not None:
            return val
        b = mask & -mask
        i = b.bit_length() - 1
        rem = mask ^ b
        best = rec(rem)
        chosen = 0
        for gm, wi, _, _, _, _ in by_first[i]:
            if (mask & gm) == gm:
                cand = wi + rec(mask ^ gm)
                if cand > best:
                    best = cand
                    chosen = gm
        memo[mask] = best
        pick[mask] = chosen
        return best

    full_mask = (1 << len(top)) - 1
    total = F(rec(full_mask), scale)
    witness = []
    cur = full_mask
    while cur:
        m = pick[cur]
        if m:
            w, ids, kind, img_n = best_by_mask[m]
            witness.append({
                "kind": kind,
                "primes": [top[i][0] for i in ids],
                "orders": [top[i][1] for i in ids],
                "image_size_n": img_n,
                "saving": str(w),
            })
            cur ^= m
        else:
            cur ^= cur & -cur
    return total, witness


def main():
    t0 = time.monotonic()
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    selftest_rows = selftest_triples()
    rows, shards, baseline39, census_sha, census_occ = load_census_and_baselines(args.repo)
    open_targets = sorted(set(shards) - baseline39)
    need(len(open_targets) == 518, f"expected 518 open targets, got {len(open_targets)}")

    greedy_pos = 0
    hard_targets = []
    for L in open_targets:
        top = sorted(rows[L].items(), key=lambda x: (x[1], x[0]))[:16]
        M = sum((F(1, e) for e in rows[L].values()), F(0))
        if M - greedy_pairs(top) < 1:
            greedy_pos += 1
        else:
            hard_targets.append((L, top, M))

    cart_screens = []
    enh_screens = []
    cart_map = {}
    enh_map = {}
    improved_targets = []
    totals = {
        "cart_triples": 0,
        "noncart_fullpair_triples": 0,
        "cart_quads": 0,
        "targets_with_noncart_triples": 0,
    }

    for L, top, M in hard_targets:
        blocks_c, n_ct, _, n_q = build_blocks(top, include_noncart_triples=False)
        blocks_e, _, n_nc, _ = build_blocks(top, include_noncart_triples=True)
        totals["cart_triples"] += n_ct
        totals["noncart_fullpair_triples"] += n_nc
        totals["cart_quads"] += n_q
        if n_nc > 0:
            totals["targets_with_noncart_triples"] += 1

        sav_c, wit_c = exact_pack(top, blocks_c)
        net_c = M - sav_c
        cart_map[L] = (M, sav_c, net_c, wit_c)
        if net_c < 1:
            cart_screens.append({
                "L": L,
                "shard": shards[L],
                "mass": str(M),
                "saving": str(sav_c),
                "net": str(net_c),
                "margin": str(F(1) - net_c),
            })

        if n_nc > 0:
            sav_e, wit_e = exact_pack(top, blocks_e)
        else:
            sav_e, wit_e = sav_c, wit_c
        net_e = M - sav_e
        enh_map[L] = (M, sav_e, net_e, wit_e)
        if net_e < 1:
            enh_screens.append({
                "L": L,
                "shard": shards[L],
                "mass": str(M),
                "saving": str(sav_e),
                "net": str(net_e),
                "margin": str(F(1) - net_e),
                "witness_blocks": wit_e,
            })

        if sav_e > sav_c:
            gain = sav_e - sav_c
            improved_targets.append({
                "L": L,
                "shard": shards[L],
                "mass": str(M),
                "cart_saving": str(sav_c),
                "enh_saving": str(sav_e),
                "gain": str(gain),
                "cart_net": str(net_c),
                "enh_net": str(net_e),
                "flipped_by_noncart": bool(net_c >= 1 and net_e < 1),
                "witness_blocks": wit_e,
            })

    cart_set = {r["L"] for r in cart_screens}
    enh_set = {r["L"] for r in enh_screens}
    need(cart_set <= enh_set, "enhanced packing lost a Cartesian screen")
    new_flips_ids = sorted(enh_set - cart_set)
    new_flips = [r for r in enh_screens if r["L"] in set(new_flips_ids)]
    new_flips.sort(key=lambda r: (-F(r["margin"]), r["L"]))

    improved_targets.sort(key=lambda r: (-F(r["gain"]), r["L"]))
    top10_gains = improved_targets[:10]

    # Verify witness blocks for every newly flipped target
    for rec in new_flips:
        L = rec["L"]
        used = set()
        sav_chk = F(0)
        for b in rec["witness_blocks"]:
            ps = b["primes"]
            es = b["orders"]
            need(len(ps) == len(es) and len(set(ps)) == len(ps), "bad witness shape")
            need(not (used & set(ps)), "overlapping witness blocks")
            need(all(rows[L][p] == e for p, e in zip(ps, es)), "order mismatch in witness")
            if b["kind"] == "pair":
                need(full_pair(ps[0], es[0], ps[1], es[1]), "pair not full")
                s_exp = F(1, es[0] * es[1])
            elif b["kind"] == "cart_triple":
                need(block_is_full_cartesian(tuple(zip(ps, es))), "cart triple invalid")
                s_exp = cartesian_saving(tuple(zip(ps, es)))
            elif b["kind"] == "noncart_fullpair_triple":
                n_ijk = exact_full_pair_triple_image_size(ps[0], es[0], ps[1], es[1], ps[2], es[2])
                need(n_ijk == b["image_size_n"], "image size mismatch in witness")
                s_exp = triple_ie_saving(es[0], es[1], es[2], n_ijk)
            elif b["kind"] == "cart_quad":
                need(block_is_full_cartesian(tuple(zip(ps, es))), "cart quad invalid")
                s_exp = cartesian_saving(tuple(zip(ps, es)))
            else:
                raise ValueError(f"unknown block kind: {b['kind']}")
            need(s_exp == F(b["saving"]), "witness saving mismatch")
            used.update(ps)
            sav_chk += s_exp
        M_chk = sum((F(1, e) for e in rows[L].values()), F(0))
        need(M_chk - sav_chk == F(rec["net"]) and F(rec["net"]) < 1, "witness net check failed")

    need(len(cart_screens) == 98, f"expected 98 remaining Cartesian screens, got {len(cart_screens)}")

    elapsed_ms = int((time.monotonic() - t0) * 1000)
    out = {
        "status": "PASS",
        "track": "T02",
        "scope": "known-only screens (p <= 22,000,000); NOT full exclusions without full GMP GCD and certified residual bins",
        "elapsed_ms": elapsed_ms,
        "checks": {
            "selftest_triples": {
                "count": len(selftest_rows),
                "rows": selftest_rows,
            },
            "census": {
                "public_ge100_targets": len(shards),
                "cutoff": 22000000,
                "sha256": census_sha,
                "occurrences": census_occ,
                "baseline_certified_exclusions": len(baseline39),
                "open_targets": len(open_targets),
                "greedy_positive_top16": greedy_pos,
                "hard_nonpositive_top16": len(hard_targets),
            },
            "block_counts": totals,
            "cartesian_only_packing": {
                "remaining_known_only_screens": len(cart_screens),
                "expected_from_block_peer_minus_4": 98,
            },
            "enhanced_noncartesian_packing": {
                "total_enhanced_screens": len(enh_screens),
                "new_noncartesian_flips_count": len(new_flips),
                "targets_improved_by_noncartesian_triples": len(improved_targets),
                "new_noncartesian_flips": new_flips,
                "top10_largest_saving_gains": top10_gains,
            },
        },
        "errors": [],
        "skipped": [],
    }
    args.out.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps({
        "status": out["status"],
        "track": out["track"],
        "elapsed_ms": elapsed_ms,
        "cart_screens": len(cart_screens),
        "total_enhanced_screens": len(enh_screens),
        "new_noncartesian_flips_count": len(new_flips),
        "targets_improved_by_noncartesian_triples": len(improved_targets),
    }))


if __name__ == "__main__":
    main()
