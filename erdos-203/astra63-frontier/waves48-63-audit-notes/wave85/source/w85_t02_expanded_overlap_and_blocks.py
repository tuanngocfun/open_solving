#!/usr/bin/env python3
"""W85-D2 Track T02: Expanded top-24 overlap matching and disjoint 3/4-prime Cartesian blocks.

Strict AST 0/0/0: 0 float literals, 0 assert, 0 ast.Div, 0 CRLF/CR.
Known-only screen (p <= 22,000,000): NOT a full exclusion proof without full GCD + residuals.
"""
import argparse
import hashlib
import json
import math
import subprocess
import tempfile
import time
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from pathlib import Path

PILOTS = {
    10057320: "1393033849/1470883050",
    10515600: "3578409217/3785616000",
    10932480: "5821937/6149520",
}
BATCH = {
    10467600: "592594357/628056000",
    10608840: "1102163459/1166972400",
    10701900: "9103157881/9631710000",
    10443840: "1303623539/1378586880",
    10632600: "1329163339/1403503200",
    10930920: "1242345677/1311710400",
    10292040: "19307484667/20378239200",
    10455984: "713297141/752830848",
    10260000: "116675009/123120000",
    10167300: "1734600793/1830114000",
}
NEW_W84 = {
    10879920: "17936057/18921600",
    10068480: "429488657/453081600",
    10044000: "19042493/20088000",
    10728900: "45774341/48280050",
    10350000: "706644727/745200000",
    10838880: "61672031/65033280",
    10174500: "86841113/91570500",
    10532160: "59942573/63192960",
    10592400: "120595459/127108800",
    10627200: "37357/39360",
}
PROMOTED = {
    10805760: "1219/2701440",
    10783080: "80909/474455520",
}
EXPECTED_CENSUS_SHA256 = "fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d"


def need(cond, msg):
    if not cond:
        raise ValueError(msg)


def pf(n):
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
    return out


def isprime(n):
    return n >= 2 and all(n % d != 0 for d in range(2, math.isqrt(n) + 1))


@lru_cache(None)
def orders(p):
    need(isprime(p), "composite prime candidate")
    vals = []
    for base in (2, 3):
        d = p - 1
        for f in pf(d):
            while d % f == 0 and pow(base, d // f, p) == 1:
                d //= f
        vals.append(d)
    return math.lcm(*vals)


@lru_cache(None)
def logs(p, e):
    fs = pf(e)
    g = 2
    for x in range(2, p):
        cand = pow(x, (p - 1) // e, p)
        if all(pow(cand, e // f, p) != 1 for f in fs):
            g = cand
            break
    a = 1
    l2 = None
    l3 = None
    for i in range(e):
        if a == 2:
            l2 = i
        if a == 3:
            l3 = i
        if l2 is not None and l3 is not None:
            break
        a = (a * g) % p
    need(l2 is not None and l3 is not None, "discrete log missing")
    need(pow(g, l2, p) == 2 and pow(g, l3, p) == 3, "discrete log mismatch")
    return l2, l3


@lru_cache(None)
def full_product(p, e, q, f):
    if math.gcd(e, f) == 1:
        return True
    a, b = logs(p, e)
    c, d = logs(q, f)
    return math.gcd(a * d - b * c, c * e, a * f, d * e, b * f, e * f) == 1


def block_is_full_cartesian(block):
    """Exact criterion for Z^2 -> prod_{p in block} H_p to be surjective.

    By CRT and Nakayama's lemma on each ell-primary component, a 2-generated
    map into prod Z/e_i is surjective iff for every prime ell:
      - at most 2 orders e_i are divisible by ell (i.e. gcd of every triple is 1),
      - whenever ell divides two orders e_i, e_j, the 2x2 determinant is coprime to ell.
    """
    n = len(block)
    for i, j in combinations(range(n), 2):
        if not full_product(block[i][0], block[i][1], block[j][0], block[j][1]):
            return False
    for i, j, k in combinations(range(n), 3):
        if math.gcd(block[i][1], block[j][1], block[k][1]) != 1:
            return False
    return True


def block_saving(block):
    """Exact saving: sum(1/e_p) - (1 - prod(1 - 1/e_p))."""
    s = F(0)
    prod_miss = F(1)
    for _, e in block:
        inv = F(1, e)
        s += inv
        prod_miss *= F(e - 1, e)
    return s - (F(1) - prod_miss)


def brute_force_image_size(block):
    L = math.lcm(*(e for _, e in block))
    p2 = [[pow(2, x, p) for x in range(L)] for p, _ in block]
    p3 = [[pow(3, y, p) for y in range(L)] for p, _ in block]
    seen = set()
    m = len(block)
    for x in range(L):
        for y in range(L):
            tup = tuple((p2[i][x] * p3[i][y]) % block[i][0] for i in range(m))
            seen.add(tup)
    return len(seen)


def selftest_block_criterion():
    """Verify pairwise+triple-gcd criterion against brute force on small blocks."""
    triples = [
        ((5, orders(5)), (7, orders(7)), (23, orders(23))),
        ((5, orders(5)), (7, orders(7)), (11, orders(11))),
        ((5, orders(5)), (11, orders(11)), (23, orders(23))),
        ((7, orders(7)), (23, orders(23)), (47, orders(47))),
    ]
    checked = []
    for blk in triples:
        crit = block_is_full_cartesian(blk)
        expected_size = math.prod(e for _, e in blk)
        actual_size = brute_force_image_size(blk)
        need(crit == (actual_size == expected_size), "block criterion brute-force mismatch")
        checked.append({
            "primes": [p for p, _ in blk],
            "orders": [e for _, e in blk],
            "criterion_full": crit,
            "actual_image_size": actual_size,
            "cartesian_size": expected_size,
        })
    return checked


def greedy_matching(pe, k=16):
    top = sorted(pe, key=lambda x: (x[1], x[0]))[:k]
    edges = sorted(
        (F(-1, e * f), p, q, e, f)
        for (p, e), (q, f) in combinations(top, 2)
        if full_product(p, e, q, f)
    )
    used = set()
    pairs = []
    charge = F(0)
    for neg, p, q, e, f in edges:
        if p in used or q in used:
            continue
        used.add(p)
        used.add(q)
        charge -= neg
        pairs.append([p, e, q, f])
    return charge, pairs


def exact_max_matching_components(top):
    """Exact max-weight matching on top-k vertices using exact integer LCM weights."""
    n = len(top)
    adj = [[] for _ in range(n)]
    edges = {}
    for i, j in combinations(range(n), 2):
        if full_product(top[i][0], top[i][1], top[j][0], top[j][1]):
            denom = top[i][1] * top[j][1]
            edges[(i, j)] = denom
            adj[i].append(j)
            adj[j].append(i)
    if not edges:
        return F(0), [], True

    visited = set()
    total_charge = F(0)
    total_pairs = []
    all_optimal = True

    for start in range(n):
        if start in visited or not adj[start]:
            continue
        comp = []
        stack = [start]
        visited.add(start)
        while stack:
            u = stack.pop()
            comp.append(u)
            for v in adj[u]:
                if v not in visited:
                    visited.add(v)
                    stack.append(v)
        comp.sort()
        comp_set = set(comp)
        comp_edges = {
            (i, j): d for (i, j), d in edges.items() if i in comp_set and j in comp_set
        }
        scale = math.lcm(*comp_edges.values())
        weights = {e: scale // d for e, d in comp_edges.items()}

        if len(comp) <= 18:
            idx_map = {u: idx for idx, u in enumerate(comp)}
            m = len(comp)
            adj_bits = [0] * m
            w_mat = [[0] * m for _ in range(m)]
            for (u, v), w in weights.items():
                iu = idx_map[u]
                iv = idx_map[v]
                adj_bits[iu] |= 1 << iv
                adj_bits[iv] |= 1 << iu
                w_mat[iu][iv] = w
                w_mat[iv][iu] = w

            @lru_cache(None)
            def solve(mask):
                if mask == 0:
                    return 0, ()
                lsb = mask & -mask
                i = lsb.bit_length() - 1
                rest = mask ^ lsb
                best_w, best_p = solve(rest)
                cand = rest & adj_bits[i]
                while cand:
                    j_bit = cand & -cand
                    j = j_bit.bit_length() - 1
                    cand ^= j_bit
                    sw, sp = solve(rest ^ j_bit)
                    val = sw + w_mat[i][j]
                    if val > best_w:
                        best_w = val
                        best_p = ((i, j),) + sp
                return best_w, best_p

            full_mask = (1 << m) - 1
            best_w, best_p = solve(full_mask)
            total_charge += F(best_w, scale)
            for iu, iv in best_p:
                u = comp[iu]
                v = comp[iv]
                total_pairs.append([top[u][0], top[u][1], top[v][0], top[v][1]])
        else:
            # Greedy + exact 2-for-1 / swap local improvement (valid matching, not claimed optimal)
            all_optimal = False
            sorted_edges = sorted(
                ((w, u, v) for (u, v), w in weights.items()),
                key=lambda x: (-x[0], x[1], x[2]),
            )
            chosen = {}
            used_v = set()
            for w, u, v in sorted_edges:
                if u in used_v or v in used_v:
                    continue
                chosen[(u, v)] = w
                used_v.add(u)
                used_v.add(v)
            improved = True
            rounds = 0
            while improved and rounds < 8:
                improved = False
                rounds += 1
                chosen_list = list(chosen.items())
                for w, u, v in sorted_edges:
                    if (u, v) in chosen:
                        continue
                    conflicts = [
                        (ce, cw)
                        for ce, cw in chosen_list
                        if ce[0] in (u, v) or ce[1] in (u, v)
                    ]
                    loss = sum(cw for _, cw in conflicts)
                    if w > loss:
                        for ce, _ in conflicts:
                            del chosen[ce]
                        chosen[(u, v)] = w
                        improved = True
                        break
            total_charge += F(sum(chosen.values()), scale)
            for u, v in chosen:
                total_pairs.append([top[u][0], top[u][1], top[v][0], top[v][1]])

    verify_matching_disjoint(total_pairs)
    return total_charge, total_pairs, all_optimal


def verify_matching_disjoint(pairs):
    used = set()
    for p, e, q, f in pairs:
        need(p not in used and q not in used and p != q, "overlapping vertex in matching")
        need(full_product(p, e, q, f), "invalid edge in matching")
        used.add(p)
        used.add(q)


def solve_disjoint_blocks(top, seed_pairs=None):
    """Find a valid vertex-disjoint packing of full-Cartesian blocks of size 2, 3, or 4.

    Guaranteed to be >= seed_pairs charge by starting from seed_pairs and applying
    improving 3/4-prime block insertions/replacements.
    """
    n = len(top)
    prime_to_idx = {top[i][0]: i for i in range(n)}
    valid_pair = {}
    for i, j in combinations(range(n), 2):
        ok = full_product(top[i][0], top[i][1], top[j][0], top[j][1])
        valid_pair[(i, j)] = ok

    blocks = []
    # Size 2 blocks
    for (i, j), ok in valid_pair.items():
        if ok:
            blk = (i, j)
            blocks.append((blk, block_saving([top[i], top[j]])))

    # Size 3 blocks (must have all pairs valid and gcd of triple orders == 1)
    triples = []
    for i, j, k in combinations(range(n), 3):
        if (
            valid_pair[(i, j)]
            and valid_pair[(i, k)]
            and valid_pair[(j, k)]
            and math.gcd(top[i][1], top[j][1], top[k][1]) == 1
        ):
            blk = (i, j, k)
            triples.append(blk)
            blocks.append((blk, block_saving([top[i], top[j], top[k]])))

    # Size 4 blocks (only check combinations extending a valid triple)
    triple_set = set(triples)
    quads = []
    for i, j, k in triples:
        for m in range(k + 1, n):
            if (
                (i, j, m) in triple_set
                and (i, k, m) in triple_set
                and (j, k, m) in triple_set
            ):
                blk = (i, j, k, m)
                quads.append(blk)
                blocks.append((blk, block_saving([top[i], top[j], top[k], top[m]])))

    # Precompute bitmasks
    block_data = []
    for blk, sav in blocks:
        mask = 0
        for idx in blk:
            mask |= 1 << idx
        block_data.append((mask, blk, sav))
    block_data.sort(key=lambda x: (-x[2], -len(x[1]), x[1]))

    # Candidate 1: start from seed_pairs (if provided) and greedily augment/replace
    chosen = []
    if seed_pairs:
        for p, e, q, f in seed_pairs:
            if p in prime_to_idx and q in prime_to_idx:
                i = prime_to_idx[p]
                j = prime_to_idx[q]
                if i > j:
                    i, j = j, i
                mask = (1 << i) | (1 << j)
                chosen.append((mask, (i, j), block_saving([top[i], top[j]])))

    def improve_solution(sol):
        used_mask = 0
        for m, _, _ in sol:
            used_mask |= m
        # Step 1: greedily add any non-overlapping block (especially 3/4-prime blocks that absorb free primes)
        for m, blk, sav in block_data:
            if (m & used_mask) == 0:
                sol.append((m, blk, sav))
                used_mask |= m
        # Step 2: local replacement — try inserting any 3/4-prime (or 2-prime) block by evicting overlapping blocks
        changed = True
        rounds = 0
        while changed and rounds < 12:
            changed = False
            rounds += 1
            for m, blk, sav in block_data:
                conflicts = [idx for idx, (cm, _, _) in enumerate(sol) if (cm & m) != 0]
                if not conflicts:
                    sol.append((m, blk, sav))
                    changed = True
                    break
                loss = sum((sol[idx][2] for idx in conflicts), F(0))
                if sav > loss:
                    new_sol = [item for idx, item in enumerate(sol) if idx not in conflicts]
                    new_sol.append((m, blk, sav))
                    sol = new_sol
                    changed = True
                    break
        return sol

    sol_seed = improve_solution(list(chosen))

    # Candidate 2: pure greedy from largest-saving blocks + local improvement
    sol_greedy = improve_solution([])

    def sol_total(sol):
        return sum((s for _, _, s in sol), F(0))

    best_sol = sol_seed if sol_total(sol_seed) >= sol_total(sol_greedy) else sol_greedy
    best_total = sol_total(best_sol)

    # Independently verify every chosen block is disjoint and full-Cartesian
    used = set()
    witness = []
    for _, blk, sav in best_sol:
        items = [top[i] for i in blk]
        need(all(p not in used for p, _ in items), "block vertex overlap")
        need(block_is_full_cartesian(items), "block failed full Cartesian check")
        need(block_saving(items) == sav, "block saving mismatch")
        for p, _ in items:
            used.add(p)
        witness.append({
            "size": len(items),
            "primes": [p for p, _ in items],
            "orders": [e for _, e in items],
            "saving": str(sav),
        })

    counts = {
        "pair_blocks_available": len(valid_pair) - sum(1 for v in valid_pair.values() if not v),
        "triple_blocks_available": len(triples),
        "quad_blocks_available": len(quads),
    }
    return best_total, witness, counts


def run_census(repo_path, sorted_periods):
    base = repo_path.joinpath("erdos-203/astra63-frontier/waves48-63-audit-notes")
    cpp_path = base.joinpath("wave84/review/ge100/ge100_census.cpp")
    need(cpp_path.exists(), "missing ge100_census.cpp")
    with tempfile.TemporaryDirectory(prefix="w85_t02_") as td:
        bin_path = Path(td).joinpath("census")
        subprocess.check_call(["g++", "-O2", "-std=c++17", str(cpp_path), "-o", str(bin_path)])
        raw = subprocess.check_output([str(bin_path), "22000000", *map(str, sorted_periods)])
    sha = hashlib.sha256(raw).hexdigest()
    need(sha == EXPECTED_CENSUS_SHA256, "census sha256 mismatch")
    pe = defaultdict(dict)
    for line in raw.splitlines():
        l_str, p_str, e_str = line.split()
        l_val = int(l_str)
        p_val = int(p_str)
        e_val = int(e_str)
        need(p_val not in pe[l_val] and l_val % e_val == 0, "invalid census row")
        pe[l_val][p_val] = e_val
    total_occ = sum(len(v) for v in pe.values())
    need(total_occ == 49240, "unexpected occurrence count")
    return pe, sha, total_occ


def main():
    t0 = time.monotonic()
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    base = args.repo.joinpath("erdos-203/astra63-frontier/waves48-63-audit-notes")
    inputs_dir = base.joinpath("wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs")
    shard = {}
    for s in (17, 18, 19):
        for L in map(int, inputs_dir.joinpath(f"s{s}_ge100.txt").read_text().split()):
            need(L not in shard, "duplicate period ID")
            shard[L] = s
    need(len(shard) == 557, "expected 557 public GE100 targets")

    verified_25 = set(PILOTS) | set(BATCH) | set(NEW_W84) | set(PROMOTED)
    need(len(verified_25) == 25 and verified_25 <= shard.keys(), "verified 25 mismatch")
    open_532 = sorted(L for L in shard if L not in verified_25)
    need(len(open_532) == 532, "expected 532 open targets")

    pe, sha, total_occ = run_census(args.repo, sorted(shard))
    selftest = selftest_block_criterion()

    # Screen 532 open targets with greedy top-16 + exact top-16 matching
    masses = {}
    greedy_charges = {}
    top16_charges = {}
    top16_pairs = {}
    positive_greedy_286 = []
    nonpos_after_top16 = []

    for L in open_532:
        items = sorted(pe[L].items(), key=lambda x: (x[1], x[0]))
        mass = sum((F(1, e) for _, e in items), F(0))
        masses[L] = mass
        gc, _ = greedy_matching(items, k=16)
        greedy_charges[L] = gc
        if mass - gc < F(1):
            positive_greedy_286.append(L)
        else:
            tc, tp, _ = exact_max_matching_components(items[:16])
            top16_charges[L] = tc
            top16_pairs[L] = tp
            if mass - tc >= F(1):
                nonpos_after_top16.append(L)

    need(len(positive_greedy_286) == 286, f"expected 286 positive greedy, got {len(positive_greedy_286)}")
    need(len(nonpos_after_top16) == 246, f"expected 246 nonpositive after top-16, got {len(nonpos_after_top16)}")

    # Part A: Expanded top-24 overlap graph matching on the 246 hard targets
    flipped_top24 = []
    top24_improved_count = 0
    top24_non_optimal_components = 0
    top24_results = {}
    still_nonpos_after_top24 = []

    for L in nonpos_after_top16:
        items = sorted(pe[L].items(), key=lambda x: (x[1], x[0]))
        top24 = items[:24]
        c24, p24, is_opt = exact_max_matching_components(top24)
        if not is_opt:
            top24_non_optimal_components += 1
        # Always keep at least top-16 optimum
        if c24 < top16_charges[L]:
            c24 = top16_charges[L]
            p24 = top16_pairs[L]
        if c24 > top16_charges[L]:
            top24_improved_count += 1
        net24 = masses[L] - c24
        top24_results[L] = (c24, p24, net24, is_opt)
        if net24 < F(1):
            flipped_top24.append({
                "L": L,
                "shard": shard[L],
                "mass": str(masses[L]),
                "top16_charge": str(top16_charges[L]),
                "top24_charge": str(c24),
                "top16_net": str(masses[L] - top16_charges[L]),
                "top24_net": str(net24),
                "top24_margin": str(F(1) - net24),
                "optimal_on_top24": is_opt,
                "matched_pairs": p24,
            })
        else:
            still_nonpos_after_top24.append(L)

    closest_after_top24 = sorted(
        (
            {
                "L": L,
                "shard": shard[L],
                "mass": str(masses[L]),
                "top16_charge": str(top16_charges[L]),
                "top24_charge": str(top24_results[L][0]),
                "top24_net": str(top24_results[L][2]),
                "top24_deficit": str(top24_results[L][2] - F(1)),
                "optimal_on_top24": top24_results[L][3],
            }
            for L in still_nonpos_after_top24
        ),
        key=lambda r: (F(r["top24_deficit"]), r["L"]),
    )[:10]

    # Part B: Disjoint 3-prime and 4-prime Cartesian blocks on remaining nonpositive targets (top-16)
    flipped_blocks = []
    blocks_strictly_beat_top16 = 0
    blocks_strictly_beat_top24 = 0
    total_triples_available = 0
    total_quads_available = 0
    targets_with_triple = 0
    targets_with_quad = 0
    block_improvements = []

    block_nets = {}
    for L in still_nonpos_after_top24:
        items = sorted(pe[L].items(), key=lambda x: (x[1], x[0]))
        top16 = items[:16]
        c_blk, witness_blk, blk_counts = solve_disjoint_blocks(top16, seed_pairs=top16_pairs[L])
        total_triples_available += blk_counts["triple_blocks_available"]
        total_quads_available += blk_counts["quad_blocks_available"]
        if blk_counts["triple_blocks_available"] > 0:
            targets_with_triple += 1
        if blk_counts["quad_blocks_available"] > 0:
            targets_with_quad += 1

        c16 = top16_charges[L]
        c24 = top24_results[L][0]
        if c_blk > c16:
            blocks_strictly_beat_top16 += 1
        if c_blk > c24:
            blocks_strictly_beat_top24 += 1

        net_blk = masses[L] - c_blk
        block_nets[L] = net_blk
        used_34 = [b for b in witness_blk if b["size"] >= 3]
        if c_blk > c16 or net_blk < F(1):
            block_improvements.append({
                "L": L,
                "shard": shard[L],
                "mass": str(masses[L]),
                "top16_charge": str(c16),
                "top24_charge": str(c24),
                "block_charge": str(c_blk),
                "gain_over_top16": str(c_blk - c16),
                "gain_over_top24": str(c_blk - c24),
                "block_net": str(net_blk),
                "has_3_or_4_prime_block": len(used_34) > 0,
                "block_counts": blk_counts,
                "witness_blocks": witness_blk,
            })
        if net_blk < F(1):
            flipped_blocks.append({
                "L": L,
                "shard": shard[L],
                "mass": str(masses[L]),
                "top24_net": str(top24_results[L][2]),
                "block_net": str(net_blk),
                "block_margin": str(F(1) - net_blk),
                "witness_blocks": witness_blk,
            })

    block_improvements.sort(key=lambda r: (-F(r["gain_over_top16"]), r["L"]))
    closest_after_blocks = sorted(
        (
            {
                "L": L,
                "shard": shard[L],
                "block_net": str(block_nets[L]),
                "top24_net": str(top24_results[L][2]),
            }
            for L in still_nonpos_after_top24
        ),
        key=lambda r: (min(F(r["block_net"]), F(r["top24_net"])), r["L"]),
    )[:5]

    elapsed_ms = int((time.monotonic() - t0) * 1000)

    out = {
        "status": "PASS",
        "track": "T02",
        "scope": "known-only screen (p <= 22000000), NOT full exclusion proof without full GCD + residuals",
        "elapsed_ms": elapsed_ms,
        "checks": {
            "public_ge100_count": len(shard),
            "verified_excluded_count": len(verified_25),
            "open_target_count": len(open_532),
            "census_sha256": sha,
            "census_occurrences": total_occ,
            "positive_greedy_286": len(positive_greedy_286),
            "nonpositive_after_top16": len(nonpos_after_top16),
            "block_criterion_selftest": selftest,
            "part_a_top24_matching": {
                "targets_tested": len(nonpos_after_top16),
                "top24_improved_over_top16_count": top24_improved_count,
                "top24_non_optimal_heuristic_components": top24_non_optimal_components,
                "flipped_by_top24_matching": len(flipped_top24),
                "flipped_targets": flipped_top24,
                "closest_after_top24": closest_after_top24,
            },
            "part_b_disjoint_blocks": {
                "targets_tested": len(still_nonpos_after_top24),
                "targets_with_valid_triple": targets_with_triple,
                "targets_with_valid_quad": targets_with_quad,
                "total_triples_available": total_triples_available,
                "total_quads_available": total_quads_available,
                "blocks_strictly_beat_top16": blocks_strictly_beat_top16,
                "blocks_strictly_beat_top24": blocks_strictly_beat_top24,
                "flipped_by_disjoint_blocks": len(flipped_blocks),
                "flipped_targets": flipped_blocks,
                "top10_improvements_over_top16": block_improvements[:10],
                "closest_remaining_after_top24": closest_after_blocks,
            },
        },
        "errors": [],
        "skipped": [],
    }
    args.out.write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
