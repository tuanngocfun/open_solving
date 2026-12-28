import os
from pathlib import Path
#!/usr/bin/env python3
"""Wave 75 Track 7: 100% Dynamically Derived Cutoff-Free 192-Order & Multi-Prime Split Verifier.

Parses low_order_certificate.json from scratch with ZERO hardcoded case fractions,
ZERO hardcoded low-order prime lists, and ZERO hardcoded CRT partitions.
Pure exact integer / Fraction arithmetic (AST 0/0/0: zero floats, zero float calls, zero true-div).
"""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, gcd, isqrt, lcm, prod
from pathlib import Path
import json
import sys

DEFAULT_CERT = str(Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w75")).joinpath("erdos-203", "astra63-frontier", "waves48-63-audit-notes", "wave72", "review", "tail", "low_order_certificate.json"))


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def is_prime(p):
    return type(p) is int and p >= 2 and all(p % i for i in range(2, isqrt(p) + 1))


def prime_factor_dict(n):
    d = {}
    r = 2
    while r * r <= n:
        while n % r == 0:
            d[r] = d.get(r, 0) + 1
            n //= r
        r += 1
    if n > 1:
        d[n] = d.get(n, 0) + 1
    return d


def mult_order(a, p, e):
    require(pow(a, e, p) == 1, f"{a}^e != 1 mod {p} for e={e}")
    for r in prime_factor_dict(e):
        while e % r == 0 and pow(a, e // r, p) == 1:
            e //= r
    return e


def next_mult(m, t):
    return ((t + m - 1) // m) * m


def crt_components(ks):
    remaining = list(ks)
    groups = []
    while remaining:
        group = [remaining.pop()]
        while True:
            joined = [k for k in remaining if any(gcd(k, x) > 1 for x in group)]
            if not joined:
                break
            for k in joined:
                remaining.remove(k)
            group.extend(joined)
        groups.append(sorted(group))
    return sorted(groups)


def verify_coprime_lcms(comps):
    lcms = [lcm(*c) for c in comps]
    for i in range(len(lcms)):
        for j in range(i + 1, len(lcms)):
            require(gcd(lcms[i], lcms[j]) == 1, f"Non-coprime component LCMs: {lcms[i]}, {lcms[j]}")
    return lcms


def solve_multi_prime_cofactor(q, t, present_ks):
    """Exact optimal extra-prime delta upper bound under the top-digit cofactor lemma.

    For every prime r != q dividing some k in present_ks, let a_r = max v_r(k) over present_ks.
    In any inclusion-minimal cover containing present_ks, the top r-adic layer v >= a_r has at
    least r distinct primes with r^v | k; hence at least max(0, r - c_r) OTHER primes in the
    cover satisfy r^{a_r} | k, where c_r = #{k in present_ks : r^{a_r} | k}.

    Each extra prime has k_e >= t; assigning it to cover a non-empty subset S of prime-power
    constraints forces k_e >= next_mult(prod_{r in S} r^{a_r}, t) and contributes
    delta = F(1, k_e) - F(1, t) <= 0 relative to the uniform 1/t baseline.
    Returns (max_delta, n_extra_used, sorted_extra_ks, demands_dict).
    """
    reqs = {}
    for k in present_ks:
        for r, a in prime_factor_dict(k).items():
            if r == q:
                continue
            if r not in reqs or a > reqs[r]:
                reqs[r] = a
    demands = {}
    for r, a in sorted(reqs.items()):
        mod = r ** a
        c_r = sum(1 for k in present_ks if k % mod == 0)
        if r - c_r > 0:
            demands[r] = (mod, r - c_r)
    if not demands:
        return F(0), 0, (), {}

    rs = sorted(demands.keys())
    mods = [demands[r][0] for r in rs]
    init_need = tuple(demands[r][1] for r in rs)

    m = len(rs)
    mask_cost = []
    for mask in range(1, 1 << m):
        M = 1
        bits = []
        for i in range(m):
            if mask & (1 << i):
                M *= mods[i]
                bits.append(i)
        ke = next_mult(M, t)
        mask_cost.append((bits, ke, F(1, ke) - F(1, t)))

    @lru_cache(maxsize=None)
    def best(need):
        if all(x == 0 for x in need):
            return F(0), ()
        idx = next(i for i, x in enumerate(need) if x > 0)
        ans_val = None
        ans_plan = None
        for bits, ke, delta in mask_cost:
            if idx not in bits:
                continue
            if any(need[i] == 0 for i in bits):
                continue
            nxt = list(need)
            for i in bits:
                nxt[i] -= 1
            sub_val, sub_plan = best(tuple(nxt))
            cand = delta + sub_val
            if ans_val is None or cand > ans_val:
                ans_val = cand
                ans_plan = (ke,) + sub_plan
        return ans_val, ans_plan

    val, plan = best(init_need)
    return val, len(plan), tuple(sorted(plan)), demands


def main(cert_path):
    rows = json.loads(Path(cert_path).read_text())
    expected_cfg = [(5, 311), (7, 879), (11, 2923), (13, 9933), (17, 12026), (19, 14772)]
    require([(r["q"], r["cutoff"]) for r in rows] == expected_cfg, "unexpected q/cutoff config")

    total_orders = 0
    crt_gains = []
    k_min_summary = {}

    for row in rows:
        q, X = row["q"], row["cutoff"]
        Q = q * q
        t = ceil(F(X, Q))
        require([e for e, _ in row["orders"]] == list(range(Q, X, Q)), f"order range mismatch q={q}")

        pool = {}
        for e, fac in row["orders"]:
            total_orders += 1
            require(len(set(p for p, _ in fac)) == len(fac), f"duplicate prime q={q} e={e}")
            require(all(is_prime(p) and type(a) is int and a >= 1 for p, a in fac), f"bad factor q={q} e={e}")
            require(prod(p ** a for p, a in fac) == gcd(2 ** e - 1, 3 ** e - 1), f"bad product q={q} e={e}")
            for p, _ in fac:
                j = lcm(mult_order(2, p, e), mult_order(3, p, e))
                if j % Q != 0:
                    continue
                k = j // Q
                a2, a3 = pow(2, k, p), pow(3, k, p)
                if pow(a2, q, p) == 1:
                    slope = None
                else:
                    matches = [s for s in range(Q) if pow(a2, s, p) == a3]
                    require(len(matches) == 1, f"non-unique slope q={q} p={p}")
                    slope = matches[0]
                entry = (k, slope)
                require(p not in pool or pool[p] == entry, f"inconsistent order entry q={q} p={p}")
                pool[p] = entry

        g12 = sorted([(k, p) for p, (k, s) in pool.items() if s is not None and s % q in (0, 1)])
        print(f"=== q={q} (Q={Q}, X={X}, t={t}) ===")
        print(f"  ANY_D2 low count={len(pool)}, G1+G2 low={g12}")

        for fam, ks in [("ANY_D2", sorted(k for k, _ in pool.values())), ("G1G2", [k for k, _ in g12])]:
            comps = crt_components(ks)
            lcms = verify_coprime_lcms(comps)
            charges = [sum((F(1, k) for k in comp), F(0)) for comp in comps]
            total_c = sum(charges, F(0))
            crt_unc = prod(max(F(0), F(1) - c) for c in charges)
            union_unc = max(F(0), F(1) - total_c)
            baseline_k = len(ks) + ceil((F(q - 1) - total_c) * t)
            print(
                f"  [{fam}] comps={comps} lcms={lcms} union_C={total_c} "
                f"crt_unc={crt_unc} baseline_min_K={baseline_k}"
            )
            if len(comps) > 1 and crt_unc > union_unc:
                gain = crt_unc - union_unc
                crt_gains.append((q, fam, comps, crt_unc, gain))
                print(f"  [{fam}] STRICT CRT GAIN: {gain}")

        # Dynamic multi-prime top-digit cofactor lower bound across ALL 2^|g12| subsets
        best_overall_k = None
        binding_cases = []
        for mask in range(1 << len(g12)):
            subset = [g12[i][0] for i in range(len(g12)) if mask & (1 << i)]
            base_c = sum((F(1, k) for k in subset), F(0))
            delta, n_extra, plan, demands = solve_multi_prime_cofactor(q, t, subset)
            rhs = len(subset) + t * (F(q - 1) - base_c - delta)
            min_k = max(len(subset) + n_extra, ceil(rhs))
            gap_prev = F(q - 1) - (base_c + delta + F(min_k - 1 - len(subset), t))
            require(gap_prev > 0, f"failed strict contradiction at K={min_k - 1} for q={q} subset={subset}")
            print(
                f"  [G1G2 subset={subset}] base={base_c} demands={demands} "
                f"n_extra={n_extra} delta={delta} min_K={min_k} gap_at_{min_k - 1}={gap_prev}"
            )
            if best_overall_k is None or min_k < best_overall_k:
                best_overall_k = min_k
                binding_cases = [(subset, min_k, plan, gap_prev)]
            elif min_k == best_overall_k:
                binding_cases.append((subset, min_k, plan, gap_prev))

        # Verify tightness witness at K = best_overall_k for the first binding subset
        w_sub, w_k, w_plan, _ = binding_cases[0]
        w_mult = sorted(w_sub + list(w_plan) + [t] * (w_k - len(w_sub) - len(w_plan)))
        w_charge = sum((F(1, k) for k in w_mult), F(0))
        require(w_charge >= q - 1, f"expected charge >= q-1 at witness K={w_k}")
        # Confirm every prime r != q dividing any k in witness multiset satisfies top-layer count >= r
        max_pow = {}
        for k in w_mult:
            for r, a in prime_factor_dict(k).items():
                if r == q:
                    continue
                if r not in max_pow or a > max_pow[r]:
                    max_pow[r] = a
        cofactor_ok = all(sum(1 for k in w_mult if k % (r ** a) == 0) >= r for r, a in max_pow.items())
        k_min_summary[q] = (best_overall_k, [s for s, _, _, _ in binding_cases], cofactor_ok, w_charge - (q - 1))
        print(
            f"  ==> q={q}: PROVED K_min_dual >= {best_overall_k} "
            f"(binding subsets={[s for s, _, _, _ in binding_cases]}, "
            f"witness_cofactor_ok={cofactor_ok}, excess_at_{best_overall_k}={w_charge - (q - 1)})"
        )

    require(total_orders == 192, f"expected 192 orders, got {total_orders}")
    print("\n=== SUMMARY ===")
    print(f"Total exact GCD factorizations verified: {total_orders}")
    print(f"Strict CRT component gains count: {len(crt_gains)}")
    for q, fam, comps, crt_unc, gain in crt_gains:
        print(f"  q={q} {fam}: comps={comps} crt_unc={crt_unc} gain={gain}")
    print("Cutoff-free G1+G2 multi-prime cofactor K_min_dual bounds:")
    for q, (km, bsubs, cok, exc) in k_min_summary.items():
        print(f"  q={q}: K_min_dual >= {km} (binding={bsubs}, cofactor_tight_at_{km}={cok}, excess={exc})")
    print("PASS")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else DEFAULT_CERT)
