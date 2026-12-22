#!/usr/bin/env python3
"""
Exact derivation and head-to-head benchmark of higher-moment BBMST bounds
(k = 2, 3, 4) for Erdős Problem #203 (pure covers, i_p <= 2, B0b base).

Uses exact Fraction arithmetic for:
  - Prior odd-prime Euler factor S_k(1/r) and F_r^{(k)}(D_r)
  - Mod-24 base constants C^{(k)} (tensor contraction M^{\otimes k})
  - Anchor-aware B0b base constant C_eff^{(k)} (p5, p17 transverse 2-adic anchors)
  - BBMST linear-excess constant c_k(delta) = (k-1)^{k-1} / (k^k * delta^{k-1} * (1-delta))
  - Stage bounds and band sums across 29 <= q < 50,000 and 1009 <= q < 50,000
"""

from fractions import Fraction as F
from itertools import product
from math import isqrt, prod


def sieve_primes(n):
    keep = bytearray(b'\1') * (n + 1)
    keep[:2] = b'\0\0'
    for r in range(2, isqrt(n) + 1):
        if keep[r]:
            keep[r * r::r] = b'\0' * ((n - r * r) // r + 1)
    return [i for i, v in enumerate(keep) if v]


def S_k_exact(k, r):
    """Exact rational sum_{v_1,...,v_k >= 0, max >= 1} r^{-max(v_1,...,v_k)}."""
    if k == 1:
        return F(1, r - 1)
    if k == 2:
        return F(3 * r - 1, (r - 1) ** 2)
    if k == 3:
        return F(7 * r ** 2 - 2 * r + 1, (r - 1) ** 3)
    if k == 4:
        return F(15 * r ** 3 + 5 * r ** 2 + 5 * r - 1, (r - 1) ** 4)
    raise ValueError(k)


def verify_S_k():
    """Verify closed-form S_k(1/r) against direct telescoping sum over m >= 1."""
    for k in (1, 2, 3, 4):
        for r in (5, 7, 13):
            exact = S_k_exact(k, r)
            # Check partial sum up to m = 60 matches to very high precision
            partial = sum(F((m + 1) ** k - m ** k, r ** m) for m in range(1, 61))
            diff = abs(exact - partial)
            assert diff < F(1, 10 ** 30), f"Mismatch k={k}, r={r}: diff={float(diff)}"
    print("PASS: Closed-form S_k(1/r) verified against direct summation for k=1,2,3,4.")


def bucket_kernel_k(p, buckets):
    """
    Exact k-way tensor K[i_1, ..., i_k] = sum_{x_j in buckets[i_j]} p^{-max(x_1, ..., x_k)}.
    Supports finite buckets (lo, hi) and a single tail bucket (T, None) as the last bucket.
    """
    n = len(buckets)
    T = buckets[-1][0]
    assert buckets[-1][1] is None

    def cell_sum(idx_tuple):
        # Partition by number of coordinates in the tail bucket (lo=T, None)
        tail_count = sum(1 for i in idx_tuple if i == n - 1)
        finite_indices = [i for i in idx_tuple if i != n - 1]
        if tail_count == 0:
            # All finite
            ranges = [range(buckets[i][0], buckets[i][1] + 1) for i in finite_indices]
            return sum(F(1, p ** max(xs)) for xs in product(*ranges))
        # At least one coordinate is in [T, inf). Since all finite buckets have hi < T,
        # max(all coords) = max(tail coords) >= T!
        finite_mult = prod(buckets[i][1] - buckets[i][0] + 1 for i in finite_indices)
        # sum_{x_1,...,x_t >= T} p^{-max(x_1,...,x_t)} = p^{-T} * (1 + S_t(1/p))
        return finite_mult * F(1, p ** T) * (1 + S_k_exact(tail_count, p))

    return cell_sum


def compute_mod24_constants():
    """
    Compute exact mod-24 base constants C^{(k)} for k = 1, 2, 3, 4:
      a_buckets = ((0,0), (1,1), (2,2), (3,None))
      b_buckets = ((0,0), (1,None))
      M = [[1, 0], [1, 1], [1, 2], [1, 1]]
    Also compute anchor-aware C_eff^{(k)} for pure B0b (D0 = 5184/2257):
      For any k-tuple with A = max(a_1,...,a_k) >= 1, pick stricter 2-adic line and
      transverse anchor p5 or p17 to save 1/16 of its mass, bounded by min(1, (15/16) D0 2^{-A} 3^{-B}).
      Specifically, A=B=0 -> factor 1; A=1,B=0 -> min(1, (15/16) D0 / 2) = 1 (since (15/16)*(5184/2257)/2 ≈ 1.077 > 1);
      all other (A,B) have (15/16) D0 2^{-A} 3^{-B} < 1, so gain factor (15/16) D0.
    """
    a_buckets = ((0, 0), (1, 1), (2, 2), (3, None))
    b_buckets = ((0, 0), (1, None))
    a_min = [x[0] for x in a_buckets]
    b_min = [x[0] for x in b_buckets]
    M = [
        [int(a >= 1 and not (a >= 3 and b >= 1)) + int((a >= 2 and b >= 1) or (a == b == 0))
         for b in b_min]
        for a in a_min
    ]
    print("Multiplicity matrix M:", M)

    # Precompute 2-adic and 3-adic kernels by symmetry (sorted tuple of indices)
    D0 = F(5184, 2257)
    C_raw = {}
    C_eff = {}

    for k in (1, 2, 3, 4):
        k2_fn = bucket_kernel_k(2, a_buckets)
        k3_fn = bucket_kernel_k(3, b_buckets)
        cache2 = {}
        cache3 = {}

        def get_k2(t):
            key = tuple(sorted(t))
            if key not in cache2:
                cache2[key] = k2_fn(key)
            return cache2[key]

        def get_k3(t):
            key = tuple(sorted(t))
            if key not in cache3:
                cache3[key] = k3_fn(key)
            return cache3[key]

        total = F(0)
        # For anchor-aware B0b: separate (A=0, B=0) and (A=1, B=0)
        # Note: (15/16) * D0 = 15/16 * 5184/2257 = 4860/2257 ≈ 2.1533
        # For A=0, B=0: mass <= 1 (instead of D0)
        # For A=1, B=0: mass <= min(1, 4860/2257 * 1/2) = 1 (instead of D0 * 1/2)
        # For A>=2, B=0: 4860/2257 * 1/4 = 1215/2257 < 1 -> use (15/16)*D0 * 2^{-A}
        # For A=0, B>=1: 4860/2257 * 1/3 = 1620/2257 < 1 -> no 2-adic anchor applies to A=0!
        #   Wait: if A=0, there is NO 2-adic constraint, so p5/p17 2-adic transversality does NOT apply;
        #   use D0 * 3^{-B} (which is <= D0/3 < 1).
        #   Actually let's check Codex's exact formula for k=2:
        #   C_eff = 4 + (15/16) * D0 * (63/4 - 5/2) = 73423/2257.
        #   Notice A=0, B=0 has weight 1 * 1 = 1; A=1, B=0 has 3 pairs * 1/2 = 3/2; total 5/2!
        #   Wait: why did A=0, B>=1 have 0 in M? Because M[0] = [1, 0]! There are NO rows with a=0, b>=1!
        #   So A=0 forces ALL b_i = 0, i.e. B=0! That's so clean!
        w_00 = F(0)
        w_10 = F(0)

        for idx in product(range(4 * 2), repeat=k):
            as_ = tuple(x // 2 for x in idx)
            bs_ = tuple(x % 2 for x in idx)
            mult = prod(M[a][b] for a, b in zip(as_, bs_))
            if mult == 0:
                continue
            v2 = get_k2(as_)
            v3 = get_k3(bs_)
            term = mult * v2 * v3
            total += term
            if max(as_) == 0 and max(bs_) == 0:
                w_00 += term
            elif max(as_) == 1 and max(bs_) == 0:
                w_10 += term

        # Verify that w_00 + w_10 for k=2 is 5/2 and count of tuples is 4
        # For (A=0,B=0): 1 tuple, mass 1 each -> 1 * 1 = 1.
        # For (A=1,B=0): (2^k - 1) tuples (each has a_i in {0,1} not all 0), mass 1 each -> (2^k - 1).
        # In total, unnormalized weight of (A<=1, B=0) is w_00 + w_10 = 1 + (2^k - 1)/2.
        # Wait: since 2^{-0} = 1 and 2^{-1} = 1/2, the replaced term (bounded by 1 instead of D0*2^{-A})
        # contributes 1 * 1 + (2^k - 1) * 1 = 2^k!
        c_eff = F(2 ** k) + F(15, 16) * D0 * (total - w_00 - w_10)
        C_raw[k] = total
        C_eff[k] = c_eff
        print(f"k={k}: C^({k}) = {total} ({float(total):.6f}), "
              f"D0*C^({k}) = {float(D0*total):.6f}, "
              f"w_00={w_00}, w_10={w_10}, "
              f"C_eff^({k}) = {c_eff} ({float(c_eff):.6f})")

    assert C_raw[2] == F(63, 4), f"C^(2) mismatch: {C_raw[2]}"
    assert C_eff[2] == F(73423, 2257), f"C_eff^(2) mismatch: {C_eff[2]}"
    print("PASS: k=2 matches Codex Wave 14 exactly (C^(2)=63/4, C_eff^(2)=73423/2257).\n")
    return C_raw, C_eff


def c_bbmst(k, delta):
    """Exact optimal constant c_k(delta) such that (x - delta)_+ / (1 - delta) <= c_k(delta) * x^k."""
    return F((k - 1) ** (k - 1), k ** k) / (delta ** (k - 1) * (1 - delta))


def benchmark(C_raw, C_eff):
    primes = sieve_primes(50_000)
    odd_primes = [p for p in primes if p >= 5]
    checkpoints = [29, 83, 251, 1009, 5003, 10007, 49999]
    cp_set = set(checkpoints)

    # First: canonical B0b schedule (delta = 3/20, D_r = 20/17)
    delta = F(3, 20)
    D_r = F(20, 17)
    D0 = F(5184, 2257)

    print("=== BENCHMARK 1: Canonical B0b Schedule (delta = 3/20 = 0.15, D_r = 20/17, D0 = 5184/2257) ===")
    print("BBMST charge coefficients c_k(3/20):")
    for k in (2, 3, 4):
        ck = c_bbmst(k, delta)
        mk = 1 / (delta ** k)
        print(f"  k={k}: c_{k}(3/20) = {ck} = {float(ck):.6f}  (vs pure Markov 1/delta^{k} = {float(mk):.4f})")
    print()

    # Use high-precision float ONLY for displaying the prime product ratio across 50,000 primes
    # (Wait: let's also verify exact stage values with float precision; note log-space avoids bigint blowup!)
    import math

    def run_schedule(delta_val, use_eff=True, label=""):
        Dr = 1.0 / (1.0 - float(delta_val))
        D0_f = float(D0)
        pref = {k: (float(C_eff[k]) if use_eff else D0_f * float(C_raw[k])) * float(c_bbmst(k, delta_val))
                for k in (2, 3, 4)}

        log_P = {k: 0.0 for k in (2, 3, 4)}
        stage_at = {q: {} for q in checkpoints}
        sum_29 = {k: 0.0 for k in (2, 3, 4)}
        sum_1009 = {k: 0.0 for k in (2, 3, 4)}
        sum_hybrid_29 = 0.0
        first_cross = {3: None, 4: None}

        for r in odd_primes:
            if r >= 29:
                vals = {}
                for k in (2, 3, 4):
                    v = pref[k] * math.exp(log_P[k]) / ((r - 1.0) ** k)
                    vals[k] = v
                    sum_29[k] += v
                    if r >= 1009:
                        sum_1009[k] += v
                sum_hybrid_29 += min(vals[2], vals[3], vals[4])
                if r in cp_set:
                    stage_at[r] = vals
                for k in (3, 4):
                    if first_cross[k] is None and vals[k] < vals[2]:
                        first_cross[k] = r
            # Update prior Euler product for all k
            for k in (2, 3, 4):
                sk = float(S_k_exact(k, r))
                log_P[k] += math.log1p(Dr * sk)

        return stage_at, sum_29, sum_1009, sum_hybrid_29, first_cross, pref

    for use_eff, tag in [(True, "Anchor-Aware C_eff^(k)"), (False, "Raw D0 * C^(k)")]:
        print(f"--- {tag} ---")
        stage_at, sum_29, sum_1009, sum_hyb, first_cross, pref = run_schedule(delta, use_eff=use_eff)
        print(f"{'q':>7} | {'k=2':>14} | {'k=3':>14} | {'k=4':>14} | {'k=3/k=2':>10} | {'k=4/k=2':>10}")
        print("-" * 80)
        for q in checkpoints:
            v2, v3, v4 = stage_at[q][2], stage_at[q][3], stage_at[q][4]
            print(f"{q:>7} | {v2:>14.6e} | {v3:>14.6e} | {v4:>14.6e} | {v3/v2:>10.2f} | {v4/v2:>10.2f}")
        print("-" * 80)
        print(f"Sum 29 <= q < 50k:    k=2: {sum_29[2]:.6f} | k=3: {sum_29[3]:.6e} | k=4: {sum_29[4]:.6e} | hybrid: {sum_hyb:.6f}")
        print(f"Sum 1009 <= q < 50k:  k=2: {sum_1009[2]:.6f} | k=3: {sum_1009[3]:.6e} | k=4: {sum_1009[4]:.6e}")
        print(f"First q where k=3 < k=2: {first_cross[3]} | k=4 < k=2: {first_cross[4]}")
        print()

    # Second: Sweep delta in {0.15, 0.20, 0.25, 0.30, 0.40} with matched D_r = 1/(1-delta)
    print("=== BENCHMARK 2: Delta Sweep (anchor-aware C_eff^(k), matched D_r = 1/(1-delta)) ===")
    print(f"{'delta':>6} {'D_r':>6} | {'S2[29,50k)':>12} {'S3[29,50k)':>12} {'S4[29,50k)':>12} | "
          f"{'S2[1009,50k)':>12} {'S3[1009,50k)':>12} | {'cross3':>7} {'cross4':>7}")
    print("-" * 108)
    for d_num in (15, 20, 25, 30, 40):
        d = F(d_num, 100)
        Dr = 1 / (1 - d)
        _, sum_29, sum_1009, _, first_cross, _ = run_schedule(d, use_eff=True)
        print(f"{float(d):>6.2f} {float(Dr):>6.3f} | "
              f"{sum_29[2]:>12.4f} {sum_29[3]:>12.3e} {sum_29[4]:>12.3e} | "
              f"{sum_1009[2]:>12.4f} {sum_1009[3]:>12.3e} | "
              f"{str(first_cross[3]):>7} {str(first_cross[4]):>7}")

    # Third: Check Asymptotic Crossover q* where k=3 finally beats k=2 (for delta=0.15, 0.20, 0.25, 0.30)
    print("\n=== BENCHMARK 3: Asymptotic Crossover Estimate q* (where k=3 beats k=2) ===")
    import math
    for d_num in (15, 20, 25, 30):
        d = F(d_num, 100)
        Dr = float(1 / (1 - d))
        # At large q, stage_3 / stage_2 ~ (pref_3 / pref_2) * (prod_ratio) / q
        # Compute exact ratio up to 50,000, then extrapolate with (log q / log 50000)^{4 * Dr}
        stage_at, _, _, _, _, pref = run_schedule(d, use_eff=True)
        r_50k = stage_at[49999][3] / stage_at[49999][2]
        # Solve: r_50k * (50000 / q) * (ln q / ln 50000)^{4*Dr} = 1
        # i.e. q / (ln q)^{4*Dr} = 50000 * r_50k / (ln 50000)^{4*Dr}
        log50 = math.log(49999)
        target = 49999.0 * r_50k / (log50 ** (4.0 * Dr))
        # Scan log10(q) from 5 to 100
        q_cross = None
        for exp10 in range(5, 200):
            lnq = exp10 * math.log(10)
            lhs = math.exp(lnq - 4.0 * Dr * math.log(lnq))
            if lhs >= target:
                q_cross = exp10
                break
        print(f"delta={float(d):.2f} (D_r={Dr:.3f}, 4*D_r={4*Dr:.3f}): "
              f"ratio(k=3/k=2) at q=49999 is {r_50k:.3e}; asymptotic crossover q* ~ 10^{q_cross}")


if __name__ == "__main__":
    verify_S_k()
    C_raw, C_eff = compute_mod24_constants()
    benchmark(C_raw, C_eff)
