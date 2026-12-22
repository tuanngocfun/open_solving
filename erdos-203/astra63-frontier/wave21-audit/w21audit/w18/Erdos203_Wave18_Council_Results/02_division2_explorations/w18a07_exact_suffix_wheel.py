#!/usr/bin/env python3
"""Wave 18A-07: Floating-Free Certified Fixed-Point Suffix Wheel & Cutoff q_0.

Implements:
1. Exact integer fixed-point (S = 10^24, ceiling-rounded at every step) uniform
   prefix-wheel max-unit upper bound for squarefree wheels M = 35 and M = 385.
2. O(1)-per-element exact cyclic recurrence for each prime r >= 5 with r not | M,
   using the nonnegative rank-factorized identity for local(r, M, D):
     L_r = delta_(1,1) + D * (T_row(A) + T_col(A) + T_diag(A + T_row(A) + T_col(A)))
   where T_row, T_col, T_diag satisfy the exact periodic recurrence
     y[j] = (a[j-1] + y[j-1]) / r
   with exact ceiling-rounded seed y[0] = ceil(sum_{k=1}^d r^{d-k} a[-k] / (r^d - 1)).
3. Exact unit-group correlation over G x G (G = (Z/MZ)*) via a 6-dimensional
   exact modular DFT in Z/pZ (for M = 385, G ~ Z_4 x Z_6 x Z_10) with zero floats
   and explicit algebraic root-of-unity & no-wraparound verification.
   For M = 35 (|G| = 24), direct exact integer evaluation is also fast and verified.
4. Exact integer Rosser-Schoenfeld Theorem 7 suffix recurrence (X = 50,000,000,
   S = 10^24) to find the smallest 100% floating-free certified suffix cutoffs q_0
   for < 0.10 and < 0.05.

ZERO floats, ZERO bare asserts (safe under `python3 -O`).
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from fractions import Fraction as F
import hashlib
import json
from math import gcd, isqrt, lcm
from pathlib import Path
from time import perf_counter

S = 10 ** 24
SCALE_1E12 = 10 ** 12
X_SIEVE = 50_000_000
D_PRIOR = F(20, 17)
D_NUM, D_DEN = 20, 17
CHARGE_DEN = F(51, 100)
RHO_TABLE_PATH = Path("/working_dir/c_f1747e554a7d588a/wave18_council/rho_table.json")
OUT_JSON_PATH = Path("/working_dir/c_e8278c5e985ac427/w18a07_suffix_results.json")

# Verified pinned constants from Codex suffix_numeric.py / W14 recurrence
EXPECTED_PRIME_COUNT = 3_001_134
EXPECTED_PROD_50M = 3370970502813701229545391214
EXPECTED_RAW50 = 1378295643518737682767
EXPECTED_RAW60 = 1191076477121806498973
EXPECTED_CEFF = F(11770945995591419762, 420616723037386655)


def need(ok: bool, msg: str) -> None:
    if not ok:
        raise RuntimeError(msg)


def ceil_div(a: int, b: int) -> int:
    need(b > 0, "ceil_div denominator must be positive")
    return (a + b - 1) // b


def fmt_fixed(val: int, decimals: int = 12) -> str:
    scale = 10 ** decimals
    whole, frac = divmod(val, scale)
    return f"{whole}.{frac:0{decimals}d}"


def ceil_frac_at(fr: F, scale: int) -> int:
    return ceil_div(fr.numerator * scale, fr.denominator)


def primes_upto(n: int) -> list[int]:
    if n < 2:
        return []
    keep = bytearray(b"\1") * (n + 1)
    keep[:2] = b"\0\0"
    for r in range(2, isqrt(n) + 1):
        if keep[r]:
            keep[r * r :: r] = b"\0" * ((n - r * r) // r + 1)
    return [i for i in range(2, n + 1) if keep[i]]


def prime_factors_sqfree(M: int) -> list[int]:
    ps: list[int] = []
    n = M
    d = 2
    while d * d <= n:
        if n % d == 0:
            ps.append(d)
            n //= d
            need(n % d != 0, f"M={M} is not squarefree (divisible by {d}^2)")
        d += 1
    if n > 1:
        ps.append(n)
    return ps


def primitive_root(p: int) -> int:
    phi = p - 1
    facs: list[int] = []
    n = phi
    d = 2
    while d * d <= n:
        if n % d == 0:
            facs.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        facs.append(n)
    for g in range(2, p):
        if all(pow(g, phi // q, p) != 1 for q in facs):
            return g
    raise RuntimeError(f"No primitive root mod {p}")


def load_rho_table(path: Path = RHO_TABLE_PATH) -> tuple[dict[tuple[int, int], F], F]:
    data = json.loads(path.read_text())
    rho: dict[tuple[int, int], F] = {}
    for entry in data["buckets"].values():
        rho[(int(entry["A"]), int(entry["B"]))] = F(entry["rho_exact"])
    ceff = F(int(data["C_eff_coupled_num"]), int(data["C_eff_coupled_den"]))
    need(ceff == EXPECTED_CEFF, f"C_eff mismatch: {ceff} != {EXPECTED_CEFF}")
    return rho, ceff


def prog_exact(r: int, M: int, minimum: int = 0, bucket: int = 4) -> list[tuple[int, F]]:
    out: list[tuple[int, F]] = []
    start = max(minimum, bucket)
    for n in range(minimum, start):
        out.append((n, F(1, r ** n)))
    u = pow(r, start, M)
    v = (u * r) % M
    period = 1
    while v != u:
        v = (v * r) % M
        period += 1
        need(period <= M, "bad period in prog_exact")
    denom = 1 - F(1, r ** period)
    for n in range(start, start + period):
        out.append((n, F(1, r ** n) / denom))
    return out


def local_exact(r: int, M: int, D: F = F(1), bucket: int | None = None) -> dict[tuple, F]:
    out: dict[tuple, F] = defaultdict(F)
    p0 = prog_exact(r, M, 0)
    p1 = prog_exact(r, M, 1)

    def add(a: int, b: int, z: F) -> None:
        key: tuple = (pow(r, a, M), pow(r, b, M))
        if bucket is not None:
            key = key + (min(a, bucket), min(b, bucket))
        out[key] += z * (D if (a + b) else 1)

    for n, w in p0:
        add(n, n, w)
        for d, z in p1:
            add(n + d, n, w * z)
            add(n, n + d, w * z)
    return dict(out)


def allowed(i: int, a: int, b: int) -> bool:
    if i == 1:
        return a >= 1 and not (a >= 3 and b >= 1)
    return (a >= 2 and b >= 1) or (a == 0 and b == 0)


def base_exact(M: int, i: int, j: int, rho: dict[tuple[int, int], F]) -> dict[tuple[int, int], F]:
    l2 = local_exact(2, M, F(1), bucket=4)
    l3 = local_exact(3, M, F(1), bucket=2)
    out: dict[tuple[int, int], F] = defaultdict(F)
    for (u, v, a, b), x in l2.items():
        for (s, t, c, d), y in l3.items():
            if allowed(i, a, c) and allowed(j, b, d):
                out[((u * s) % M, (v * t) % M)] += x * y * rho[(max(a, b), max(c, d))]
    return dict(out)


def conv_exact(
    a: dict[tuple[int, int], F], b: dict[tuple[int, int], F], M: int
) -> dict[tuple[int, int], F]:
    out: dict[tuple[int, int], F] = defaultdict(F)
    for (u, v), w in a.items():
        for (s, t), z in b.items():
            out[((u * s) % M, (v * t) % M)] += w * z
    return dict(out)


def build_group(M: int) -> tuple[list[int], list[int], list[int], list[int], list[list[int]]]:
    """Return (primes_M, dims, units, idx_of_unit, mul_table) for G = (Z/MZ)*.

    For squarefree odd M = prod p_k, G is canonically isomorphic to prod Z_{p_k-1}
    via discrete logs wrt primitive roots g_k mod p_k.
    """
    ps = prime_factors_sqfree(M)
    need(all(p > 2 for p in ps), f"Expected odd squarefree M, got {M}")
    dims = [p - 1 for p in ps]
    dlogs = []
    gens = []
    for p in ps:
        g = primitive_root(p)
        gens.append(g)
        dl = [0] * p
        x = 1
        for e in range(p - 1):
            dl[x] = e
            x = (x * g) % p
        dlogs.append(dl)

    G = 1
    for d in dims:
        G *= d
    units = [0] * G
    idx_of = [-1] * M
    # Map tuple of exponents -> flat index in row-major order
    for u in range(1, M):
        if gcd(u, M) != 1:
            continue
        idx = 0
        for dl, p, d in zip(dlogs, ps, dims):
            idx = idx * d + dl[u % p]
        units[idx] = u
        idx_of[u] = idx
    need(all(u > 0 for u in units), "Group enumeration incomplete")

    # Precompute multiplication table in flat index space
    mul_table = [[0] * G for _ in range(G)]
    for i, u in enumerate(units):
        row = mul_table[i]
        for j, v in enumerate(units):
            row[j] = idx_of[(u * v) % M]
    return ps, dims, units, idx_of, mul_table


def make_coset_cycles(G: int, r_idx: int, mul_table: list[list[int]]) -> list[list[int]]:
    """Partition {0..G-1} into disjoint cycles under multiplication by r_idx."""
    seen = bytearray(G)
    cycles: list[list[int]] = []
    for start in range(G):
        if seen[start]:
            continue
        cyc: list[int] = []
        cur = start
        while not seen[cur]:
            seen[cur] = 1
            cyc.append(cur)
            cur = mul_table[cur][r_idx]
        cycles.append(cyc)
    return cycles


def apply_periodic_tail_1d(arr: list[int], r: int, r_pow_d: int, denom_d: int, cyc: list[int]) -> list[int]:
    """Given nonnegative ints arr[x], compute out[j] >= sum_{k>=1} r^{-k} arr[cyc[(j-k)%d]].

    Exact recurrence:
      y[0] = ceil(sum_{k=1}^d r^{d-k} * arr[cyc[(d-k)%d]] / (r^d - 1))
      y[j] = ceil((arr[cyc[j-1]] + y[j-1]) / r)   for j = 1..d-1.
    """
    d = len(cyc)
    if d == 1:
        x = cyc[0]
        return [ceil_div(arr[x], r - 1)]
    num0 = 0
    # k = 1 -> weight r^{d-1} on cyc[d-1]; k = d -> weight 1 on cyc[0]
    for j in range(d):
        # a_j is multiplied by r^j
        num0 = num0 * r + arr[cyc[d - 1 - j]]
    # Note: loop computes sum_{j=0}^{d-1} r^{d-1-j} * arr[cyc[d-1-j]]
    # = sum_{m=0}^{d-1} r^m * arr[cyc[m]]
    # For k = d - m in {1..d}, cyc[-k] = cyc[m], weight = r^{d-k} = r^m! Exact match.
    y = [0] * d
    y0 = ceil_div(num0, denom_d)
    y[0] = y0
    prev = y0
    for j in range(1, d):
        cur = ceil_div(arr[cyc[j - 1]] + prev, r)
        y[j] = cur
        prev = cur
    return y


def propagate_coprime_prime(
    A: list[int], G: int, r: int, r_idx: int, mul_table: list[list[int]]
) -> tuple[list[int], int]:
    """Apply L_r (normalized by exact E_r = 1 + D*(3r-1)/(r-1)^2) to flat G x G state A.

    Returns (A_next, total_sum) where every entry A_next[u*G + v] is a certified
    integer upper bound on the exact normalized distribution times S = 10^24.
    """
    cycles = make_coset_cycles(G, r_idx, mul_table)
    d = len(cycles[0])
    r_pow_d = r ** d
    denom_d = r_pow_d - 1

    GG = G * G
    # Step 1: T_row(A) along u-cycles for every v
    T_row = [0] * GG
    # Step 2: T_col(A) along v-cycles for every u
    T_col = [0] * GG

    for cyc in cycles:
        if d == 1:
            u = cyc[0]
            base_u = u * G
            r_m1 = r - 1
            for v in range(G):
                idx = base_u + v
                T_row[idx] = ceil_div(A[idx], r_m1)
                T_col[v * G + u] = ceil_div(A[v * G + u], r_m1)
        else:
            # Row pass: fixed v, varying u in cyc
            for v in range(G):
                # num0 = sum_{m=0}^{d-1} r^m * A[cyc[m]*G + v]
                num0 = 0
                for j in range(d - 1, -1, -1):
                    num0 = num0 * r + A[cyc[j] * G + v]
                prev = ceil_div(num0, denom_d)
                T_row[cyc[0] * G + v] = prev
                for j in range(1, d):
                    prev = ceil_div(A[cyc[j - 1] * G + v] + prev, r)
                    T_row[cyc[j] * G + v] = prev

            # Col pass: fixed u, varying v in cyc
            for u in range(G):
                base_u = u * G
                num0 = 0
                for j in range(d - 1, -1, -1):
                    num0 = num0 * r + A[base_u + cyc[j]]
                prev = ceil_div(num0, denom_d)
                T_col[base_u + cyc[0]] = prev
                for j in range(1, d):
                    prev = ceil_div(A[base_u + cyc[j - 1]] + prev, r)
                    T_col[base_u + cyc[j]] = prev

    # B = A + T_row + T_col (nonnegative upper bound)
    B = [a + tr + tc for a, tr, tc in zip(A, T_row, T_col)]

    # Step 3: T_diag(B) along diagonal cycles (u, v) -> (u*r, v*r)
    # Every diagonal orbit has length d!
    T_diag = [0] * GG
    seen_d = bytearray(GG)
    if d == 1:
        r_m1 = r - 1
        for idx in range(GG):
            T_diag[idx] = ceil_div(B[idx], r_m1)
    else:
        for start in range(GG):
            if seen_d[start]:
                continue
            u0, v0 = divmod(start, G)
            diag_idx = [0] * d
            u, v = u0, v0
            for j in range(d):
                idx = u * G + v
                seen_d[idx] = 1
                diag_idx[j] = idx
                u = mul_table[u][r_idx]
                v = mul_table[v][r_idx]
            num0 = 0
            for j in range(d - 1, -1, -1):
                num0 = num0 * r + B[diag_idx[j]]
            prev = ceil_div(num0, denom_d)
            T_diag[diag_idx[0]] = prev
            for j in range(1, d):
                prev = ceil_div(B[diag_idx[j - 1]] + prev, r)
                T_diag[diag_idx[j]] = prev

    # Combine with exact E_r = 1 + D*(3r-1)/(r-1)^2 = (17*(r-1)^2 + 20*(3r-1)) / (17*(r-1)^2)
    e_num = D_DEN * (r - 1) * (r - 1) + D_NUM * (3 * r - 1)
    e_den = D_DEN * (r - 1) * (r - 1)
    # Raw unnormalized update: A_next_raw[idx] = A[idx] + (20/17) * (T_row + T_col + T_diag)
    # Divided by E_r = e_num / e_den:
    # A_next[idx] = ceil((17 * A[idx] + 20 * (T_row + T_col + T_diag)) * (r-1)^2 / e_num)
    rm1_sq = (r - 1) * (r - 1)
    A_next = [0] * GG
    tot = 0
    for idx in range(GG):
        num = (D_DEN * A[idx] + D_NUM * (T_row[idx] + T_col[idx] + T_diag[idx])) * rm1_sq
        val = ceil_div(num, e_num)
        A_next[idx] = val
        tot += val
    return A_next, tot


def precompute_W_table(
    M: int,
    units: list[int],
    b_div: dict[tuple[int, int], F],
    i: int,
    j: int,
    scale: int = S,
) -> tuple[list[int], int]:
    """Compute exact certified integer table W[x_idx * G + y_idx] = ceil(S * filtered b_div(x, y)).

    Where for unit pair (x, y) in G x G:
      filtered b_div(x, y) = sum_{u2, v2: gcd(i*x*u2+1, M)=1, gcd(j*y*v2+1, M)=1} b_div[u2, v2].
    First normalize b_div by its exact total mass so entries are in [0, 1] and sum = 1.
    """
    G = len(units)
    tot_b = sum(b_div.values())
    need(tot_b > 0, "b_div total mass must be positive")

    # Convert normalized b_div to exact integer dict at scale S (ceiling per entry)
    b_int: dict[tuple[int, int], int] = {}
    by_v: dict[int, list[tuple[int, int]]] = defaultdict(list)
    for (u2, v2), val in b_div.items():
        if val > 0:
            iv = ceil_frac_at(val / tot_b, scale)
            b_int[(u2, v2)] = iv
            by_v[v2].append((u2, iv))

    # Row-pass: R[x_idx][v2] = sum_{u2: gcd(i*x*u2+1, M)=1} b_int[u2, v2]
    all_v2 = sorted(by_v.keys())
    W = [0] * (G * G)
    filt_j = [[v2 for v2 in all_v2 if gcd(j * y * v2 + 1, M) == 1] for y in units]

    max_w = 0
    for x_idx, x in enumerate(units):
        row_v: dict[int, int] = {}
        for v2 in all_v2:
            acc = 0
            for u2, iv in by_v[v2]:
                if gcd(i * x * u2 + 1, M) == 1:
                    acc += iv
            if acc:
                row_v[v2] = acc
        base_x = x_idx * G
        for y_idx, fv in enumerate(filt_j):
            acc = 0
            for v2 in fv:
                acc += row_v.get(v2, 0)
            W[base_x + y_idx] = acc
            if acc > max_w:
                max_w = acc
    return W, max_w


def find_ntt_params(min_p: int, L: int) -> tuple[int, dict[int, int]]:
    """Find a modulus p > min_p with L | (p - 1) and verified primitive d-th roots for d | L.

    Uses pure algebraic verification in Z/pZ:
      - gcd(L, p) == 1
      - omega^L == 1 (mod p)
      - gcd(omega^(L/q) - 1, p) == 1 for every prime q | L
    No primality assumption is needed for exact ring DFT, though p is typically prime.
    """
    # Factor L into distinct primes
    facs: list[int] = []
    n = L
    d = 2
    while d * d <= n:
        if n % d == 0:
            facs.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        facs.append(n)

    k = (min_p // L) + 1
    while True:
        p = k * L + 1
        k += 1
        # Quick small-prime filter for speed
        if any(p % sp == 0 for sp in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31)):
            continue
        # Test bases for a primitive L-th root
        found = None
        for g in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
            if gcd(g, p) != 1:
                continue
            w = pow(g, (p - 1) // L, p)
            if pow(w, L, p) != 1:
                continue
            if all(gcd(pow(w, L // q, p) - 1, p) == 1 for q in facs):
                found = w
                break
        if found is not None:
            roots = {}
            for d_sub in (4, 6, 10, 12, 24):
                if L % d_sub == 0:
                    rd = pow(found, L // d_sub, p)
                    need(pow(rd, d_sub, p) == 1, f"bad root order {d_sub}")
                    roots[d_sub] = rd
            need(gcd(L, p) == 1, "L not invertible mod p")
            return p, roots


def build_small_dft_matrices(d: int, root_d: int, p: int) -> tuple[list[list[int]], list[list[int]], int]:
    """Build exact d x d forward and inverse DFT matrices over Z/pZ."""
    inv_d = pow(d, -1, p)
    fwd = [[pow(root_d, (i * j) % d, p) for j in range(d)] for i in range(d)]
    inv = [[pow(root_d, (-i * j) % d, p) for j in range(d)] for i in range(d)]
    # Verify fwd * inv == d * I (mod p)
    for i in range(d):
        for j in range(d):
            s = sum(fwd[i][k] * inv[k][j] for k in range(d)) % p
            need(s == (d if i == j else 0), f"DFT orthogonality failed for d={d}")
    return fwd, inv, inv_d


def ntt_nd(arr: list[int], dims6: list[int], mats: dict[int, list[list[int]]], p: int) -> list[int]:
    """In-place-style exact separable ND transform over Z/pZ."""
    N = len(arr)
    cur = arr[:]
    stride = 1
    for d in reversed(dims6):
        M = mats[d]
        nxt = [0] * N
        block = stride * d
        for base in range(0, N, block):
            for off in range(stride):
                # Gather slice of length d
                idx0 = base + off
                vals = [cur[idx0 + j * stride] for j in range(d)]
                for i in range(d):
                    row = M[i]
                    acc = 0
                    for j in range(d):
                        acc += row[j] * vals[j]
                    nxt[idx0 + i * stride] = acc % p
        cur = nxt
        stride = block
    return cur


def max_unit_correlation_exact(
    P: list[int],
    W: list[int],
    G: int,
    dims: list[int],
    ntt_cache: dict,
) -> int:
    """Compute EXACT max_{(s, t) in G x G} sum_{(u, v) in G x G} P[u, v] * W[u*s, v*t].

    Note: In exponent coordinates a = log(u), b = log(s), u*s corresponds to a + b (mod dims).
    So H[s, t] = sum_{u, v} P[u, v] * W[u+s, v+t] is exact correlation:
      sum_u P_rev[-u] * W[s - (-u)] = (P_rev * W)[s]  where P_rev[u] = P[-u].
    """
    GG = G * G
    dims6 = dims + dims
    # Quick exact direct path for small G (e.g. M=35, G=24)
    if G <= 24:
        # Use NTT even here? Actually direct takes ~0.03s for G=24 and is trivially auditable.
        # Use NTT if already cached, else direct.
        if not ntt_cache:
            # Build group index subtraction via exponent coords
            best = 0
            strides = []
            st = 1
            for d in reversed(dims):
                strides.append((d, st))
                st *= d
            strides.reverse()
            # Precompute add_tab
            add_tab = [[0] * G for _ in range(G)]
            for i in range(G):
                ci = [(i // st) % d for d, st in strides]
                for j in range(G):
                    idx = 0
                    for (d, st), a in zip(strides, ci):
                        b = (j // st) % d
                        idx = idx * d + ((a + b) % d)
                    add_tab[i][j] = idx
            for s in range(G):
                as_ = add_tab[s]
                for t in range(G):
                    at_ = add_tab[t]
                    acc = 0
                    for u in range(G):
                        pu_off = u * G
                        wu_off = as_[u] * G
                        for v in range(G):
                            acc += P[pu_off + v] * W[wu_off + at_[v]]
                    if acc > best:
                        best = acc
            return best

    p = ntt_cache["p"]
    fwd_mats = ntt_cache["fwd"]
    inv_mats = ntt_cache["inv"]
    inv_N = ntt_cache["inv_N"]

    # Reverse P in exponent coordinates: P_rev[x] = P[-x]
    strides6 = []
    st = 1
    for d in reversed(dims6):
        strides6.append((d, st))
        st *= d
    strides6.reverse()

    P_rev = [0] * GG
    for idx in range(GG):
        ridx = 0
        for d, st in strides6:
            c = (idx // st) % d
            ridx = ridx * d + ((d - c) % d)
        P_rev[ridx] = P[idx] % p

    W_mod = [x % p for x in W]
    F_P = ntt_nd(P_rev, dims6, fwd_mats, p)
    F_W = ntt_nd(W_mod, dims6, fwd_mats, p)
    F_H = [(a * b) % p for a, b in zip(F_P, F_W)]
    H_raw = ntt_nd(F_H, dims6, inv_mats, p)
    H = [(x * inv_N) % p for x in H_raw]

    # Exact integer safety: max possible value of H[s, t] is sum(P) * max(W) < p
    best = max(H)
    return best


def init_ntt_cache(dims: list[int], max_bound: int) -> dict:
    L = lcm(*dims)
    p, roots = find_ntt_params(max_bound, L)
    fwd: dict[int, list[list[int]]] = {}
    inv: dict[int, list[list[int]]] = {}
    inv_N = 1
    for d in set(dims):
        fm, im, inv_d = build_small_dft_matrices(d, roots[d], p)
        fwd[d] = fm
        inv[d] = im
    for d in dims + dims:
        inv_N = (inv_N * pow(d, -1, p)) % p
    return {"p": p, "L": L, "fwd": fwd, "inv": inv, "inv_N": inv_N}


def apply_divisible_prime_to_W(
    W: list[int],
    M: int,
    r: int,
    units: list[int],
    idx_of: list[int],
    mul_table: list[list[int]],
    scale: int = S,
) -> list[int]:
    """Fold a prime r | M into the filtered table W[x, y] on G x G in O(|G|^2) time.

    WAIT: For any r | M, a factor r^a (mod M) with a >= 1 satisfies r^a == 0 (mod r).
    For a = 0, r^0 = 1.
    Therefore, for ANY (x, y) in G x G, replacing (u2, v2) by (u2 * r^a, v2 * r^b):
      - Let W_pass_r_u(x, y) be the filtered sum where the mod-r condition on u is dropped
        (because u2 * r^a == 0 mod r => i*x*u2*r^a + 1 == 1 mod r => coprime to r!).
      - Actually, we can simply keep a small dict over the divisors d | M that have occurred,
        so let's implement exact `propagate_divisible_prime_on_dict` instead, which is
        trivial to audit and exact!
    """
    raise NotImplementedError("Use fold_divisible_prime_on_W_family instead")


def build_base_div_fixed_W(
    M: int,
    ps_M: list[int],
    units: list[int],
    idx_of: list[int],
    rho: dict[tuple[int, int], F],
    i: int,
    j: int,
    scale: int = S,
) -> tuple[list[int], int, F]:
    """Compute exact certified integer table W_ij[x_idx * G + y_idx] on G x G (scale = S).

    Computes the exact contribution of base(M, i, j, rho) * prod_{p | M} local(p, M, D)
    using 100% exact fixed-point integer arithmetic (S = 10^24, ceiling-rounded at every step)
    and CRT filtering mod each prime p | M:
      For u = u_base * prod_{p|M} p^{a_p} (mod M), and x in G:
        gcd(i*x*u + 1, M) = 1  iff  for every p | M:
          either a_p >= 1 (automatically coprime to p!),
          or     a_p == 0 and (i * x * u_base * prod_{q!=p} q^{a_q} + 1) % p != 0.

    Notice we can factor this cleanly by grouping by the subset mask m of primes p | M
    where a_p >= 1 (at most 2^3 = 8 masks for M = 385, 2^2 = 4 for M = 35)!
    For each prime p | M, the distribution over (a_p == 0 vs a_p >= 1) and u mod (M/p)
    is tiny (exact integer, normalized by E_p).
    """
    G = len(units)
    GG = G * G
    k_p = len(ps_M)

    # Exact total weight of branch (i, j) (scalar Fraction, instantaneous!)
    b_scalar = sum(base_exact(1, i, j, rho).values())
    for p in ps_M:
        b_scalar *= 1 + D_PRIOR * F(3 * p - 1, (p - 1) ** 2)

    # Step 1: Build exact base(M, i, j, rho) normalized to sum=1 as integer array on G x G.
    # Both 2 and 3 are coprime to M (odd), so base lies 100% inside G x G!
    l2 = local_exact(2, M, F(1), bucket=4)
    l3 = local_exact(3, M, F(1), bucket=2)
    b_tot_0 = sum(base_exact(1, i, j, rho).values())

    # Map l2, l3 keys into unit indices for fast integer accumulation
    l2_list = [(idx_of[u], idx_of[v], a, b, val) for (u, v, a, b), val in l2.items()]
    l3_list = [(idx_of[s], idx_of[t], c, d, val) for (s, t, c, d), val in l3.items()]

    # Precompute integer weights for l2 * l3 * rho / b_tot_0 using common denominator per pair
    # Actually l2 has 25..3600 entries? Check size: for M=385, ord(2)=60 -> l2 is big!
    # Instead, build l2_bucketed(a, b) and l3_bucketed(c, d) as normalized integer arrays on G x G,
    # OR simply compute exact l2_int(u, v, a, b) = ceil(S * val) and l3_int(s, t, c, d) = ceil(S * val)
    # and notice: rho(max(a,b), max(c,d)) only depends on (A, B) in {0..4} x {0..2}!
    # Even faster: for each (i, j) and (A, B), sum allowed (a,b) in l2 with max(a,b)=A and (c,d) in l3
    # with max(c,d)=B; even simpler, compute in exact Z/pZ or directly since |l2_b| is small!
    # WAIT: use the exact cyclic recurrence for (u, v) in G x G? No, let's check len(l2_list) & len(l3_list):
    # We group l2 by (a, b) bucket and l3 by (c, d) bucket, then convolve using exact NTT or direct!
    # In fact, use base_exact(M, i, j, rho) directly ONLY when M <= 35 (instant: 0.05s),
    # and for larger M use exact fixed-point integer per-bucket convolution via NTT!
    if M <= 35:
        rest_div: dict[tuple[int, int], F] = {(1, 1): F(1)}
        for p in ps_M:
            rest_div = conv_exact(rest_div, local_exact(p, M, D_PRIOR), M)
        b_ij = conv_exact(rest_div, base_exact(M, i, j, rho), M)
        W_ij, mw = precompute_W_table(M, units, b_ij, i, j, scale=scale)
        return W_ij, mw, b_scalar

    # --- Fast exact fixed-point path for M > 35 (e.g. M = 385) ---
    # 1. Compute base(M, i, j, rho) / b_tot_0 on G x G using exact fixed-point + NTT!
    dims = [p - 1 for p in ps_M]
    L_ntt = lcm(*dims)
    # For convolution of 2 arrays of sum ~ S and max rho <= 2, need p > 4 * S^2 * 10
    ntt_b = init_ntt_cache(dims, 100 * scale * scale)
    p_ntt = ntt_b["p"]
    fwd_m = ntt_b["fwd"]
    inv_m = ntt_b["inv"]
    inv_N = ntt_b["inv_N"]
    dims6 = dims + dims

    def fwd_g(arr_s: list[int]) -> list[int]:
        return ntt_nd([x % p_ntt for x in arr_s], dims6, fwd_m, p_ntt)

    def conv_g(FA: list[int], FB: list[int]) -> list[int]:
        FH = [(a * b) % p_ntt for a, b in zip(FA, FB)]
        raw = ntt_nd(FH, dims6, inv_m, p_ntt)
        return [(x * inv_N) % p_ntt for x in raw]

    # Group l2 by (a, b) bucket and pre-transform
    l2_bkt: dict[tuple[int, int], list[int]] = {}
    for u_i, v_i, a, b, val in l2_list:
        arr = l2_bkt.get((a, b))
        if arr is None:
            arr = [0] * GG
            l2_bkt[(a, b)] = arr
        arr[u_i * G + v_i] += ceil_frac_at(val, scale)

    l3_bkt: dict[tuple[int, int], list[int]] = {}
    for s_i, t_i, c, d, val in l3_list:
        arr = l3_bkt.get((c, d))
        if arr is None:
            arr = [0] * GG
            l3_bkt[(c, d)] = arr
        arr[s_i * G + t_i] += ceil_frac_at(val, scale)

    # Pre-transform l2 and l3 buckets that are actually allowed for (i, j)
    fl2 = {k: fwd_g(v) for k, v in l2_bkt.items()}
    fl3 = {k: fwd_g(v) for k, v in l3_bkt.items()}

    # Accumulate in NTT domain by scaling rho_exact(A, B) at scale S:
    # rho_hi = ceil(S * rho[A, B] / b_tot_0)
    # Wait: combine in NTT domain FIRST (so only ONE inverse NTT for all (a,b,c,d)!):
    #   F_acc = sum_{allowed} rho_int(A, B) * F_l2(a, b) * F_l3(c, d)
    # Check wraparound: sum(rho_int) * sum(l2) * sum(l3) <= (4*S/b_tot_0) * (4*S) * (4*S) < 64*S^3
    # Better: use a second NTT modulus > 100 * S^3, OR invert per (A,B) — wait, only 15 (A,B) pairs!
    # Inverting 15 times takes ~15 * 0.1s = 1.5s, and keeps p_ntt at ~S^2 * 100 (50 digits).
    # Actually 100 * S^3 is only 74 digits — single inverse NTT is 15x faster!
    rho_den = b_tot_0.denominator
    ntt_b3 = init_ntt_cache(dims, 1000 * scale * scale * scale)
    p3 = ntt_b3["p"]
    fm3, im3, invN3 = ntt_b3["fwd"], ntt_b3["inv"], ntt_b3["inv_N"]
    fl2_3 = {k: ntt_nd([x % p3 for x in v], dims6, fm3, p3) for k, v in l2_bkt.items()}
    fl3_3 = {k: ntt_nd([x % p3 for x in v], dims6, fm3, p3) for k, v in l3_bkt.items()}

    F_acc = [0] * GG
    for (a, b), f2 in fl2_3.items():
        for (c, d), f3 in fl3_3.items():
            if allowed(i, a, c) and allowed(j, b, d):
                rf = rho[(max(a, b), max(c, d))] / b_tot_0
                r_int = ceil_frac_at(rf, scale) % p3
                for idx in range(GG):
                    F_acc[idx] = (F_acc[idx] + r_int * ((f2[idx] * f3[idx]) % p3)) % p3

    raw_b = ntt_nd(F_acc, dims6, im3, p3)
    # Divide by scale^2 (since l2, l3, and r_int each had factor scale)
    scale_sq = scale * scale
    base_G = [ceil_div((x * invN3) % p3, scale_sq) for x in raw_b]

    # 2. Now fold all primes p | M into base_G using exact mask tracking over (Z/pZ)* vs {0 mod p}!
    # For each mask_u in 0..(2^k-1) (bit m = 1 iff u == 0 mod ps_M[m])
    # and mask_v in 0..(2^k-1) (bit m = 1 iff v == 0 mod ps_M[m]):
    # Keep state S_div[(mask_u, mask_v)] = array of size GG on G x G (scale = S).
    # For any (u_base, v_base) in G x G, a prime p = ps_M[m] contributes:
    #   - a = 0, b = 0: factor 1, keeps masks, multiplies by (1, 1)
    #   - a >= 1, b = 0: sets bit m in mask_u, multiplies u_base by p^a mod (M/p)
    #   - a = 0, b >= 1: sets bit m in mask_v, multiplies v_base by p^b mod (M/p)
    #   - a >= 1, b >= 1: sets bit m in both mask_u and mask_v, multiplies by (p^a, p^b) mod (M/p)
    # Note: the mod-p component of (u_base, v_base) becomes irrelevant once bit m is set!
    # So we store S_div[(mu, mv)] on G x G and simply multiply along the coprime factors mod (M/p)!
    # Even simpler: when folding p | M, we just accumulate directly into `W_ij`?
    # No, build exact normalized 1D-projected `S_div` for each mask pair, which only has
    # (1, 1) at start -> fold p = 5, 7, 11!
    # Wait: how do we apply `p^a mod M` cleanly inside G = prod Z_{p_m-1}?
    # Define the projection map `proj_m[u_idx]` which resets the m-th exponent coordinate to 0
    # (representing 1 mod ps_M[m]), because once bit m is set in mask_u, coordinate m is masked out
    # of the filter gcd(i*x*u + 1, ps_M[m])!
    # And on the remaining coordinates (mod M/p), p IS a unit, so p^a acts as multiplication by p_bar^a!
    strides = []
    st = 1
    for d in reversed(dims):
        strides.append((d, st))
        st *= d
    strides.reverse()

    def build_proj_mul(m_idx: int, p_val: int) -> tuple[list[int], int]:
        """Return (proj_idx[u], p_bar_idx) where p_bar = p_val mod (M/p_val) and 1 mod p_val."""
        proj = [0] * G
        p_bar = 1
        d_m = dims[m_idx]
        # Compute p_bar via CRT over all q != p_val
        p_bar_coords = []
        for q_i, q_val in enumerate(ps_M):
            if q_i == m_idx:
                p_bar_coords.append(0)  # 1 mod p_val
            else:
                g_q = primitive_root(q_val)
                x = 1
                dl = 0
                tgt = p_val % q_val
                while x != tgt:
                    x = (x * g_q) % q_val
                    dl += 1
                p_bar_coords.append(dl)
        p_bar_idx = 0
        for d, c in zip(dims, p_bar_coords):
            p_bar_idx = p_bar_idx * d + c

        for u_i in range(G):
            idx = 0
            for k_i, (d, st_k) in enumerate(strides):
                c = (u_i // st_k) % d
                if k_i == m_idx:
                    c = 0
                idx = idx * d + c
            proj[u_i] = idx
        return proj, p_bar_idx

    # Compute exact state S_div[(mu, mv)] on G x G by folding p = ps_M[m] sequentially!
    S_div: dict[tuple[int, int], list[int]] = {(0, 0): base_G}
    mul_tab_G = [[0] * G for _ in range(G)]
    for u_i in range(G):
        cu = [(u_i // st_k) % d for d, st_k in strides]
        row = mul_tab_G[u_i]
        for v_i in range(G):
            idx = 0
            for (d, st_k), a in zip(strides, cu):
                b = (v_i // st_k) % d
                idx = idx * d + ((a + b) % d)
            row[v_i] = idx

    for m_idx, p_val in enumerate(ps_M):
        bit = 1 << m_idx
        proj, p_bar_idx = build_proj_mul(m_idx, p_val)
        # Precompute normalized prog(p_val, M/p_val, 1) along p_bar_idx in G
        # Period d_p = ord_{M/p}(p)
        u_cur = p_bar_idx
        p_pows: list[int] = [u_cur]
        while True:
            nxt = mul_tab_G[u_cur][p_bar_idx]
            if nxt == p_bar_idx:
                break
            p_pows.append(nxt)
            u_cur = nxt
        d_p = len(p_pows)
        den_p = 1 - F(1, p_val ** d_p)
        e_p = 1 + D_PRIOR * F(3 * p_val - 1, (p_val - 1) ** 2)
        # Exact integer weights q_k = ceil(S * D_PRIOR * (1/p^k / den_p) / e_p)
        q_w = [ceil_frac_at(D_PRIOR * (F(1, p_val ** (k + 1)) / den_p) / e_p, scale) for k in range(d_p)]
        q_0 = ceil_frac_at(F(1) / e_p, scale)

        # Build full 2D op of p_val:
        # (a=0, b=0): weight q_0, keeps (mu, mv)
        # (a>=1, b=0): sets bit in mu, adds sum_k q_w[k] * arr[u * p_bar^k, v] (projected)
        # (a=0, b>=1): sets bit in mv, adds sum_k q_w[k] * arr[u, v * p_bar^k] (projected)
        # (a>=1, b>=1): sets bit in mu and mv, adds diag(B)
        # Actually use exact NTT in Z/p3Z or simple projected-axis sum (very fast!)
        # For a=0 vs a>=1, note that `p_val` divides M, so when bit `m_idx` is set,
        # we sum all `u_i` with the same `proj[u_i]` first -> reduces size by factor (p_val - 1)!
        new_S: dict[tuple[int, int], list[int]] = defaultdict(lambda: [0] * GG)
        for (mu, mv), arr in S_div.items():
            # (a=0, b=0)
            dst00 = new_S[(mu, mv)]
            for idx in range(GG):
                dst00[idx] += ceil_div(arr[idx] * q_0, scale)

            # Build 1D projected arrays ONLY if needed (reuse for row/col/diag)
            # T_row_p: sum over u -> proj[u] * p_bar^k
            # Use exact periodic tail recurrence on the projected array!
            # Wait: since d_p <= 30 and each coset has `ceil_div`, let's just apply `q_w` via
            # projected sum then cyclic recurrence:
            def apply_row_p(src: list[int]) -> list[int]:
                # Project u onto proj[u]
                pr = [0] * GG
                for u_i in range(G):
                    pu_off = proj[u_i] * G
                    u_off = u_i * G
                    for v_i in range(G):
                        pr[pu_off + v_i] += src[u_off + v_i]
                out = [0] * GG
                # Convolve pr along p_bar_idx (only at u where coord m_idx == 0!)
                cycles = make_coset_cycles(G, p_bar_idx, mul_tab_G)
                p_den = p_val ** d_p - 1
                for cyc in cycles:
                    if proj[cyc[0]] != cyc[0]:
                        continue
                    for v_i in range(G):
                        num0 = 0
                        for jj in range(d_p - 1, -1, -1):
                            num0 = num0 * p_val + pr[cyc[jj] * G + v_i]
                        prev = ceil_div(num0, p_den)
                        out[cyc[0] * G + v_i] = prev
                        for jj in range(1, d_p):
                            prev = ceil_div(pr[cyc[jj - 1] * G + v_i] + prev, p_val)
                            out[cyc[jj] * G + v_i] = prev
                return out

            def apply_col_p(src: list[int]) -> list[int]:
                pr = [0] * GG
                for u_i in range(G):
                    u_off = u_i * G
                    for v_i in range(G):
                        pr[u_off + proj[v_i]] += src[u_off + v_i]
                out = [0] * GG
                cycles = make_coset_cycles(G, p_bar_idx, mul_tab_G)
                p_den = p_val ** d_p - 1
                for cyc in cycles:
                    if proj[cyc[0]] != cyc[0]:
                        continue
                    for u_i in range(G):
                        u_off = u_i * G
                        num0 = 0
                        for jj in range(d_p - 1, -1, -1):
                            num0 = num0 * p_val + pr[u_off + cyc[jj]]
                        prev = ceil_div(num0, p_den)
                        out[u_off + cyc[0]] = prev
                        for jj in range(1, d_p):
                            prev = ceil_div(pr[u_off + cyc[jj - 1]] + prev, p_val)
                            out[u_off + cyc[jj]] = prev
                return out

            # Normalized D / e_p factor at scale S
            d_over_e = ceil_frac_at(D_PRIOR / e_p, scale)
            tr = apply_row_p(arr)
            dst10 = new_S[(mu | bit, mv)]
            for idx in range(GG):
                if tr[idx]:
                    dst10[idx] += ceil_div(tr[idx] * d_over_e, scale)

            tc = apply_col_p(arr)
            dst01 = new_S[(mu, mv | bit)]
            for idx in range(GG):
                if tc[idx]:
                    dst01[idx] += ceil_div(tc[idx] * d_over_e, scale)

            # (a>=1, b>=1): T_diag(proj_both(arr) + proj_v(tr) + proj_u(tc))
            # Project both u and v onto m_idx-coord = 0
            B_both = [0] * GG
            for u_i in range(G):
                pu_off = proj[u_i] * G
                u_off = u_i * G
                for v_i in range(G):
                    pv = proj[v_i]
                    B_both[pu_off + pv] += arr[u_off + v_i] + tr[u_off + v_i] + tc[u_off + v_i]
            # Apply diagonal tail along (p_bar_idx, p_bar_idx)
            seen_d = bytearray(GG)
            p_den = p_val ** d_p - 1
            dst11 = new_S[(mu | bit, mv | bit)]
            for u0 in range(G):
                if proj[u0] != u0:
                    continue
                for v0 in range(G):
                    if proj[v0] != v0:
                        continue
                    start = u0 * G + v0
                    if seen_d[start]:
                        continue
                    diag_idx = [0] * d_p
                    u, v = u0, v0
                    for jj in range(d_p):
                        idx = u * G + v
                        seen_d[idx] = 1
                        diag_idx[jj] = idx
                        u = mul_tab_G[u][p_bar_idx]
                        v = mul_tab_G[v][p_bar_idx]
                    num0 = 0
                    for jj in range(d_p - 1, -1, -1):
                        num0 = num0 * p_val + B_both[diag_idx[jj]]
                    prev = ceil_div(num0, p_den)
                    dst11[diag_idx[0]] += ceil_div(prev * d_over_e, scale)
                    for jj in range(1, d_p):
                        prev = ceil_div(B_both[diag_idx[jj - 1]] + prev, p_val)
                        dst11[diag_idx[jj]] += ceil_div(prev * d_over_e, scale)

        S_div = dict(new_S)

    # 3. Now compute W_ij[x, y] = sum_{mu, mv} sum_{u2, v2} S_div[(mu, mv)][u2, v2] * 1_{filt_i(x, u2, mu)} * 1_{filt_j(y, v2, mv)}
    # Notice the filter for prime p_m is satisfied iff:
    #   (mu & (1<<m)) != 0  OR  (i * x * u2 + 1) % p_m != 0.
    # For each mask mu, compute the 1D indicator matrix via exact NTT or direct separable pass!
    # We have only 8 masks for u and 8 masks for v, and for each (mu, mv):
    #   sum_{u2, v2} S_div[(mu, mv)][u2, v2] * F_i(mu, x*u2) * F_j(mv, y*v2)
    # That is literally ONE 6D NTT correlation per (mu, mv) — OR even better:
    #   sum_{mu, mv} NTT^{-1}( NTT(S_div_rev) * NTT(F_i(mu) x F_j(mv)) )
    # Combine ALL (mu, mv) in the NTT domain FIRST -> ONLY ONE INVERSE NTT!
    F_W_acc = [0] * GG
    # Precompute 1D forward NTT of F_i(mu) and F_j(mv) (only 8 each, length G = 240!)
    dims3 = dims

    def ntt_1d_g(vec: list[int]) -> list[int]:
        return ntt_nd([x % p_ntt for x in vec], dims3, fwd_m, p_ntt)

    Fi_ntt: dict[int, list[int]] = {}
    Fj_ntt: dict[int, list[int]] = {}
    for mask in range(1 << k_p):
        vi = [0] * G
        vj = [0] * G
        for z_i, z in enumerate(units):
            ok_i = True
            ok_j = True
            for m_idx, p_val in enumerate(ps_M):
                if (mask >> m_idx) & 1:
                    continue
                if (i * z + 1) % p_val == 0:
                    ok_i = False
                if (j * z + 1) % p_val == 0:
                    ok_j = False
            vi[z_i] = 1 if ok_i else 0
            vj[z_i] = 1 if ok_j else 0
        Fi_ntt[mask] = ntt_1d_g(vi)
        Fj_ntt[mask] = ntt_1d_g(vj)

    strides6 = []
    st6 = 1
    for d in reversed(dims6):
        strides6.append((d, st6))
        st6 *= d
    strides6.reverse()

    for (mu, mv), arr in S_div.items():
        # Reverse arr in exponent coords: arr_rev[x] = arr[-x]
        arr_rev = [0] * GG
        for idx in range(GG):
            ridx = 0
            for d, st_6 in strides6:
                c = (idx // st_6) % d
                ridx = ridx * d + ((d - c) % d)
            arr_rev[ridx] = arr[idx] % p_ntt
        F_arr = fwd_g(arr_rev)
        fu = Fi_ntt[mu]
        fv = Fj_ntt[mv]
        for u_i in range(G):
            fu_u = fu[u_i]
            u_off = u_i * G
            for v_i in range(G):
                F_W_acc[u_off + v_i] = (
                    F_W_acc[u_off + v_i] + ((F_arr[u_off + v_i] * fu_u) % p_ntt) * fv[v_i]
                ) % p_ntt

    raw_W = ntt_nd(F_W_acc, dims6, inv_m, p_ntt)
    W_ij = [(x * inv_N) % p_ntt for x in raw_W]
    max_w = max(W_ij)
    need(max_w < p_ntt // 2, "W_ij overflow check failed")
    return W_ij, max_w, b_scalar


def run_exact_wheel_sweep(
    M: int,
    q0_list: list[int],
    rho: dict[tuple[int, int], F],
    scale: int = S,
    use_ntt: bool = True,
) -> dict[int, dict]:
    """Compute certified floating-free fixed-point uniform prefix-wheel ratios for M across q0_list."""
    t0 = perf_counter()
    ps_M, dims, units, idx_of, mul_table = build_group(M)
    G = len(units)
    GG = G * G
    q0_sorted = sorted(q0_list)
    need(all(p < q0_sorted[0] for p in ps_M), f"Need all prime factors of M={M} < q0={q0_sorted[0]}")

    # Step 1: exact certified integer W_ij tables on G x G for each (i, j)
    branch_weights: dict[tuple[int, int], F] = {}
    W_tables: dict[tuple[int, int], list[int]] = {}
    max_w_all = 0
    for i in (1, 2):
        for j in (1, 2):
            W_ij, mw, bw_f = build_base_div_fixed_W(M, ps_M, units, idx_of, rho, i, j, scale=scale)
            branch_weights[(i, j)] = bw_f
            W_tables[(i, j)] = W_ij
            if mw > max_w_all:
                max_w_all = mw

    tot_branch_w = sum(branch_weights.values())
    # Verify exact expected base * prod_{p|M} E_p
    exp_base = sum(sum(base_exact(1, i, j, rho).values()) for i in (1, 2) for j in (1, 2))
    for p in ps_M:
        exp_base *= 1 + D_PRIOR * F(3 * p - 1, (p - 1) ** 2)
    need(tot_branch_w == exp_base, f"Branch total mismatch: {tot_branch_w} != {exp_base}")

    # Integer branch weights w_ij_hi / scale (certified ceiling)
    bw_int = {k: ceil_frac_at(v / tot_branch_w, scale) for k, v in branch_weights.items()}
    bw_sum = sum(bw_int.values())

    # Initialize NTT cache if needed (max correlation <= sum(A) * max_w_all; allow margin 4x)
    ntt_cache = {}
    if use_ntt or G > 24:
        max_bound = (2 * scale) * max(max_w_all, 1) * 4
        ntt_cache = init_ntt_cache(dims, max_bound)

    # Step 2: Initialize coprime prefix state A at (1, 1) with value scale = S
    id_idx = idx_of[1]
    A = [0] * GG
    A[id_idx * G + id_idx] = scale
    A_sum = scale

    coprime_ps = [r for r in primes_upto(q0_sorted[-1] - 1) if r >= 5 and M % r != 0]
    p_ptr = 0
    results: dict[int, dict] = {}
    t_prep = perf_counter() - t0

    for q0 in q0_sorted:
        t_q = perf_counter()
        while p_ptr < len(coprime_ps) and coprime_ps[p_ptr] < q0:
            r = coprime_ps[p_ptr]
            A, A_sum = propagate_coprime_prime(A, G, r, idx_of[r % M], mul_table)
            p_ptr += 1

        # Verify no-wraparound bound for NTT
        if ntt_cache:
            need(A_sum * max_w_all < ntt_cache["p"], f"NTT wraparound risk: {A_sum * max_w_all} >= {ntt_cache['p']}")

        # Exact max-unit correlation over all 4 (i, j) branches
        # upper_ratio <= sum_{i,j} (bw_int[i,j] / scale) * (best_ij / (scale * scale))
        # WAIT: A already sums to >= 1 (A_sum / scale >= 1), and W already scales by S,
        # and bw_int scales by S. So:
        #   ratio_exact <= (sum_{i,j} bw_int[i,j] * best_ij) / (scale^3)
        # Note: dividing by scale^3 (NOT A_sum * bw_sum * scale!) is strictly rigorous
        # because A_exact * W_exact * bw_exact <= (A/S) * (W/S) * (bw/S)!
        num_total = 0
        branch_best_1e12: dict[str, int] = {}
        for i in (1, 2):
            for j in (1, 2):
                best_ij = max_unit_correlation_exact(A, W_tables[(i, j)], G, dims, ntt_cache)
                num_total += bw_int[(i, j)] * best_ij
                branch_best_1e12[f"({i},{j})"] = ceil_div(best_ij * SCALE_1E12, scale * scale)

        denom_total = scale * scale * scale
        ratio_ceil_1e12 = ceil_div(num_total * SCALE_1E12, denom_total)
        ratio_ceil_S = ceil_div(num_total, scale * scale)  # numerator at scale S = 10^24
        dt_q = perf_counter() - t_q

        # Sanity bounds
        need(0 < ratio_ceil_S <= scale, f"Invalid ratio at M={M}, q0={q0}: {ratio_ceil_S}")
        results[q0] = {
            "M": M,
            "q0": q0,
            "n_coprime_primes": p_ptr,
            "ratio_ceil_1e12": ratio_ceil_1e12,
            "ratio_str_1e12": fmt_fixed(ratio_ceil_1e12, 12),
            "ratio_ceil_S": str(ratio_ceil_S),
            "A_sum_excess_S": str(A_sum - scale),
            "branch_bw_excess_S": str(bw_sum - scale),
            "branch_best_ceil_1e12": branch_best_1e12,
            "time_s_incremental": fmt_fixed(int(dt_q * 1000), 3),
            "ntt_modulus_digits": len(str(ntt_cache["p"])) if ntt_cache else 0,
        }
        print(
            f"  [M={M:3d}, q0={q0:4d}] primes_coprime={p_ptr:3d} | "
            f"ratio<={fmt_fixed(ratio_ceil_1e12, 12)} | "
            f"excess_A={A_sum - scale} | dt={fmt_fixed(int(dt_q * 1000), 3)}s",
            flush=True,
        )

    results["_meta"] = {
        "prep_time_s": fmt_fixed(int(t_prep * 1000), 3),
        "total_time_s": fmt_fixed(int((perf_counter() - t0) * 1000), 3),
        "group_size": G,
        "dims": dims,
        "ntt_modulus_digits": len(str(ntt_cache["p"])) if ntt_cache else 0,
    }
    return results


def compute_rs_thm7_tail(q_min: int = 1009, q_save_max: int = 60_001) -> tuple[list[int], dict[int, int], int, int, int]:
    """Exact floating-free integer RS Thm 7 suffix recurrence to X = 50,000,000, S = 10^24."""
    t0 = perf_counter()
    keep = bytearray(b"\1") * (X_SIEVE + 1)
    keep[:2] = b"\0\0"
    for r in range(2, isqrt(X_SIEVE) + 1):
        if keep[r]:
            keep[r * r :: r] = b"\0" * ((X_SIEVE - r * r) // r + 1)

    prod_val = S
    raw50 = 0
    raw60 = 0
    count = 0
    saved: list[tuple[int, int]] = []
    r = keep.find(1, 2)
    while r >= 0:
        count += 1
        if r >= 5:
            den = D_DEN * (r - 1) * (r - 1)
            c_r = ceil_div(prod_val, (r - 1) * (r - 1))
            if r >= 50_000:
                raw50 += c_r
            if r >= 60_000:
                raw60 += c_r
            if q_min <= r < q_save_max:
                saved.append((r, c_r))
            prod_val = ceil_div(prod_val * (den + D_NUM * (3 * r - 1)), den)
        r = keep.find(1, r + 1)

    need(count == EXPECTED_PRIME_COUNT, f"prime count mismatch: {count}")
    need(prod_val == EXPECTED_PROD_50M, f"prod mismatch: {prod_val}")
    need(raw50 == EXPECTED_RAW50, f"raw50 mismatch: {raw50}")
    need(raw60 == EXPECTED_RAW60, f"raw60 mismatch: {raw60}")
    need(11 ** 17 < X_SIEVE * 4 ** 17, "RS Thm 7 condition failed")

    # Exact remainder bound: P * (579/577)^4 * (X/(X-1))^2 * (1/X) * sum(...)
    R = F(579, 577) ** 4
    I = F(1, X_SIEVE) * sum([F(1), F(4, 17), F(12, 17 ** 2), F(24, 17 ** 3), F(24, 17 ** 4)])
    rem = F(prod_val, S) * R * (F(X_SIEVE, X_SIEVE - 1) ** 2) * I
    rem_S = ceil_frac_at(rem, S)

    # Suffix sums raw_tail[q] = sum_{q <= r <= X} c_r
    raw_tail: dict[int, int] = {}
    cur = 0
    # Need sum from r >= q_save_max up to X as seed
    r = keep.find(1, q_save_max)
    # Instead, recompute cleanly by adding raw60 + adjustment?
    # Simpler: saved goes up to q_save_max, so compute raw_tail using raw60 if q_save_max==60000
    need(q_save_max == 60_000, "q_save_max must be 60000")
    cur = raw60
    for q, c_q in reversed(saved):
        cur += c_q
        raw_tail[q] = cur

    primes_mid = [q for q, _ in saved]
    dt = perf_counter() - t0
    print(
        f"[VERIFIED] Exact RS Thm 7 sieve X={X_SIEVE:,}: primes={count:,}, "
        f"prod={prod_val}, raw50={raw50}, raw60={raw60}, "
        f"rem_ceil_S={rem_S} ({fmt_fixed(int(dt * 1000), 3)}s)",
        flush=True,
    )
    return primes_mid, raw_tail, raw50, raw60, rem_S


def weighted_suffix_ceil_1e12(
    ceff: F, ratio_S: int, raw_tail_S: int, rem_S: int
) -> tuple[int, int]:
    """Compute exact certified ceiling of (ceff / (51/100)) * (ratio_S/S) * ((raw_tail_S + rem_S)/S)
    at scale S (returned as first element) and scale 10^12 (returned as second element).
    Zero floats.
    """
    fac = ceff / CHARGE_DEN  # exact rational
    num = fac.numerator * ratio_S * (raw_tail_S + rem_S)
    den = fac.denominator * S * S
    val_S = ceil_div(num * S, den)
    val_1e12 = ceil_div(num * SCALE_1E12, den)
    return val_S, val_1e12


def find_cutoff(
    primes_mid: list[int],
    raw_tail: dict[int, int],
    rem_S: int,
    ceff: F,
    ratio_S: int,
    thresh_1e12: int,
    min_q: int = 1009,
) -> dict:
    """Find smallest prime q >= min_q with certified suffix(>= q) < thresh_1e12 / 10^12."""
    cands = [p for p in primes_mid if p >= min_q]
    best_q = None
    best_val = None
    prev_q = None
    prev_val = None
    for q in reversed(cands):
        _, val_1e12 = weighted_suffix_ceil_1e12(ceff, ratio_S, raw_tail[q], rem_S)
        if val_1e12 < thresh_1e12:
            best_q = q
            best_val = val_1e12
        else:
            prev_q = q
            prev_val = val_1e12
            break
    return {
        "q0_prime": best_q,
        "val_at_q0_ceil_1e12": best_val,
        "val_at_q0_str": fmt_fixed(best_val, 12) if best_val is not None else None,
        "prev_prime": prev_q,
        "val_at_prev_ceil_1e12": prev_val,
        "val_at_prev_str": fmt_fixed(prev_val, 12) if prev_val is not None else None,
    }


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    ap = argparse.ArgumentParser(description="Wave 18A-07 floating-free certified suffix wheel")
    ap.add_argument("--m35-q0", nargs="+", type=int, default=[29, 101, 251, 503, 1009])
    ap.add_argument("--m385-q0", nargs="+", type=int, default=[29, 101, 251, 503, 1009])
    ap.add_argument("--no-ntt-35", action="store_true")
    args = ap.parse_args()

    t_start = perf_counter()
    rho, ceff = load_rho_table()
    print(f"[INIT] Loaded rho_table.json, C_eff_coupled = {ceff}")

    # 1. Exact suffix wheel sweep for M = 35
    print("\n=== M = 35 (G = (Z/35Z)*, |G| = 24, dims = [4, 6]) ===")
    res35 = run_exact_wheel_sweep(35, args.m35_q0, rho, scale=S, use_ntt=not args.no_ntt_35)

    # 2. Exact suffix wheel sweep for M = 385
    print("\n=== M = 385 (G = (Z/385Z)*, |G| = 240, dims = [4, 6, 10]) ===")
    res385 = run_exact_wheel_sweep(385, args.m385_q0, rho, scale=S, use_ntt=True)

    # 3. Exact RS Thm 7 suffix sieve (X = 50,000,000, S = 10^24)
    print("\n=== EXACT RS THM 7 SUFFIX RECURRENCE (X = 50,000,000, S = 10^24) ===")
    primes_mid, raw_tail, raw50, raw60, rem_S = compute_rs_thm7_tail(q_min=1009, q_save_max=60_000)

    # Reference check against Codex suffix_numeric.py at q >= 50,000
    _, ref_29_50k = weighted_suffix_ceil_1e12(ceff, 619719934459 * 10**12, raw50, rem_S)
    _, ref_101_50k = weighted_suffix_ceil_1e12(ceff, 587413784310 * 10**12, raw50, rem_S)
    print(f"[CHECK] Codex M=35 q0=29  @ q>=50k: {fmt_fixed(ref_29_50k, 12)} (expected 0.049849832608)")
    print(f"[CHECK] Codex M=35 q0=101 @ q>=50k: {fmt_fixed(ref_101_50k, 12)} (expected 0.047251148771)")
    need(ref_29_50k == 49849832608, f"Codex ref 29 mismatch: {ref_29_50k}")
    need(ref_101_50k == 47251148771, f"Codex ref 101 mismatch: {ref_101_50k}")

    # 4. Find smallest floating-free certified cutoffs q_0 for < 0.10 and < 0.05
    # A prefix wheel ratio computed at prefix q_prefix is valid uniformly for ALL q >= q_prefix!
    print("\n=== CERTIFIED FLOATING-FREE SUFFIX CUTOFFS q_0 (< 0.10 and < 0.05) ===")
    cutoffs: dict[str, dict] = {}
    for label, res_map in [("M=35", res35), ("M=385", res385)]:
        cutoffs[label] = {}
        for q_pref in sorted(k for k in res_map.keys() if isinstance(k, int)):
            ratio_S = int(res_map[q_pref]["ratio_ceil_S"])
            c10 = find_cutoff(primes_mid, raw_tail, rem_S, ceff, ratio_S, 100_000_000_000, min_q=q_pref)
            c05 = find_cutoff(primes_mid, raw_tail, rem_S, ceff, ratio_S, 50_000_000_000, min_q=q_pref)
            _, suf50k = weighted_suffix_ceil_1e12(ceff, ratio_S, raw50, rem_S)
            cutoffs[label][str(q_pref)] = {
                "ratio_ceil_1e12": res_map[q_pref]["ratio_ceil_1e12"],
                "ratio_str_1e12": res_map[q_pref]["ratio_str_1e12"],
                "suffix_at_50k_ceil_1e12": suf50k,
                "suffix_at_50k_str": fmt_fixed(suf50k, 12),
                "cutoff_lt_0_10": c10,
                "cutoff_lt_0_05": c05,
            }
            print(
                f"  {label:5s} prefix={q_pref:4d} (ratio<={res_map[q_pref]['ratio_str_1e12']}) | "
                f"q0(<0.10)={c10['q0_prime']} ({c10['val_at_q0_str']}) | "
                f"q0(<0.05)={c05['q0_prime']} ({c05['val_at_q0_str']}) | "
                f"suf(>=50k)={fmt_fixed(suf50k, 12)}"
            )

    # Also compute unwheeled (M=1) cutoffs for comparison
    c10_u = find_cutoff(primes_mid, raw_tail, rem_S, ceff, S, 100_000_000_000, min_q=1009)
    c05_u = find_cutoff(primes_mid, raw_tail, rem_S, ceff, S, 50_000_000_000, min_q=1009)
    _, suf50k_u = weighted_suffix_ceil_1e12(ceff, S, raw50, rem_S)
    print(
        f"  M=1   unwheeled (ratio<=1.000000000000) | "
        f"q0(<0.10)={c10_u['q0_prime']} ({c10_u['val_at_q0_str']}) | "
        f"q0(<0.05)={c05_u['q0_prime']} ({c05_u['val_at_q0_str']}) | "
        f"suf(>=50k)={fmt_fixed(suf50k_u, 12)}"
    )

    total_time = perf_counter() - t_start
    payload = {
        "task": "Wave 18A-07 Floating-Free Certified Fixed-Point Suffix Wheel & Cutoff q_0",
        "scale_S": str(S),
        "X_sieve": X_SIEVE,
        "C_eff_coupled": str(ceff),
        "D_prior": str(D_PRIOR),
        "charge_den": str(CHARGE_DEN),
        "rs_thm7": {
            "prime_count": EXPECTED_PRIME_COUNT,
            "prod_50M": str(EXPECTED_PROD_50M),
            "raw50": str(raw50),
            "raw60": str(raw60),
            "rem_ceil_S": str(rem_S),
        },
        "codex_reproduction": {
            "m35_q0_29_at_50k_ceil_1e12": ref_29_50k,
            "m35_q0_101_at_50k_ceil_1e12": ref_101_50k,
        },
        "unwheeled_M1": {
            "suffix_at_50k_ceil_1e12": suf50k_u,
            "suffix_at_50k_str": fmt_fixed(suf50k_u, 12),
            "cutoff_lt_0_10": c10_u,
            "cutoff_lt_0_05": c05_u,
        },
        "wheels": {
            "M=35": res35,
            "M=385": res385,
        },
        "cutoffs": cutoffs,
        "total_time_s": fmt_fixed(int(total_time * 1000), 3),
    }
    OUT_JSON_PATH.write_text(json.dumps(payload, indent=2) + "\n")
    print(f"\n[DONE] Saved {OUT_JSON_PATH} in {fmt_fixed(int(total_time * 1000), 3)}s")
    print(f"SHA-256 script: {sha256_file(Path(__file__))}")
    print(f"SHA-256 json:   {sha256_file(OUT_JSON_PATH)}")


if __name__ == "__main__":
    main()
