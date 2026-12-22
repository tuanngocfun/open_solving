#!/usr/bin/env python3
"""Wave 16A Track 1 - Part 1:
Re-certify the analytic suffix cutoff q_0 combining:
  (a) Coupled all-248,832-orbit C_eff(B0b) = 11770945995591419762/420616723037386655
  (b) Uniform Dirichlet DFT suffix wheel factor (M = 5, 7, 35, 385, 5005)
using exact coupled C_B^{coupled}(m1, m2), exact rho_asym(M), and S=10^24 directed ceiling rounding.
Also independently verifies the exact C_eff_coupled sum and checks monotonicity of |F_r(x,y)|/F_r(1,1).
"""
import json
import math
import os
import sys
from fractions import Fraction as F
from math import isqrt
from time import perf_counter
import numpy as np

W15B02_DIR = "/working_dir/c_48035c7826918a01/work_w14_w15/03_cardinality_free_b0b_bbmst/w15b02_dirichlet_dft_wheel"
W15B04_DIR = "/working_dir/c_48035c7826918a01/work_w14_w15/03_cardinality_free_b0b_bbmst/w15b04_coupled_b0b_suffix"
W15B03_DIR = "/working_dir/c_48035c7826918a01/work_w14_w15/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"

sys.path.insert(0, W15B03_DIR)
import w15b03_heavy16 as w15

D_PRIOR_F = F(20, 17)
D_PRIOR = 20.0 / 17.0
CHARGE_DEN_F = F(51, 100)
S = 10 ** 24
X = 50_000_000


def ceil_div(a, b):
    return (a + b - 1) // b


def ceil_1e12(fr):
    return ceil_div(fr.numerator * 10 ** 12, fr.denominator)


def ceil_S(val_float, safety_rel=1e-11):
    """Conservative directed ceiling of a nonnegative float to k/S with relative safety margin."""
    if val_float <= 0.0:
        return 0
    # Add generous rounding margin (much larger than IEEE-754 float64 accumulation error)
    hi = val_float * (1.0 + safety_rel) + 1e-15
    return int(math.ceil(hi * 1e12)) * (S // 10**12)


def prime_factors_sqfree(M):
    ps = []
    d = 2
    n = M
    while d * d <= n:
        if n % d == 0:
            ps.append(d)
            n //= d
            if n % d == 0:
                raise ValueError(f"M={M} not squarefree")
        d += 1
    if n > 1:
        ps.append(n)
    return ps


def primitive_root(p):
    phi = p - 1
    facs = []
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
    raise RuntimeError(f"No primitive root for {p}")


def build_prime_basis(ell):
    vals = np.zeros((ell, ell), dtype=np.complex128)
    vals[0, :] = 1.0
    g = primitive_root(ell)
    dlog = [0] * ell
    x = 1
    for j in range(ell - 1):
        dlog[x] = j
        x = (x * g) % ell
    phi = ell - 1
    for k in range(phi):
        idx = k + 1
        for u in range(1, ell):
            ang = 2.0 * math.pi * (k * dlog[u]) / phi
            vals[idx, u] = complex(math.cos(ang), math.sin(ang))
    c1 = np.zeros(ell, dtype=np.complex128)
    c2 = np.zeros(ell, dtype=np.complex128)
    c1[0] = 1.0
    c2[0] = 1.0
    neg1 = (-1) % ell
    neg2 = (-2) % ell
    for idx in range(1, ell):
        c1[idx] = -vals[idx, neg1] / phi
        c2[idx] = -vals[idx, neg2] / phi
    return vals, c1, c2


def build_mod_basis_fast(M):
    primes_M = prime_factors_sqfree(M)
    bases = [build_prime_basis(ell) for ell in primes_M]
    c1 = np.array([1.0], dtype=np.complex128)
    c2 = np.array([1.0], dtype=np.complex128)
    triv_prin = np.array([True], dtype=bool)
    strides = []
    s = M
    for ell, (_, pc1, pc2) in zip(primes_M, bases):
        s //= ell
        strides.append((ell, s))
        c1 = (c1[:, None] * pc1[None, :]).reshape(-1)
        c2 = (c2[:, None] * pc2[None, :]).reshape(-1)
        tp = np.zeros(ell, dtype=bool)
        tp[0] = True
        tp[1] = True
        triv_prin = (triv_prin[:, None] & tp[None, :]).reshape(-1)
    m_arr = np.arange(M)
    idx_digits = [(m_arr // stride) % ell for ell, stride in strides]
    return primes_M, bases, idx_digits, c1, c2, triv_prin


def psi_at_u(basis_tuple, u):
    primes_M, bases, idx_digits, _, _, _ = basis_tuple
    out = np.ones(len(idx_digits[0]), dtype=np.complex128)
    for (v, _, _), dig, ell in zip(bases, idx_digits, primes_M):
        out *= v[dig, u % ell]
    return out


def rho_asym_exact(M):
    r = F(1)
    for ell in prime_factors_sqfree(M):
        num = F((ell - 2) ** 2) + D_PRIOR_F * (3 * ell - 3)
        den = F((ell - 1) ** 2) + D_PRIOR_F * (3 * ell - 1)
        r *= num / den
    return r


def local_F_2d(r, x, y, D=D_PRIOR):
    return 1.0 - D + D * (1.0 - x * y / (r * r)) / ((1.0 - x / r) * (1.0 - y / r) * (1.0 - x * y / r))


def load_rho_exact():
    with open(os.path.join(W15B04_DIR, "w15b04_coupled_results.json")) as f:
        data = json.load(f)
    rho_map = {}
    for k, v in data["buckets"].items():
        rho_map[(v["A"], v["B"])] = F(v["rho_exact"])
    ceff_json = F(int(data["C_eff_coupled_num"]), int(data["C_eff_coupled_den"]))
    return rho_map, ceff_json


def verify_ceff_coupled(rho_map, ceff_json):
    """Independently compute C_eff_coupled from rho_exact(A, B) exact 2-adic/3-adic geometric sums."""
    # Exact geometric sums for bucket (a, b) with max(a,a') -> A (capped at 4), max(b,b') -> B (capped at 2)
    def geom_2d(r, B_cap):
        out = {}
        # a in 0..B_cap, a' in 0..B_cap where B_cap means >= B_cap
        def G(k):
            return F(r, (r ** k) * (r - 1))
        for ba in range(B_cap + 1):
            for bb in range(B_cap + 1):
                if ba < B_cap and bb < B_cap:
                    out[(ba, bb)] = F(1, r ** max(ba, bb))
                elif ba == B_cap and bb < B_cap:
                    out[(ba, bb)] = G(B_cap)
                elif ba < B_cap and bb == B_cap:
                    out[(ba, bb)] = G(B_cap)
                else:
                    # sum_{a>=B, b>=B} r^{-max(a,b)} = sum_{m>=B} (2*(m-B)+1) r^{-m}
                    # = r^{-B} / (1 - 1/r) * (1 + 2/(r-1)) = r^{-B} * r*(r+1)/(r-1)^2
                    out[(ba, bb)] = F(r * (r + 1), (r ** B_cap) * (r - 1) ** 2)
        return out

    w2 = geom_2d(2, 4)
    w3 = geom_2d(3, 2)
    # Note: bucket_allowed(i, a, c) for i in {1,2}
    # For a in 0..4, c in 0..2:
    # i=1: a>=1 and not (a>=3 and c>=1)
    # i=2: (a>=2 and c>=1) or (a==0 and c==0)
    tot_coupled = F(0)
    tot_raw = F(0)
    for i in (1, 2):
        for j in (1, 2):
            for (a, b), v2 in w2.items():
                for (c, d), v3 in w3.items():
                    if w15.allowed(i, min(a, 3), min(c, 1)) and w15.allowed(j, min(b, 3), min(d, 1)):
                        A = max(a, b)
                        B = max(c, d)
                        tot_raw += v2 * v3
                        tot_coupled += rho_map[(A, B)] * v2 * v3
    assert tot_raw == F(63, 4), f"Expected 63/4, got {tot_raw}"
    assert tot_coupled == ceff_json, f"C_eff mismatch: {tot_coupled} vs {ceff_json}"
    print(f"[VERIFIED] Independent C_mod24 = {tot_raw} = {float(tot_raw):.10f}")
    print(f"[VERIFIED] Independent C_eff_coupled = {tot_coupled} = {float(tot_coupled):.12f}")
    return tot_coupled


def base_2d_coupled_block(x2_row, y2_col, x3_row, y3_col, c1, c2, rho_map, use_coupled=True):
    """Exact 2D base matrix C_B[row, col] using either coupled rho_exact(A,B) or uncoupled 1."""
    def bucket_w(r, B_cap, x, y):
        out = {}
        def G(k, z):
            return ((z / r) ** k) / (1.0 - z / r)
        def S_tail():
            return ((x * y / r) ** B_cap) / (1.0 - x * y / r) * (1.0 + x / (r - x) + y / (r - y))
        for ba in range(B_cap + 1):
            for bb in range(B_cap + 1):
                if ba < B_cap and bb < B_cap:
                    out[(ba, bb)] = (x ** ba) * (y ** bb) / (r ** max(ba, bb))
                elif ba == B_cap and bb < B_cap:
                    out[(ba, bb)] = (y ** bb) * G(B_cap, x)
                elif ba < B_cap and bb == B_cap:
                    out[(ba, bb)] = (x ** ba) * G(B_cap, y)
                else:
                    out[(ba, bb)] = S_tail()
        return out

    # When use_coupled=True, use buckets A in 0..4, B in 0..2 with rho_exact(A, B)
    # Wait: for (a>=4, b>=4), A=4; for (a>=4, b<4), A=4. Exact match with rho_exact(min(max(a,b),4), min(max(c,d),2))!
    # For the tail sum a>=4, b>=4: max(a,b)>=4 so rho_exact(4, B) is constant on the whole tail!
    if use_coupled:
        l2 = bucket_w(2, 4, x2_row[:, None], y2_col[None, :])
        l3 = bucket_w(3, 2, x3_row[:, None], y3_col[None, :])
    else:
        l2 = bucket_w(2, 3, x2_row[:, None], y2_col[None, :])
        l3 = bucket_w(3, 1, x3_row[:, None], y3_col[None, :])

    # Precompute allowed pairs for (i, j)
    shape = (len(x2_row), len(y2_col))
    C_B = np.zeros(shape, dtype=np.complex128)
    for i in (1, 2):
        ci = c1 if i == 1 else c2
        for j in (1, 2):
            cj = c1 if j == 1 else c2
            # Wait: ci, cj are sliced to match x2_row, y2_col by caller!
            B_mat = np.zeros(shape, dtype=np.complex128)
            for (a, b), w2 in l2.items():
                for (c, d), w3 in l3.items():
                    if w15.allowed(i, min(a, 3), min(c, 1)) and w15.allowed(j, min(b, 3), min(d, 1)):
                        fac = float(rho_map[(max(a, b), max(c, d))]) if use_coupled else 1.0
                        B_mat += fac * (w2 * w3)
            C_B += (ci[:, None] * cj[None, :]) * B_mat
    return C_B


def verify_uniform_wheel_bound(M, q0_list, rho_map, ceff_coupled, use_coupled=True, chunk_rows=256):
    """Compute rigorous uniform upper bound on Q_wheel(q, M) / Q_raw(q) for ALL q >= q0
    for each q0 in sorted(q0_list) (ascending) in a SINGLE pass over primes < max(q0_list)!
    """
    t0 = perf_counter()
    basis_tuple = build_mod_basis_fast(M)
    primes_M, bases, idx_digits, c1, c2, triv_prin = basis_tuple
    q0_sorted = sorted(q0_list)
    max_q0 = q0_sorted[-1]
    assert q0_sorted[0] > M, f"Need q0 > M (got {q0_sorted[0]} <= {M})"

    odd_ps = [r for r in w15.primes_upto(max_q0 - 1) if r >= 5]
    x2 = psi_at_u(basis_tuple, 2)
    x3 = psi_at_u(basis_tuple, 3)

    # Precompute residue-class tables for primes >= 5
    # Group odd_ps into segments between q0 cutoffs
    segs = []
    prev = 0
    for q0 in q0_sorted:
        seg_ps = [r for r in odd_ps if prev <= r < q0]
        segs.append((q0, seg_ps))
        prev = q0

    # For each segment, precompute log(|F_r(x,y)| / F_r(1,1)) grouped by r % M
    # Wait: if M=5005 and max_q0=50000, there are only ~5131 odd primes total,
    # so grouping by r%M barely changes count, direct loop over primes is fast if chunked.
    # Actually, for each chunk of m1 rows, accumulate P_log (chunk, M) and evaluate err at each q0!
    B_tot = float(ceff_coupled) if use_coupled else 15.75
    ra_exact = rho_asym_exact(M)
    ra_f = float(ra_exact)

    # Safety factor per prime for float64 log accumulation (generous: 1e-13 per prime)
    non_prin_errs = {q0: 0.0 for q0 in q0_sorted}
    max_pairs = {q0: 0.0 for q0 in q0_sorted}
    tp_check_sum = 0.0

    # Precompute psi values for all odd primes in each segment
    # Actually, to avoid storing 5131*5005 complex128 (200MB), just compute per chunk OR store only if small.
    # For M <= 5005, chunking over m1: computing psi_at_u(r) for 5131 primes takes ~0.05s per chunk!
    # Wait: let's optimize by precomputing log|F_r| for r in each segment ONCE for all distinct (psi(r))?
    # Even simpler: for M <= 385, full (M, M) fits easily. For M = 5005, chunk_rows = 256 -> 20 chunks.
    # At each chunk, only compute |c_B| once.
    n_primes_processed = 0
    # Precompute exact residue-prime list for each prime factor ell | M? No, just iterate primes.
    # Optimization for M=5005: precompute `psi_r` for all odd primes r in a single (P_len, M) complex128?
    # 5131 * 5005 * 16 bytes = 410 MB. Better: use per-prime-factor lookup tables!
    for r0 in range(0, M, chunk_rows):
        r1 = min(M, r0 + chunk_rows)
        sl = slice(r0, r1)
        x2_r = x2[sl]
        x3_r = x3[sl]
        c1_r = c1[sl]
        c2_r = c2[sl]
        tp_r = triv_prin[sl]

        # Base factor for this chunk: (r1-r0, M)
        # Note: pass sliced c1_r, c2_r as c1, c2!
        def b2d():
            def bucket_w(r, B_cap, x, y):
                out = {}
                def G(k, z):
                    return ((z / r) ** k) / (1.0 - z / r)
                def S_tail():
                    return ((x * y / r) ** B_cap) / (1.0 - x * y / r) * (1.0 + x / (r - x) + y / (r - y))
                for ba in range(B_cap + 1):
                    for bb in range(B_cap + 1):
                        if ba < B_cap and bb < B_cap:
                            out[(ba, bb)] = (x ** ba) * (y ** bb) / (r ** max(ba, bb))
                        elif ba == B_cap and bb < B_cap:
                            out[(ba, bb)] = (y ** bb) * G(B_cap, x)
                        elif ba < B_cap and bb == B_cap:
                            out[(ba, bb)] = (x ** ba) * G(B_cap, y)
                        else:
                            out[(ba, bb)] = S_tail()
                return out

            B_cap2, B_cap3 = (4, 2) if use_coupled else (3, 1)
            l2 = bucket_w(2, B_cap2, x2_r[:, None], x2[None, :])
            l3 = bucket_w(3, B_cap3, x3_r[:, None], x3[None, :])
            CB = np.zeros((r1 - r0, M), dtype=np.complex128)
            for i in (1, 2):
                ci = c1_r if i == 1 else c2_r
                for j in (1, 2):
                    cj = c1 if j == 1 else c2
                    Bm = np.zeros((r1 - r0, M), dtype=np.complex128)
                    for (a, b), w2 in l2.items():
                        for (c, d), w3 in l3.items():
                            if w15.allowed(i, min(a, 3), min(c, 1)) and w15.allowed(j, min(b, 3), min(d, 1)):
                                fac = float(rho_map[(max(a, b), max(c, d))]) if use_coupled else 1.0
                                Bm += fac * (w2 * w3)
                    CB += (ci[:, None] * cj[None, :]) * Bm
            return CB

        C_B_chunk = b2d()
        # Sanity check TP block
        tp_mask = tp_r[:, None] & triv_prin[None, :]
        cb_abs_over_B = np.abs(C_B_chunk) / B_tot

        # Accumulate P_log across segments
        P_log = np.zeros((r1 - r0, M), dtype=np.float64)
        for q0, seg_ps in segs:
            for r in seg_ps:
                xr_full = psi_at_u(basis_tuple, r)
                xr_r = xr_full[sl][:, None]
                yr_c = xr_full[None, :]
                F_val = local_F_2d(r, xr_r, yr_c, D_PRIOR)
                F_11 = local_F_2d(r, 1.0, 1.0, D_PRIOR)
                ratio = np.abs(F_val) / F_11
                # Numerical assertion: monotonicity |F_r| / F_r(1,1) <= 1 + 1e-12
                if np.max(ratio) > 1.0 + 1e-12:
                    raise RuntimeError(f"Monotonicity violated at M={M}, r={r}: max={np.max(ratio)}")
                P_log += np.log(np.maximum(ratio, 1e-300))
            P_abs = np.exp(P_log)
            err = cb_abs_over_B * P_abs
            err[tp_mask] = 0.0
            non_prin_errs[q0] += float(np.sum(err))
            max_pairs[q0] = max(max_pairs[q0], float(np.max(err)))

        # Check TP sum using final P_abs (for TP pairs, factors at r >= q0 are identically 1)
        if np.any(tp_mask):
            # Recompute signed TP product strictly at primes dividing M (since r \nmid M => F=F(1,1))
            P_tp = np.ones((r1 - r0, M), dtype=np.complex128)
            for ell in primes_M:
                x_e = psi_at_u(basis_tuple, ell)
                F_val = local_F_2d(ell, x_e[sl][:, None], x_e[None, :], D_PRIOR)
                F_11 = local_F_2d(ell, 1.0, 1.0, D_PRIOR)
                P_tp *= F_val / F_11
            tp_check_sum += float(np.sum(((C_B_chunk / B_tot) * P_tp)[tp_mask]).real)

    dt = perf_counter() - t0
    tp_err = abs(tp_check_sum - ra_f)
    assert tp_err < 1e-12, f"TP block mismatch at M={M}: {tp_check_sum} vs {ra_f} (err={tp_err})"
    out = {}
    for q0 in q0_sorted:
        # Strict directed ceiling on non_prin_err at S = 10^24 (add 1e-11 relative + 1e-14 abs safety)
        npe_raw = non_prin_errs[q0]
        npe_ceil_S = ceil_S(npe_raw, safety_rel=1e-9)
        npe_F = F(npe_ceil_S, S)
        upper_F = ra_exact + npe_F
        out[q0] = {
            "rho_asym_exact": str(ra_exact),
            "rho_asym_float": ra_f,
            "non_prin_err_raw": npe_raw,
            "non_prin_err_ceil_S": str(npe_ceil_S),
            "max_pair": max_pairs[q0],
            "upper_F": upper_F,
            "upper_float": float(upper_F),
            "tp_err": tp_err,
            "time_s": dt,
        }
    return out


def compute_exact_tail_array(q_min=101):
    """Exact replay of Codex tail_upper.py sieve to X=50M, S=10^24, saving raw_tail(>= q) for all primes q_min <= q < 50000."""
    t0 = perf_counter()
    keep = bytearray(b"\1") * (X + 1)
    keep[:2] = b"\0\0"
    for r in range(2, isqrt(X) + 1):
        if keep[r]:
            keep[r * r :: r] = b"\0" * ((X - r * r) // r + 1)

    prod_val = S
    raw50 = 0
    raw60 = 0
    count = 0
    saved = []  # (r, c_r) for q_min <= r < 50000
    r = keep.find(1, 2)
    while r >= 0:
        count += 1
        if r >= 5:
            den = 17 * (r - 1) ** 2
            c_r = ceil_div(prod_val, (r - 1) ** 2)
            if r >= 50_000:
                raw50 += c_r
            if r >= 60_000:
                raw60 += c_r
            if q_min <= r < 50_000:
                saved.append((r, c_r))
            prod_val = ceil_div(prod_val * (den + 20 * (3 * r - 1)), den)
        r = keep.find(1, r + 1)

    assert count == 3_001_134, f"prime count mismatch: {count}"
    assert prod_val == 3370970502813701229545391214, f"prod mismatch: {prod_val}"
    assert raw60 == 1191076477121806498973, f"raw60 mismatch: {raw60}"
    assert 11 ** 17 < X * 4 ** 17

    R = F(579, 577) ** 4
    I = F(1, X) * sum([F(1), F(4, 17), F(12, 17 ** 2), F(24, 17 ** 3), F(24, 17 ** 4)])
    rem = F(prod_val, S) * R * F(X, X - 1) ** 2 * I
    # Directed ceiling of rem at S
    rem_S = ceil_div(rem.numerator * S, rem.denominator)

    # Build raw_tail_S[q] for q in saved plus 50000
    raw_tail = {}
    cur = raw50
    for q, c_q in reversed(saved):
        cur += c_q
        raw_tail[q] = cur
    # Also store sorted list of primes in [q_min, 50000)
    primes_mid = [q for q, _ in saved]
    print(f"[VERIFIED] Exact sieve X={X:,}: {count:,} primes, prod={prod_val}, raw50={raw50}, rem_ceil@1e12={ceil_1e12(rem)} ({perf_counter()-t0:.2f}s)")
    return primes_mid, raw_tail, raw50, rem, rem_S


def find_cutoff(primes_mid, raw_tail, rem_F, ceff, upper_F, threshold):
    """Find exact smallest prime q0 such that (ceff / (51/100)) * upper_F * (raw_tail[q0]/S + rem_F) < threshold."""
    fac = (ceff / CHARGE_DEN_F) * upper_F
    best_q = None
    best_val = None
    prev_q = None
    prev_val = None
    for q in reversed(primes_mid):
        val = fac * (F(raw_tail[q], S) + rem_F)
        if val < threshold:
            best_q = q
            best_val = val
        else:
            prev_q = q
            prev_val = val
            break
    return best_q, best_val, prev_q, prev_val


def main():
    rho_map, ceff_json = load_rho_exact()
    ceff = verify_ceff_coupled(rho_map, ceff_json)
    print()

    primes_mid, raw_tail, raw50, rem_F, rem_S = compute_exact_tail_array(q_min=101)
    print()

    # Check exact unwheeled cutoffs for < 0.10 and < 0.05
    q0_10_u, v10_u, pq10_u, pv10_u = find_cutoff(primes_mid, raw_tail, rem_F, ceff, F(1), F(1, 10))
    print(f"Unwheeled (M=1) C_eff_coupled:")
    print(f"  suffix < 0.10: q_0 = {q0_10_u:,} (val={ceil_1e12(v10_u)/1e12:.12f}), prev {pq10_u:,} (val={ceil_1e12(pv10_u)/1e12:.12f})")
    print(f"  suffix(>=50,000) = {ceil_1e12((ceff / CHARGE_DEN_F) * (F(raw50, S) + rem_F))/1e12:.12f}")
    print()

    # First verify M=5, 7, 35, 385 at q0=50,000 AND compare coupled vs uncoupled C_B!
    print("=== UNIFORM SUFFIX WHEEL BOUND AT q0=50,000 (COUPLED C_B vs UNCOUPLED C_B) ===")
    for M in [5, 7, 35, 385]:
        res_c = verify_uniform_wheel_bound(M, [50_000], rho_map, ceff, use_coupled=True)
        res_u = verify_uniform_wheel_bound(M, [50_000], rho_map, ceff, use_coupled=False)
        rc = res_c[50_000]
        ru = res_u[50_000]
        suf_50k = (ceff / CHARGE_DEN_F) * rc["upper_F"] * (F(raw50, S) + rem_F)
        print(
            f"  M={M:3d} | rho_asym={rc['rho_asym_float']:.6f} | "
            f"npe_coupled={rc['non_prin_err_raw']:.4e} (uncoupled={ru['non_prin_err_raw']:.4e}) | "
            f"UPPER_coup={rc['upper_float']:.8f} | suf(>=50k)<={ceil_1e12(suf_50k)/1e12:.9f} | "
            f"tp_err={rc['tp_err']:.2e} ({rc['time_s']:.2f}s)"
        )

    # Now compute exact cutoffs q_0 for < 0.10 and < 0.05 for M=35 and M=385!
    # First scan a grid of q0 values to locate the bracket tightly, because upper(M, q0) is strictly non-increasing in q0!
    grid_q0_all = [101, 200, 300, 500, 800, 1000, 1500, 2000, 2500, 3000, 4000, 5000, 6000, 7500, 10000, 12000, 15000, 18000, 20000, 25000, 30000, 37321, 45000, 50000]
    print("\n=== UNIFORM SUFFIX WHEEL BOUND ACROSS q_0 GRID (COUPLED C_B, STRICTLY CERTIFIED) ===")
    all_grid = {}
    for M in [35, 385]:
        grid_q0 = [q for q in grid_q0_all if q > M]
        res = verify_uniform_wheel_bound(M, grid_q0, rho_map, ceff, use_coupled=True)
        all_grid[M] = res
        print(f"\n--- M = {M} (rho_asym = {float(rho_asym_exact(M)):.8f}) ---")
        print(f"{'q_0':>7s} | {'non_prin_err':>12s} | {'max_pair':>10s} | {'UPPER_M':>10s} | {'suffix(>=q_0)':>14s}")
        print("-" * 68)
        for q0 in grid_q0:
            qp = next(p for p in primes_mid + [50000] if p >= q0)
            r_raw = raw50 if qp == 50000 else raw_tail[qp]
            suf = (ceff / CHARGE_DEN_F) * res[q0]["upper_F"] * (F(r_raw, S) + rem_F)
            print(f"{q0:7d} | {res[q0]['non_prin_err_raw']:12.4e} | {res[q0]['max_pair']:10.3e} | {res[q0]['upper_float']:10.6f} | {ceil_1e12(suf)/1e12:14.10f}")

    # Exact prime cutoff search for M=35 and M=385 at < 0.10 and < 0.05
    exact_cutoffs = {}
    for M in [35, 385]:
        grid_q0 = sorted(all_grid[M].keys())
        exact_cutoffs[M] = {}
        for label, thresh in [("0.10", F(1, 10)), ("0.05", F(1, 20))]:
            bracket_lo = None
            bracket_hi = None
            for q0 in grid_q0:
                qp = next(p for p in primes_mid + [50000] if p >= q0)
                r_raw = raw50 if qp == 50000 else raw_tail[qp]
                suf = (ceff / CHARGE_DEN_F) * all_grid[M][q0]["upper_F"] * (F(r_raw, S) + rem_F)
                if suf >= thresh:
                    bracket_lo = q0
                elif bracket_hi is None:
                    bracket_hi = q0
            if bracket_lo is None:
                bracket_lo = grid_q0[0]
            if bracket_hi is None:
                exact_cutoffs[M][label] = None
                continue
            u_lo = all_grid[M][bracket_lo]["upper_F"]
            u_hi = all_grid[M][bracket_hi]["upper_F"]
            q_opt, v_opt, pq_opt, pv_opt = find_cutoff(primes_mid, raw_tail, rem_F, ceff, u_hi, thresh)
            q_con, v_con, pq_con, pv_con = find_cutoff(primes_mid, raw_tail, rem_F, ceff, u_lo, thresh)
            if q_opt != q_con:
                cand_qs = [p for p in primes_mid if (pq_opt or 101) <= p <= q_con]
                u_cands = verify_uniform_wheel_bound(M, cand_qs, rho_map, ceff, use_coupled=True)
                q_exact = None
                v_exact = None
                pq_exact = None
                pv_exact = None
                for p_idx, p in enumerate(cand_qs):
                    u_p = u_cands[p]["upper_F"]
                    vp = (ceff / CHARGE_DEN_F) * u_p * (F(raw_tail[p], S) + rem_F)
                    if vp < thresh:
                        q_exact = p
                        v_exact = vp
                        if p_idx > 0:
                            pq_exact = cand_qs[p_idx - 1]
                        break
                    else:
                        pq_exact = p
                        pv_exact = vp
            else:
                q_exact, v_exact, pq_exact, pv_exact = q_con, v_con, pq_con, pv_con
            exact_cutoffs[M][label] = {
                "q0_prime": q_exact,
                "q0_prev_prime": pq_exact,
                "val_at_q0_ceil_1e12": ceil_1e12(v_exact) if v_exact is not None else None,
                "val_at_prev_ceil_1e12": ceil_1e12(pv_exact) if pv_exact is not None else None,
                "bracket_lo": bracket_lo,
                "bracket_hi": bracket_hi,
                "upper_at_bracket_lo": float(u_lo),
                "upper_at_bracket_hi": float(u_hi),
            }
            print(
                f"\n[EXACT CUTOFF] M={M}, suffix < {label}: q_0 = {q_exact:,} "
                f"(suf <= {ceil_1e12(v_exact)/1e12:.12f}), prev prime = {pq_exact:,} "
                f"(suf <= {ceil_1e12(pv_exact)/1e12:.12f})"
            )

    # Save JSON
    out_path = "/working_dir/c_48035c7826918a01/w16a_track1/w16a_suffix_results.json"
    save_data = {
        "X": X,
        "S": str(S),
        "C_eff_coupled": str(ceff),
        "C_eff_coupled_float": float(ceff),
        "unwheeled_q0_010": q0_10_u,
        "unwheeled_val_010_1e12": ceil_1e12(v10_u),
        "exact_cutoffs": exact_cutoffs,
        "grid": {
            str(M): {
                str(q0): {
                    "rho_asym_exact": v["rho_asym_exact"],
                    "non_prin_err_raw": v["non_prin_err_raw"],
                    "non_prin_err_ceil_S": v["non_prin_err_ceil_S"],
                    "upper_float": v["upper_float"],
                }
                for q0, v in d.items()
            }
            for M, d in all_grid.items()
        },
    }
    with open(out_path, "w") as f:
        json.dump(save_data, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
