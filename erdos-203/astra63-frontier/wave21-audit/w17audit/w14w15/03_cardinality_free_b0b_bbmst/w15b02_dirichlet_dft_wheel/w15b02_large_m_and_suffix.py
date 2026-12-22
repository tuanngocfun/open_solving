#!/usr/bin/env python3
"""W15B-02: Memory-safe 1D-DFT Wheel for M = 5005, 85085 (d_cut = 5000)
+ Uniform Suffix Wheel Bound (q >= 50,000) for M = 5, 7, 35, 385
+ Middle-band [29, 50,000) synthesis table.
"""
import math
import sys
from fractions import Fraction as F
from time import perf_counter
import numpy as np

sys.path.insert(0, '/working_dir/c_4278215e1efb1565')
import w15a01_benchmark as w15
import w15a01_midband_estimate as w15mid

sys.path.insert(0, '/working_dir/c_0261effebbc0cded')
import w15b02_dft_wheel as dft

D_PRIOR = 20.0 / 17.0
D_PRIOR_F = F(20, 17)
C_EFF_F = F(73423, 2257)
C_MOD24_F = F(63, 4)
CHARGE_DEN_F = F(51, 100)
ANCHOR_PAIR_CAP_F = F(4860, 2257)
CODEX_SUFFIX_50K = 0.0834


def rho_asym(M):
    r = F(1)
    for ell in dft.prime_factors_sqfree(M):
        num = F((ell - 2) ** 2) + D_PRIOR_F * (3 * ell - 3)
        den = F((ell - 1) ** 2) + D_PRIOR_F * (3 * ell - 1)
        r *= num / den
    return r


def build_lazy_basis(M):
    """Memory-safe O(M) representation of all M basis functions via prime factors."""
    primes_M = dft.prime_factors_sqfree(M)
    bases = [dft.build_prime_basis(ell) for ell in primes_M]
    # Build c1, c2 of length M (just 1D arrays!)
    c1 = np.array([1.0], dtype=np.complex128)
    c2 = np.array([1.0], dtype=np.complex128)
    strides = []
    # For Kronecker order: index m decomposes into mixed-radix digits (k_0, k_1, ..., k_{w-1})
    s = M
    for ell, (_, pc1, pc2) in zip(primes_M, bases):
        s //= ell
        strides.append((ell, s))
        c1 = (c1[:, None] * pc1[None, :]).reshape(-1)
        c2 = (c2[:, None] * pc2[None, :]).reshape(-1)
    # Build psi_at_u(u) helper: O(M)
    idx_digits = []
    m_arr = np.arange(M)
    for ell, stride in strides:
        idx_digits.append((m_arr // stride) % ell)
    def psi_at(u):
        out = np.ones(M, dtype=np.complex128)
        for (v, _, _), dig, ell in zip(bases, idx_digits, primes_M):
            out *= v[dig, u % ell]
        return out
    return primes_M, bases, idx_digits, c1, c2, psi_at


def md_dft_1d_lazy(q, M, prior_ps, d_list, lazy_basis):
    """Memory-safe O(M * pi(q)) 1D Dirichlet character DFT for M_d^{(M)}."""
    primes_M, bases, idx_digits, c1, c2, psi_at = lazy_basis
    odd_ps = [r for r in prior_ps if r >= 5]

    x2 = psi_at(2)
    x3 = psi_at(3)
    xq = psi_at(q)
    fq = xq / (q - xq)

    # Cache psi_at(r) only by r % M? No, even faster: compute psi_at(r) directly,
    # and group odd primes by r % M ONLY if M is small; for large M, loop over r directly.
    full_odd = np.ones(M, dtype=np.complex128)
    # Precompute f0 for r <= 5000 if needed for divisor adjustment
    max_d = max(d_list) if d_list else 1
    f0_cache = {}
    for r in odd_ps:
        xr = psi_at(r)
        fr0 = 1.0 + D_PRIOR * xr / (r - xr)
        full_odd *= fr0
        if r <= max_d:
            f0_cache[r] = (xr, fr0)
    full_odd_q = full_odd * fq

    base_cache = {}
    out = {}
    for d in d_list:
        fac = dict(w15.factors(d))
        a = fac.pop(2, 0)
        b = fac.pop(3, 0)
        vec = full_odd_q
        if fac:
            vec = full_odd_q.copy()
            for r, v in fac.items():
                xr, fr0 = f0_cache[r]
                frv = D_PRIOR * (xr ** v) / ((r ** (v - 1)) * (r - xr))
                vec *= (frv / fr0)
        val = 0.0 + 0.0j
        for i in (1, 2):
            key = (i, a, b)
            if key not in base_cache:
                base_cache[key] = dft.base_1d(a, b, x2, x3, i)
            ci = c1 if i == 1 else c2
            val += np.sum(ci * base_cache[key] * vec)
        out[d] = val.real
    return out


def get_d_list(q, dmax):
    return [d for d in range(1, dmax + 1) if all(r < q for r, _ in w15.factors(d))]


def run_large_M(qs=(29, 83, 251, 1009, 5003), Ms=(5005, 85085), d_cut=2000, cutoff=1_000_000, dmax_head=200):
    print(f"=== RIGOROUS 1D-DFT WHEEL (d_cut={d_cut}) + HEAD REMOVAL (e<={cutoff:,}, dmax={dmax_head}) ===")
    ps_set = set(w15.primes_upto(2 * cutoff + 1))

    # Precompute baseline M_d(1) and h(d)
    q_data = {}
    for q in qs:
        prior = w15.primes_upto(q - 1)
        q_raw = float(w15.product_bound(q))
        d_list = get_d_list(q, d_cut)
        h_map = {d: float(dict(w15.divisor_weights(w15.factors(d)))[d]) for d in d_list}
        # Exact M_d(1) via M=1 formula (super fast)
        m1 = {d: float(v) for d, v in w15.compute_md_lower(q, 1, prior, d_list).items()}
        cov = sum(h_map[d] * m1[d] * m1[d] for d in d_list) / q_raw
        q_data[q] = (prior, q_raw, d_list, h_map, m1, cov)
        print(f"  q={q:4d}: |d<={d_cut}|={len(d_list):4d}, coverage of Q_raw = {100*cov:.2f}%")

    print()
    hdr = (
        f"{'M':>5s} | {'q':>4s} | {'Q_raw':>10s} | {'Q_whl_rig':>10s} | {'Q_cmb_rig':>10s} "
        f"| {'whl/raw':>7s} | {'cmb/raw':>7s} | {'rho_asym':>8s} | {'time':>6s}"
    )
    print(hdr)
    print("-" * len(hdr))

    for M in Ms:
        lazy_b = build_lazy_basis(M)
        ra = float(rho_asym(M))
        for q in qs:
            t0 = perf_counter()
            prior, q_raw, d_list, h_map, m1, _ = q_data[q]
            mM = md_dft_1d_lazy(q, M, prior, d_list, lazy_b)
            delta, _, _, _, _ = w15.compute_head_delta(q, M, cutoff, dmax_head, ps_set)
            sub_whl = sum(h_map[d] * (m1[d] ** 2 - mM[d] ** 2) for d in d_list)
            q_whl = q_raw - sub_whl
            sub_cmb = 0.0
            for d in d_list:
                x = float(delta[d]) if d in delta else 0.0
                rem = max(0.0, mM[d] - x)
                sub_cmb += h_map[d] * (m1[d] ** 2 - rem ** 2)
            q_cmb = q_raw - sub_cmb
            dt = perf_counter() - t0
            print(
                f"{M:5d} | {q:4d} | {q_raw:10.7f} | {q_whl:10.7f} | {q_cmb:10.7f} "
                f"| {q_whl/q_raw:7.5f} | {q_cmb/q_raw:7.5f} | {ra:8.5f} | {dt:5.2f}s",
                flush=True,
            )


def uniform_suffix_bound(M, q0=50_000):
    t0 = perf_counter()
    primes_M, psi, c1, c2, triv_prin = dft.build_mod_basis(M)
    odd_ps = [r for r in w15.primes_upto(q0 - 1) if r >= 5]
    by_res = {}
    for r in odd_ps:
        by_res.setdefault(r % M, []).append(r)

    # Note: to stay ultra-fast for M=385, use float64 log-product accumulation!
    P_log = np.zeros((M, M), dtype=np.float64)
    for u, rlist in by_res.items():
        x = psi[:, u][:, None]
        y = psi[:, u][None, :]
        # Vectorize over rlist? Loop over rlist is fast when using in-place operations
        for r in rlist:
            F_val = dft.local_F_2d(r, x, y, D_PRIOR)
            F_11 = dft.local_F_2d(r, 1.0, 1.0, D_PRIOR)
            P_log += np.log(np.maximum(np.abs(F_val) / F_11, 1e-300))

    P_abs = np.exp(P_log)
    # Exact base factor
    u2, u3 = 2 % M, 3 % M
    x2, x3 = psi[:, u2], psi[:, u3]
    B_tot_11 = 0.0
    C_B = np.zeros((M, M), dtype=np.complex128)
    for i in (1, 2):
        for j in (1, 2):
            B_11 = dft.base_2d_matrix(1.0, 1.0, 1.0, 1.0, i, j).real
            B_tot_11 += B_11
            B = np.zeros((M, M), dtype=np.complex128)
            l2 = dft.local_2d_bucket_weights(2, 3, x2[:, None], x2[None, :])
            l3 = dft.local_2d_bucket_weights(3, 1, x3[:, None], x3[None, :])
            for (a, b), w2 in l2.items():
                for (c, d), w3 in l3.items():
                    if w15.allowed(i, a, c) and w15.allowed(j, b, d):
                        B += w2 * w3
            ci = c1 if i == 1 else c2
            cj = c1 if j == 1 else c2
            C_B += (ci[:, None] * cj[None, :]) * B

    tp_mask = triv_prin[:, None] & triv_prin[None, :]
    err_matrix = (np.abs(C_B) / B_tot_11) * P_abs
    err_matrix[tp_mask] = 0.0
    non_prin_err = float(np.sum(err_matrix))
    max_single_pair = float(np.max(err_matrix))
    ra = float(rho_asym(M))
    upper = ra + non_prin_err
    dt = perf_counter() - t0
    print(f"  M={M:3d} (q>={q0:,}): rho_asym={ra:.6f} | non_prin_err<={non_prin_err:.6e} (max_pair={max_single_pair:.3e}) | UNIFORM UPPER={upper:.6f} | new_suffix<={upper*CODEX_SUFFIX_50K:.6f} ({dt:.2f}s)", flush=True)
    return ra, non_prin_err, upper


if __name__ == "__main__":
    run_large_M(qs=(29, 83, 251, 1009, 5003), Ms=(5005,), d_cut=2000)
    print("\n=== UNIFORM SUFFIX WHEEL BOUND (ALL q >= 50,000) ===")
    for M in [5, 7, 35, 385]:
        uniform_suffix_bound(M, q0=50_000)
