#!/usr/bin/env python3
"""Export exact M=385 basis (psi, base_1d_bucket_ball, primes) for W24C-02 C++ pure-integer __int128 1D head DFT."""
import os
import struct
import sys
from time import perf_counter

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
W17_DIR = "/working_dir/c_f1747e554a7d588a/wave17_pkg/03_cardinality_free_wave17"
W19_DIR = "/working_dir/c_f1747e554a7d588a/wave19_pkg/W19A-04"
W15_DIR = "/working_dir/c_57752a0240576781/master/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
sys.path.insert(0, W17_DIR)
sys.path.insert(0, W15_DIR)
sys.path.insert(0, W19_DIR)

import w17a01_heavy16_m385 as h16b
import w19a04_upper_mid_ball_closure as w19

M = 385
B = w19.B              # 10^40
B_CPP = 10 ** 16       # C++ __int128 ball scale
SCALE_DIV = B // B_CPP # 10^24
Q_MIN = 6000
Q_MAX = 15187
DMAX = 500


def to_cpp_ball(z):
    r, i, e = z
    nr = r // SCALE_DIV
    ni = i // SCALE_DIV
    ne = (e + SCALE_DIV - 1) // SCALE_DIV + 2
    return (nr, ni, ne)


def main():
    t0 = perf_counter()
    psi, c1, c2 = h16b.build_mod_basis_ball([5, 7, 11])
    is_prime = w19.build_is_prime_bytearray(Q_MAX + 10)
    all_ps = [r for r in range(5, Q_MAX) if is_prime[r]]
    small_odd_ps = [r for r in all_ps if r <= DMAX]
    mid_tail_init_ps = [r for r in all_ps if DMAX < r <= Q_MIN]
    target_qs = [q for q in all_ps if Q_MIN < q < Q_MAX]

    # Exact bucket base vectors for 0 <= a_d <= 8, 0 <= b_d <= 5, (ac, bc) in BUCKETS (12)
    # 2^9 = 512 > 500, 3^6 = 729 > 500
    buckets = list(h16b.BUCKETS)
    bin_path = os.path.join(OUT_DIR, "w24c02_basis.bin")
    with open(bin_path, "wb") as f:
        f.write(struct.pack(
            "<iiiiii",
            M, len(buckets), len(small_odd_ps), len(mid_tail_init_ps), len(target_qs), DMAX
        ))
        for ac, bc in buckets:
            f.write(struct.pack("<ii", ac, bc))
        for r in small_odd_ps:
            f.write(struct.pack("<i", r))
        for r in mid_tail_init_ps:
            f.write(struct.pack("<i", r))
        for q in target_qs:
            f.write(struct.pack("<i", q))
        # psi[c][rmod]
        for c in range(M):
            for rmod in range(M):
                nr, ni, ne = to_cpp_ball(psi[c][rmod])
                f.write(struct.pack("<qqq", nr, ni, ne))
        # base_1d_bucket_ball for a_d in 0..8, b_d in 0..5, ui in 0..len(buckets)-1
        for a_d in range(9):
            for b_d in range(6):
                for ac, bc in buckets:
                    vec = h16b.build_base_1d_bucket_ball(psi, c1, c2, a_d, b_d, ac, bc)
                    for z in vec:
                        nr, ni, ne = to_cpp_ball(z)
                        f.write(struct.pack("<qqq", nr, ni, ne))

    dt = perf_counter() - t0
    print(f"Exported {bin_path} ({os.path.getsize(bin_path)/1e6:.2f} MB) in {dt:.2f}s")
    print(f"  small_odd={len(small_odd_ps)}, mid_tail_init={len(mid_tail_init_ps)}, target_qs={len(target_qs)}")
    print(f"  buckets={len(buckets)}: {buckets}")


if __name__ == "__main__":
    main()
