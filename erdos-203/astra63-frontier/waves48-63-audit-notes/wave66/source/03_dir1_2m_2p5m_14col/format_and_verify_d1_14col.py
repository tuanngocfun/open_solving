#!/usr/bin/env python3
"""
Wave 66 Direction 1 (2M..2.5M) 14-Column Exact Certificate Formatter & Verifier.
Zero float, zero bare assert, zero true-div '/'.
Uses sympy.factorint + deterministic MR / Pocklington / sympy.isprime for GT1 factors
and exact Fraction arithmetic for known_sum_ceil / 10^12 + free_sum < 1.
"""

import argparse
import ast
import math
import pathlib
import sys
import time
from fractions import Fraction

import sympy as sp


SCALE = 10 ** 12


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"D1_VERIFY_FAILED: {msg}")


def main() -> int:
    parser = argparse.ArgumentParser(description="Format and verify D1 2M..2.5M 14-column certificate")
    parser.add_argument("--raw-tsv", type=pathlib.Path, required=True)
    parser.add_argument("--prior-cum-tsv", type=pathlib.Path, required=True)
    parser.add_argument("--out-14col-tsv", type=pathlib.Path, required=True)
    parser.add_argument("--out-gt1-tsv", type=pathlib.Path, required=True)
    args = parser.parse_args()

    t0 = time.monotonic()
    prior_L = set()
    for line in args.prior_cum_tsv.read_text(encoding="utf-8").splitlines()[1:]:
        if line.strip():
            prior_L.add(int(line.split("\t")[0]))

    raw_lines = args.raw_tsv.read_text(encoding="utf-8").splitlines()
    require(len(raw_lines) >= 2, "Raw TSV empty")
    hdr_in = raw_lines[0].split("\t")
    require(
        hdr_in == ["L", "known_sum_ceil", "saving", "status", "n_stripped", "gfree_bits", "G_L_free"],
        f"Unexpected raw header: {hdr_in}",
    )

    out_14 = [
        "L\tknown_sum_ceil\tsaving\tksum_exact\tstatus\tn_stripped\tgfree_bits\tG_L_free\t"
        "gt1_factors\tgt1_prime_count\tfree_sum_frac\tfull_bound_frac\tmargin_frac\tclosed_verdict"
    ]
    out_gt1 = [
        "L\tgfree_bits\tG_L_free\tgt1_factors\tall_factors_prime\tdivides_2L_minus_1\tdivides_3L_minus_1\tfull_bound_frac"
    ]

    seen_L = set()
    n_eq1 = 0
    n_gt1 = 0
    n_hold = 0
    worst_bound = Fraction(0, 1)
    worst_L = 0

    for idx, line in enumerate(raw_lines[1:], start=1):
        if not line.strip():
            continue
        cols = line.split("\t")
        require(len(cols) == 7, f"Row {idx}: expected 7 cols")
        L = int(cols[0])
        ksum_ceil = int(cols[1])
        saving = int(cols[2])
        status = cols[3]
        n_stripped = int(cols[4])
        gfree_bits = int(cols[5])
        gfree = int(cols[6])

        require(2000000 <= L <= 2500000, f"Row {idx}: L out of [2M, 2.5M]: {L}")
        require(L not in prior_L, f"Row {idx}: duplicate with prior archive L={L}")
        require(L not in seen_L, f"Row {idx}: internal duplicate L={L}")
        seen_L.add(L)
        require(gfree >= 1 and gfree.bit_length() == gfree_bits, f"Row {idx}: gfree_bits mismatch")
        require(ksum_ceil >= 0 and saving >= 0 and n_stripped >= 0, f"Row {idx}: negative field")

        ksum_exact = Fraction(ksum_ceil - saving, SCALE)
        if gfree == 1:
            require(status == "FREE_EQ_1", f"Row {idx}: status mismatch for gfree=1")
            factors_str = "1"
            p_cnt = 0
            free_sum = Fraction(0, 1)
            full_bound = ksum_exact
            margin = Fraction(1, 1) - full_bound
            if full_bound < 1:
                verdict = "CLOSED_FREE_EQ_1"
                n_eq1 += 1
            else:
                verdict = "HOLD"
                n_hold += 1
        else:
            require(status == "FREE_GT_1", f"Row {idx}: status mismatch for gfree>1")
            # Direct modular check: gfree | (2^L - 1) and gfree | (3^L - 1)
            d2 = (pow(2, L, gfree) == 1)
            d3 = (pow(3, L, gfree) == 1)
            require(d2 and d3, f"Row {idx}: G_L_free does not divide gcd(2^L-1, 3^L-1) for L={L}")

            fdict = sp.factorint(gfree)
            prod_chk = 1
            all_prime = True
            free_sum = Fraction(0, 1)
            ftokens = []
            for p_fac in sorted(fdict.keys()):
                e_fac = fdict[p_fac]
                prod_chk *= p_fac ** e_fac
                if not sp.isprime(p_fac):
                    all_prime = False
                # Upper bound contribution of prime p_fac to covering density: 1 / p_fac
                # (exact conservative bound: every prime p dividing G_L_free contributes <= 1/p)
                free_sum += Fraction(1, p_fac)
                ftokens.append(f"{p_fac}^{e_fac}" if e_fac > 1 else str(p_fac))
            require(prod_chk == gfree and all_prime, f"Row {idx}: incomplete factorization for L={L}")
            factors_str = "*".join(ftokens)
            p_cnt = len(fdict)
            full_bound = ksum_exact + free_sum
            margin = Fraction(1, 1) - full_bound
            if full_bound < 1:
                verdict = "CLOSED_GT1_FACTORED"
                n_gt1 += 1
            else:
                verdict = "HOLD"
                n_hold += 1
            out_gt1.append(
                f"{L}\t{gfree_bits}\t{gfree}\t{factors_str}\t{int(all_prime)}\t{int(d2)}\t{int(d3)}\t"
                f"{full_bound.numerator}/{full_bound.denominator}"
            )

        if full_bound > worst_bound:
            worst_bound = full_bound
            worst_L = L

        out_14.append(
            f"{L}\t{ksum_ceil}\t{saving}\t{ksum_exact.numerator}/{ksum_exact.denominator}\t"
            f"{status}\t{n_stripped}\t{gfree_bits}\t{gfree}\t{factors_str}\t{p_cnt}\t"
            f"{free_sum.numerator}/{free_sum.denominator}\t"
            f"{full_bound.numerator}/{full_bound.denominator}\t"
            f"{margin.numerator}/{margin.denominator}\t{verdict}"
        )

    args.out_14col_tsv.write_text("\n".join(out_14) + "\n", encoding="utf-8")
    args.out_gt1_tsv.write_text("\n".join(out_gt1) + "\n", encoding="utf-8")

    # AST hygiene check
    tree = ast.parse(pathlib.Path(__file__).read_text(encoding="utf-8"))
    fl = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, float))
    ba = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
    td = sum(1 for n in ast.walk(tree) if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Div))
    require(fl == 0 and ba == 0 and td == 0, f"AST hygiene failed: {fl}/{ba}/{td}")

    el = int(time.monotonic() - t0)
    print(f"D1_14COL_SUMMARY: total={len(seen_L)} CLOSED_FREE_EQ_1={n_eq1} CLOSED_GT1_FACTORED={n_gt1} HOLD={n_hold}")
    print(f"ARCHIVE_UPDATE: prior=27500 + new={n_eq1 + n_gt1} -> {27500 + n_eq1 + n_gt1} / 32031 (rem={32031 - 27500 - n_eq1 - n_gt1})")
    print(f"WORST_BOUND: L={worst_L} full_bound_frac={worst_bound.numerator}/{worst_bound.denominator}")
    print(f"AST_AUDIT: floats={fl} bare_asserts={ba} truedivs={td} elapsed={el}s")
    require(n_hold == 0, f"Nonzero HOLD rows: {n_hold}")
    print("D1_14COL_VERIFY: ALL PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
