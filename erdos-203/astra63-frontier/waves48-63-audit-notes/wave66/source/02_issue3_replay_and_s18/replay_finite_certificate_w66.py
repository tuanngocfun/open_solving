#!/usr/bin/env python3
"""
Wave 66 Unified Fail-Closed Finite Certificate Replay Engine (Issue #3).
Integrates:
  - w64_gate_review.py fail-closed schema/duplicate/header/range checks
  - 38c36fe S17 shape/sign/hex/bit-length guards (no negative fields, strict lowercase hex, exact bit_length)
  - Full Direction 1 (known_sum_ceil - saving)/10^12 + free_sum < 1 and GT1 primality checks
  - Direct ctypes libgmp.so.10 naive full-GMP gcd(2^L - 1, 3^L - 1) divisibility & stripped-GCD replay

Zero float, zero bare assert, zero true-div '/'.
"""

import argparse
import ast
import ctypes
import ctypes.util
import pathlib
import re
import sys
import time
from fractions import Fraction

import sympy as sp


SCALE = 10 ** 12
HEX_RE = re.compile(r"^[0-9a-f]+$")
INT_RE = re.compile(r"^[0-9]+$")


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(f"REPLAY_REJECTED: {msg}")


def parse_nonneg_int(tok: str, name: str) -> int:
    require(bool(INT_RE.match(tok)), f"{name} must be a non-negative integer, got {tok!r}")
    return int(tok)


def parse_nonneg_frac(tok: str, name: str) -> Fraction:
    if "/" in tok:
        parts = tok.split("/")
        require(len(parts) == 2, f"{name} malformed fraction {tok!r}")
        num = parse_nonneg_int(parts[0], f"{name}.num")
        den = parse_nonneg_int(parts[1], f"{name}.den")
        require(den > 0, f"{name} zero denominator")
        return Fraction(num, den)
    return Fraction(parse_nonneg_int(tok, name), 1)


def validate_stage_b_row(cols: list, track_name: str, check_divisibility: bool = True) -> dict:
    """
    Validate a 10-column Stage B row (S17, S18, S19, S20) with all 38c36fe S17 shape/sign/hex guards:
      L, bits, nz, tcap, qS, qR, qTot, closed, dt_ms_or_dt_s, G_hex
    """
    require(len(cols) == 10, f"{track_name}: expected 10 columns, got {len(cols)}")
    L = parse_nonneg_int(cols[0], "L")
    require(L > 0, f"{track_name}: L must be > 0")
    bits = parse_nonneg_int(cols[1], "bits")
    nz = parse_nonneg_int(cols[2], "nz")
    tcap = parse_nonneg_int(cols[3], "tcap")
    qS = parse_nonneg_frac(cols[4], "qS")
    qR = parse_nonneg_frac(cols[5], "qR")
    qTot = parse_nonneg_frac(cols[6], "qTot")
    closed = parse_nonneg_int(cols[7], "closed")
    # dt column can be integer ms (S20) or non-negative decimal seconds string (S17/S18/S19)
    dt_tok = cols[8]
    require(bool(re.match(r"^[0-9]+(\.[0-9]+)?$", dt_tok)), f"{track_name}: invalid dt {dt_tok!r}")
    g_hex = cols[9]

    require(bool(HEX_RE.match(g_hex)), f"{track_name}: G_hex is not strict lowercase hex: {g_hex!r}")
    G_int = int(g_hex, 16)
    require(G_int > 0, f"{track_name}: G_hex decodes to 0")
    require(G_int.bit_length() == bits, f"{track_name}: bit_length {G_int.bit_length()} != bits {bits}")
    require(qS + qR == qTot, f"{track_name}: qS + qR != qTot ({qS} + {qR} != {qTot})")
    require(qTot < 1, f"{track_name}: qTot >= 1 ({qTot})")
    require(closed == 1, f"{track_name}: closed != 1 ({closed})")

    if check_divisibility and G_int > 1:
        require(pow(2, L, G_int) == 1, f"{track_name}: G does not divide 2^L - 1 at L={L}")
        require(pow(3, L, G_int) == 1, f"{track_name}: G does not divide 3^L - 1 at L={L}")

    return {"L": L, "bits": bits, "nz": nz, "tcap": tcap, "qTot": qTot, "G_int": G_int}


def validate_d1_14col_row(cols: list, check_divisibility: bool = True) -> dict:
    """Validate a 14-column Direction 1 row with exact Fraction arithmetic and GT1 primality."""
    require(len(cols) == 14, f"D1_14col: expected 14 columns, got {len(cols)}")
    L = parse_nonneg_int(cols[0], "L")
    require(L > 0, "D1_14col: L must be > 0")
    ksum_ceil = parse_nonneg_int(cols[1], "known_sum_ceil")
    saving = parse_nonneg_int(cols[2], "saving")
    require(ksum_ceil >= saving, "D1_14col: saving > known_sum_ceil")
    ksum_exact = parse_nonneg_frac(cols[3], "ksum_exact")
    require(ksum_exact == Fraction(ksum_ceil - saving, SCALE), "D1_14col: ksum_exact mismatch")
    status = cols[4]
    n_stripped = parse_nonneg_int(cols[5], "n_stripped")
    gfree_bits = parse_nonneg_int(cols[6], "gfree_bits")
    gfree = parse_nonneg_int(cols[7], "G_L_free")
    factors_str = cols[8]
    p_cnt = parse_nonneg_int(cols[9], "gt1_prime_count")
    free_sum = parse_nonneg_frac(cols[10], "free_sum_frac")
    full_bound = parse_nonneg_frac(cols[11], "full_bound_frac")
    margin = parse_nonneg_frac(cols[12], "margin_frac")
    verdict = cols[13]

    require(gfree >= 1 and gfree.bit_length() == gfree_bits, "D1_14col: gfree_bits mismatch")
    if gfree == 1:
        require(status == "FREE_EQ_1" and verdict == "CLOSED_FREE_EQ_1", "D1_14col: FREE_EQ_1 verdict mismatch")
        require(factors_str == "1" and p_cnt == 0 and free_sum == 0, "D1_14col: FREE_EQ_1 factor fields mismatch")
    else:
        require(status == "FREE_GT_1" and verdict == "CLOSED_GT1_FACTORED", "D1_14col: FREE_GT_1 verdict mismatch")
        if check_divisibility:
            require(pow(2, L, gfree) == 1 and pow(3, L, gfree) == 1, f"D1_14col: G_L_free does not divide gcd at L={L}")
        prod_chk = 1
        fsum_chk = Fraction(0, 1)
        toks = factors_str.split("*")
        require(len(toks) == p_cnt and p_cnt >= 1, "D1_14col: gt1_prime_count mismatch")
        seen_p = set()
        for tok in toks:
            if "^" in tok:
                ps, es = tok.split("^")
                p = parse_nonneg_int(ps, "factor.p")
                e = parse_nonneg_int(es, "factor.e")
            else:
                p = parse_nonneg_int(tok, "factor.p")
                e = 1
            require(p >= 2 and e >= 1 and p not in seen_p, f"D1_14col: invalid factor token {tok!r}")
            require(sp.isprime(p), f"D1_14col: non-prime factor {p}")
            seen_p.add(p)
            prod_chk *= p ** e
            fsum_chk += Fraction(1, p)
        require(prod_chk == gfree, "D1_14col: factor product != G_L_free")
        require(fsum_chk == free_sum, "D1_14col: free_sum_frac mismatch")

    require(ksum_exact + free_sum == full_bound, "D1_14col: full_bound_frac mismatch")
    require(full_bound < 1, "D1_14col: full_bound_frac >= 1")
    require(full_bound + margin == 1, "D1_14col: margin_frac mismatch")
    return {"L": L, "gfree": gfree, "full_bound": full_bound, "n_stripped": n_stripped}


def validate_d1_7col_row(cols: list, check_divisibility: bool = True) -> dict:
    """Validate a legacy 7-column Direction 1 row (W64 archive format)."""
    require(len(cols) == 7, f"D1_7col: expected 7 columns, got {len(cols)}")
    L = parse_nonneg_int(cols[0], "L")
    ksum_ceil = parse_nonneg_int(cols[1], "known_sum_ceil")
    saving = parse_nonneg_int(cols[2], "saving")
    require(ksum_ceil >= saving, "D1_7col: saving > known_sum_ceil")
    status = cols[3]
    require(status in ("FREE_EQ_1", "FREE_GT_1"), f"D1_7col: bad status {status!r}")
    _n_stripped = parse_nonneg_int(cols[4], "n_stripped")
    gfree_bits = parse_nonneg_int(cols[5], "gfree_bits")
    gfree = parse_nonneg_int(cols[6], "G_L_free")
    require(gfree >= 1 and gfree.bit_length() == gfree_bits, "D1_7col: gfree_bits mismatch")
    if gfree == 1:
        require(status == "FREE_EQ_1", "D1_7col: status mismatch for gfree=1")
        require(ksum_ceil - saving < SCALE, "D1_7col: bound >= 1")
    else:
        require(status == "FREE_GT_1", "D1_7col: status mismatch for gfree>1")
        if check_divisibility:
            require(pow(2, L, gfree) == 1 and pow(3, L, gfree) == 1, f"D1_7col: G_L_free does not divide gcd at L={L}")
    return {"L": L, "gfree": gfree}


def load_gmp():
    libpath = ctypes.util.find_library("gmp") or "libgmp.so.10"
    gmp = ctypes.CDLL(libpath)

    class Mpz(ctypes.Structure):
        _fields_ = [
            ("_mp_alloc", ctypes.c_int),
            ("_mp_size", ctypes.c_int),
            ("_mp_d", ctypes.c_void_p),
        ]

    mpz_ptr = ctypes.POINTER(Mpz)
    gmp.__gmpz_init.argtypes = [mpz_ptr]
    gmp.__gmpz_clear.argtypes = [mpz_ptr]
    gmp.__gmpz_ui_pow_ui.argtypes = [mpz_ptr, ctypes.c_ulong, ctypes.c_ulong]
    gmp.__gmpz_sub_ui.argtypes = [mpz_ptr, mpz_ptr, ctypes.c_ulong]
    gmp.__gmpz_gcd.argtypes = [mpz_ptr, mpz_ptr, mpz_ptr]
    gmp.__gmpz_get_str.argtypes = [ctypes.c_char_p, ctypes.c_int, mpz_ptr]
    gmp.__gmpz_get_str.restype = ctypes.c_void_p
    libc = ctypes.CDLL(ctypes.util.find_library("c") or "libc.so.6")
    libc.free.argtypes = [ctypes.c_void_p]
    return gmp, Mpz, libc


def naive_full_gcd_int(gmp, Mpz, libc, L: int) -> int:
    a, b, g = Mpz(), Mpz(), Mpz()
    gmp.__gmpz_init(ctypes.byref(a))
    gmp.__gmpz_init(ctypes.byref(b))
    gmp.__gmpz_init(ctypes.byref(g))
    try:
        gmp.__gmpz_ui_pow_ui(ctypes.byref(a), 2, L)
        gmp.__gmpz_sub_ui(ctypes.byref(a), ctypes.byref(a), 1)
        gmp.__gmpz_ui_pow_ui(ctypes.byref(b), 3, L)
        gmp.__gmpz_sub_ui(ctypes.byref(b), ctypes.byref(b), 1)
        gmp.__gmpz_gcd(ctypes.byref(g), ctypes.byref(a), ctypes.byref(b))
        ptr = gmp.__gmpz_get_str(None, 16, ctypes.byref(g))
        hx = ctypes.string_at(ptr).decode("ascii")
        libc.free(ptr)
        return int(hx, 16)
    finally:
        gmp.__gmpz_clear(ctypes.byref(a))
        gmp.__gmpz_clear(ctypes.byref(b))
        gmp.__gmpz_clear(ctypes.byref(g))


def replay_stratified_tracks(track_specs: list, per_track: int) -> int:
    gmp, Mpz, libc = load_gmp()
    total_ok = 0
    for name, fmt, path_str in track_specs:
        p = pathlib.Path(path_str)
        lines = [l for l in p.read_text(encoding="utf-8").splitlines()[1:] if l.strip()]
        n = len(lines)
        require(n >= per_track, f"{name}: fewer than {per_track} rows")
        # Pick evenly spaced stratified indices
        step = max(1, (n - 1) // max(1, per_track - 1)) if per_track > 1 else 1
        picks = [lines[min(i * step, n - 1)] for i in range(per_track)]
        for r_idx, line in enumerate(picks, start=1):
            cols = line.split("\t")
            if fmt == "stage_b":
                rec = validate_stage_b_row(cols, name, check_divisibility=True)
                L, G_val = rec["L"], rec["G_int"]
            elif fmt == "d1_14":
                rec = validate_d1_14col_row(cols, check_divisibility=True)
                L, G_val = rec["L"], rec["gfree"]
            elif fmt == "d1_7":
                rec = validate_d1_7col_row(cols, check_divisibility=True)
                L, G_val = rec["L"], rec["gfree"]
            else:
                raise ValueError(f"Unknown format {fmt}")
            t1 = time.monotonic()
            g_full = naive_full_gcd_int(gmp, Mpz, libc, L)
            require(g_full % G_val == 0, f"{name}: G does not divide naive full gcd at L={L}")
            ms = int((time.monotonic() - t1) * 1000)
            print(f"  REPLAY [{name} {r_idx}/{per_track}] L={L} full_gcd_bits={g_full.bit_length()} claimed_bits={G_val.bit_length()} PASS ({ms} ms)")
            total_ok += 1
    return total_ok


def main() -> int:
    parser = argparse.ArgumentParser(description="Wave 66 Unified Fail-Closed Finite Certificate Replay")
    parser.add_argument("--track", action="append", default=[], help="name:fmt:path (fmt in stage_b,d1_14,d1_7)")
    parser.add_argument("--per-track", type=int, default=3)
    args = parser.parse_args()

    t0 = time.monotonic()
    specs = [tuple(x.split(":", 2)) for x in args.track]
    total = replay_stratified_tracks(specs, args.per_track)

    tree = ast.parse(pathlib.Path(__file__).read_text(encoding="utf-8"))
    fl = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, float))
    ba = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
    td = sum(1 for n in ast.walk(tree) if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Div))
    require(fl == 0 and ba == 0 and td == 0, f"AST hygiene failed: {fl}/{ba}/{td}")
    el = int(time.monotonic() - t0)
    print(f"STRATIFIED_REPLAY_SUMMARY: {total}/{len(specs) * args.per_track} PASS across {len(specs)} tracks ({el}s) AST={fl}/{ba}/{td}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
