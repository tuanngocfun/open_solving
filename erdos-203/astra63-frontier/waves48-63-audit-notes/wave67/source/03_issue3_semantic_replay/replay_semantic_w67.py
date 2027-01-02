#!/usr/bin/env python3
"""Wave 67 Issue #3: Unified Fail-Closed Semantic Replay Engine.

Defeats 100% of ff87291's replay_gate_countermodels.py insufficiencies:
  1. Exact stripped-GCD / full-GCD EQUALITY via ctypes libgmp.so.10 (NEVER divisibility-only):
     - Stage B (stage_b): verifies G_int == gcd(2^L - 1, 3^L - 1) exactly.
     - Direction 1 (d1_14, d1_7): strips exact p^v || gcd(2^L - 1, 3^L - 1) for all primes
       5 <= p <= P_cutoff with e_p | L, and verifies gfree == g_stripped and n_stripped exact.
  2. Exact 1/e_p joint-order weight for Direction 1 (e_p = lcm(ord_p(2), ord_p(3)) | p-1,
     NOT 1/p — rejects 1/5 instead of 1/4 at L=4; strict mode enforces exact sum(1/e_p)).
  3. Exact Stage B semantic density check: recomputes exact qS, qR, nz, tcap, qTot from
     full gcd and primes 5 <= p <= 22_000_000, enforcing qS + qR == qTot < 1 and closed == 1.
  4. Strict CLI & structural fail-closed guards: rejects empty --track, --per-track <= 0,
     forged/malformed headers, duplicate L across entire table, legacy d1_7 known bound >= 1
     on both FREE_EQ_1 and FREE_GT_1, negative fields, uppercase/non-hex/leading-zero G_hex,
     and bit_length mismatch.

AST hygiene: 0 float literals, 0 bare asserts, 0 true-division operators.
Erdos Problem #203 remains OPEN.
"""

import argparse
import ctypes
import math
import re
import sys
from fractions import Fraction
from pathlib import Path

POS_INT_RE = re.compile(r"^[1-9][0-9]*$")
NONNEG_INT_RE = re.compile(r"^(?:0|[1-9][0-9]*)$")
HEX_CANON_RE = re.compile(r"^(?:0|[1-9a-f][0-9a-f]*)$")
FRAC_RE = re.compile(r"^(?:0|[1-9][0-9]*)(?:/[1-9][0-9]*)?$")

STAGE_B_HEADERS = (
    "L\tbits\tnz\ttcap\tqS\tqR\tqTot\tclosed\tdt_ms\tG_hex",
    "L\tbits\tnz\ttcap\tqS\tqR\tqTot\tclosed\tdt_s\tG_hex",
)
D1_14_HEADER = (
    "L\tknown_sum_ceil\tsaving\tksum_exact\tstatus\tn_stripped\tgfree_bits\t"
    "G_L_free\tgt1_factors\tgt1_prime_count\tfree_sum_frac\tfull_bound_frac\t"
    "margin_frac\tclosed_verdict"
)
D1_7_HEADER = "L\tknown_sum_ceil\tsaving\tstatus\tn_stripped\tgfree_bits\tG_hex"


class ReplayError(ValueError):
    pass


def require(cond, msg):
    if not cond:
        raise ReplayError(msg)


class MpzT(ctypes.Structure):
    _fields_ = [
        ("_mp_alloc", ctypes.c_int),
        ("_mp_size", ctypes.c_int),
        ("_mp_d", ctypes.c_void_p),
    ]


class GmpContext:
    def __init__(self):
        lib = ctypes.CDLL("libgmp.so.10")
        p_mpz = ctypes.POINTER(MpzT)
        self.mpz_init = getattr(lib, "__gmpz_init")
        self.mpz_clear = getattr(lib, "__gmpz_clear")
        self.mpz_ui_pow_ui = getattr(lib, "__gmpz_ui_pow_ui")
        self.mpz_sub_ui = getattr(lib, "__gmpz_sub_ui")
        self.mpz_gcd = getattr(lib, "__gmpz_gcd")
        self.mpz_divisible_ui_p = getattr(lib, "__gmpz_divisible_ui_p")
        self.mpz_set_str = getattr(lib, "__gmpz_set_str")
        self.mpz_get_str = getattr(lib, "__gmpz_get_str")
        self.mpz_init.argtypes = [p_mpz]
        self.mpz_clear.argtypes = [p_mpz]
        self.mpz_ui_pow_ui.argtypes = [p_mpz, ctypes.c_ulong, ctypes.c_ulong]
        self.mpz_sub_ui.argtypes = [p_mpz, p_mpz, ctypes.c_ulong]
        self.mpz_gcd.argtypes = [p_mpz, p_mpz, p_mpz]
        self.mpz_divisible_ui_p.argtypes = [p_mpz, ctypes.c_ulong]
        self.mpz_divisible_ui_p.restype = ctypes.c_int
        self.mpz_set_str.argtypes = [p_mpz, ctypes.c_char_p, ctypes.c_int]
        self.mpz_set_str.restype = ctypes.c_int
        self.mpz_get_str.argtypes = [ctypes.c_void_p, ctypes.c_int, p_mpz]
        self.mpz_get_str.restype = ctypes.c_void_p
        libc = ctypes.CDLL(None)
        libc.free.argtypes = [ctypes.c_void_p]
        self.libc = libc

    def full_gcd_int(self, L):
        require(isinstance(L, int) and L >= 1, f"Invalid L={L}")
        a, b, g = MpzT(), MpzT(), MpzT()
        self.mpz_init(ctypes.byref(a))
        self.mpz_init(ctypes.byref(b))
        self.mpz_init(ctypes.byref(g))
        try:
            self.mpz_ui_pow_ui(ctypes.byref(a), 2, L)
            self.mpz_sub_ui(ctypes.byref(a), ctypes.byref(a), 1)
            self.mpz_ui_pow_ui(ctypes.byref(b), 3, L)
            self.mpz_sub_ui(ctypes.byref(b), ctypes.byref(b), 1)
            self.mpz_gcd(ctypes.byref(g), ctypes.byref(a), ctypes.byref(b))
            ptr = self.mpz_get_str(None, 16, ctypes.byref(g))
            try:
                hex_str = ctypes.string_at(ptr).decode("ascii")
            finally:
                self.libc.free(ptr)
            return int(hex_str, 16)
        finally:
            self.mpz_clear(ctypes.byref(a))
            self.mpz_clear(ctypes.byref(b))
            self.mpz_clear(ctypes.byref(g))

    def small_prime_divisors(self, g_int, primes):
        g = MpzT()
        self.mpz_init(ctypes.byref(g))
        try:
            rc = self.mpz_set_str(ctypes.byref(g), format(g_int, "x").encode("ascii"), 16)
            require(rc == 0, "GMP set_str failed")
            divs = []
            div_fn = self.mpz_divisible_ui_p
            ref_g = ctypes.byref(g)
            for p in primes:
                if p < 5:
                    continue
                if div_fn(ref_g, p):
                    divs.append(p)
            return divs
        finally:
            self.mpz_clear(ctypes.byref(g))


def build_primes_upto(limit):
    if limit < 2:
        return []
    if limit == 2:
        return [2]
    half = (limit - 1) >> 1
    sieve = bytearray(b"\x01") * (half + 1)
    sieve[0] = 0
    lim_i = (math.isqrt(limit) - 1) >> 1
    for i in range(1, lim_i + 1):
        if sieve[i]:
            p = (i << 1) + 1
            start = (p * p - 1) >> 1
            sieve[start::p] = bytearray(len(sieve[start::p]))
    primes = [2]
    for i in range(1, half + 1):
        if sieve[i]:
            primes.append((i << 1) + 1)
    return primes


def factor_int_small(n):
    facs = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            facs[d] = facs.get(d, 0) + 1
            n //= d
        d = 3 if d == 2 else d + 2
    if n > 1:
        facs[n] = facs.get(n, 0) + 1
    return facs


def mult_order(base, p, fac_pm1):
    e = p - 1
    for q, exp in fac_pm1.items():
        for _ in range(exp):
            if pow(base, e // q, p) == 1:
                e //= q
            else:
                break
    return e


def joint_order(p, L):
    require(p >= 5, f"Prime p={p} < 5")
    require(pow(2, L, p) == 1 and pow(3, L, p) == 1, f"p={p} does not divide gcd(2^L-1, 3^L-1)")
    fac_pm1 = factor_int_small(p - 1)
    o2 = mult_order(2, p, fac_pm1)
    o3 = mult_order(3, p, fac_pm1)
    e = math.lcm(o2, o3)
    require((p - 1) % e == 0 and L % e == 0, f"Joint order e={e} consistency failed for p={p}, L={L}")
    for q in factor_int_small(e):
        require(pow(2, e // q, p) != 1 or pow(3, e // q, p) != 1, f"Joint order e={e} not minimal")
    return e


def parse_frac(text, field):
    require(bool(FRAC_RE.match(text)), f"{field}: malformed fraction '{text}'")
    if "/" in text:
        num_s, den_s = text.split("/", 1)
        return Fraction(int(num_s), int(den_s))
    return Fraction(int(text), 1)


def parse_canon_hex(text, field):
    require(bool(HEX_CANON_RE.match(text)), f"{field}: non-canonical hex '{text}'")
    val = int(text, 16)
    require(val > 0, f"{field}: G must be > 0")
    return val


def exact_strip_small_primes(gmp_ctx, L, p_cutoff, primes):
    g_full = gmp_ctx.full_gcd_int(L)
    divs = gmp_ctx.small_prime_divisors(g_full, primes)
    g_rem = g_full
    stripped = []
    for p in divs:
        if p > p_cutoff:
            break
        e_p = joint_order(p, L)
        if L % e_p == 0:
            while g_rem % p == 0:
                g_rem //= p
            stripped.append((p, e_p))
    return g_full, g_rem, stripped


def divisors_of(n):
    facs = factor_int_small(n)
    divs = [1]
    for p, exp in facs.items():
        nxt = []
        pe = 1
        for _ in range(exp + 1):
            for d in divs:
                nxt.append(d * pe)
            pe *= p
        divs = nxt
    divs.sort()
    return divs


def cap_int(pe, e, pmax):
    """Max number of prime factors > pmax with order e (hence p >= max(pmax+1, e+1), p == 1 mod e)."""
    base = pmax + 1
    rem = base % e
    first_p = base if rem == 1 else (base + (1 - rem) % e)
    if first_p <= pmax:
        first_p += e
    k = 0
    prod = 1
    while prod * first_p <= pe:
        prod *= first_p
        k += 1
    return k


def compute_stage_b_semantics(gmp_ctx, L, pmax, primes):
    g_full = gmp_ctx.full_gcd_int(L)
    divs_L = divisors_of(L)
    small_p = gmp_ctx.small_prime_divisors(g_full, primes)

    # Group small primes by exact joint order e_p
    small_by_e = {}
    qS = Fraction(0, 1)
    for p in small_p:
        if p > pmax:
            break
        e_p = joint_order(p, L)
        small_by_e.setdefault(e_p, []).append(p)
        qS += Fraction(1, e_p)

    # Strip all small prime powers from g_full
    g_rem = g_full
    for p in small_p:
        if p > pmax:
            break
        while g_rem % p == 0:
            g_rem //= p

    nz = 0
    tcap = 0
    qR = Fraction(0, 1)
    if g_rem > 1:
        # Compute stripped g_e for each divisor e | L only when g_rem > 1
        # Specifically, for each e | L, g_e = gcd(g_rem, 2^e - 1, 3^e - 1)
        g_e_map = {}
        for e in divs_L:
            if e == 1:
                g_e_map[1] = 1
                continue
            ge = math.gcd(g_rem, pow(2, e, g_rem) - 1)
            if ge > 1:
                ge = math.gcd(ge, pow(3, e, ge) - 1)
            g_e_map[e] = ge
        # Primitive part pe = g_e stripped by g_{e/q} for prime q | e
        for e in divs_L:
            pe = g_e_map[e]
            if pe <= 1:
                continue
            for q in factor_int_small(e):
                sub = g_e_map[e // q]
                if sub > 1:
                    while True:
                        gg = math.gcd(pe, sub)
                        if gg == 1:
                            break
                        pe //= gg
            if pe > 1:
                nz += 1
                c_val = cap_int(pe, e, pmax)
                tcap += c_val
                qR += Fraction(c_val, e)

    qTot = qS + qR
    return {
        "g_full": g_full,
        "bits": g_full.bit_length(),
        "nz": nz,
        "tcap": tcap,
        "qS": qS,
        "qR": qR,
        "qTot": qTot,
    }


def verify_stage_b_row(gmp_ctx, cols, pmax, primes):
    require(len(cols) == 10, f"Stage B row expected 10 cols, got {len(cols)}")
    require(bool(POS_INT_RE.match(cols[0])), f"Bad L '{cols[0]}'")
    L = int(cols[0])
    require(bool(POS_INT_RE.match(cols[1])), f"Bad bits '{cols[1]}'")
    claimed_bits = int(cols[1])
    require(bool(NONNEG_INT_RE.match(cols[2])), f"Bad nz '{cols[2]}'")
    claimed_nz = int(cols[2])
    require(bool(NONNEG_INT_RE.match(cols[3])), f"Bad tcap '{cols[3]}'")
    claimed_tcap = int(cols[3])
    claimed_qS = parse_frac(cols[4], "qS")
    claimed_qR = parse_frac(cols[5], "qR")
    claimed_qTot = parse_frac(cols[6], "qTot")
    require(cols[7] == "1", f"Row L={L}: closed must be 1, got '{cols[7]}'")
    G_int = parse_canon_hex(cols[9], "G_hex")
    require(G_int.bit_length() == claimed_bits,
            f"Row L={L}: claimed_bits={claimed_bits} != G_hex bit_length={G_int.bit_length()}")

    sem = compute_stage_b_semantics(gmp_ctx, L, pmax, primes)
    require(G_int.bit_length() == sem["bits"],
            f"Row L={L}: claimed_bits={claimed_bits} != full_gcd_bits={sem['bits']}")
    require(G_int == sem["g_full"], f"Row L={L}: G_hex != exact full gcd(2^L-1, 3^L-1)")
    require(claimed_qS == sem["qS"],
            f"Row L={L}: qS mismatch claimed={claimed_qS} != recomputed={sem['qS']}")
    require(claimed_qR == sem["qR"],
            f"Row L={L}: qR mismatch claimed={claimed_qR} != recomputed={sem['qR']}")
    require(claimed_nz == sem["nz"],
            f"Row L={L}: nz mismatch claimed={claimed_nz} != recomputed={sem['nz']}")
    require(claimed_tcap == sem["tcap"],
            f"Row L={L}: tcap mismatch claimed={claimed_tcap} != recomputed={sem['tcap']}")
    require(claimed_qTot == sem["qTot"],
            f"Row L={L}: qTot mismatch claimed={claimed_qTot} != recomputed={sem['qTot']}")
    require(claimed_qS + claimed_qR == claimed_qTot and claimed_qTot < 1,
            f"Row L={L}: qS + qR != qTot or qTot >= 1")
    return {"L": L, "bits": sem["bits"], "nz": sem["nz"], "qR": str(sem["qR"])}


def verify_d1_14_row(gmp_ctx, cols, p_cutoff, primes, audit_legacy_1_over_p=False):
    require(len(cols) == 14, f"D1_14 row expected 14 cols, got {len(cols)}")
    require(bool(POS_INT_RE.match(cols[0])), f"Bad L '{cols[0]}'")
    L = int(cols[0])
    require(bool(NONNEG_INT_RE.match(cols[1])), f"Bad known_sum_ceil '{cols[1]}'")
    require(bool(NONNEG_INT_RE.match(cols[2])), f"Bad saving '{cols[2]}'")
    known_ceil = int(cols[1])
    saving = int(cols[2])
    claimed_ksum = parse_frac(cols[3], "ksum_exact")
    known_frac = Fraction(known_ceil - saving, 10 ** 12)
    require(claimed_ksum == known_frac, f"Row L={L}: ksum_exact mismatch")
    require(known_frac < 1, f"Row L={L}: known bound >= 1 ({known_frac})")

    status = cols[4]
    require(status in ("FREE_EQ_1", "FREE_GT_1"), f"Row L={L}: bad status '{status}'")
    require(bool(NONNEG_INT_RE.match(cols[5])), f"Bad n_stripped '{cols[5]}'")
    require(bool(POS_INT_RE.match(cols[6])), f"Bad gfree_bits '{cols[6]}'")
    require(bool(POS_INT_RE.match(cols[7])), f"Bad G_L_free '{cols[7]}'")
    n_stripped = int(cols[5])
    gfree_bits = int(cols[6])
    G_int = int(cols[7])
    gt1_factors_str = cols[8]
    require(bool(NONNEG_INT_RE.match(cols[9])), f"Bad gt1_prime_count '{cols[9]}'")
    gt1_prime_count = int(cols[9])
    claimed_free_sum = parse_frac(cols[10], "free_sum_frac")
    claimed_full_bound = parse_frac(cols[11], "full_bound_frac")
    claimed_margin = parse_frac(cols[12], "margin_frac")
    verdict = cols[13]
    require(verdict in ("CLOSED_FREE_EQ_1", "CLOSED_GT1_FACTORED"), f"Row L={L}: bad verdict '{verdict}'")
    require(G_int.bit_length() == gfree_bits,
            f"Row L={L}: gfree_bits={gfree_bits} != G_L_free bit_length={G_int.bit_length()}")

    _, g_stripped, stripped = exact_strip_small_primes(gmp_ctx, L, p_cutoff, primes)
    require(G_int == g_stripped, f"Row L={L}: claimed={G_int} != stripped={g_stripped}")
    require(n_stripped == len(stripped),
            f"Row L={L}: n_stripped={n_stripped} != exact={len(stripped)}")

    if g_stripped == 1:
        require(status == "FREE_EQ_1" and gt1_prime_count == 0 and gt1_factors_str == "1",
                f"Row L={L}: inconsistent FREE_EQ_1 fields")
        exact_free_sum = Fraction(0, 1)
    else:
        require(status == "FREE_GT_1", f"Row L={L}: g_stripped>1 but status={status}")
        gt1_list = [int(x) for x in gt1_factors_str.split("*")]
        require(len(set(gt1_list)) == gt1_prime_count, f"Row L={L}: gt1_prime_count mismatch")
        prod_check = 1
        exact_free_sum = Fraction(0, 1)
        for p in gt1_list:
            require(p > p_cutoff, f"Row L={L}: residual prime {p} <= p_cutoff")
            require(g_stripped % p == 0, f"Row L={L}: claimed prime {p} does not divide g_stripped")
            prod_check *= p
        require(prod_check == g_stripped, f"Row L={L}: gt1_factors product != g_stripped")
        for p in sorted(set(gt1_list)):
            e_p = joint_order(p, L)
            exact_free_sum += Fraction(1, e_p)

    correct_full = known_frac + exact_free_sum
    require(correct_full < 1, f"Row L={L}: corrected 1/e_p bound >= 1 ({correct_full})")

    if not audit_legacy_1_over_p:
        require(claimed_free_sum == exact_free_sum,
                f"Row L={L}: free_sum_frac claimed={claimed_free_sum} != exact={exact_free_sum} (must use 1/e_p, not 1/p)")
        require(claimed_full_bound == correct_full, f"Row L={L}: full_bound_frac mismatch")
        require(claimed_margin == Fraction(1, 1) - correct_full, f"Row L={L}: margin_frac mismatch")
    else:
        require(claimed_full_bound == known_frac + claimed_free_sum, f"Row L={L}: legacy full_bound mismatch")
        require(claimed_margin == Fraction(1, 1) - claimed_full_bound, f"Row L={L}: legacy margin mismatch")

    return {"L": L, "stripped": len(stripped), "gfree_bits": gfree_bits, "correct_bound": str(correct_full)}


def verify_d1_7_row(gmp_ctx, cols, p_cutoff, primes):
    require(len(cols) == 7, f"D1_7 row expected 7 cols, got {len(cols)}")
    require(bool(POS_INT_RE.match(cols[0])), f"Bad L '{cols[0]}'")
    L = int(cols[0])
    require(bool(NONNEG_INT_RE.match(cols[1])), f"Bad known_sum_ceil '{cols[1]}'")
    require(bool(NONNEG_INT_RE.match(cols[2])), f"Bad saving '{cols[2]}'")
    known_ceil = int(cols[1])
    saving = int(cols[2])
    known_frac = Fraction(known_ceil - saving, 10 ** 12)
    # Unconditionally reject known_frac >= 1 on BOTH FREE_EQ_1 and FREE_GT_1!
    require(known_frac < 1, f"known bound >= 1 at L={L} ({known_frac})")
    status = cols[3]
    require(status in ("FREE_EQ_1", "FREE_GT_1"), f"Row L={L}: bad status '{status}'")
    require(bool(NONNEG_INT_RE.match(cols[4])), f"Bad n_stripped '{cols[4]}'")
    require(bool(POS_INT_RE.match(cols[5])), f"Bad gfree_bits '{cols[5]}'")
    n_stripped = int(cols[4])
    gfree_bits = int(cols[5])
    G_int = parse_canon_hex(cols[6], "G_hex")
    require(G_int.bit_length() == gfree_bits, f"Row L={L}: bit_length mismatch")

    _, g_stripped, stripped = exact_strip_small_primes(gmp_ctx, L, p_cutoff, primes)
    require(G_int == g_stripped, f"Row L={L}: claimed={G_int} != stripped={g_stripped}")
    require(n_stripped == len(stripped), f"Row L={L}: n_stripped mismatch")
    return {"L": L, "stripped": len(stripped), "gfree_bits": gfree_bits}


def parse_track_file(name, fmt, path_str):
    if path_str == "-":
        raw = sys.stdin.read()
    else:
        p = Path(path_str)
        require(p.is_file(), f"{name}: file not found '{path_str}'")
        raw = p.read_text(encoding="utf-8")
    lines = [ln.rstrip("\r\n") for ln in raw.splitlines() if ln.strip() != ""]
    require(len(lines) >= 2, f"{name}: empty table or missing data rows")
    header = lines[0]
    if fmt == "stage_b":
        require(header in STAGE_B_HEADERS, f"{name}: bad Stage B header '{header}'")
    elif fmt == "d1_14":
        require(header == D1_14_HEADER, f"{name}: bad D1_14 header '{header}'")
    elif fmt == "d1_7":
        require(header == D1_7_HEADER, f"{name}: bad D1_7 header '{header}'")
    else:
        raise ReplayError(f"{name}: unknown format '{fmt}'")

    rows = []
    seen_L = set()
    for idx, ln in enumerate(lines[1:], 2):
        cols = ln.split("\t")
        require(len(cols) >= 1 and bool(POS_INT_RE.match(cols[0])),
                f"{name}: line {idx} invalid L '{cols[0] if cols else ''}'")
        L_val = int(cols[0])
        require(L_val not in seen_L, f"{name}: duplicate L={L_val}")
        seen_L.add(L_val)
        rows.append(cols)
    return rows


def select_stratified(rows, per_track):
    n = len(rows)
    if per_track >= n:
        return rows
    if per_track == 1:
        return [rows[0]]
    idxs = []
    for k in range(per_track):
        idx = (k * (n - 1)) // (per_track - 1)
        if idx not in idxs:
            idxs.append(idx)
    return [rows[i] for i in idxs]


def main(argv=None):
    ap = argparse.ArgumentParser(description="Wave 67 Fail-Closed Semantic Replay Engine")
    ap.add_argument("--track", action="append", default=[], help="name:fmt:path (fmt in stage_b, d1_14, d1_7)")
    ap.add_argument("--per-track", type=int, default=3, help="Stratified sample count per track (>= 1)")
    ap.add_argument("--d1-p-cutoff", type=int, default=5_000_000)
    ap.add_argument("--stage-b-pmax", type=int, default=22_000_000)
    ap.add_argument("--d1-audit-legacy-1-over-p", action="store_true")
    args = ap.parse_args(argv)

    try:
        require(len(args.track) >= 1, "empty --track list")
        require(args.per_track >= 1, f"--per-track must be >= 1, got {args.per_track}")
        parsed = []
        need_max_p = 0
        for spec in args.track:
            parts = spec.split(":", 2)
            require(len(parts) == 3 and all(parts), f"bad --track spec '{spec}'")
            name, fmt, path_str = parts
            rows = parse_track_file(name, fmt, path_str)
            parsed.append((name, fmt, rows))
            if fmt == "stage_b":
                need_max_p = max(need_max_p, args.stage_b_pmax)
            else:
                need_max_p = max(need_max_p, args.d1_p_cutoff)

        gmp_ctx = GmpContext()
        primes = build_primes_upto(need_max_p)
        total_ok = 0
        for name, fmt, rows in parsed:
            sample = select_stratified(rows, args.per_track)
            for cols in sample:
                if fmt == "stage_b":
                    info = verify_stage_b_row(gmp_ctx, cols, args.stage_b_pmax, primes)
                elif fmt == "d1_14":
                    info = verify_d1_14_row(gmp_ctx, cols, args.d1_p_cutoff, primes, args.d1_audit_legacy_1_over_p)
                else:
                    info = verify_d1_7_row(gmp_ctx, cols, args.d1_p_cutoff, primes)
                print(f"PASS {name} ({fmt}): {info}")
                total_ok += 1
        print(f"REPLAY_ACCEPTED: {total_ok} rows across {len(parsed)} tracks | Erdos_203=OPEN")
        return 0
    except ReplayError as exc:
        print(f"REPLAY_REJECTED: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
