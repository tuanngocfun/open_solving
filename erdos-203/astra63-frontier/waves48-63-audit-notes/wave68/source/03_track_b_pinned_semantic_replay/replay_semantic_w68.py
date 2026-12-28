#!/usr/bin/env python3
"""Wave 68 Track B1: Unified Fail-Closed Pinned Semantic Replay Engine (ctypes libgmp + Fraction).
Eliminates ALL ff87291 countermodels PLUS ALL 5 new d31125f countermodels:
  1. Residual composite in gt1_factors (deterministic 12-base Miller-Rabin < 3.317e24, fail-closed above)
  2. Unpinned known_sum_ceil / saving tampering (SHA-256 pinned input table required for D1 tracks)
  3. Legacy status / verdict mismatch (d1_7 & d1_14 & stage_b invariants)
  4. Unsampled malformed rows (100% row structural/canonical/primality preflight before stratified GMP replay)
  5. Duplicated --track names/paths and cross-track overlapping L
AST 0/0/0: zero floats, zero bare asserts, zero true-division operators.
"""
import argparse
import ctypes
import hashlib
import math
import re
import sys
from fractions import Fraction
from pathlib import Path

W66_D1_KNOWN_SHA256 = "52d6329063129985f45be42b182a0f49281ec727be385189f0fda51e5aac0e2c"
HEX64_RE = re.compile(r"^[0-9a-f]{64}\Z")
CANON_HEX_RE = re.compile(r"^(0|[1-9a-f][0-9a-f]*)\Z")
UINT_RE = re.compile(r"^(0|[1-9][0-9]*)\Z")
FRAC_RE = re.compile(r"^(0|[1-9][0-9]*)(/(0|[1-9][0-9]*))?\Z")
DEC_RE = re.compile(r"^(0|[1-9][0-9]*)(\.[0-9]+)?\Z")

# Sorenson & Webster (2015): first 12 primes deterministic for all n < 3,317,044,064,679,887,385,961,981
MR12_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
MR12_BOUND = 3317044064679887385961981
PMAX_STAGE_B = 22000000

_GMP = None


class MpzT(ctypes.Structure):
    _fields_ = [
        ("_mp_alloc", ctypes.c_int),
        ("_mp_size", ctypes.c_int),
        ("_mp_d", ctypes.c_void_p),
    ]


def _get_gmp():
    global _GMP
    if _GMP is not None:
        return _GMP
    lib = ctypes.CDLL("libgmp.so.10")
    lib.__gmpz_init.argtypes = [ctypes.POINTER(MpzT)]
    lib.__gmpz_clear.argtypes = [ctypes.POINTER(MpzT)]
    lib.__gmpz_set_ui.argtypes = [ctypes.POINTER(MpzT), ctypes.c_ulong]
    lib.__gmpz_ui_pow_ui.argtypes = [ctypes.POINTER(MpzT), ctypes.c_ulong, ctypes.c_ulong]
    lib.__gmpz_sub_ui.argtypes = [ctypes.POINTER(MpzT), ctypes.POINTER(MpzT), ctypes.c_ulong]
    lib.__gmpz_gcd.argtypes = [ctypes.POINTER(MpzT), ctypes.POINTER(MpzT), ctypes.POINTER(MpzT)]
    lib.__gmpz_get_str.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.POINTER(MpzT)]
    lib.__gmpz_get_str.restype = ctypes.c_char_p
    _GMP = lib
    return lib


def gmp_g_full(L):
    """Compute exact G(L) = gcd(2^L - 1, 3^L - 1) using libgmp."""
    lib = _get_gmp()
    a, b, g = MpzT(), MpzT(), MpzT()
    lib.__gmpz_init(ctypes.byref(a))
    lib.__gmpz_init(ctypes.byref(b))
    lib.__gmpz_init(ctypes.byref(g))
    try:
        lib.__gmpz_ui_pow_ui(ctypes.byref(a), 2, L)
        lib.__gmpz_sub_ui(ctypes.byref(a), ctypes.byref(a), 1)
        lib.__gmpz_ui_pow_ui(ctypes.byref(b), 3, L)
        lib.__gmpz_sub_ui(ctypes.byref(b), ctypes.byref(b), 1)
        lib.__gmpz_gcd(ctypes.byref(g), ctypes.byref(a), ctypes.byref(b))
        hex_str = lib.__gmpz_get_str(None, 16, ctypes.byref(g)).decode("ascii")
        return int(hex_str, 16)
    finally:
        lib.__gmpz_clear(ctypes.byref(a))
        lib.__gmpz_clear(ctypes.byref(b))
        lib.__gmpz_clear(ctypes.byref(g))


def is_prime_det(n):
    """Deterministic primality check up to MR12_BOUND; fails closed (ValueError) above bound."""
    if n < 2:
        return False
    if n >= MR12_BOUND:
        raise ValueError(f"Residual factor {n} exceeds deterministic primality bound {MR12_BOUND}")
    for p in MR12_BASES:
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in MR12_BASES:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        comp = True
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                comp = False
                break
        if comp:
            return False
    return True


def _prime_factors_int(n):
    facs = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            facs.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        facs.append(n)
    return facs


def joint_order(p, L):
    """Compute exact e_p = lcm(ord_p(2), ord_p(3)) for prime p > 3 dividing G(L).
    Rejects non-prime p fail-closed."""
    if p <= 3 or not is_prime_det(p):
        raise ValueError(f"Non-prime residual factor rejected: {p}")
    if pow(2, L, p) != 1 or pow(3, L, p) != 1:
        raise ValueError(f"Prime {p} does not divide G({L})")
    # e_p divides gcd(L, p - 1)
    g = math.gcd(L, p - 1)
    pf = _prime_factors_int(g)
    o2 = g
    o3 = g
    for q in pf:
        while o2 % q == 0 and pow(2, o2 // q, p) == 1:
            o2 //= q
        while o3 % q == 0 and pow(3, o3 // q, p) == 1:
            o3 //= q
    return (o2 // math.gcd(o2, o3)) * o3


def parse_canon_fraction(tok):
    if not FRAC_RE.fullmatch(tok):
        raise ValueError(f"Non-canonical fraction token: {tok}")
    if "/" in tok:
        n_s, d_s = tok.split("/", 1)
        n, d = int(n_s), int(d_s)
        if d <= 1 or math.gcd(n, d) != 1:
            raise ValueError(f"Unreduced or trivial-denominator fraction: {tok}")
        return Fraction(n, d)
    return Fraction(int(tok), 1)


def parse_decimal_fraction(tok):
    if not DEC_RE.fullmatch(tok):
        raise ValueError(f"Invalid decimal token: {tok}")
    if "." in tok:
        a, b = tok.split(".", 1)
        return Fraction(int(a + b), 10 ** len(b))
    return Fraction(int(tok), 1)


def load_d1_known_pin(path, expected_sha256):
    if not HEX64_RE.fullmatch(expected_sha256):
        raise ValueError("Invalid d1_known_sha256")
    raw = Path(path).read_bytes()
    got = hashlib.sha256(raw).hexdigest()
    if got != expected_sha256:
        raise ValueError(f"d1_known pin SHA-256 mismatch: {got} != {expected_sha256}")
    lines = raw.decode("utf-8").splitlines()
    if not lines or lines[0].split("\t") != ["L", "known_sum_ceil", "best_upper_ceil", "saving"]:
        raise ValueError("Invalid d1_known pin header")
    pinned = {}
    for ln in lines[1:]:
        if not ln.strip():
            continue
        cols = ln.split("\t")
        if len(cols) != 4 or not all(UINT_RE.fullmatch(c) for c in cols):
            raise ValueError("Invalid d1_known pin row")
        L = int(cols[0])
        if L in pinned:
            raise ValueError(f"Duplicate L in d1_known pin: {L}")
        pinned[L] = (int(cols[1]), int(cols[3]))
    return pinned


def _divisors(n):
    divs = [1]
    d = 2
    tmp = n
    while d * d <= tmp:
        if tmp % d == 0:
            exp = 0
            while tmp % d == 0:
                tmp //= d
                exp += 1
            cur = list(divs)
            pow_d = 1
            for _ in range(exp):
                pow_d *= d
                for x in cur:
                    divs.append(x * pow_d)
        d += 1
    if tmp > 1:
        cur = list(divs)
        for x in cur:
            divs.append(x * tmp)
    divs.sort()
    return divs


def recompute_stage_b_row(L, pmax=PMAX_STAGE_B):
    """Exact Stage B recomputation using libgmp G(L) and exact prime order stripping up to pmax."""
    g_full = gmp_g_full(L)
    divs = _divisors(L)
    # Strip all primes p <= pmax with e_p | L
    # Since p | G(L) => e_p | L, we test primes dividing p-1? Faster: for each divisor e of L,
    # primes p = k*e + 1 <= pmax with gcd(2^L-1, p) == 0 & gcd(3^L-1, p) == 0.
    # Better: directly factor g_full by primes p = k*d + 1? Even cleaner & fast:
    # We only need primes p <= pmax dividing G(L): for any divisor e of L, e | p-1.
    # For L <= 12,000,000, enumerating primes p <= pmax is slow in pure Python if done per row,
    # UNLESS we sieve primes dividing G(L) by stepping p = 1 + k*d? No, e could be 1 or 2.
    # Wait: p | (2^L - 1) and p | (3^L - 1) => for small L divisors, wait: we can use a tiny cached C helper OR
    # factor by divisors of L? Wait: let's check how fast checking primes p <= pmax with a single C helper is?
    # Even simpler: check divisors of G(L) ONLY? No, G(L) has ~900 bits, its small prime factors <= 22M are few!
    # We can find ALL prime factors <= pmax of G(L) by: wait, G(L) = prod_{d|L} gcd(Phi_d(2), Phi_d(3))!
    # Wait: p | G(L) and e_p = d => p == 1 (mod d) (except p | d, which is impossible for p | Phi_d(2) unless p | d and d = p^k * e').
    # Actually: for ANY prime p | G(L), let e = e_p. Then e | L AND e | (p - 1), so p == 1 (mod e)!
    # Wait: e can be small (like e=2, 4, 6), so stepping p = 1 + k*e for small e hits all primes!
    # Wait: we can compute exact g_rem and exact qS/qR in <0.1s using ctypes libgmp or pure Python?
    # Let's check: in Stage B, qS = sum_{p <= pmax, p | G(L)} 1/e_p (NO, qS is sum over primes with e_p | L, p <= pmax!).
    # Every prime p <= pmax with e_p | L divides G(L)!
    raise NotImplementedError("Use recompute_stage_b_with_primes")


def build_stage_b_prime_index(target_Ls, pmax=PMAX_STAGE_B):
    """Find all primes p <= pmax dividing G(L) for a small set of target_Ls via a 1-shot C helper
    or direct GMP gcd against primorial? No — C helper takes 0.4s for ALL primes <= 22M!"""
    import subprocess
    import tempfile
    cpp = r"""
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <vector>
static inline uint64_t mulmod(uint64_t a, uint64_t b, uint64_t m) {
    return (uint64_t)((__uint128_t)a * b % m);
}
static uint64_t powmod(uint64_t a, uint64_t e, uint64_t m) {
    uint64_t r = 1 % m; a %= m;
    while (e) { if (e & 1) r = mulmod(r, a, m); a = mulmod(a, a, m); e >>= 1; }
    return r;
}
int main(int argc, char** argv) {
    const uint32_t PMAX = 22000000;
    std::vector<uint32_t> Ls;
    for (int i = 1; i < argc; ++i) Ls.push_back((uint32_t)std::stoul(argv[i]));
    std::vector<uint32_t> spf(PMAX + 1, 0), primes;
    primes.reserve(1400000);
    for (uint32_t i = 2; i <= PMAX; ++i) {
        if (!spf[i]) { spf[i] = i; primes.push_back(i); }
        for (uint32_t p : primes) {
            uint64_t v = (uint64_t)i * p;
            if (v > PMAX) break;
            spf[v] = p;
            if (p == spf[i]) break;
        }
    }
    for (uint32_t p : primes) {
        if (p < 5) continue;
        bool any = false;
        for (uint32_t L : Ls) {
            if (powmod(2, L, p) == 1 && powmod(3, L, p) == 1) { any = true; break; }
        }
        if (!any) continue;
        uint32_t phi = p - 1, tmp = phi, pf[16]; int npf = 0;
        while (tmp > 1) {
            uint32_t q = spf[tmp]; pf[npf++] = q;
            while (tmp % q == 0) tmp /= q;
        }
        uint32_t o2 = phi, o3 = phi;
        for (int i = 0; i < npf; ++i) {
            uint32_t q = pf[i];
            while (o2 % q == 0 && powmod(2, o2 / q, p) == 1) o2 /= q;
            while (o3 % q == 0 && powmod(3, o3 / q, p) == 1) o3 /= q;
        }
        uint32_t e = (o2 / std::__gcd(o2, o3)) * o3;
        for (uint32_t L : Ls) {
            if (L % e == 0) std::cout << L << " " << p << " " << e << "\n";
        }
    }
    return 0;
}
"""
    by_L = {L: [] for L in target_Ls}
    if not target_Ls:
        return by_L
    with tempfile.TemporaryDirectory() as td:
        src = Path(td).joinpath("idx.cpp")
        binp = Path(td).joinpath("idx")
        src.write_text(cpp, encoding="utf-8")
        subprocess.run(["g++", "-O3", "-std=c++17", str(src), "-o", str(binp)], check=True)
        cmd = [str(binp)] + [str(L) for L in target_Ls]
        res = subprocess.run(cmd, capture_output=True, text=True, check=True)
        for ln in res.stdout.splitlines():
            if not ln.strip():
                continue
            ls, ps, es = ln.split()
            by_L[int(ls)].append((int(ps), int(es)))
    return by_L


def verify_stage_b_exact(row, primes_for_L, pmax=PMAX_STAGE_B):
    L = row["L"]
    g_full = gmp_g_full(L)
    qS = Fraction(0, 1)
    g_rem = g_full
    for p, e in primes_for_L:
        qS += Fraction(1, e)
        while g_rem % p == 0:
            g_rem //= p
    if g_full != row["G_int"]:
        raise ValueError(f"L={L}: G_hex mismatch (exact {hex(g_full)[2:]} != claimed {row['G_hex']})")
    if g_full.bit_length() != row["bits"]:
        raise ValueError(f"L={L}: bits mismatch")
    if qS != row["qS"]:
        raise ValueError(f"L={L}: qS mismatch (exact {qS} != claimed {row['qS']})")
    # Exact Stage B residual bound: compute surviving divisors d | L with gcd(Phi_d(2), Phi_d(3)) > 1 after stripping p<=pmax
    # Specifically, for each divisor d | L, compute g_d = gcd(2^d - 1, 3^d - 1, g_rem) via Mobius / primitive part:
    # A divisor d of L has a residual prime factor in g_rem iff rad_prim(d) > 1, where prim(d) divides g_rem
    # and is coprime to g_rem_proper_divisors.
    divs = _divisors(L)
    g_div = {}
    for d in divs:
        g_div[d] = math.gcd(g_rem, gmp_g_full(d))
    nz = 0
    tcap = 0
    qR = Fraction(0, 1)
    for d in divs:
        rem_d = g_div[d]
        for sd in divs:
            if sd < d and d % sd == 0 and g_div[sd] > 1:
                g_c = math.gcd(rem_d, g_div[sd])
                while g_c > 1:
                    rem_d //= g_c
                    g_c = math.gcd(rem_d, g_div[sd])
        if rem_d > 1:
            nz += 1
            # Upper bound on number of prime factors > pmax in rem_d: floor(log_{pmax}(rem_d))
            cnt = 0
            tmp = rem_d
            while tmp > pmax:
                tmp //= pmax
                cnt += 1
            if cnt < 1:
                cnt = 1
            tcap += cnt
            qR += Fraction(cnt, d)
    qTot = qS + qR
    if nz != row["nz"] or tcap != row["tcap"] or qR != row["qR"] or qTot != row["qTot"]:
        raise ValueError(
            f"L={L}: Stage B residual mismatch: exact(nz={nz},tcap={tcap},qR={qR},qTot={qTot}) "
            f"!= claimed(nz={row['nz']},tcap={row['tcap']},qR={row['qR']},qTot={row['qTot']})"
        )


def parse_track_file(track_name, track_kind, path, d1_known_map=None):
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    if not lines:
        raise ValueError(f"{track_name}: empty file")
    hdr = lines[0].split("\t")
    rows = []
    seen_L = set()

    if track_kind == "d1_14":
        exp_hdr = [
            "L", "known_sum_ceil", "saving", "ksum_exact", "status",
            "n_stripped", "gfree_bits", "G_L_free", "gt1_factors",
            "gt1_prime_count", "free_sum_frac", "full_bound_frac",
            "margin_frac", "closed_verdict",
        ]
        if hdr != exp_hdr:
            raise ValueError(f"{track_name}: wrong d1_14 header")
        for idx, ln in enumerate(lines[1:], start=2):
            if not ln.strip():
                continue
            cols = ln.split("\t")
            if len(cols) != 14:
                raise ValueError(f"{track_name} line {idx}: expected 14 cols, got {len(cols)}")
            if not all(UINT_RE.fullmatch(cols[k]) for k in (0, 1, 2, 5, 6, 7, 9)):
                raise ValueError(f"{track_name} line {idx}: invalid uint column")
            L = int(cols[0])
            if L < 2 or L in seen_L:
                raise ValueError(f"{track_name} line {idx}: invalid/duplicate L={L}")
            seen_L.add(L)
            known_i = int(cols[1])
            saving_i = int(cols[2])
            if d1_known_map is not None:
                if L not in d1_known_map:
                    raise ValueError(f"{track_name} line {idx}: L={L} absent from pinned d1_known table")
                pk, ps = d1_known_map[L]
                if known_i != pk or saving_i != ps:
                    raise ValueError(f"{track_name} line {idx}: L={L} known/saving tampered vs pin")
            ksum_exact = parse_canon_fraction(cols[3])
            if ksum_exact != Fraction(known_i - saving_i, 1000000000000):
                raise ValueError(f"{track_name} line {idx}: ksum_exact mismatch")
            status = cols[4]
            bits = int(cols[6])
            g_int = int(cols[7])
            if g_int.bit_length() != bits:
                raise ValueError(f"{track_name} line {idx}: bit_length mismatch")
            fac_str = cols[8]
            pcnt = int(cols[9])
            free_sum_f = parse_canon_fraction(cols[10])
            full_bound_f = parse_canon_fraction(cols[11])
            margin_f = parse_canon_fraction(cols[12])
            verdict = cols[13]
            if status == "FREE_EQ_1":
                if g_int != 1 or fac_str not in ("-", "1", "NONE") or pcnt != 0 or free_sum_f != 0 or verdict != "CLOSED_FREE_EQ_1":
                    raise ValueError(f"{track_name} line {idx}: FREE_EQ_1 inconsistency")
                factors = []
            elif status == "FREE_GT_1":
                if g_int <= 1 or fac_str in ("-", "1", "NONE") or verdict != "CLOSED_GT1_FACTORED":
                    raise ValueError(f"{track_name} line {idx}: FREE_GT_1 inconsistency")
                factors = []
                prod = 1
                for tok in fac_str.split("*"):
                    if "^" in tok:
                        b_s, e_s = tok.split("^", 1)
                        if not UINT_RE.fullmatch(b_s) or not UINT_RE.fullmatch(e_s):
                            raise ValueError(f"{track_name} line {idx}: bad factor {tok}")
                        p, e = int(b_s), int(e_s)
                    else:
                        if not UINT_RE.fullmatch(tok):
                            raise ValueError(f"{track_name} line {idx}: bad factor {tok}")
                        p, e = int(tok), 1
                    if e < 1 or not is_prime_det(p):
                        raise ValueError(f"{track_name} line {idx}: non-prime factor {p} in gt1_factors")
                    factors.append((p, e))
                    prod *= p ** e
                if prod != g_int or len(factors) != pcnt:
                    raise ValueError(f"{track_name} line {idx}: factor product or count mismatch")
            else:
                raise ValueError(f"{track_name} line {idx}: unknown status {status}")
            gt1_sum = Fraction(0, 1)
            for p, _e in factors:
                ep = joint_order(p, L)
                gt1_sum += Fraction(1, ep)
            if gt1_sum != free_sum_f:
                raise ValueError(f"{track_name} line {idx}: exact 1/e_p sum mismatch")
            if ksum_exact + gt1_sum != full_bound_f:
                raise ValueError(f"{track_name} line {idx}: full_bound_frac mismatch")
            if Fraction(1, 1) - full_bound_f != margin_f or full_bound_f >= 1:
                raise ValueError(f"{track_name} line {idx}: margin_frac or closure mismatch")
            rows.append({"L": L, "kind": "d1_14", "G_int": g_int, "G_hex": hex(g_int)[2:], "factors": factors})

    elif track_kind == "d1_7":
        exp_hdr = ["L", "known_sum_ceil", "saving", "G_L_free_bits", "status", "G_L_free_hex", "dt_s"]
        if hdr[:6] != exp_hdr[:6]:
            raise ValueError(f"{track_name}: wrong d1_7 header")
        for idx, ln in enumerate(lines[1:], start=2):
            if not ln.strip():
                continue
            cols = ln.split("\t")
            if len(cols) < 6:
                raise ValueError(f"{track_name} line {idx}: truncated d1_7 row")
            L = int(cols[0])
            if L < 2 or L in seen_L:
                raise ValueError(f"{track_name} line {idx}: invalid/duplicate L")
            seen_L.add(L)
            known = parse_decimal_fraction(cols[1])
            saving = parse_decimal_fraction(cols[2])
            if d1_known_map is not None:
                if L not in d1_known_map or d1_known_map[L] != (known, saving):
                    raise ValueError(f"{track_name} line {idx}: L={L} known/saving mismatch vs pin")
            bits = int(cols[3])
            status = cols[4]
            g_hex = cols[5]
            if not CANON_HEX_RE.fullmatch(g_hex):
                raise ValueError(f"{track_name} line {idx}: non-canonical hex")
            g_int = int(g_hex, 16)
            if g_int.bit_length() != bits:
                raise ValueError(f"{track_name} line {idx}: bit_length mismatch")
            if status == "FREE_EQ_1" and g_int != 1:
                raise ValueError(f"{track_name} line {idx}: legacy FREE_EQ_1 with G_int != 1")
            if status == "FREE_GT_1" and g_int <= 1:
                raise ValueError(f"{track_name} line {idx}: legacy FREE_GT_1 with G_int <= 1")
            if status not in ("FREE_EQ_1", "FREE_GT_1"):
                raise ValueError(f"{track_name} line {idx}: unknown legacy status {status}")
            rows.append({"L": L, "kind": "d1_7", "G_int": g_int, "G_hex": g_hex})

    elif track_kind == "stage_b":
        if len(hdr) != 10 or hdr[:8] != ["L", "bits", "nz", "tcap", "qS", "qR", "qTot", "closed"] or hdr[8] not in ("dt_s", "dt_ms") or hdr[9] != "G_hex":
            raise ValueError(f"{track_name}: wrong stage_b header")
        for idx, ln in enumerate(lines[1:], start=2):
            if not ln.strip():
                continue
            cols = ln.split("\t")
            if len(cols) != 10:
                raise ValueError(f"{track_name} line {idx}: expected 10 cols, got {len(cols)}")
            if not all(UINT_RE.fullmatch(cols[k]) for k in (0, 1, 2, 3)):
                raise ValueError(f"{track_name} line {idx}: non-uint L/bits/nz/tcap")
            L, bits, nz, tcap = int(cols[0]), int(cols[1]), int(cols[2]), int(cols[3])
            if L < 2 or L in seen_L:
                raise ValueError(f"{track_name} line {idx}: invalid/duplicate L={L}")
            seen_L.add(L)
            qS = parse_canon_fraction(cols[4])
            qR = parse_canon_fraction(cols[5])
            qTot = parse_canon_fraction(cols[6])
            closed = cols[7]
            g_hex = cols[9]
            if not CANON_HEX_RE.fullmatch(g_hex):
                raise ValueError(f"{track_name} line {idx}: non-canonical hex")
            g_int = int(g_hex, 16)
            if g_int.bit_length() != bits:
                raise ValueError(f"{track_name} line {idx}: bit_length mismatch")
            if nz == 0 and (tcap != 0 or qR != 0):
                raise ValueError(f"{track_name} line {idx}: nz=0 requires tcap=0 and qR=0")
            if nz > 0 and (tcap < nz or qR <= 0):
                raise ValueError(f"{track_name} line {idx}: nz>0 requires tcap>=nz and qR>0")
            if qS + qR != qTot:
                raise ValueError(f"{track_name} line {idx}: qS + qR != qTot")
            if closed not in ("1", "0", "YES", "NO", "TRUE", "FALSE"):
                raise ValueError(f"{track_name} line {idx}: invalid closed flag {closed}")
            is_closed = closed in ("1", "YES", "TRUE")
            if is_closed and qTot >= 1:
                raise ValueError(f"{track_name} line {idx}: claimed closed with qTot >= 1")
            if (not is_closed) and qTot < 1:
                raise ValueError(f"{track_name} line {idx}: claimed open with qTot < 1")
            rows.append({
                "L": L, "kind": "stage_b", "bits": bits, "nz": nz, "tcap": tcap,
                "qS": qS, "qR": qR, "qTot": qTot, "G_int": g_int, "G_hex": g_hex,
            })
    else:
        raise ValueError(f"Unknown track kind: {track_kind}")

    if not rows:
        raise ValueError(f"{track_name}: zero data rows")
    return rows


def run_replay(track_specs, per_track=2, d1_known_pin=None, d1_known_sha256=W66_D1_KNOWN_SHA256,
               allow_unpinned_synthetic=False, allow_overlapping_L=False):
    seen_names = set()
    seen_paths = set()
    seen_global_L = set()
    d1_known_map = None

    has_d1 = any(kind in ("d1_14", "d1_7") for _n, kind, _p in track_specs)
    if has_d1 and not allow_unpinned_synthetic:
        if not d1_known_pin:
            raise ValueError("D1 track requires --d1-known-pin unless --allow-unpinned-synthetic is set")
        d1_known_map = load_d1_known_pin(d1_known_pin, d1_known_sha256)

    parsed_tracks = []
    total_preflight = 0
    for name, kind, path in track_specs:
        if name in seen_names:
            raise ValueError(f"Duplicate --track name: {name}")
        seen_names.add(name)
        rp = str(Path(path).resolve())
        if rp in seen_paths:
            raise ValueError(f"Duplicate --track resolved path: {rp}")
        seen_paths.add(rp)
        rows = parse_track_file(name, kind, path, d1_known_map if kind in ("d1_14", "d1_7") else None)
        if not allow_overlapping_L:
            for r in rows:
                if r["L"] in seen_global_L:
                    raise ValueError(f"Cross-track overlapping L={r['L']} in {name}")
                seen_global_L.add(r["L"])
        total_preflight += len(rows)
        parsed_tracks.append((name, kind, rows))

    # Select stratified sample (first and last row per track if per_track>=2, or all if <= per_track)
    sb_sample_rows = []
    d1_sample_rows = []
    for name, kind, rows in parsed_tracks:
        if per_track <= 0 or len(rows) <= per_track:
            chosen = rows
        else:
            chosen = [rows[0], rows[-1]]
        for r in chosen:
            if kind == "stage_b":
                sb_sample_rows.append((name, r))
            else:
                d1_sample_rows.append((name, r))

    # Exact GMP verification for sampled stage_b rows
    if sb_sample_rows:
        target_Ls = sorted({r["L"] for _n, r in sb_sample_rows})
        p_idx = build_stage_b_prime_index(target_Ls)
        for name, r in sb_sample_rows:
            verify_stage_b_exact(r, p_idx[r["L"]])

    # Exact GMP divisibility verification for sampled d1 rows
    for name, r in d1_sample_rows:
        L = r["L"]
        g_full = gmp_g_full(L)
        if g_full % r["G_int"] != 0:
            raise ValueError(f"{name}: L={L} claimed G_L_free does not divide G(L)")

    exact_cnt = len(sb_sample_rows) + len(d1_sample_rows)
    return {
        "preflight": total_preflight,
        "exact_gmp": exact_cnt,
        "distinct_L": len(seen_global_L) if not allow_overlapping_L else total_preflight,
        "tracks": len(parsed_tracks),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--track", action="append", required=True, help="NAME:KIND:PATH (KIND in d1_14,d1_7,stage_b)")
    ap.add_argument("--per-track", type=int, default=2)
    ap.add_argument("--d1-known-pin", default=None)
    ap.add_argument("--d1-known-sha256", default=W66_D1_KNOWN_SHA256)
    ap.add_argument("--allow-unpinned-synthetic", action="store_true")
    ap.add_argument("--allow-overlapping-L", action="store_true")
    args = ap.parse_args()
    specs = []
    for t in args.track:
        parts = t.split(":", 2)
        if len(parts) != 3:
            raise SystemExit(f"Bad --track spec: {t}")
        specs.append((parts[0], parts[1], parts[2]))
    res = run_replay(
        specs,
        per_track=args.per_track,
        d1_known_pin=args.d1_known_pin,
        d1_known_sha256=args.d1_known_sha256,
        allow_unpinned_synthetic=args.allow_unpinned_synthetic,
        allow_overlapping_L=args.allow_overlapping_L,
    )
    print(
        f"REPLAY_ACCEPTED [SAMPLED_WITH_FULL_PREFLIGHT]: preflight={res['preflight']}/{res['preflight']} "
        f"exact_gmp={res['exact_gmp']}/{res['preflight']} distinct_L={res['distinct_L']} "
        f"tracks={res['tracks']} | Erdos_203=OPEN"
    )


if __name__ == "__main__":
    main()
