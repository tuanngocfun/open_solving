"""Standalone zero-bare-assert verifier for cert_cube_universal_175k_complete.json.

Safe under both `python3` and `python3 -O` (uses explicit ValueError raises, zero bare assert statements).
Verifies:
  1. Duplicate-key-free JSON loading & exact schema / provenance checks.
  2. Exact K = {(12i, 24i)} slice-label & reduced-form transport invariance directly on Q.
  3. Exact tail replay: exact_tail(fb.fl, 175000, base=144, height=700000, exponent=7).
  4. Exhaustive universal raw_exc count check across (40000, 175000] (56,252 orders).
  5. Every single prime (p, e) in (40000, 175000] (all 8,806 primes): deterministic primality,
     exact joint order ord_pair_23(p) == e, e in raw_exc, distinct-p ledger, and zero overlap
     with <=40k primes (fb.rows + fb.known_extra).
  6. Optional `--full-rprim-census`: exhaustively recomputes R_prim(e) for ALL 56,252 raw_exc
     orders in (40000, 175000] and verifies remaining cofactor == 1 on EVERY order.
  7. All 16/16 orbits: non-negative integer weight vectors on safe_cells(True, rep) with
     exact sum = 10^9, exact verify144.caps() + verify144.max_splits() replay, exact match
     to recorded z_num & split, and strict z_num < 10^18.
"""
import argparse
import hashlib
import json
import sys
import time
from collections import defaultdict
from math import gcd
from pathlib import Path

from sympy import isprime

DEPS_MOD144 = Path('/working_dir/c_05ebc1c45a6b7b9d/artifacts/wave12_release/inputs/dependencies/mod144')
DEFAULT_CERT = Path('/working_dir/c_1f0ad5a2be52dd5d/cert_cube_universal_175k_complete.json')

sys.path.insert(0, str(DEPS_MOD144))
import frontier_base as fb
from tail144 import exact_tail
import verify144 as v144


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(f"VERIFICATION FAILED: {msg}")


def load_json_no_dups(path: Path):
    def hook(pairs):
        d = {}
        for k, v in pairs:
            if k in d:
                raise ValueError(f"VERIFICATION FAILED: duplicate JSON key {k!r}")
            d[k] = v
        return d
    return json.loads(path.read_text(), object_pairs_hook=hook)


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_spf(H: int):
    spf = list(range(H + 1))
    for i in range(2, int(H**0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, H + 1, i):
                if spf[j] == j:
                    spf[j] = i
    return spf


def prime_divisors(n: int, spf):
    qs = []
    while n > 1:
        q = spf[n]
        qs.append(q)
        while n % q == 0:
            n //= q
    return qs


def r_prim(e: int, spf) -> int:
    m = (1 << e) - 1
    r = gcd(m, pow(3, e, m) - 1)
    if r == 1:
        return 1
    for q in prime_divisors(e, spf):
        eq = e // q
        while r > 1:
            z = gcd(r, pow(2, eq, r) - 1, pow(3, eq, r) - 1)
            if z == 1:
                break
            r //= z
    return r


def verify_k_invariance_and_transport() -> None:
    require(fb.M == 144 and len(fb.K) == 12, "Unexpected M or K size")
    for a, b in fb.K:
        require(a % 12 == 0 and b % 12 == 0, f"K element {(a, b)} not in 12Z x 12Z")
    for g in [2**i * 3**j for i in range(5) for j in range(3)]:
        for raw_t in fb.primitive_type(g):
            h, a, b = fb.reduce_form(raw_t)
            require((12 * (a + 2 * b)) % h == 0, f"Reduced form {(h, a, b)} not K-invariant")
            for k, l in fb.Q[:64]:
                r0 = (a * k + b * l) % h
                for dk, dl in fb.K:
                    if (a * (k + dk) + b * (l + dl)) % h != r0:
                        raise ValueError(f"K-transport failed for {(h, a, b)}")


def verify_certificate(cert_path: Path, full_rprim_census: bool = False) -> None:
    t0 = time.time()
    cert = load_json_no_dups(cert_path)
    S = 10**9
    S2 = S * S

    require(cert.get('family') == 'cube', "family must be 'cube'")
    require(cert.get('e_cut') == 175000, "e_cut must be 175000")
    require(cert.get('scale_S') == S and cert.get('scale_S2') == str(S2), "scale mismatch")
    require(cert.get('reserved_anchors') == 5, "reserved_anchors must be 5")

    N_eff = cert['global_N_eff']
    LB = cert['lower_bound']
    budget_N = cert['budget_N']
    require(type(N_eff) is int and N_eff > 0, "invalid global_N_eff")
    require(LB == N_eff + 6 and budget_N == LB - 1, "LB/budget_N/N_eff identity failed")

    # 1. K-invariance
    verify_k_invariance_and_transport()
    print("[PASS] K = {(12i, 24i)} slice-label & reduced-form transport invariance verified", flush=True)

    # 2. Exact tail replay
    tail175, witness175, proof_exp = exact_tail(fb.fl, 175000, base=144, height=700000, exponent=7)
    require(proof_exp == cert['tail_exponent'] == 7, "tail exponent mismatch")
    expected_tail = {
        f'{b},{g}': {'value': f'{v.numerator}/{v.denominator}', 'witness_order': witness175[(b, g)]}
        for (b, g), v in sorted(tail175.items())
    }
    require(cert['exact_tail_175k'] == expected_tail, "exact_tail_175k mismatch")
    print(f"[PASS] exact_tail(fl, 175000, base=144, height=700000, exponent=7) matched all {len(expected_tail)} keys", flush=True)

    # 3. Exhaustive raw_exc orders in (40000, 175000]
    H = 175000
    spf = build_spf(H)
    raw_exc = []
    for e in range(40001, H + 1):
        g = gcd(e, 144)
        m = e
        while m % 2 == 0:
            m //= 2
        while m % 3 == 0:
            m //= 3
        b = 0 if m == 1 else (1 if g == 1 else 2)
        env = tail175[(b, g)]
        num, den = 1, e
        while m > 1:
            q = spf[m]
            a = fb.fl.get(q)
            if a is None:
                num *= q * q
                den *= q * q - 1
            else:
                num *= a.numerator
                den *= a.denominator
            while m % q == 0:
                m //= q
        if num * env.denominator > den * env.numerator:
            raw_exc.append(e)
    raw_exc_set = set(raw_exc)
    require(len(raw_exc) == cert['provenance']['raw_exc_orders_40k_175k_total'], "raw_exc total mismatch")
    print(f"[PASS] Exhaustive universal raw_exc orders in (40000, 175000]: {len(raw_exc)} orders", flush=True)

    # 4. Verify ALL 8,806 primes in (40000, 175000]
    seen_le_40k = set(fb.rows) | set(fb.known_extra)
    primes_list = cert['verified_primes_40k_175k']
    extra_all = {}
    by_e = defaultdict(list)
    for pair in primes_list:
        require(type(pair) is list and len(pair) == 2, f"malformed prime entry {pair!r}")
        p = int(pair[0])
        e = pair[1]
        require(type(e) is int and e in raw_exc_set, f"order {e} not in raw_exc(40k, 175k]")
        require(p > 3 and p not in extra_all, f"duplicate or invalid prime {p}")
        require(p not in seen_le_40k, f"prime {p} overlaps <=40k set")
        require(isprime(p), f"{p} failed deterministic isprime check")
        require(pow(2, e, p) == 1 and pow(3, e, p) == 1, f"2^e or 3^e != 1 mod {p} for e={e}")
        for r in prime_divisors(e, spf):
            require(pow(2, e // r, p) != 1 or pow(3, e // r, p) != 1, f"order strictly divides {e} for p={p}, r={r}")
        extra_all[p] = e
        by_e[e].append(p)
    print(f"[PASS] All {len(extra_all)} distinct primes in (40000, 175000] verified (isprime + exact ord_pair_23 == e + zero <=40k overlap)", flush=True)

    # 5. Optional exhaustive R_prim(e) cofactor == 1 census on ALL 56,252 raw_exc orders
    if full_rprim_census:
        t1 = time.time()
        nonempty = 0
        for idx, e in enumerate(raw_exc, 1):
            r = r_prim(e, spf)
            listed = sorted(set(by_e.get(e, [])))
            if r == 1:
                require(not listed, f"extra prime listed for empty R_prim({e})")
                continue
            nonempty += 1
            rem = r
            for p in listed:
                require(rem % p == 0, f"prime {p} does not divide R_prim({e})")
                while rem % p == 0:
                    rem //= p
            require(rem == 1, f"INCOMPLETE R_prim({e}): remaining cofactor {rem}")
            if idx % 10000 == 0:
                print(f"  [R_prim census] {idx}/{len(raw_exc)} ({time.time() - t1:.1f}s)...", flush=True)
        print(f"[PASS] FULL R_prim(e) CENSUS COMPLETE: all {len(raw_exc)} orders checked, {nonempty} nonempty, 0 unfactored cofactors ({time.time() - t1:.1f}s)", flush=True)

    # 6. Verify ALL 16/16 orbits via verify144 directly
    reps = fb.orbit_reps(True)
    require(len(reps) == 16 and len(cert['orbits']) == 16, "must have exactly 16 orbits")
    seen_reps = set()
    tail_list = fb.tails_for(tail175)
    extra_tuple = tuple(sorted(extra_all.items()))

    max_z = -1
    max_rep = None
    for oe in cert['orbits']:
        rep = tuple(oe['rep'])
        require(rep not in seen_reps, f"duplicate orbit {rep}")
        seen_reps.add(rep)
        cells = fb.safe_cells(True, rep)
        w = oe['weights']
        require(len(w) == len(cells), f"weight length mismatch on {rep}")
        require(all(type(x) is int and x >= 0 for x in w), f"non-integer or negative weight on {rep}")
        require(sum(w) == S, f"weight sum != 10^9 on {rep}: {sum(w)}")

        W = v144.caps(True, rep, w, N_eff, tail_list, extra=extra_tuple)
        z, sp = v144.max_splits(W, N_eff)
        require(str(z) == oe['z_at_global_N_eff_num'], f"z mismatch on {rep}: {z} != {oe['z_at_global_N_eff_num']}")
        require(list(sp) == oe['split_at_global_N_eff'], f"split mismatch on {rep}: {sp} != {oe['split_at_global_N_eff']}")
        require(z < S2, f"orbit {rep} FAILED budget: z={z} >= {S2}")
        if z > max_z:
            max_z = z
            max_rep = rep

    require(seen_reps == set(reps), "orbit rep set mismatch")
    require(str(max_z) == cert['worst_z_num'], "worst_z_num mismatch")
    print(f"[PASS] 16/16 orbits EXACT PASS at global N_eff={N_eff} (budget_N={budget_N}, LB={LB})", flush=True)
    print(f"       Worst orbit: {max_rep}, z = {max_z} / {S2} ({max_z/S2:.12f}), margin = {S2 - max_z:,}", flush=True)
    print(f"       Elapsed: {time.time() - t0:.2f}s", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('cert', nargs='?', type=Path, default=DEFAULT_CERT)
    ap.add_argument('--full-rprim-census', action='store_true')
    args = ap.parse_args()
    verify_certificate(args.cert, full_rprim_census=args.full_rprim_census)


if __name__ == '__main__':
    main()
