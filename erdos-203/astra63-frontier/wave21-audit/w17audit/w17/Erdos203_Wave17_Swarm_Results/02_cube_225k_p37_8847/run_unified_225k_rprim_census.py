"""Independent unified verifier for cert_cube_universal_225k_complete.json.

Performs every exact check (zero bare asserts, zero floats in verification):
  1. K-invariance & reduced-form transport invariance.
  2. Provenance SHA-256 verification against cert_cube_universal_200k_complete.json and new_primes_225k.json.
  3. Exact tail replay: exact_tail(fb.fl, 225000, base=144, height=900000, exponent=7).
  4. Exhaustive universal raw_exc enumeration in (40000, 225000] (all 83,268 orders).
  5. Deterministic isprime + exact ord_pair_23(p) == e + zero <=40k overlap + zero duplicates
     on ALL 12,546 distinct primes in (40000, 225000].
  6. Parallel exact R_prim(e) cofactor == 1 check on all 12,568 delta orders (default)
     or all 83,268 orders (with --full).
  7. Exact 16/16-orbit verification via verify144 directly at global_N_eff (8686 -> LB=8692).
"""
import argparse
import hashlib
import json
import os
import sys
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from math import gcd
from pathlib import Path

from sympy import isprime

OUT_DIR = Path('/working_dir/c_04ec401066163256')
DEPS_MOD144 = Path('/working_dir/c_05ebc1c45a6b7b9d/artifacts/wave12_release/inputs/dependencies/mod144')
CERT_200K = Path('/working_dir/c_f1747e554a7d588a/wave16_pkg/02_cube_200k_8464/cert_cube_universal_200k_complete.json')
NEW_225K = OUT_DIR / 'new_primes_225k.json'
CERT_PATH = OUT_DIR / 'cert_cube_universal_225k_complete.json'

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


def raw_exc_range(lo: int, hi: int, tail_map, spf):
    out = []
    for e in range(lo + 1, hi + 1):
        g = gcd(e, 144)
        m = e
        while m % 2 == 0:
            m //= 2
        while m % 3 == 0:
            m //= 3
        b = 0 if m == 1 else (1 if g == 1 else 2)
        env = tail_map[(b, g)]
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
            out.append(e)
    return out


def check_rprim_chunk(args):
    orders_with_primes, H = args
    spf = build_spf(H)
    nonempty = 0
    for e, listed in orders_with_primes:
        r = r_prim(e, spf)
        if r == 1:
            if listed:
                raise ValueError(f"VERIFICATION FAILED: extra prime listed for empty R_prim({e})")
            continue
        nonempty += 1
        rem = r
        for p in listed:
            if rem % p != 0:
                raise ValueError(f"VERIFICATION FAILED: prime {p} does not divide R_prim({e})")
            while rem % p == 0:
                rem //= p
        if rem != 1:
            raise ValueError(f"VERIFICATION FAILED: INCOMPLETE R_prim({e}): remaining cofactor {rem}")
    return len(orders_with_primes), nonempty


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


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--full', action='store_true', help='Re-check all 83,268 raw_exc orders instead of just the 12,568 delta orders.')
    args = parser.parse_args()

    t0 = time.time()
    cert_sha = sha256_file(CERT_PATH)
    new_sha = sha256_file(NEW_225K)
    cert200_sha = sha256_file(CERT_200K)
    print(f"Cert 225k SHA-256: {cert_sha}", flush=True)
    cert = load_json_no_dups(CERT_PATH)
    S = 10**9
    S2 = S * S

    require(cert.get('family') == 'cube', "family must be 'cube'")
    require(cert.get('e_cut') == 225000, "e_cut must be 225000")
    require(cert.get('tail_base') == 144 and cert.get('tail_height') == 900000, "tail_base/tail_height mismatch")
    require(cert.get('scale_S') == S and cert.get('scale_S2') == str(S2), "scale mismatch")
    require(cert.get('reserved_anchors') == 5, "reserved_anchors must be 5")
    require(cert['provenance']['cert_200k_sha256'] == cert200_sha, "cert_200k_sha256 mismatch")
    require(cert['provenance']['new_primes_225k_sha256'] == new_sha, "new_primes_225k_sha256 mismatch")
    require(cert['provenance']['unfactored_composites_40k_225k'] == 0, "unfactored_composites must be 0")
    print("[PASS] Schema & provenance SHA-256 checks verified", flush=True)

    N_eff = cert['global_N_eff']
    LB = cert['lower_bound']
    budget_N = cert['budget_N']
    require(type(N_eff) is int and N_eff > 0, "invalid global_N_eff")
    require(LB == N_eff + 6 and budget_N == LB - 1, "LB/budget_N/N_eff identity failed")

    # 1. K-invariance
    verify_k_invariance_and_transport()
    print("[PASS] K = {(12i, 24i)} slice-label & reduced-form transport invariance verified", flush=True)

    # 2. Exact tail replay
    tail200, _, _ = exact_tail(fb.fl, 200000, base=144, height=800000, exponent=7)
    tail225, witness225, proof_exp = exact_tail(fb.fl, 225000, base=144, height=900000, exponent=7)
    require(proof_exp == cert['tail_exponent'] == 7, "tail exponent mismatch")
    expected_tail = {
        f'{b},{g}': {'value': f'{v.numerator}/{v.denominator}', 'witness_order': witness225[(b, g)]}
        for (b, g), v in sorted(tail225.items())
    }
    require(cert['exact_tail_225k'] == expected_tail, "exact_tail_225k mismatch")
    print(f"[PASS] exact_tail(fl, 225000, base=144, height=900000, exponent=7) matched all {len(expected_tail)} keys", flush=True)

    # 3. Exhaustive raw_exc orders in (40000, 225000]
    H = 225000
    spf = build_spf(H)
    raw_exc_200 = set(raw_exc_range(40000, 200000, tail200, spf))
    raw_exc = raw_exc_range(40000, H, tail225, spf)
    raw_exc_set = set(raw_exc)
    delta_orders = sorted(raw_exc_set - raw_exc_200)
    require(len(raw_exc_200) == 70700, f"expected 70700 200k orders, got {len(raw_exc_200)}")
    require(len(raw_exc) == cert['provenance']['raw_exc_orders_40k_225k_total'], "raw_exc total mismatch")
    print(f"[PASS] Exhaustive universal raw_exc(40k, 225k]: {len(raw_exc)} total ({len(raw_exc_200)} from 200k + {len(delta_orders)} delta)", flush=True)

    # 4. Verify ALL primes in (40000, 225000]
    seen_le_40k = set(fb.rows) | set(fb.known_extra)
    primes_list = cert['verified_primes_40k_225k']
    extra_all = {}
    by_e = defaultdict(list)
    for pair in primes_list:
        require(type(pair) is list and len(pair) == 2, f"malformed prime entry {pair!r}")
        p = int(pair[0])
        e = pair[1]
        require(type(e) is int and e in raw_exc_set, f"order {e} not in raw_exc(40k, 225k]")
        require(p > 3 and p not in extra_all, f"duplicate or invalid prime {p}")
        require(p not in seen_le_40k, f"prime {p} overlaps <=40k set")
        require(isprime(p), f"{p} failed deterministic isprime check")
        require(pow(2, e, p) == 1 and pow(3, e, p) == 1, f"2^e or 3^e != 1 mod {p} for e={e}")
        for r in prime_divisors(e, spf):
            require(pow(2, e // r, p) != 1 or pow(3, e // r, p) != 1, f"order strictly divides {e} for p={p}, r={r}")
        extra_all[p] = e
        by_e[e].append(p)
    require(len(extra_all) == cert['provenance']['total_verified_primes_40k_225k'], "prime count mismatch")
    print(f"[PASS] All {len(extra_all)} distinct primes in (40000, 225000] verified (isprime + exact ord_pair_23 == e + zero <=40k overlap)", flush=True)

    # 5. Parallel exact R_prim(e) cofactor == 1 check
    t1 = time.time()
    target_orders = raw_exc if args.full else delta_orders
    work = [(e, sorted(set(by_e.get(e, [])))) for e in target_orders]
    n_workers = max(1, os.cpu_count() or 2)
    chunks = [(work[i::n_workers], H) for i in range(n_workers)]
    total_checked = 0
    total_nonempty = 0
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for checked, nonempty in ex.map(check_rprim_chunk, chunks):
            total_checked += checked
            total_nonempty += nonempty
    require(total_checked == len(target_orders), "checked count mismatch")
    scope_label = "FULL" if args.full else "DELTA (beyond verified 200k)"
    print(f"[PASS] {scope_label} R_prim(e) CENSUS: {total_checked} orders checked, {total_nonempty} nonempty, 0 missing, 0 unfactored ({time.time() - t1:.2f}s)", flush=True)

    # 6. Verify ALL 16/16 orbits via verify144 directly
    reps = fb.orbit_reps(True)
    require(len(reps) == 16 and len(cert['orbits']) == 16, "must have exactly 16 orbits")
    seen_reps = set()
    tail_list = fb.tails_for(tail225)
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
    require(list(max_rep) == cert['worst_orbit'], "worst_orbit mismatch")
    print(f"[PASS] 16/16 orbits EXACT PASS at global N_eff={N_eff} (budget_N={budget_N}, LB={LB})", flush=True)
    print(f"       Worst orbit: {list(max_rep)}, z = {max_z} / {S2}, margin = {S2 - max_z:,}", flush=True)
    print(f"       Total Verification Elapsed: {time.time() - t0:.2f}s", flush=True)


if __name__ == '__main__':
    main()
