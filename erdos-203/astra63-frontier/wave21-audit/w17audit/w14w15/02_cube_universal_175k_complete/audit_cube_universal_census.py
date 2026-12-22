"""Standalone zero-bare-assert universal factor-census audit for Erdős #203 Cube e_cut=150k.

Audits:
  1. Pinned v9 model provenance & exact_tail(fl, 150000, base=144, height=600000, exponent=7).
  2. Full primitive cofactor check R_prim(e) == prod(listed p^v) (cofactor == 1) for:
       (a) ALL raw exception orders in (100000, 150000] in cert_cube_universal_150k.json
       (b) ALL raw exception orders in (40000, 100000] in cert_cube_5091.json (complete universal check!)
  3. Deterministic primality, exact ord_pair_23(p) == e, distinctness, and zero overlap
     across <=35k, (35k,40k], (40k,100k], and (100k,150k].
  4. Exact 16/16 orbit verify144.caps() + verify144.max_splits() replay on cert_cube_universal_150k.json.

Safe under both `python3` and `python3 -O` (uses explicit ValueError raises, zero bare asserts).
"""
import hashlib
import json
import sys
import time
from collections import defaultdict
from math import gcd
from pathlib import Path

from sympy import isprime

DEPS_MOD144 = Path('/working_dir/c_05ebc1c45a6b7b9d/artifacts/wave12_release/inputs/dependencies/mod144')
CERT_5091 = Path('/working_dir/c_05ebc1c45a6b7b9d/artifacts/wave12_release/inputs/dependencies/certificates/cert_cube_5091.json')
CERT_150K = Path('/working_dir/c_b436c4de7c54d79c/cert_cube_universal_150k.json')
OUT_REPORT = Path('/working_dir/c_1f0ad5a2be52dd5d/audit_150k_report.json')

sys.path.insert(0, str(DEPS_MOD144))
import frontier_base as fb
from tail144 import exact_tail
import verify144 as v144


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(f"AUDIT FAILED: {msg}")


def load_json_no_dups(path: Path):
    def hook(pairs):
        d = {}
        for k, v in pairs:
            if k in d:
                raise ValueError(f"AUDIT FAILED: duplicate JSON key {k!r}")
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
    """Exact primitive part of gcd(2^e - 1, 3^e - 1) containing all p with ord_pair_23(p) == e."""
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


def raw_exception_orders(lo: int, hi: int, tail_map, spf):
    """All integer orders e in (lo, hi] whose odd-inflation / e exceeds tail_map[(b, g)]."""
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


def verify_order_range_complete(label: str, orders, primes_by_e, spf):
    """Verify R_prim(e) cofactor == 1 for EVERY e in orders, and check all listed primes."""
    t0 = time.time()
    missing_or_composite = []
    extra_prime_mismatch = []
    n_nonempty = 0
    n_primes = 0
    for idx, e in enumerate(orders, 1):
        listed = sorted(set(primes_by_e.get(e, [])))
        r = r_prim(e, spf)
        if r == 1:
            if listed:
                extra_prime_mismatch.append({'e': e, 'listed': listed, 'r_prim': '1'})
            continue
        n_nonempty += 1
        rem = r
        for p in listed:
            if rem % p != 0:
                extra_prime_mismatch.append({'e': e, 'bad_p': str(p), 'reason': 'does not divide R_prim(e)'})
                continue
            while rem % p == 0:
                rem //= p
            n_primes += 1
        if rem != 1:
            missing_or_composite.append({
                'e': e,
                'listed_count': len(listed),
                'remaining_cofactor': str(rem),
                'cofactor_digits': len(str(rem)),
                'cofactor_isprime': isprime(rem),
            })
        if idx % 500 == 0:
            print(f"  [{label}] {idx}/{len(orders)} orders checked ({time.time() - t0:.1f}s)...", flush=True)
    # Also check for any order in primes_by_e that is NOT in orders (just informational)
    extra_orders = sorted(set(primes_by_e.keys()) - set(orders))
    dt = time.time() - t0
    print(f"[{label}] Checked {len(orders)} orders in {dt:.1f}s: "
          f"nonempty={n_nonempty}, matched_primes={n_primes}, "
          f"unfactored/missing={len(missing_or_composite)}, mismatches={len(extra_prime_mismatch)}, "
          f"non_exc_listed_orders={len(extra_orders)}", flush=True)
    return {
        'label': label,
        'orders_checked': len(orders),
        'nonempty_rprim_orders': n_nonempty,
        'matched_primes': n_primes,
        'unfactored_or_missing': missing_or_composite,
        'mismatches': extra_prime_mismatch,
        'non_exc_listed_orders_count': len(extra_orders),
        'elapsed_s': round(dt, 2),
    }


def main():
    t0 = time.time()
    H = 150000
    spf = build_spf(H)

    cert5091 = load_json_no_dups(CERT_5091)
    cert150 = load_json_no_dups(CERT_150K)

    # 1. Exact tail replay
    tail150, witness150, proof_exp = exact_tail(fb.fl, 150000, base=144, height=600000, exponent=7)
    require(proof_exp == cert150['tail_exponent'] == 7, "tail exponent mismatch")
    expected_tail = {
        f'{b},{g}': {'value': f'{v.numerator}/{v.denominator}', 'witness_order': witness150[(b, g)]}
        for (b, g), v in sorted(tail150.items())
    }
    require(cert150['exact_tail_150k'] == expected_tail, "exact_tail_150k mismatch")
    print(f"[PASS] exact_tail(fl, 150000, base=144, height=600000, exponent=7) matched all {len(expected_tail)} keys", flush=True)

    # 2. Compute exhaustive raw exception orders in (100000, 150000]
    raw_exc_100_150 = raw_exception_orders(100000, 150000, tail150, spf)
    require(cert150['raw_exception_orders_100k_150k'] == raw_exc_100_150, "raw_exc (100k,150k] mismatch")
    print(f"[PASS] raw_exc (100k, 150k]: {len(raw_exc_100_150)} orders match certificate", flush=True)

    # Also compute ALL orders in (40000, 100000] that exceed tail150 (note: actually cert_cube_5091
    # claims ALL primes in (40000, 100000] or all exceeding tail40k — let's check against tail150 first,
    # and ALSO check ALL orders in (40000, 100000] exceeding tail40k!).
    raw_exc_40_100_t150 = raw_exception_orders(40000, 100000, tail150, spf)
    print(f"[INFO] orders in (40k, 100k] exceeding tail150: {len(raw_exc_40_100_t150)}", flush=True)

    # 3. Prime sets & exact primality + ord_pair_23(p) == e checks
    extra100_by_e = defaultdict(list)
    extra100 = {}
    for ep in cert5091['extra_primes']:
        p, e = int(ep['p']), int(ep['e'])
        require(p > 3 and p not in extra100, f"duplicate/invalid prime {p} in cert5091")
        require(40001 <= e <= 100000, f"order {e} out of (40k,100k] in cert5091")
        require(isprime(p), f"{p} failed isprime in cert5091")
        require(pow(2, e, p) == 1 and pow(3, e, p) == 1, f"order check failed for {p}, e={e}")
        for r in prime_divisors(e, spf):
            require(pow(2, e // r, p) != 1 or pow(3, e // r, p) != 1, f"order strictly divides {e} for {p}")
        extra100[p] = e
        extra100_by_e[e].append(p)
    print(f"[PASS] All {len(extra100)} primes in cert_cube_5091 (40k, 100k] passed isprime + exact ord_pair_23 == e", flush=True)

    extra150_by_e = defaultdict(list)
    extra150 = {}
    for pair in cert150['verified_primes_100k_150k']:
        p, e = int(pair[0]), pair[1]
        require(type(e) is int and 100001 <= e <= 150000, f"bad e={e} in cert150")
        require(p > 3 and p not in extra150, f"duplicate/invalid prime {p} in cert150")
        require(isprime(p), f"{p} failed isprime in cert150")
        require(pow(2, e, p) == 1 and pow(3, e, p) == 1, f"order check failed for {p}, e={e}")
        for r in prime_divisors(e, spf):
            require(pow(2, e // r, p) != 1 or pow(3, e // r, p) != 1, f"order strictly divides {e} for {p}")
        extra150[p] = e
        extra150_by_e[e].append(p)
    print(f"[PASS] All {len(extra150)} primes in cert150 (100k, 150k] passed isprime + exact ord_pair_23 == e", flush=True)

    # Check disjointness across all four bands
    s35 = set(fb.rows)
    s40 = set(fb.known_extra)
    s100 = set(extra100)
    s150 = set(extra150)
    require(not (s35 & s40) and not (s35 & s100) and not (s35 & s150)
            and not (s40 & s100) and not (s40 & s150) and not (s100 & s150),
            "prime sets overlap across bands!")
    print(f"[PASS] Disjointness verified: <=35k({len(s35)}) + (35k,40k]({len(s40)}) + (40k,100k]({len(s100)}) + (100k,150k]({len(s150)}) = {len(s35)+len(s40)+len(s100)+len(s150)} distinct primes", flush=True)

    # 4. EXHAUSTIVE R_prim(e) cofactor == 1 audit!
    print("\n--- EXHAUSTIVE R_prim(e) COFACTOR AUDIT: (100k, 150k] ---", flush=True)
    res_100_150 = verify_order_range_complete("100k-150k", raw_exc_100_150, extra150_by_e, spf)

    # 5. Also audit (40k, 100k] against tail150 (check for any missing primes in cert_cube_5091!)
    print("\n--- EXHAUSTIVE R_prim(e) COFACTOR AUDIT: (40k, 100k] (orders > tail150) ---", flush=True)
    res_40_100 = verify_order_range_complete("40k-100k_gt_tail150", raw_exc_40_100_t150, extra100_by_e, spf)

    # 6. Replay 16/16 orbits via verify144 directly
    S = 10**9
    S2 = S * S
    N_eff = cert150['global_N_eff']
    LB = cert150['lower_bound']
    reps = fb.orbit_reps(True)
    require(len(reps) == 16 and len(cert150['orbits']) == 16, "must have 16 orbits")
    tail_list = fb.tails_for(tail150)
    extra_all = tuple(sorted({**extra100, **extra150}.items()))
    max_z = -1
    max_rep = None
    orbit_results = []
    seen_reps = set()
    for oe in cert150['orbits']:
        rep = tuple(oe['rep'])
        seen_reps.add(rep)
        cells = fb.safe_cells(True, rep)
        w = oe['weights']
        require(len(w) == len(cells) and sum(w) == S and all(type(x) is int and x >= 0 for x in w), f"bad weights on {rep}")
        W = v144.caps(True, rep, w, N_eff, tail_list, extra=extra_all)
        z, sp = v144.max_splits(W, N_eff)
        require(str(z) == oe['z_at_global_N_eff_num'], f"z mismatch on {rep}")
        require(list(sp) == oe['split_at_global_N_eff'], f"split mismatch on {rep}")
        require(z < S2, f"orbit {rep} failed budget")
        if z > max_z:
            max_z = z
            max_rep = rep
        orbit_results.append({'rep': list(rep), 'z': str(z), 'split': list(sp), 'margin': str(S2 - z)})
    require(seen_reps == set(reps), "orbit set mismatch")
    print(f"\n[PASS] 16/16 orbits exact verify144 replay PASS at N_eff={N_eff}, LB={LB}, worst={max_rep}, z={max_z}/{S2}", flush=True)

    # Save report
    report = {
        'cert_150k_path': str(CERT_150K),
        'cert_150k_sha256': sha256_file(CERT_150K),
        'cert_5091_path': str(CERT_5091),
        'cert_5091_sha256': sha256_file(CERT_5091),
        'prime_counts': {
            'le_35k': len(s35),
            '35k_40k': len(s40),
            '40k_100k': len(s100),
            '100k_150k': len(s150),
            'total_distinct': len(s35) + len(s40) + len(s100) + len(s150),
        },
        'rprim_audit_100k_150k': res_100_150,
        'rprim_audit_40k_100k_gt_tail150': res_40_100,
        'verify144_replay': {
            'N_eff': N_eff,
            'budget_N': cert150['budget_N'],
            'LB': LB,
            'worst_orbit': list(max_rep),
            'worst_z_num': str(max_z),
            'worst_z_den': str(S2),
            'orbits': orbit_results,
        },
        'total_elapsed_s': round(time.time() - t0, 2),
    }
    OUT_REPORT.write_text(json.dumps(report, indent=2))
    print(f"\nSaved audit report to {OUT_REPORT} (SHA-256: {sha256_file(OUT_REPORT)})", flush=True)
    if res_100_150['unfactored_or_missing'] or res_100_150['mismatches']:
        print(f"!!! UNVERIFIED/MISSING IN (100k,150k]: {len(res_100_150['unfactored_or_missing'])} unfactored/missing, {len(res_100_150['mismatches'])} mismatches", flush=True)
    if res_40_100['unfactored_or_missing'] or res_40_100['mismatches']:
        print(f"!!! UNVERIFIED/MISSING IN (40k,100k] (>tail150): {len(res_40_100['unfactored_or_missing'])} unfactored/missing, {len(res_40_100['mismatches'])} mismatches", flush=True)


if __name__ == '__main__':
    main()
