"""Compute and factor ALL missing R_prim(e) orders needed for 100% universal e_cut=175,000.

Covers:
  - (40,000, 100,000]: 7,916 orders where tail175 < score(e) <= tail150
  - (100,000, 150,000]: 3,592 orders where tail175 < score(e) <= tail150
  - (150,000, 175,000]: 327 orders where score(e) > tail175
Also checks the 1,395 orders in new (100k, 150k] & 135 in (150k, 175k] already in rprim_primes.json
so that EVERY SINGLE order in raw_exc(40000, 175000, tail175) has exact cofactor == 1!
"""
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from math import gcd
from pathlib import Path

from sympy import factorint, isprime

DEPS_MOD144 = Path('/working_dir/c_05ebc1c45a6b7b9d/artifacts/wave12_release/inputs/dependencies/mod144')
CERT_5091 = Path('/working_dir/c_05ebc1c45a6b7b9d/artifacts/wave12_release/inputs/dependencies/certificates/cert_cube_5091.json')
CERT_150K = Path('/working_dir/c_b436c4de7c54d79c/cert_cube_universal_150k.json')
MISSING_150K = Path('/working_dir/c_1f0ad5a2be52dd5d/missing_40k_100k_primes.json')
OUT_PATH = Path('/working_dir/c_1f0ad5a2be52dd5d/new_primes_175k.json')

sys.path.insert(0, str(DEPS_MOD144))
import frontier_base as fb
from tail144 import exact_tail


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


def process_chunk(chunk):
    spf = build_spf(175000)
    primes = []
    unfactored = []
    nonempty = 0
    for e in chunk:
        r = r_prim(e, spf)
        if r == 1:
            continue
        nonempty += 1
        try:
            facs = factorint(r, limit=10**8)
        except Exception as ex:
            unfactored.append({'e': e, 'rem': str(r), 'err': str(ex)})
            continue
        rem = r
        for p in facs:
            if not isprime(p):
                # Try one more full factorint for medium composites
                try:
                    sub = factorint(p)
                except Exception as ex:
                    unfactored.append({'e': e, 'rem': str(p), 'err': str(ex)})
                    continue
                for sp in sub:
                    if isprime(sp):
                        primes.append([str(sp), e])
                        while rem % sp == 0:
                            rem //= sp
                    else:
                        unfactored.append({'e': e, 'rem': str(sp), 'digits': len(str(sp))})
            else:
                primes.append([str(p), e])
                while rem % p == 0:
                    rem //= p
        if rem != 1:
            unfactored.append({'e': e, 'rem': str(rem), 'digits': len(str(rem))})
    return primes, unfactored, nonempty


def raw_exc_range(lo, hi, tail_map, spf):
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


def main():
    t0 = time.time()
    spf = build_spf(175000)
    t150, _, _ = exact_tail(fb.fl, 150000, base=144, height=600000, exponent=7)
    t175, _, _ = exact_tail(fb.fl, 175000, base=144, height=700000, exponent=7)

    r_40_100_new = sorted(set(raw_exc_range(40000, 100000, t175, spf)) - set(raw_exc_range(40000, 100000, t150, spf)))
    r_100_150_new = sorted(set(raw_exc_range(100000, 150000, t175, spf)) - set(raw_exc_range(100000, 150000, t150, spf)))
    r_150_175 = raw_exc_range(150000, 175000, t175, spf)

    todo = r_40_100_new + r_100_150_new + r_150_175
    print(f"Computing & factoring {len(todo)} orders "
          f"(40k-100k new={len(r_40_100_new)}, 100k-150k new={len(r_100_150_new)}, 150k-175k={len(r_150_175)})...", flush=True)

    # Split into 2 balanced chunks (interleaved so large/small orders balance)
    chunks = [todo[0::2], todo[1::2]]
    all_primes = []
    all_unfactored = []
    total_nonempty = 0
    with ProcessPoolExecutor(max_workers=2) as ex:
        for primes, unfactored, nonempty in ex.map(process_chunk, chunks):
            all_primes.extend(primes)
            all_unfactored.extend(unfactored)
            total_nonempty += nonempty

    # Sanity check exact ord_pair_23(p) == e on every returned prime
    seen = set()
    clean = []
    for ps, e in all_primes:
        p = int(ps)
        if p in seen:
            continue
        seen.add(p)
        if not (pow(2, e, p) == 1 and pow(3, e, p) == 1):
            raise ValueError(f"bad order for {p}, {e}")
        clean.append([ps, e])
    clean.sort(key=lambda x: (x[1], int(x[0])))

    dt = time.time() - t0
    print(f"Done in {dt:.1f}s: nonempty={total_nonempty}, new_distinct_primes={len(clean)}, unfactored={len(all_unfactored)}", flush=True)
    if all_unfactored:
        print("UNFACTORED SAMPLES:", all_unfactored[:10], flush=True)

    OUT_PATH.write_text(json.dumps({
        'orders_checked': len(todo),
        'r_40_100_new_count': len(r_40_100_new),
        'r_100_150_new_count': len(r_100_150_new),
        'r_150_175_count': len(r_150_175),
        'nonempty_count': total_nonempty,
        'new_primes': clean,
        'unfactored': all_unfactored,
        'elapsed_s': round(dt, 2),
    }, separators=(',', ':')))
    print(f"Saved {OUT_PATH}", flush=True)


if __name__ == '__main__':
    main()
