"""Compute and factor ALL missing R_prim(e) orders needed for 100% universal e_cut=200,000.

Covers:
  - (40,000, 175,000]: 14,135 orders where tail200 < score(e) <= tail175
  - (175,000, 200,000]: 313 orders where score(e) > tail200
Saves /working_dir/c_371b09fca645d643/new_primes_200k.json and builds
/working_dir/c_371b09fca645d643/cert_cube_universal_200k_complete.json.
"""
import hashlib
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from math import gcd
from pathlib import Path

from sympy import factorint, isprime

DEPS_MOD144 = Path('/working_dir/c_05ebc1c45a6b7b9d/artifacts/wave12_release/inputs/dependencies/mod144')
CERT_175K = Path('/working_dir/c_371b09fca645d643/master/02_cube_universal_175k_complete/cert_cube_universal_175k_complete.json')
OUT_NEW = Path('/working_dir/c_371b09fca645d643/new_primes_200k.json')
OUT_CERT = Path('/working_dir/c_371b09fca645d643/cert_cube_universal_200k_complete.json')

sys.path.insert(0, str(DEPS_MOD144))
import frontier_base as fb
from tail144 import exact_tail
import verify144 as v144


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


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
    spf = build_spf(200000)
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
    spf = build_spf(200000)
    t175, _, _ = exact_tail(fb.fl, 175000, base=144, height=700000, exponent=7)
    t200, w200, proof_exp = exact_tail(fb.fl, 200000, base=144, height=800000, exponent=7)

    r_40_175_t175 = set(raw_exc_range(40000, 175000, t175, spf))
    r_40_175_new = sorted(set(raw_exc_range(40000, 175000, t200, spf)) - r_40_175_t175)
    r_175_200 = raw_exc_range(175000, 200000, t200, spf)
    todo = r_40_175_new + r_175_200
    print(f"Factoring {len(todo)} new orders (40k-175k delta={len(r_40_175_new)}, 175k-200k={len(r_175_200)})...", flush=True)

    chunks = [todo[0::2], todo[1::2]]
    all_primes = []
    all_unfactored = []
    total_nonempty = 0
    with ProcessPoolExecutor(max_workers=2) as ex:
        for primes, unfactored, nonempty in ex.map(process_chunk, chunks):
            all_primes.extend(primes)
            all_unfactored.extend(unfactored)
            total_nonempty += nonempty

    # Verify exact ord_pair_23(p) == e on every new prime
    seen = set()
    clean = []
    for ps, e in all_primes:
        p = int(ps)
        if p in seen:
            continue
        seen.add(p)
        if not (isprime(p) and pow(2, e, p) == 1 and pow(3, e, p) == 1):
            raise ValueError(f"Bad prime/order: {p}, {e}")
        for r in prime_divisors(e, spf):
            if pow(2, e // r, p) == 1 and pow(3, e // r, p) == 1:
                raise ValueError(f"Order strictly divides {e} for {p}")
        clean.append([ps, e])
    clean.sort(key=lambda x: (x[1], int(x[0])))

    dt = time.time() - t0
    print(f"Done factoring in {dt:.2f}s: nonempty={total_nonempty}, new_distinct_primes={len(clean)}, unfactored={len(all_unfactored)}", flush=True)
    OUT_NEW.write_text(json.dumps({
        'orders_checked': len(todo),
        'r_40_175_new_count': len(r_40_175_new),
        'r_175_200_count': len(r_175_200),
        'nonempty_count': total_nonempty,
        'new_primes': clean,
        'unfactored': all_unfactored,
        'elapsed_s': round(dt, 2),
    }, separators=(',', ':')))

    if all_unfactored:
        print("UNFACTORED:", all_unfactored[:10], flush=True)
        return

    # Merge with 175k cert primes
    cert175 = json.loads(CERT_175K.read_text())
    p175 = {int(p): int(e) for p, e in cert175['verified_primes_40k_175k']}
    p200 = {int(p): int(e) for p, e in clean}
    overlap = set(p175) & set(p200)
    if overlap:
        raise ValueError(f"Overlap between 175k and new 200k primes: {len(overlap)}")
    all_extra = {**p175, **p200}
    extra_sorted = sorted(all_extra.items(), key=lambda kv: (kv[1], kv[0]))
    extra_tuple = tuple(sorted(all_extra.items()))
    tail_list = fb.tails_for(t200)

    # Binary search global N_eff across ALL 16 orbits
    S = 10**9
    S2 = S * S
    lo, hi = 8198, 9000
    while lo < hi:
        mid = (lo + hi + 1) // 2
        ok = True
        for oe in cert175['orbits']:
            W = v144.caps(True, tuple(oe['rep']), oe['weights'], mid, tail_list, extra=extra_tuple)
            z, _ = v144.max_splits(W, mid)
            if z >= S2:
                ok = False
                break
        if ok:
            lo = mid
        else:
            hi = mid - 1
    N_eff = lo
    LB = N_eff + 6
    budget_N = LB - 1

    orbit_entries = []
    max_z = -1
    max_rep = None
    for oe in sorted(cert175['orbits'], key=lambda o: tuple(o['rep'])):
        rep = tuple(oe['rep'])
        w = oe['weights']
        W = v144.caps(True, rep, w, N_eff, tail_list, extra=extra_tuple)
        z, sp = v144.max_splits(W, N_eff)
        if z >= S2:
            raise ValueError(f"Orbit {rep} failed at N_eff={N_eff}")
        if z > max_z:
            max_z = z
            max_rep = rep
        orbit_entries.append({
            'rep': list(rep),
            'n_cells': len(w),
            'sum_weights': sum(w),
            'z_at_global_N_eff_num': str(z),
            'z_at_global_N_eff_den': str(S2),
            'split_at_global_N_eff': list(sp),
            'weights': w,
        })

    cert_obj = {
        'schema_version': 'erdos203.cube.universal200k.complete.v1',
        'family': 'cube',
        'closure_type': 'UNIVERSAL weight-independent COMPLETE census (ALL 70,700 raw_exc orders in (40000, 200000] factored to cofactor == 1)',
        'e_cut': 200000,
        'tail_base': 144,
        'tail_height': 800000,
        'tail_exponent': proof_exp,
        'global_N_eff': N_eff,
        'budget_N': budget_N,
        'lower_bound': LB,
        'reserved_anchors': 5,
        'worst_orbit': list(max_rep),
        'worst_z_num': str(max_z),
        'worst_z_den': str(S2),
        'scale_S': S,
        'scale_S2': str(S2),
        'provenance': {
            'cert_175k_sha256': sha256_file(CERT_175K),
            'new_primes_200k_sha256': sha256_file(OUT_NEW),
            'primes_40k_175k_count': len(p175),
            'new_primes_200k_count': len(p200),
            'total_verified_primes_40k_200k': len(extra_sorted),
            'raw_exc_orders_40k_200k_total': len(r_40_175_t175) + len(todo),
            'unfactored_composites_40k_200k': 0,
        },
        'exact_tail_200k': {
            f'{b},{g}': {'value': f'{v.numerator}/{v.denominator}', 'witness_order': w200[(b, g)]}
            for (b, g), v in sorted(t200.items())
        },
        'verified_primes_40k_200k': [[str(p), e] for p, e in extra_sorted],
        'orbits': orbit_entries,
    }
    OUT_CERT.write_text(json.dumps(cert_obj, separators=(',', ':')))
    print(f"\n[COMPLETE] Wrote {OUT_CERT} ({OUT_CERT.stat().st_size:,} bytes)", flush=True)
    print(f"Cert 200k SHA-256: {sha256_file(OUT_CERT)}", flush=True)
    print(f"Total verified primes in (40k, 200k]: {len(extra_sorted)} (175k: {len(p175)} + new: {len(p200)})", flush=True)
    print(f"global_N_eff={N_eff}, budget_N={budget_N}, LB={LB}, worst_orbit={list(max_rep)}", flush=True)
    print(f"worst_z = {max_z} / {S2} ({max_z/S2:.12f}), margin = {S2 - max_z:,}", flush=True)


if __name__ == '__main__':
    main()
