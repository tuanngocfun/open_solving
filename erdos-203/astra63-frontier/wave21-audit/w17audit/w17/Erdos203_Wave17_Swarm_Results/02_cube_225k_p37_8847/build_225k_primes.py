"""Compute and factor ALL missing R_prim(e) orders needed for 100% universal e_cut=225,000.

Covers delta beyond cert_cube_universal_200k_complete.json (70,700 raw_exc orders):
  - (40,000, 200,000]: 12,335 orders where tail225 < score(e) <= tail200
  - (200,000, 225,000]: 233 orders where score(e) > tail225
Total delta orders: 12,568; Total universal raw_exc orders in (40,000, 225,000]: 83,268.

Saves:
  - /working_dir/c_04ec401066163256/new_primes_225k.json
  - /working_dir/c_04ec401066163256/cert_cube_universal_225k_complete.json
"""
import hashlib
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from math import gcd
from pathlib import Path

from sympy import factorint, isprime

OUT_DIR = Path('/working_dir/c_04ec401066163256')
DEPS_MOD144 = Path('/working_dir/c_05ebc1c45a6b7b9d/artifacts/wave12_release/inputs/dependencies/mod144')
CERT_200K = Path('/working_dir/c_f1747e554a7d588a/wave16_pkg/02_cube_200k_8464/cert_cube_universal_200k_complete.json')
OUT_NEW = OUT_DIR / 'new_primes_225k.json'
OUT_CERT = OUT_DIR / 'cert_cube_universal_225k_complete.json'

E_CUT_PREV = 200000
E_CUT = 225000
HEIGHT_PREV = 800000
HEIGHT = 900000
PROOF_EXP_REQ = 7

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


def factor_with_fallback(n: int):
    """Factor positive integer n into distinct prime factors using sympy + /usr/bin/factor fallback."""
    if n <= 1:
        return []
    if isprime(n):
        return [n]
    primes = []
    unfactored = []
    try:
        facs = factorint(n, limit=10**8)
    except Exception:
        facs = {n: 1}

    queue = list(facs.keys())
    while queue:
        p = queue.pop()
        if p <= 1:
            continue
        if isprime(p):
            primes.append(p)
            continue
        # Try full sympy factorint
        sub_found = False
        try:
            sub = factorint(p)
            if len(sub) > 1 or (len(sub) == 1 and next(iter(sub)) != p):
                for sp in sub:
                    queue.append(sp)
                sub_found = True
        except Exception:
            pass
        if sub_found:
            continue
        # Fallback to GNU /usr/bin/factor
        try:
            res = subprocess.run(['/usr/bin/factor', str(p)], capture_output=True, text=True, timeout=120)
            if res.returncode == 0:
                parts = res.stdout.strip().split(':')[1].split()
                fvals = [int(x) for x in parts]
                if len(fvals) > 1 or (len(fvals) == 1 and isprime(fvals[0])):
                    for fv in fvals:
                        if fv != p:
                            queue.append(fv)
                        elif isprime(fv):
                            primes.append(fv)
                        else:
                            unfactored.append(fv)
                    continue
        except Exception:
            pass
        unfactored.append(p)
    return sorted(set(primes)), sorted(set(unfactored))


def process_chunk(chunk):
    spf = build_spf(E_CUT)
    primes = []
    unfactored = []
    nonempty = 0
    for e in chunk:
        r = r_prim(e, spf)
        if r == 1:
            continue
        nonempty += 1
        found_p = []
        bad_rem = []
        try:
            facs = factorint(r, limit=10**8)
        except Exception as ex:
            unfactored.append({'e': e, 'rem': str(r), 'digits': len(str(r)), 'err': str(ex)})
            continue
        rem = r
        for p in facs:
            if isprime(p):
                found_p.append(p)
                while rem % p == 0:
                    rem //= p
            else:
                res = factor_with_fallback(p)
                if isinstance(res, tuple):
                    sp_list, uf_list = res
                else:
                    sp_list, uf_list = res, []
                for sp in sp_list:
                    if isprime(sp):
                        found_p.append(sp)
                        while rem % sp == 0:
                            rem //= sp
                for uf in uf_list:
                    bad_rem.append(uf)
        if rem != 1:
            # Try fallback on remaining cofactor directly
            res = factor_with_fallback(rem)
            if isinstance(res, tuple):
                sp_list, uf_list = res
            else:
                sp_list, uf_list = res, []
            for sp in sp_list:
                if isprime(sp):
                    found_p.append(sp)
                    while rem % sp == 0:
                        rem //= sp
            if rem != 1:
                unfactored.append({'e': e, 'rem': str(rem), 'digits': len(str(rem))})
        for p in sorted(set(found_p)):
            primes.append([str(p), e])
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
    n_workers = max(1, os.cpu_count() or 2)
    spf = build_spf(E_CUT)
    t200, _, _ = exact_tail(fb.fl, E_CUT_PREV, base=144, height=HEIGHT_PREV, exponent=PROOF_EXP_REQ)
    t225, w225, proof_exp = exact_tail(fb.fl, E_CUT, base=144, height=HEIGHT, exponent=PROOF_EXP_REQ)
    if proof_exp != PROOF_EXP_REQ:
        raise ValueError(f"Unexpected proof_exp: {proof_exp} != {PROOF_EXP_REQ}")

    r_40_200_t200 = set(raw_exc_range(40000, E_CUT_PREV, t200, spf))
    r_40_200_new = sorted(set(raw_exc_range(40000, E_CUT_PREV, t225, spf)) - r_40_200_t200)
    r_200_225 = raw_exc_range(E_CUT_PREV, E_CUT, t225, spf)
    todo = r_40_200_new + r_200_225
    total_raw_exc = len(r_40_200_t200) + len(todo)
    print(
        f"Factoring {len(todo)} new orders with {n_workers} workers "
        f"(40k-200k delta={len(r_40_200_new)}, 200k-225k={len(r_200_225)}, total raw_exc={total_raw_exc})...",
        flush=True,
    )

    chunks = [todo[i::n_workers] for i in range(n_workers)]
    all_primes = []
    all_unfactored = []
    total_nonempty = 0
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for primes, unfactored, nonempty in ex.map(process_chunk, chunks):
            all_primes.extend(primes)
            all_unfactored.extend(unfactored)
            total_nonempty += nonempty

    # Verify exact ord_pair_23(p) == e on every new prime
    seen_le_40k = set(fb.rows) | set(fb.known_extra)
    seen = set()
    clean = []
    for ps, e in all_primes:
        p = int(ps)
        if p in seen:
            continue
        seen.add(p)
        if p in seen_le_40k:
            raise ValueError(f"New prime {p} overlaps <=40k set")
        if not (p > 3 and isprime(p) and pow(2, e, p) == 1 and pow(3, e, p) == 1):
            raise ValueError(f"Bad prime/order: {p}, {e}")
        for r in prime_divisors(e, spf):
            if pow(2, e // r, p) == 1 and pow(3, e // r, p) == 1:
                raise ValueError(f"Order strictly divides {e} for {p}")
        clean.append([ps, e])
    clean.sort(key=lambda x: (x[1], int(x[0])))

    dt = time.time() - t0
    print(
        f"Done factoring in {dt:.2f}s: nonempty={total_nonempty}, "
        f"new_distinct_primes={len(clean)}, unfactored={len(all_unfactored)}",
        flush=True,
    )
    OUT_NEW.write_text(json.dumps({
        'e_cut_prev': E_CUT_PREV,
        'e_cut': E_CUT,
        'orders_checked': len(todo),
        'r_40_200_new_count': len(r_40_200_new),
        'r_200_225_count': len(r_200_225),
        'total_raw_exc_40k_225k': total_raw_exc,
        'nonempty_count': total_nonempty,
        'new_primes': clean,
        'unfactored': all_unfactored,
        'elapsed_s': round(dt, 2),
    }, separators=(',', ':')))

    if all_unfactored:
        print("UNFACTORED:", all_unfactored[:10], flush=True)
        return

    # Merge with 200k cert primes
    cert200 = json.loads(CERT_200K.read_text())
    p200 = {int(p): int(e) for p, e in cert200['verified_primes_40k_200k']}
    p225 = {int(p): int(e) for p, e in clean}
    overlap = set(p200) & set(p225)
    if overlap:
        raise ValueError(f"Overlap between 200k and new 225k primes: {len(overlap)}")
    all_extra = {**p200, **p225}
    extra_sorted = sorted(all_extra.items(), key=lambda kv: (kv[1], kv[0]))
    extra_tuple = tuple(sorted(all_extra.items()))
    tail_list = fb.tails_for(t225)

    # Binary search global N_eff across ALL 16 orbits (exact integer arithmetic)
    S = 10**9
    S2 = S * S
    lo, hi = 8458, 9500
    while lo < hi:
        mid = (lo + hi + 1) // 2
        ok = True
        for oe in cert200['orbits']:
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
    for oe in sorted(cert200['orbits'], key=lambda o: tuple(o['rep'])):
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
        'schema_version': 'erdos203.cube.universal225k.complete.v1',
        'family': 'cube',
        'closure_type': (
            f'UNIVERSAL weight-independent COMPLETE census '
            f'(ALL {total_raw_exc:,} raw_exc orders in (40000, 225000] factored to cofactor == 1)'
        ),
        'e_cut': E_CUT,
        'tail_base': 144,
        'tail_height': HEIGHT,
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
            'cert_200k_sha256': sha256_file(CERT_200K),
            'new_primes_225k_sha256': sha256_file(OUT_NEW),
            'primes_40k_200k_count': len(p200),
            'new_primes_225k_count': len(p225),
            'total_verified_primes_40k_225k': len(extra_sorted),
            'raw_exc_orders_40k_225k_total': total_raw_exc,
            'unfactored_composites_40k_225k': 0,
        },
        'exact_tail_225k': {
            f'{b},{g}': {'value': f'{v.numerator}/{v.denominator}', 'witness_order': w225[(b, g)]}
            for (b, g), v in sorted(t225.items())
        },
        'verified_primes_40k_225k': [[str(p), e] for p, e in extra_sorted],
        'orbits': orbit_entries,
    }
    OUT_CERT.write_text(json.dumps(cert_obj, separators=(',', ':')))
    total_dt = time.time() - t0
    print(f"\n[COMPLETE] Wrote {OUT_CERT} ({OUT_CERT.stat().st_size:,} bytes)", flush=True)
    print(f"new_primes_225k.json SHA-256: {sha256_file(OUT_NEW)}", flush=True)
    print(f"Cert 225k SHA-256: {sha256_file(OUT_CERT)}", flush=True)
    print(f"Total verified primes in (40k, 225k]: {len(extra_sorted)} (200k: {len(p200)} + new: {len(p225)})", flush=True)
    print(f"global_N_eff={N_eff}, budget_N={budget_N}, LB={LB}, worst_orbit={list(max_rep)}", flush=True)
    print(f"worst_z = {max_z} / {S2}, margin = {S2 - max_z:,}", flush=True)
    print(f"Total runtime: {total_dt:.2f}s", flush=True)


if __name__ == '__main__':
    main()
