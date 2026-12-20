import sys, time, json
from pathlib import Path
from fractions import Fraction as F
from math import gcd
from collections import Counter
from multiprocessing import Pool

base = Path('/working_dir/c_d1babfb18badf0f7/artifacts/file_generation/ttl=63d/intermediate/mixed_tail/mod3_release')
sys.path[:0] = [str(base/'publish/replay/mod144'), str(base/'mod3_next')]

import frontier_base as f
from tail144 import exact_tail
from sparse_tail import orders_above

def is_probable_prime(n):
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small:
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in small:
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True

def fac(e):
    v = {}
    q = 2
    while q * q <= e:
        while e % q == 0:
            v[q] = v.get(q, 0) + 1
            e //= q
        q += 1
    if e > 1:
        v[e] = 1
    return v

def mersenne_pow3(e):
    m = (1 << e) - 1
    x = 1
    for ch in bin(e)[2:]:
        x = x * x
        while x > m:
            x = (x & m) + (x >> e)
        if ch == '1':
            x = x * 3
            if x > m:
                x = (x & m) + (x >> e)
    return 0 if x == m else x

def genuine_opt(e):
    m = (1 << e) - 1
    r = gcd(m, mersenne_pow3(e) - 1)
    if r == 1:
        return []
    for q in fac(e):
        eq = e // q
        while r > 1:
            z = gcd(r, gcd(pow(2, eq, r) - 1, pow(3, eq, r) - 1))
            if z == 1:
                break
            r //= z
        if r == 1:
            return []
    out = []
    step = e * (1 + e % 2)
    if r > 10**12 and is_probable_prime(r):
        assert (r - 1) % step == 0
        return [r]
    p = step + 1
    while p * p <= r:
        if r % p == 0:
            out.append(p)
            while r % p == 0:
                r //= p
            if r > 10**12 and is_probable_prime(r):
                assert (r - 1) % step == 0
                out.append(r)
                return out
        p += step
    if r > 1:
        assert (r - 1) % step == 0
        out.append(r)
    return out

def worker(e):
    return e, genuine_opt(e)

def guard_check(thresholds, height=600000, exponent=7):
    ok = 0
    for (b, g), z in sorted(thresholds.items()):
        if b == 0:
            passed = (height + 1) * z >= 1
        else:
            passed = g * (height + 1) ** (exponent - 1) * (z.numerator ** exponent) >= (z.denominator ** exponent)
        assert passed, f"Guard failed for {(b, g)} at H={height}"
        ok += 1
    return ok, len(thresholds)

if __name__ == '__main__':
    E_TARGET = 125000
    H_GUARD = 600000
    t0 = time.time()
    raw40 = exact_tail(f.fl, 40000)[0]
    raw100 = exact_tail(f.fl, 100000)[0]
    rawE = exact_tail(f.fl, E_TARGET)[0]

    th100 = {k: min(F(9, 10) * raw40[k], raw100[k]) for k in raw40}
    thE = {k: min(F(9, 10) * raw40[k], rawE[k]) for k in raw40}

    ok_g, tot_g = guard_check(thE, height=H_GUARD, exponent=7)
    print(f"22/22 Guard check at H={H_GUARD:,}: {ok_g}/{tot_g} PASS", flush=True)

    o100 = list(orders_above(f.fl, 40000, th100, height=H_GUARD))
    oE = list(orders_above(f.fl, 40000, thE, height=H_GUARD))
    b_of_e = {e: b for e, b, g in oE}
    s100 = {e for e, b, g in o100}
    sE = {e for e, b, g in oE}
    assert s100.issubset(sE), "o100 not subset of oE!"

    cnt100 = Counter(b for e, b, g in o100)
    cntE = Counter(b for e, b, g in oE)
    print(f"All-groups 100k shapes: {len(o100)} {dict(sorted(cnt100.items()))}", flush=True)
    print(f"All-groups 125k shapes: {len(oE)} {dict(sorted(cntE.items()))}", flush=True)

    cached_100 = [tuple(x) for x in json.loads(Path('/tmp/extra_allgroups_100k.json').read_text())]
    assert all(e in s100 for p, e in cached_100)
    print(f"Loaded /tmp/extra_allgroups_100k.json: {len(cached_100)} primes", flush=True)

    todo = sorted(e for e, b, g in oE if e not in s100)
    todo_cnt = Counter(b_of_e[e] for e in todo)
    print(f"New orders to factor: {len(todo)} {dict(sorted(todo_cnt.items()))}", flush=True)

    new_primes = []
    t1 = time.time()
    with Pool(2) as pool:
        for i, (e, ps) in enumerate(pool.imap_unordered(worker, todo, chunksize=32), 1):
            for p in ps:
                new_primes.append((p, e))
            if i % 1000 == 0 or i == len(todo):
                print(f"  done {i}/{len(todo)} ({time.time()-t1:.1f}s), new_primes={len(new_primes)}", flush=True)

    all_extra = sorted(set(cached_100) | set(new_primes))
    assert len({p for p, e in all_extra}) == len(all_extra), "Duplicate prime across orders!"

    # Verify exact primality + exact joint-order for every new prime
    t_ver = time.time()
    for p, e in new_primes:
        assert p not in f.rows and p not in f.known_extra, f"Overlap prime {p}"
        assert is_probable_prime(p), f"Composite {p}!"
        assert pow(2, e, p) == 1 and pow(3, e, p) == 1, f"Order fail {p}, {e}"
        assert all(pow(2, e // q, p) != 1 or pow(3, e // q, p) != 1 for q in fac(e)), f"Non-primitive {p}, {e}"
    print(f"Verified {len(new_primes)} new primes (primality + exact joint order) in {time.time()-t_ver:.2f}s", flush=True)

    out_path = Path('/tmp/wave3/extra_allgroups_highE.json')
    out_path.write_text(json.dumps(all_extra))

    prime_cnt_100 = Counter(b_of_e[e] for p, e in cached_100)
    prime_cnt_new = Counter(b_of_e[e] for p, e in new_primes)
    prime_cnt_all = Counter(b_of_e[e] for p, e in all_extra)
    dt_total = time.time() - t0
    meta = {
        'E_target': E_TARGET,
        'H_guard': H_GUARD,
        'guard_pass': f'{ok_g}/{tot_g}',
        'shapes_100k': len(o100),
        'shapes_125k': len(oE),
        'shapes_by_b': dict(sorted(cntE.items())),
        'new_orders': len(todo),
        'new_orders_by_b': dict(sorted(todo_cnt.items())),
        'primes_100k': len(cached_100),
        'primes_100k_by_b': dict(sorted(prime_cnt_100.items())),
        'primes_new': len(new_primes),
        'primes_new_by_b': dict(sorted(prime_cnt_new.items())),
        'primes_total': len(all_extra),
        'primes_total_by_b': dict(sorted(prime_cnt_all.items())),
        'build_time_s': round(dt_total, 2),
        'factor_time_s': round(time.time() - t1, 2),
    }
    Path('/tmp/wave3/build_meta.json').write_text(json.dumps(meta, indent=2))
    print(f"\nSaved {out_path}: {len(all_extra)} total genuine primes", flush=True)
    print(f"  100k primes by b: {dict(sorted(prime_cnt_100.items()))} (total={len(cached_100)})", flush=True)
    print(f"  New primes by b:  {dict(sorted(prime_cnt_new.items()))} (total={len(new_primes)})", flush=True)
    print(f"  125k primes by b: {dict(sorted(prime_cnt_all.items()))} (total={len(all_extra)})", flush=True)
    print(f"Total runtime: {dt_total:.2f}s", flush=True)
