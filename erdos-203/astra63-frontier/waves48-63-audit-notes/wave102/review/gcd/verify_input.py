"""Independent input, primality and modular valuation verifier for W102."""
import hashlib, json, math, sys
from pathlib import Path
src = Path(sys.argv[1])
data = json.loads(src.read_text())
rows = data['certificates']
if not (type(rows) is list and len(rows) == 32):
    raise ValueError('type(rows) is list and len(rows) == 32')
ids = [r['L'] for r in rows]
if not all((type(x) is int and x > 11000000 for x in ids)):
    raise ValueError('all((type(x) is int and x > 11000000 for x in ids))')
if not len(set(ids)) == 32:
    raise ValueError('len(set(ids)) == 32')
primes = {}
for r in rows:
    L = r['L']
    fac = r['factors']
    if not (type(fac) is list and len(fac) == r['prime_count']):
        raise ValueError("type(fac) is list and len(fac) == r['prime_count']")
    if not all((type(f['p']) is int and type(f['v']) is int and (f['p'] > 3) and (f['v'] > 0) for f in fac)):
        raise ValueError("all((type(f['p']) is int and type(f['v']) is int and (f['p'] > 3) and (f['v'] > 0) for f in fac))")
    if not len({f['p'] for f in fac}) == len(fac):
        raise ValueError("len({f['p'] for f in fac}) == len(fac)")
    P = 1
    for f in fac:
        p, v = (f['p'], f['v'])
        P *= p ** v
        if not pow(2, L, p ** v) == pow(3, L, p ** v) == 1:
            raise ValueError('pow(2, L, p ** v) == pow(3, L, p ** v) == 1')
        if not (pow(2, L, p ** (v + 1)) != 1 or pow(3, L, p ** (v + 1)) != 1):
            raise ValueError('pow(2, L, p ** (v + 1)) != 1 or pow(3, L, p ** (v + 1)) != 1')
        primes[p] = True
    if not P.bit_length() == r['gcd_bit_length']:
        raise ValueError("P.bit_length() == r['gcd_bit_length']")
    Path(f'row_{L}.txt').write_text(f'{L} {P}\n')
lim = math.isqrt(max(primes))
sieve = bytearray([1]) * (lim + 1)
sieve[:2] = b'\x00\x00'
for i in range(2, math.isqrt(lim) + 1):
    if sieve[i]:
        sieve[i * i::i] = bytes((lim - i * i) // i + 1)
small = [i for i, b in enumerate(sieve) if b]
divisions = 0
for p in primes:
    for q in small:
        if q * q > p:
            break
        divisions += 1
        if not p % q != 0:
            raise ValueError(p)
out = {'input_sha256': hashlib.sha256(src.read_bytes()).hexdigest(), 'rows': len(rows), 'unique_ids': len(set(ids)), 'min_L': min(ids), 'max_L': max(ids), 'prime_incidences': sum((len(r['factors']) for r in rows)), 'unique_primes': len(primes), 'max_p': max(primes), 'min_p': min(primes), 'primality_divisions': divisions, 'max_prime_count': max((len(r['factors']) for r in rows)), 'largest_sieve_prime': small[-1], 'all_valuation_checks': 'PASS', 'row_ids': sorted(ids)}
print(json.dumps(out, indent=2))
