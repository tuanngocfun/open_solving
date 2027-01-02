"""Independent exact arithmetic oracle; no source changes.

Usage: python -BO exp4_oracle.py PATH_TO_W96_INPUT
"""
import copy
import hashlib
import importlib.util
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

def require(test, message):
    if not test:
        raise RuntimeError(message)

def prime_sieve(bound):
    s = bytearray(b'\x01') * (bound + 1)
    s[:2] = b'\x00\x00'
    for p in range(2, math.isqrt(bound) + 1):
        if s[p]:
            s[p*p:bound+1:p] = b'\x00' * ((bound-p*p)//p+1)
    return [p for p in range(2,bound+1) if s[p]]

def cycle(base, prime):
    residue = base % prime
    count = 1
    while residue != 1:
        residue = residue * base % prime
        count += 1
        require(count < prime, 'cyclic order exceeded group size')
    return count

def folded_gcd(L):
    a = (1 << L) - 1
    return math.gcd(a, (pow(3, L, a) - 1) % a)

def oracle(L, primes):
    g = folded_gcd(L)
    rem = g
    rec = []
    for p in primes:
        if rem == 1:
            break
        k = 0
        while rem % p == 0:
            rem //= p
            k += 1
        if k:
            o2, o3 = cycle(2,p), cycle(3,p)
            joint = math.lcm(o2,o3)
            require(L % joint == 0, 'order not dividing period')
            rec.append(dict(p=p, valuation=k, ord2=o2, ord3=o3, joint_order=joint))
    require(rem == 1, 'sieve insufficient to factor')
    require(math.prod(r['p']**r['valuation'] for r in rec) == g, 'product mismatch')
    return dict(gcd_bit_length=g.bit_length(), prime_count=len(rec), primes=[r['p'] for r in rec],
                prime_records=rec, sum_inv_pm1=str(sum((Fraction(1,r['p']-1) for r in rec), Fraction(0))),
                sum_inv_lcm=str(sum((Fraction(1,r['joint_order']) for r in rec), Fraction(0))),
                table_sha256=hashlib.sha256(json.dumps(rec,separators=(',',':'),sort_keys=True).encode()).hexdigest())

def main():
    root=Path(sys.argv[1])
    sp=importlib.util.spec_from_file_location('w96_exp4',root/'w96_exp4_perfect_power_55440_65520.py')
    m=importlib.util.module_from_spec(sp)
    sp.loader.exec_module(m)
    primes=prime_sieve(1_000_000)
    output={}
    for L in (55440,65520):
        rec = oracle(L, primes)
        w = m.build_authenticated_period_receipt(L)
        for key,v in rec.items():
            require(w[key]==v, f'{L} {key} mismatch')
        require(w['density_sum_status']=='receipt_only' and w['covers_all_residues_certified'] is False, 'scope error')
        require(m.verify_receipt(w)[0], 'ordinary verifier unexpectedly rejects receipt')
        checks={}
        for key, val in [('gcd_bit_length',0),('primes',[]),('table_sha256','0'*64)]:
            x=copy.deepcopy(w)
            x[key]=val
            checks[key]={'accepted_inconsistent_metadata':m.verify_receipt(x)[0]}
        result={k:v for k,v in rec.items() if k not in ('prime_records','primes')}
        result.update(max_prime=max(rec['primes']), max_valuation=max(r['valuation'] for r in rec['prime_records']),
                      scope='receipt_only', all_fields_match_oracle=True, metadata_consistency=checks)
        output[str(L)] = result
    print(json.dumps(output,indent=2,sort_keys=True))
if __name__=='__main__':
    main()
