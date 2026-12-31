#!/usr/bin/env python3
"""Run with PYTHONPATH containing gmpy2 and argv[1] the waves48-63-audit-notes directory."""
import hashlib, json, sys
from pathlib import Path
from multiprocessing import Pool
from gmpy2 import mpz, gcd, powmod
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def verify(v):
    L,h=v
    m=(mpz(1)<<L)-1
    actual=gcd(m, mpz(3)**L-1)
    reduced=gcd(m,powmod(3,L,m)-1)
    if actual!=h or reduced!=h:
        raise ValueError(f'exact GCD mismatch {L}')
    return {'L':L,'bits':actual.bit_length(),'digest_hex_lf':hashlib.sha256((format(actual,'x')+'\n').encode()).hexdigest(),'route_match':True}
if __name__=='__main__':
    a=Path(sys.argv[1]); b=a/'wave92/review'
    pins={'batch.tsv':'631291e7bee16b1e83bbb9297ab4260a3e113746772d7c0976737b32c0ed96f9','fold.tsv':'631291e7bee16b1e83bbb9297ab4260a3e113746772d7c0976737b32c0ed96f9','direction.json':'7695b927bfd27902624763ac657b7b0f4659c44480526a40b497c86c39417f96','join.json':'4a648b0ce8b3f5245295536da4e63318488b7a981caab9a285b158ea86f9f582'}
    if any(sha(b/f)!=h for f,h in pins.items()): raise ValueError('fixture hash')
    ledger=[(int(l),mpz(h,16)) for l,h in (s.split() for s in (b/'fold.tsv').read_text().splitlines())]
    j=json.loads((b/'join.json').read_text()); ids={k:set(v) for k,v in j['ids'].items()}
    if [len(ids[k]) for k in ('canonical','inherited','canary','finite_union','remaining','unverified_claims','outside_claims')]!=[557,152,8,160,397,53,344]: raise ValueError('counts')
    if not (ids['canary']==set(l for l,_ in ledger) and not(ids['inherited']&ids['canary']) and ids['finite_union']==ids['inherited']|ids['canary'] and ids['remaining']==ids['canonical']-ids['finite_union'] and ids['remaining']==ids['unverified_claims']|ids['outside_claims'] and not(ids['unverified_claims']&ids['outside_claims'])): raise ValueError('join')
    with Pool(2) as p: rows=p.map(verify,ledger)
    print(json.dumps({'status':'PASS','fixture_hashes':pins,'rows':rows,'historical':'UNKNOWN_UNSUBTRACTED','new_exclusions':0},indent=2))
