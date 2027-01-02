#!/usr/bin/env python3
"""Independent Pocklington-tree and manifest audit of W90 T07's pinned inheritance."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess

p = argparse.ArgumentParser()
p.add_argument('--repo', type=Path, required=True)
p.add_argument('--out', type=Path, required=True)
a = p.parse_args()
base = a.repo / 'erdos-203/astra63-frontier/waves48-63-audit-notes'

def require(valid, msg):
    if not valid:
        raise ValueError(msg)

def pairs(items):
    d = {}
    for k, v in items:
        require(k not in d, 'duplicate JSON key')
        d[k] = v
    return d

def loads(text):
    return json.loads(text, object_pairs_hook=pairs)

def sha(raw):
    return hashlib.sha256(raw).hexdigest()

# Independently use the first twelve prime bases, valid below
# 318665857834031151167461 (>2^64), not original seven witnesses.
def mrprime(n):
    if not (2 <= n < (1 << 64)):
        return False
    primes = (2,3,5,7,11,13,17,19,23,29,31,37)
    if n in primes:
        return True
    if any(n % q == 0 for q in primes):
        return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    return all(pow(q,d,n)==1 or any(pow(q,d*(1<<i),n)==n-1 for i in range(s)) for q in primes)

def dec(v):
    require(type(v) is str and v.isdecimal() and v.isascii() and v==str(int(v)), 'noncanonical integer')
    return int(v)

def positive(v):
    require(type(v) is int and v > 0, 'invalid positive integer')
    return v

def cert(n,obj):
    require(dec(obj['n'])==n and positive(obj['bits'])==n.bit_length(), 'node mismatch')
    if obj['method']=='det_mr_64':
        require(set(obj)=={'method','n','bits'} and mrprime(n), 'leaf invalid')
        return 1
    require(obj['method']=='pocklington_n_minus_1' and n>=1<<64 and n%2==1, 'root type invalid')
    require(set(obj)=={'method','n','bits','nm1_factors','witnesses','sub_certs'}, 'node keys invalid')
    fs,ws,ss = [obj[k] for k in ('nm1_factors','witnesses','sub_certs')]
    require(set(fs)==set(ws)==set(ss) and len(fs)>0, 'child key mismatch')
    product=math.prod(dec(q)**positive(e) for q,e in fs.items())
    require(product == n-1 and product**2 > n, 'Pocklington factor product mismatch')
    nodes=1
    for qstr in fs:
        q,w=dec(qstr),positive(ws[qstr])
        require(2<=q<n and 1<w<n, 'child range')
        require(pow(w,n-1,n)==1 and math.gcd(pow(w,(n-1)//q,n)-1,n)==1,'Pocklington witness')
        nodes += cert(q,ss[qstr])
    return nodes

raw=(base/'wave79/source/w79_t07_residual_certs.json').read_bytes()
reg=(base/'wave79/review/certs/regenerated-certificates.json').read_bytes()
require(raw==reg,'regenerated mismatch')
d=loads(raw.decode())
ledger=[loads(s) for s in (base/'wave77/review/residual/residual-independent.log').read_text().splitlines() if s.startswith('{')]
required={r['row']:r for r in ledger if int(r['residual'])>1}
require(len(ledger)==48 and len({r['row'] for r in ledger})==48 and len(required)==45,'row census')
rows,primes=set(),set()
for r in d['row_factorizations']:
    row=positive(r['row']); n=dec(r['residual'])
    require(row in required and row not in rows,'row identity'); rows.add(row)
    require(n==int(required[row]['residual']) and r['shape']==required[row]['shape'],'row value')
    require(positive(r['residual_bits'])==n.bit_length(),'row bits')
    require(positive(r['square_mult'])==(2 if math.isqrt(n)**2==n else 1),'square_mult')
    factors={dec(q):positive(e) for q,e in r['factors'].items()}
    require(all(q>19 for q in factors) and math.prod(q**e for q,e in factors.items())==n,'row factor product')
    primes.update(factors)
require(rows==set(required),'missing row')
small={q for q in primes if q < 1<<64}
large=primes-small
require(all(mrprime(q) for q in small),'composite factors')
roots=d['pocklington_certs_gt64']
require({dec(q) for q in roots}==large,'root coverage')
nodes=sum(cert(dec(q),c) for q,c in roots.items())
manifests=[]
for w in (82,83,84,85,86):
    wave=base/f'wave{w}'
    source=wave/'source/SHA256SUMS.txt'
    if not source.is_file(): source=wave/'review/SOURCE_SHA256SUMS.txt'
    for label, path, root in [('source',source,wave/'source'),('review',wave/'review/SHA256SUMS.txt',wave/'review')]:
        records={}
        for line in path.read_text().splitlines():
            h,key=line.split(None,1); key=key.strip().removeprefix('*')
            key=str(Path(key))
            require(key not in records and len(h)==64 and all(c in '0123456789abcdef' for c in h),'manifest syntax or duplicate')
            require(not Path(key).is_absolute() and '..' not in Path(key).parts,'manifest path')
            records[key]=h
        missing=[];wrong=[]
        for k,v in records.items():
            f=root/k
            if not f.is_file(): missing.append(k)
            elif sha(f.read_bytes())!=v: wrong.append(k)
        manifests.append({'wave':w,'label':label,'entries':len(records),'matching':len(records)-len(missing)-len(wrong),'missing':missing,'wrong':wrong})
result={'observed_head':subprocess.check_output(['git','-C',str(a.repo),'rev-parse','HEAD'],text=True).strip(),'cert_sha256':sha(raw),'cert_rows':len(rows),'distinct_primes':len(primes),'mr64_count':len(small),'pocklington_roots':len(large),'nodes':nodes,'max_prime_bits':max(primes).bit_length(),'max_row_bits':max(int(r['residual']).bit_length() for r in ledger),'manifests':manifests}
a.out.write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
