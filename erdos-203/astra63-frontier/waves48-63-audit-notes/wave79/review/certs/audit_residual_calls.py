#!/usr/bin/env python3
"""Audit the sole transitive W65 call and factor/certificate discovery under
a local no-child-process policy. Residual recomputation itself is separately
covered by the original live T07 replay.
"""
import argparse
import importlib.util
import json
import math
from pathlib import Path
import sys

def main():
    p=argparse.ArgumentParser()
    p.add_argument('repo',type=Path)
    p.add_argument('source',type=Path)
    args=p.parse_args()
    prevented=[]
    def audit(event, arguments):
        if event in ('subprocess.Popen','os.system','os.posix_spawn','os.exec','os.fork','os.forkpty'):
            prevented.append(event)
            raise RuntimeError('unexpected process call '+event)
    sys.addaudithook(audit)
    spec=importlib.util.spec_from_file_location('w79_t07',args.source)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    base=args.repo/'erdos-203/astra63-frontier/waves48-63-audit-notes'
    gen=base/'wave65/review/derived-h3/certify_beta11_h3_all_minors.py'
    w=m.load_module('w65_indep',gen)
    def forbidden(*a,**kw):
        raise RuntimeError('unexpected factor helper/cache access')
    class Poison:
        __getitem__=__contains__=__iter__=__len__=__bool__=get=items=keys=values=forbidden
    w.KNOWN_FACTOR_CERTIFICATES=Poison()
    for f in ('gnu_factor_verified','ecm_factor_one','strip_and_factor'):
        setattr(w,f,forbidden)
    shapes=[list(s) for s,f,e in w.enumerate_h3_outside_k0()]
    logged=[json.loads(line) for line in (base/'wave77/review/residual/residual-independent.log').read_text().splitlines() if line.startswith('{')]
    if len(logged)!=48 or shapes!=[l['shape'] for l in logged]:
        raise ValueError('shape mismatch')
    primes=set()
    factored=0
    for r in logged:
        n=int(r['residual'])
        if n==1:continue
        # Full factor discovery without reading the supplied certificate.
        f=m.pure_python_factor(n)
        if math.prod(p**e for p,e in f.items())!=n:raise ValueError('factor mismatch')
        primes.update(f);factored+=1
    cache={}; nodes=0;large=0
    for prime in sorted(primes):
        cert=m.build_pocklington_cert(prime,cache)
        count=m.verify_cert_strict(cert,prime)
        if prime>=2**64:large+=1;nodes+=count
    if (factored,len(primes),large,nodes)!=(45,90,11,100):
        raise ValueError('unexpected replay counts')
    print(json.dumps({'status':'PASS','enumerated_rows':len(shapes),'factored_rows':factored,'certified_primes':len(primes),'large_roots':large,'large_tree_nodes':nodes,'external_process_attempts':prevented,'precomputed_cache_and_helpers_poisoned':True,'read_supplied_certificates':False},sort_keys=True))
if __name__=='__main__':main()
