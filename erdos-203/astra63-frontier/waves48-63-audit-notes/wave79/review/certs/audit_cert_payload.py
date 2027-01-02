#!/usr/bin/env python3
"""Independent Wave79 certificate replay with strict manifest/schema checks.
Uses pinned Wave78 stdlib verifier's alternate MR bases and recursive proofs.
No factor discovery; use T07 live result separately for that claim.
"""
import argparse
import copy
import hashlib
import importlib.util
import json
from pathlib import Path

def need(cond, msg):
    if not cond:
        raise ValueError(msg)

def strict_load(p):
    def no_duplicates(pairs):
        d = {}
        for k,v in pairs:
            need(k not in d, 'duplicate key '+k)
            d[k]=v
        return d
    def bad_constant(x):
        raise ValueError('non-JSON constant: '+x)
    return json.loads(p.read_text(),object_pairs_hook=no_duplicates,parse_constant=bad_constant)

def schema(payload):
    need(type(payload) is dict and set(payload)=={'gen_sha256','row_factorizations','pocklington_certs_gt64'}, 'top fields')
    need(type(payload['row_factorizations']) is list and len(payload['row_factorizations'])==45,'row count')
    for r in payload['row_factorizations']:
        need(type(r) is dict and set(r)=={'row','shape','square_mult','residual','residual_bits','factors'},'row fields')
        need(type(r['shape']) is list and len(r['shape'])==4 and all(type(x) is int and x>=2 for x in r['shape']),'shape metadata')
        need(type(r['square_mult']) is int and type(r['residual_bits']) is int and type(r['factors']) is dict,'row metadata types')
    return payload

def main():
    p=argparse.ArgumentParser()
    p.add_argument('repo', type=Path)
    p.add_argument('shipped',type=Path)
    p.add_argument('--generated',type=Path)
    args=p.parse_args()
    base=args.repo/'erdos-203/astra63-frontier/waves48-63-audit-notes'
    helper=base/'wave78/review/certs/strict_replay.py'
    spec=importlib.util.spec_from_file_location('independent_w78',helper)
    m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    ledger=base/'wave77/review/residual/residual-independent.log'
    need(hashlib.sha256(ledger.read_bytes()).hexdigest()=='5ea000371404bc6b046c0eefc65963b63fa9f6f03499a642c6dbf52fcd0bce66','ledger hash')
    gen=base/'wave65/review/derived-h3/certify_beta11_h3_all_minors.py'
    need(hashlib.sha256(gen.read_bytes()).hexdigest()=='69e502a9421bd3ee49f93fc7ab90af40e154787abad5921e55d15cc5145569cd','generator hash')
    logged=[json.loads(l) for l in ledger.read_text().splitlines() if l.startswith('{')]
    shipped=schema(strict_load(args.shipped)); res=m.replay(shipped,logged)
    tests={
        'top extra':lambda o:o.__setitem__('unused',True),
        'row extra':lambda o:o['row_factorizations'][0].__setitem__('unused',True),
        'shape float':lambda o:o['row_factorizations'][0]['shape'].__setitem__(0,float(o['row_factorizations'][0]['shape'][0])),
        'row bool square':lambda o:o['row_factorizations'][0].__setitem__('square_mult',True),
        'row bool bits':lambda o:o['row_factorizations'][0].__setitem__('residual_bits',True)
    }
    rejected=[]
    for name,f in tests.items():
        mutant=copy.deepcopy(shipped);f(mutant)
        try: schema(mutant);m.replay(mutant,logged)
        except (ValueError,KeyError,TypeError):rejected.append(name)
        else: raise ValueError('mutation accepted: '+name)
    result={'status':'PASS','shipped_sha256':hashlib.sha256(args.shipped.read_bytes()).hexdigest(),'independent_stats':res,'extra_schema_mutations_rejected':rejected}
    if args.generated:
        generated=schema(strict_load(args.generated)); result['generated_stats']=m.replay(generated,logged)
        result['generated_factor_rows_equal']=generated['row_factorizations']==shipped['row_factorizations']
        result['generated_recursive_certs_equal']=generated['pocklington_certs_gt64']==shipped['pocklington_certs_gt64']
        result['generated_byte_equal']=args.generated.read_bytes()==args.shipped.read_bytes()
        result['generated_sha256']=hashlib.sha256(args.generated.read_bytes()).hexdigest()
        need(result['generated_factor_rows_equal'],'factor rows differ')
    print(json.dumps(result,sort_keys=True))
if __name__=='__main__':main()
