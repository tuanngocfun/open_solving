#!/usr/bin/env python3
"""Test extra metadata-only cases against the original W79 verifier."""
import argparse
import copy
import importlib.util
import json
from pathlib import Path

def main():
    p=argparse.ArgumentParser()
    p.add_argument('repo',type=Path);p.add_argument('source',type=Path);p.add_argument('certificate',type=Path)
    a=p.parse_args()
    s=importlib.util.spec_from_file_location('w79_t07',a.source)
    m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
    base=a.repo/'erdos-203/astra63-frontier/waves48-63-audit-notes'
    rows=[json.loads(l) for l in (base/'wave77/review/residual/residual-independent.log').read_text().splitlines() if l.startswith('{')]
    payload=m.strict_json_loads(a.certificate.read_text())
    results=[]
    for name,mutate in [
        ('extra top field',lambda o:o.__setitem__('unexpected',True)),
        ('extra row field',lambda o:o['row_factorizations'][0].__setitem__('unexpected',True)),
        ('float shape component',lambda o:o['row_factorizations'][0]['shape'].__setitem__(0,float(o['row_factorizations'][0]['shape'][0]))),
        ('bool row square',lambda o:o['row_factorizations'][0].__setitem__('square_mult',True)),
        ('bool row bits',lambda o:o['row_factorizations'][0].__setitem__('residual_bits',True)),
    ]:
        o=copy.deepcopy(payload);mutate(o)
        try:
            m.strict_verify_payload(o,rows)
            results.append({'mutation':name,'accepted':True})
        except (ValueError,KeyError,TypeError) as e:results.append({'mutation':name,'accepted':False,'reason':str(e)})
    print(json.dumps({'scope':'metadata-only; no false primality statement demonstrated','results':results},sort_keys=True))
if __name__=='__main__':main()
