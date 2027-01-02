#!/usr/bin/env python3
"""Local negative fixtures; do not touch pinned inputs or public repo."""
import json, subprocess, sys, tempfile
from pathlib import Path
work=Path(__file__).resolve().parent
repo=Path(sys.argv[1]).resolve()
lines=(work/'known_order_census.tsv').read_text().splitlines()
a,b,c=lines[0].split('\t')
negative={
    'duplicate': lines+[lines[0]],
    'unknown_period': ['1\t'+b+'\t'+c]+lines[1:],
    'removed_support': lines[1:],
    'invalid_order': [a+'\t'+b+'\t0']+lines[1:],
}
records={}
for name,rows in negative.items():
    with tempfile.TemporaryDirectory() as d:
        p=Path(d)
        (p/'known_order_census.tsv').write_text('\n'.join(rows)+'\n')
        r=subprocess.run([sys.executable,'-B','-O',str(work/'check_exact_support.py'),str(repo),str(p)],capture_output=True,text=True)
        if r.returncode==0 or (p/'exact_support_certificate.json').exists():
            raise RuntimeError(f'bad input accepted {name}')
        records[name]={'rejected':True,'returncode':r.returncode,'reason':r.stderr.splitlines()[-1]}
print(json.dumps(records,sort_keys=True))
