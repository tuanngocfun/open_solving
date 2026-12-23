#!/usr/bin/env python3
"""Independent all-proper-divisor support and modular power bucket check."""
import sys,json
from pathlib import Path
HERE=Path(__file__).resolve().parent
from audit_base import audit
src={}
for fname in ('scan.jsonl','scan_extended.jsonl'):
    for line in (HERE/fname).read_text().splitlines():
        row=json.loads(line);src[row['q']]=row
for q,row in sorted(src.items()):
    c=row['best_certificate'];x,w=audit(q,1,c['B'])
    if x!=c['caps'] or (c['witness'][0],c['witness'][2]) not in w:
        raise RuntimeError(f'mismatch q={q}: {x,w} vs {c}')
print('PASS independent all-order support and central coefficient')
