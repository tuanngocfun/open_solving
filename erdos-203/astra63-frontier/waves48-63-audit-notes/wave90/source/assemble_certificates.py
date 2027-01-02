#!/usr/bin/env python3
"""Reassemble the archived certificate JSON from individually reviewed rows."""
import argparse, hashlib, json
from pathlib import Path
ap=argparse.ArgumentParser()
ap.add_argument('--out',type=Path,required=True)
a=ap.parse_args()
rows=[]
for i in range(1,6):
    shard=json.loads((Path(__file__).parent/f'certificates_{i:02}.json').read_text())
    rows.extend(shard['rows'])
if len(rows)!=45 or len({r['L'] for r in rows})!=45:
    raise ValueError('certificate cohort mismatch')
data=(json.dumps({'wave':'W90','status':'PASS','count':45,'rows':rows},indent=2)+'\n').encode()
if hashlib.sha256(data).hexdigest()!='a398203b77f374d35e3d3d5ca60dda1213728f5f5942898385c7777e052190bd':
    raise ValueError('original certificate byte hash mismatch')
a.out.write_bytes(data)
