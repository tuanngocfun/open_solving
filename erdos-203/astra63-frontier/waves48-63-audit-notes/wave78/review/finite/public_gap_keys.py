"""Emit all 85 public W64-minus-W62 keys from the two pinned public files."""
import hashlib,sys
from pathlib import Path
repo=Path(sys.argv[1])
base=repo/'erdos-203/astra63-frontier/waves48-63-audit-notes/wave67/provenance-w64/selected'
paths=[base/'wave_64/w64_s3/replay_inputs/s19_in95_100.txt',base/'wave_62/w62_s5_dir2_s19/s19_in95_100.txt']
pins=['89a72e2e837fc82d1ff2f928858cea6fe4754475e568479a2c1a9bbb74b9f77d','668b1e51489f8ddb5521cf6abeb621d38b511b3afc4ed3e3f26a3d53cb4243b8']
rows=[]
for p,h,n in zip(paths,pins,[191,106]):
    raw=p.read_bytes()
    keys=[int(x) for x in raw.split()]
    if hashlib.sha256(raw).hexdigest()!=h or len(keys)!=n or len(set(keys))!=n:
        raise SystemExit('pin or count mismatch')
    rows.append(set(keys))
a,b=rows
gap=sorted(a-b)
if not b<=a or len(gap)!=85 or gap[0]!=10668000 or gap[-1]!=10813680:
    raise SystemExit('public gap mismatch')
print(*gap)
