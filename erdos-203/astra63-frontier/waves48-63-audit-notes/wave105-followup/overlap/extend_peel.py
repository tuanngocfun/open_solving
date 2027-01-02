import argparse, json, hashlib
from pathlib import Path
from peel import peel
from overlap import exact
p=argparse.ArgumentParser();p.add_argument('--ledger',required=True);p.add_argument('--caps',nargs='+',type=int,default=[300,400,500,600,700,800,900,1000,1100]);p.add_argument('--cols',nargs='+',type=int,default=[50]);args=p.parse_args()
raw=Path(args.ledger).read_bytes()
if hashlib.sha256(raw).hexdigest()!='52a341f4b4eef4f96cda6b1ab84b1cbf9d6ca22e91ee10ffba3d121ca1c41c5c':raise ValueError('ledger SHA mismatch')
data=json.loads(raw); support=data['support']
if data['cap']<max(args.caps):raise ValueError('ledger insufficient')
rows=[]
for M in args.caps:
    r=peel(M,support); print(M,r['initial'],len(r['remaining']),r['remaining_sum'],flush=True)
    r['fan']=[]
    for cols in args.cols:
        b=exact(2000,cols,min(M,300),pool=r['remaining'])
        b['M']=M
        b['strict']=b['base_B']<2000
        print(b,flush=True);r['fan'].append(b)
    rows.append(r)
    Path('extended_peel.json').write_text(json.dumps(rows,indent=2)+'\n')
