from fractions import Fraction
from itertools import product
from math import gcd,lcm
import argparse,json,hashlib
from pathlib import Path
from peel import peel

def project(rem,m=60):
    centres=[5,7,11,13]
    P=lcm(*rem.values())
    if P%m:raise ValueError('M does not divide lcm')
    n=m*m;full=(1<<n)-1
    groups={}; cf=[]
    for p,e in rem.items():
        d=gcd(e,m)
        a=pow(2,e//d,p);b=pow(3,e//d,p); mask={}
        ar=[pow(a,i,p) for i in range(m)];br=[pow(b,j,p) for j in range(m)]
        for i in range(m):
            for j in range(m):
                r=ar[i]*br[j]%p
                mask[r]=mask.get(r,0)|(1<<(m*i+j))
        if len(mask)!=d:raise RuntimeError('d mismatch')
        ff=tuple(sorted(mask.values()))
        if p in centres:
            if d!=e:raise RuntimeError('centre not exact')
            cf.append((0,)+ff)
        else:groups[ff]=groups.get(ff,0)+d*(P//e)
    mx=0; states=0
    for fs in product(*cf):
        u=0
        for f in fs:u|=f
        r=full^u
        score=u.bit_count()*P
        for ff,w in groups.items():score+=max((r&f).bit_count() for f in ff)*w
        mx=max(mx,score);states+=1
    return {'quotient':m,'all_states':states,'groups':len(groups),'bound':str(Fraction(mx,n*P)), 'strict':mx<n*P}
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--ledger',required=True);p.add_argument('--caps',nargs='+',type=int);a=p.parse_args()
 raw=Path(a.ledger).read_bytes()
 if hashlib.sha256(raw).hexdigest()!='52a341f4b4eef4f96cda6b1ab84b1cbf9d6ca22e91ee10ffba3d121ca1c41c5c':raise ValueError('ledger SHA mismatch')
 data=json.loads(raw);rows=[]
 if data['cap']<max(a.caps):raise ValueError('ledger insufficient')
 for cap in a.caps:
    r=peel(cap,data['support']);r['projection']=project(r['remaining']);rows.append(r)
    print(cap,len(r['remaining']),r['projection'],flush=True)
    Path('quotient.json').write_text(json.dumps(rows,indent=2)+'\n')
