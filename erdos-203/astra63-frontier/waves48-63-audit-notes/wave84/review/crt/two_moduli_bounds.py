#!/usr/bin/env python3
"""Exact restricted two-moduli projected-line-pair mass from primitive order supports."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import argparse,json,math

pairs=((13,17),(17,19),(17,23),(19,23)); dirs=('0','inf','1','-1')
A=(-4,-3,-2,-1,1,2,3,4);B=tuple(range(-5,6));C=(-8,-6,-4,-3,-2,-1,0,1,2,3,4,6,8);D=(-3,-1,1,3)
def need(cond,msg):
    if not cond:raise ValueError(msg)
def lines(q):
    S=[set(range(q))-{a%q for a in A},set(range(q))-{b%q for b in B},{c%q for c in C},{d%q for d in D}]
    R={(m,i):0 for m,ss in zip(dirs,S) for i in ss}
    for x,y in product(range(q),repeat=2):
        hits=[(m,v%q) for m,v,ss in zip(dirs,(x,y,x+y,x-y),S) if v%q in ss]
        need(hits,'not a template cover')
        if len(hits)==1:R[hits[0]]+=1
    need(all(R.values()),'nonexclusive projected line')
    return dict(zip(dirs,map(len,S))),sum(R.values())
def cap(G,e):
    s=math.lcm(e,2);z=1;n=0
    while z*(s*(n+1)+1)<=G:
        n+=1;z*=s*n+1
    return n
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--tsv',type=Path,required=True);ap.add_argument('--K',type=int,required=True);ap.add_argument('--out',type=Path,required=True);args=ap.parse_args()
    K=args.K;report={}; rows={}
    for ln in args.tsv.read_text().splitlines():
        q1,q2,k,m1,m2,G=ln.split();q1,q2,k,G=int(q1),int(q2),int(k),int(G);key=(q1,q2,m1,m2,k)
        need((q1,q2) in pairs and m1 in dirs and m2 in dirs and 1<=k<=K and G>1 and key not in rows,'bad row')
        rows[key]=G
    for q1,q2 in pairs:
        key=f'{q1},{q2}'; c={}; totals=0
        for m1,m2 in product(dirs,repeat=2):
            bins=[]
            for k in range(1,K+1):
                G=rows.get((q1,q2,m1,m2,k),1)
                if G==1:continue
                n=cap(G,q1*q2*k)
                need(n>0,'integer >1 but no possible prime')
                bins.append(dict(k=k,support=str(G),cap=n))
            offset=sum((r['cap']*(F(1,r['k'])-F(1,K+1)) for r in bins),F(0))
            rec={'minimum_k_or_lower_bound':min((r['k'] for r in bins),default=K+1),'attained_minimum_within_cutoff':bool(bins),'bins':bins,'offset':str(offset)}
            if q1>=17:
                n1,_=lines(q1);n2,_=lines(q2)
                L=n1[m1]*n2[m2]
                lb=max(math.ceil((K+1)*(L-offset)),L*rec['minimum_k_or_lower_bound'])
                rec.update(required_line_pairs=L,prime_count_lower_bound=lb);totals+=lb
            c[f'{m1},{m2}']=rec
        report[key]={'direction_pairs':c}
        if q1>=17:
            n1,x1=lines(q1);n2,x2=lines(q2)
            report[key].update(required_projected_line_pairs=sum(n1.values())*sum(n2.values()),exclusive_cell_pairs=x1*x2,restricted_prime_count_lower_bound=totals)
    args.out.write_text(json.dumps({'status':'PASS','K':K,'nontrivial_bins':len(rows),'two_moduli':report},indent=2)+'\n')
if __name__=='__main__':main()
