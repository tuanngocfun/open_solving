#!/usr/bin/env python3
"""Independent finite census via SPF order minimization, no SymPy."""
import math,json,argparse
from fractions import Fraction
from pathlib import Path
def need(x,msg):
    if not x:raise ValueError(msg)
def main():
    a=argparse.ArgumentParser();a.add_argument('--input',type=Path,required=True);a.add_argument('--out',type=Path,required=True);t=a.parse_args()
    data=json.loads(t.input.read_text())['pairs'];N=200000
    spf=list(range(N+1))
    for p in range(2,math.isqrt(N)+1):
        if spf[p]!=p:continue
        for j in range(p*p,N+1,p):
            if spf[j]==j:spf[j]=p
    def joint(p):
        order=p-1;x=order;ps=[]
        while x>1:
            d=spf[x];ps.append(d)
            while x%d==0:x//=d
        for d in ps:
            while order%d==0 and pow(2,order//d,p)==pow(3,order//d,p)==1:order//=d
        return order
    def slope(p,e,q):
        a,b=pow(2,e//q,p),pow(3,e//q,p)
        if a==1:return 'inf'
        for j in range(q):
            if pow(a,j,p)==b:return '-1' if j==q-1 else str(j)
        raise ValueError('no slope')
    result={}
    for key,v in data.items():
        q,r=map(int,key.split(','));Q=q*r;rows=[]
        for p in range(Q+1,N+1,Q):
            if spf[p]!=p:continue
            e=joint(p)
            if e%Q==0:rows.append({'p':p,'e_p':e,'m1':slope(p,e,q),'m2':slope(p,e,r)})
        need(rows==v['records'],key)
        directions={'0','inf','1','-1'}
        template=[s for s in rows if s['m1'] in directions and s['m2'] in directions]
        diag=[s for s in template if s['m1']==s['m2']]
        off=[s for s in template if s['m1']!=s['m2']]
        for typ,recs in [('all',rows),('in_template',template),('diagonal',diag),('offdiagonal',off)]:
            total=sum((Fraction(1,r['e_p']) for r in recs),Fraction())
            need(str(total)==v['exact_mass'][typ] and str(total*Q)==v['exact_conditional_mass'][typ],key+typ)
        result[key]=dict(primes=len(rows),template=len(template),distinct_slopes=len({(s['m1'],s['m2']) for s in rows}))
    t.out.write_text(json.dumps(dict(status='PASS',results=result),indent=2)+'\n')
if __name__=='__main__':main()
