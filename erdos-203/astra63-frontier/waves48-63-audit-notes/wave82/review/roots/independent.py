#!/usr/bin/env python3
"""Independent coefficient extractor (binomial formula), dense modular polys,
row elimination and finite branch replay. Nonzero h2 and zero h2 branches
separate. No claim about nonunique branches."""
import argparse,json,itertools,math,sys
from pathlib import Path
from functools import lru_cache
from collections import Counter

@lru_cache(None)
def coeff(sh,m,q,k,t,ds):
    a,b,c,d=sh
    u=a-1-k+t+ds[0]; v=b-1-t+ds[1]
    c-=ds[2]; d-=ds[3]
    if min(u,v,c,d)<0 or u+v!=c+d: return 0
    return sum(math.comb(c,v-j)*math.comb(d,j)*pow(m,j,q) for j in range(max(0,v-c),min(d,v)+1))%q

def matrix(sh,m,q,k):
    return [[coeff(sh,m,q,k,t,tuple(k*(j==i) for j in range(4))) for i in range(4)] for t in range(k+1)]

def norm(a,q):
    a=[x%q for x in a]
    while a and not a[-1]:a.pop()
    return tuple(a)
def add(a,b,q):
    return norm([x+y for x,y in itertools.zip_longest(a,b,fillvalue=0)],q)
def scale(a,s,q):return norm([s*x for x in a],q)
def mul(a,b,q):
    if not a or not b:return ()
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return norm(c,q)
def rem(a,b,q):
    if not b:return a
    while len(a)>=len(b):
        v=-a[-1]*pow(b[-1],-1,q)%q
        a=add(a,(0,)*(len(a)-len(b))+scale(b,v,q),q)
    return a
def gcd(a,b,q):
    while b:a,b=b,rem(a,b,q)
    return scale(a,pow(a[-1],-1,q),q) if a else ()

def lin(a,b,q):
    # Apply separate echelon elimination to solve polynomial RHS.
    a=[list(x) for x in a]; b=list(b); p=[]; r=0
    for j in range(len(a[0])):
        i=next((i for i in range(r,len(a)) if a[i][j]%q),None)
        if i is None:continue
        a[r],a[i]=a[i],a[r];b[r],b[i]=b[i],b[r]
        v=pow(a[r][j],-1,q); a[r]=[x*v%q for x in a[r]];b[r]=scale(b[r],v,q)
        for i in range(r+1,len(a)):
            v=-a[i][j]%q
            if v:
                a[i]=[(x+v*y)%q for x,y in zip(a[i],a[r])]
                b[i]=add(b[i],scale(b[r],v,q),q)
        p.append(j);r+=1
    return a,b,p

def backsolve(a,b,p,q,free=None):
    n=len(a[0]); result=[()]*n
    if free is not None:result[free]=(1,)
    for i,j in reversed(list(enumerate(p))):
        z=b[i]
        for l in range(j+1,n):z=add(z,scale(result[l],-a[i][l],q),q)
        result[j]=z
    return result

def ker(a,q):
    r,b,p=lin(a,[()]*len(a),q)
    return [backsolve(r,b,p,q,j) for j in range(len(a[0])) if j not in p]

def comps(n,k=4):
    if k==1:
        yield (n,);return
    for i in range(n+1):
        for rr in comps(n-i,k-1):yield (i,)+rr
def tail(h,k,q):
    # Degree-cap A/B: coefficient of reciprocal at k must vanish.
    e=[(1,)]
    for n in range(1,k+1):
        s=()
        for i in range(1,min(n,len(h)-1)+1):s=add(s,mul(h[i],e[n-i],q),q)
        e.append(scale(s,-1,q))
    return e[k]

def run(sh,q,m,mode,limit=14,branch4=None):
    K2=ker(matrix(sh,m,q,2),q)
    act=[j for j in range(4) if sh[j]>=3]
    K3=ker([[r[j] for j in act] for r in matrix(sh,m,q,3)],q)
    if len(K2)!=1:return ('rank2',0)
    if len(K3)>1:return ('ambiguous3',0)
    h=[[(1,),(),(K2[0][j] if mode=='nonzero2' else ())] for j in range(4)]
    for j in range(4):
        k3=K3[0][act.index(j)] if K3 and j in act else ()
        h[j].append((0,)+k3 if k3 and mode=='nonzero2' else k3 if mode=='zero2_nonzero3' else ())
    G=()
    for k in range(4,limit+1):
        M=matrix(sh,m,q,k)
        ac=[j for j in range(4) if sh[j]>=k]
        tails=[tail(h[j],k,q) if j<2 and j not in ac else () for j in range(4)]
        rhs=[]
        for t in range(k+1):
            s=()
            for ds in comps(k):
                if max(ds)==k:continue
                z=(1,)
                for j,i in enumerate(ds):
                    z=mul(z,h[j][i],q)
                    if not z:break
                if z:s=add(s,scale(z,coeff(sh,m,q,k,t,ds),q),q)
            for j,ta in enumerate(tails):s=add(s,scale(ta,M[t][j],q),q)
            rhs.append(scale(s,-1,q))
        a,b,p=lin([[row[j] for j in ac] for row in M],rhs,q)
        for v in b[len(p):]:G=gcd(G,v,q)
        if G==(1,):return ('eliminated',k)
        if len(p)!=len(ac):
            if branch4 is not None and mode=='zero2_zero3' and k==4 and len(ac)-len(p)==1 and not any(b):
                free=next(j for j in range(len(ac)) if j not in p)
                sol=backsolve(a,b,p,q,free if branch4 else None)
            else:return ('nonunique',k)
        else:sol=backsolve(a,b,p,q)
        for j in range(4):h[j].append(rem(sol[ac.index(j)],G,q) if j in ac else tails[j])
    if mode=='zero2_zero3' and all(not h[j][i] for j in range(4) for i in range(1,min(sh[j]+1,len(h[j])))):return ('all_roots_zero',limit)
    return ('survived',limit)

def main():
    parser=argparse.ArgumentParser(); parser.add_argument('--repo',required=True); parser.add_argument('--out',required=True); args=parser.parse_args()
    repo=Path(args.repo); base=repo/'erdos-203/astra63-frontier/waves48-63-audit-notes/wave81/review'
    specs=json.loads((base/'council/specialization_roots.json').read_text())['rows']
    e8=[r for r in json.loads((base/'w56/exception_attack.json').read_text())['records'] if r['result']!='eliminated_v3zero']
    result={}
    for name,rows in [('specialization78',specs),('exceptions8',e8)]:
        vals=[]
        for x in rows:
            sh=tuple(x['shape']); q=int(x['q']); m=int(x['m'])
            ac=[j for j in range(4) if sh[j]>=3]
            k3=len(ker([[rr[j] for j in ac] for rr in matrix(sh,m,q,3)],q))
            item={'shape':sh,'q':q,'m':m,'M3_nullity':k3}
            for mode in ('nonzero2','zero2_nonzero3','zero2_zero3'):
                item[mode]=('impossible_nonzero3',3) if mode=='zero2_nonzero3' and k3==0 else run(sh,q,m,mode)
            if item['zero2_zero3'][0]=='nonunique' and item['zero2_zero3'][1]==4:
                item['zero2_zero3_h4zero']=run(sh,q,m,'zero2_zero3',branch4=False)
                item['zero2_zero3_h4nonzero']=run(sh,q,m,'zero2_zero3',branch4=True)
            vals.append(item)
        result[name]=vals
    print(json.dumps({k:{mode:{str(x):n for x,n in Counter(tuple(row[mode]) for row in v).items()} for mode in ('nonzero2','zero2_nonzero3','zero2_zero3')} for k,v in result.items()},indent=2))
    Path(args.out).write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
