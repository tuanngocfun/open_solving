#!/usr/bin/env python3
"""Independent direct witness and determinant-based rank check; no T01 imports."""
import argparse, collections, itertools, json, math
from pathlib import Path

def require(ok, why):
    if not ok:
        raise ValueError(why)
def det(rows,q):
    n=len(rows)
    return sum((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n)) * math.prod(rows[i][p[i]] for i in range(n)) for p in itertools.permutations(range(n))) % q
def rank(M,q):
    for k in range(min(len(M), len(M[0])),0,-1):
        for ii in itertools.combinations(range(len(M)),k):
            for jj in itertools.combinations(range(len(M[0])),k):
                if det([[M[i][j] for j in jj] for i in ii],q):
                    return k
    return 0
def cf(shape,k,t,m,q,idx):
    a,b,c,d=shape
    ds=[0]*4; ds[idx]=k
    u=a-1-k+t+ds[0]; v=b-1-t+ds[1]; c-=ds[2]; d-=ds[3]
    if min(u,v,c,d)<0 or u+v!=c+d:
        return 0
    # Direct binomial convolution, independent of source polynomial library
    return sum(math.comb(c,v-j)*math.comb(d,j)*pow(m,j,q) for j in range(max(0,v-c),min(v,d)+1)) % q
def verify(row):
    q,m,shape = row['q'],row['m'],row['shape']
    A,B,C,D=(set(row[k]) for k in 'ABCD')
    require([len(s) for s in (A,B,C,D)]==shape, 'bad cardinality')
    require(all(len(row[k])==len(set(row[k])) for k in 'ABCD'),'duplicates')
    require(all(0<=v<q for s in (A,B,C,D) for v in s),'bad residue')
    kinds=collections.Counter(((a+b)%q in C,(a+m*b)%q in D) for a in A for b in B)
    require(kinds[False,False]==0,'uncovered')
    sums=[[sum(v**r for v in s)%q for s in (A,B,C,D)] for r in (1,2,3)]
    M=[[cf(shape,2,t,m,q,j) for j in range(4)] for t in range(3)]
    h2=[(sum(v*v for v in s)*pow(2,-1,q)*sgn)%q for s,sgn in zip((A,B,C,D),(1,1,-1,-1))]
    require(sums[0]==[0]*4,'not centered')
    require(all(sum(x*y for x,y in zip(r,h2))%q==0 for r in M),'h2 not in kernel')
    return dict(q=q,m=m,shape=shape,rank=rank(M,q),matrix=M,h2=h2,powers=sums,counts={'sum_only':kinds[True,False],'diff_only':kinds[False,True],'both':kinds[True,True],'uncovered':kinds[False,False]})
def lin(A,b,q):
    rows=[list(a)+[v] for a,v in zip(A,b)]
    n=len(A[0]); piv=[]; k=0
    for j in range(n):
        h=next((i for i in range(k,len(rows)) if rows[i][j]%q),None)
        if h is None: continue
        rows[k],rows[h]=rows[h],rows[k]
        z=pow(rows[k][j]%q,-1,q); rows[k]=[z*v%q for v in rows[k]]
        for i in range(len(rows)):
            if i!=k:
                z=rows[i][j]; rows[i]=[(a-z*b)%q for a,b in zip(rows[i],rows[k])]
        piv.append(j); k+=1
    consistent=all(not r[-1] for r in rows[k:])
    return consistent, rows, piv
def general_cf(shape,k,t,m,q,ds):
    a,b,c,d=shape
    u=a-1-k+t+ds[0]; v=b-1-t+ds[1]; c-=ds[2]; d-=ds[3]
    if min(u,v,c,d)<0 or u+v!=c+d:return 0
    return sum(math.comb(c,v-j)*math.comb(d,j)*pow(m,j,q) for j in range(max(0,v-c),min(v,d)+1))%q
def recip_tail(h,k,q):
    E=[1]
    for n in range(1,k):
        E.append(-sum(h[i]*E[n-i] for i in range(1,n+1))%q)
    return -sum(h[i]*E[k-i] for i in range(1,k))%q
def h4_branch(shape,q,m,nonzero):
    h=[[1,0,0,0] for _ in shape]
    for k in range(4,15):
        M=[[cf(shape,k,t,m,q,j) for j in range(4)] for t in range(k+1)]
        act=[j for j in range(4) if shape[j]>=k]
        tail=[recip_tail(h[j],k,q) if j<2 and j not in act else 0 for j in range(4)]
        rhs=[]
        for t in range(k+1):
            total=sum(tail[j]*M[t][j] for j in range(4))
            for d0 in range(k):
                for d1 in range(k-d0+1):
                    for d2 in range(k-d0-d1+1):
                        d3=k-d0-d1-d2
                        ds=(d0,d1,d2,d3)
                        if max(ds)>=k:continue
                        total+=math.prod(h[j][ds[j]] for j in range(4))*general_cf(shape,k,t,m,q,ds)
            rhs.append(-total%q)
        mat=[[mr[j] for j in act] for mr in M]
        ok,rows,piv=lin(mat,rhs,q)
        if not ok:return ('eliminated',k)
        sol=[0]*len(act)
        free=list(set(range(len(act)))-set(piv))
        if k==4:
            require(len(free)==1,'bad h4 nullity')
            sol[free[0]]=int(nonzero)
        else:require(not free,'later nonunique')
        for i,j in enumerate(piv):
            sol[j]=(rows[i][-1]-sum(rows[i][l]*sol[l] for l in free))%q
        for j in range(4):h[j].append(sol[act.index(j)] if j in act else tail[j])
    require(all(not v for j in (0,1) for v in h[j][1:shape[j]+1]),'not all A/B reciprocals zero')
    return ('all_roots_zero',14)
def key(r): return (tuple(r['shape']),r['q'],r['m'])
def main():
    p=argparse.ArgumentParser();p.add_argument('--roots',required=True);p.add_argument('--out',required=True);args=p.parse_args()
    roots=Path(args.roots)
    r=json.loads((roots/'rank2_search.json').read_text())
    src=json.loads((roots/'t01_replay.json').read_text())
    alt=json.loads((roots/'independent.json').read_text())
    result=[verify(x) for x in r]
    require(all(x['rank']==2 for x in result),'not rank2')
    spec=src['specialization_78_partition']; exc=src['exceptions_8_partition']
    kk={key(x) for x in r}
    undec=spec.get('undecided',spec.get('undecided_rank2',[]))
    require(kk=={key(x) for x in undec},'not exact residual keys')
    for part,n,ni,nc in [('specialization78',78,74,4),('exceptions8',8,4,4)]:
        rows=alt[part]
        require(len({key(x) for x in rows})==n,'bad ledger count')
        elim=[x for x in rows if x['nonzero2'][0]=='eliminated']
        require(len(elim)==ni,'bad elimination count')
        require(all(x['zero2_nonzero3'][0] in ('eliminated','impossible_nonzero3') for x in elim),'zero2 nonzero3 branch uncovered')
        for x in elim:
            if x['zero2_zero3'][0]=='all_roots_zero':continue
            require(x['zero2_zero3']==['nonunique',4],'unexpected extra branch')
            pair=[h4_branch(x['shape'],x['q'],x['m'],v) for v in (False,True)]
            require(pair==[('all_roots_zero',14),('eliminated',8)],'h4 peer discrepancy')
            result.append(dict(shape=x['shape'],q=x['q'],m=x['m'],h4zero=pair[0],h4nonzero=pair[1]))
        require(all(max(x['shape'][:2])<=14 for x in elim),'truncated A/B')
        require(n-ni==nc,'partition arithmetic')
    Path(args.out).write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__': main()
