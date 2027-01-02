#!/usr/bin/env python3
"""Exact finite-field Lagrange moment checks; no imported subject implementation."""
import functools,itertools,json,math
from pathlib import Path

def choose(n,k): return math.comb(n,k) if 0<=k<=n else 0

@functools.lru_cache(None)
def U(c,d,s,e,p):
    if c<0 or d<0 or s<0 or s>c+d:return 0
    return sum(choose(c,s-j)*choose(d,j)*pow(e,j,p) for j in range(max(0,s-c),min(s,d)+1))%p

def moments(S,w,p):
    h=[1]+[0]*w
    for x in S:
        for i in range(1,w+1): h[i]=(h[i]+x*h[i-1])%p
    return h

def signed_elem(S,w,p):
    h=[1]+[0]*w
    for x in S:
        for i in range(w,0,-1): h[i]=(h[i]-x*h[i-1])%p
    return h

def check_cover(p,m,A,B,C,D):
    a,b,c,d=map(len,(A,B,C,D)); N=c+d;e=pow(m,-1,p)
    if N!=a+b-2: raise ValueError("degree condition failed")
    if any((x+y)%p not in C and (x+m*y)%p not in D for x in A for y in B): raise ValueError("not a cover")
    ha,hb=moments(A,N,p),moments(B,N,p)
    hc,hd=signed_elem(C,N,p),signed_elem(D,N,p)
    hd=[v*pow(e,i,p)%p for i,v in enumerate(hd)]
    actual=[]
    for w in range(N+1):
        rows=[]
        for s in range(a-1-w,a):
            val=0
            for i in range(w+1):
                for j in range(w-i+1):
                    for l in range(w-i-j+1):
                        h=w-i-j-l
                        val += ha[i]*hb[j]*hc[l]*hd[h]*U(c-l,d-h,s+i,e,p)
            rows.append(val%p)
        actual.append(rows)
    if any(any(r) for r in actual): raise RuntimeError("actual moment identity failed")
    # W105 invented extra rows at r=1 if first moments vanish.
    if any(v[1] for v in (ha,hb,hc,hd)): extra=None
    else:
        extra=[(ha[2]*U(c,d,s+2,e,p)+hb[2]*U(c,d,s,e,p)+hc[2]*U(c-2,d,s,e,p)+hd[2]*U(c,d-2,s,e,p))%p for s in range(N-1)]
    return {'p':p,'m':m,'sizes':[a,b,c,d],'sets':[list(A),list(B),list(C),list(D)],'h2':[v[2] for v in (ha,hb,hc,hd)],'h3':[v[3] for v in (ha,hb,hc,hd)],'N':N,'all_true_rows_zero':sum(len(r) for r in actual),'w2_true_rows':actual[2],'w2_extra_rows':extra,'w3_first_row_A_coefficient':U(c,d,a-1,e,p),'w0_coefficient':U(c,d,a-1,e,p)}

def solve(A,b,p):
    R=[[x%p for x in row]+[z%p] for row,z in zip(A,b)]
    n=len(A[0]); k=0;piv=[]
    for j in range(n):
        z=next((i for i in range(k,len(R)) if R[i][j]),None)
        if z is None:continue
        R[k],R[z]=R[z],R[k];f=pow(R[k][j],-1,p)
        R[k]=[v*f%p for v in R[k]]
        for i in range(len(R)):
            if i!=k:
                f=R[i][j]
                R[i]=[(x-f*y)%p for x,y in zip(R[i],R[k])]
        piv.append(j);k+=1
    if any(not any(row[:n]) and row[n] for row in R):return len(piv),None
    v=[0]*n
    for i,j in enumerate(piv): v[j]=R[i][n]
    return len(piv),v

def model(p,e,c,h2,h3,cap=6):
    N=2*c; seqs=[[1,0]+[0]*(cap-1) for _ in range(4)]
    for w in range(2,cap+1): seqs[0][w]=(h2*seqs[0][w-2]+(h3*seqs[0][w-3] if w>=3 else 0))%p
    for w in range(2,cap+1):
        rows=list(range(2-w,3))
        active=[1]+([2,3] if w<=c else [])
        A=[];rhs=[]
        for s in rows:
            col={1:U(c,c,s,e,p),2:U(c-w,c,s,e,p),3:U(c,c-w,s,e,p)}
            A.append([col[j] for j in active])
            total=0
            for i in range(w+1):
                for j in range(w-i+1):
                    for l in range(w-i-j+1):
                        h=w-i-j-l
                        if w in (j,l,h):continue
                        total+=seqs[0][i]*seqs[1][j]*seqs[2][l]*seqs[3][h]*U(c-l,c-h,s+i,e,p)
            rhs.append(-total%p)
        rank,sol=solve(A,rhs,p)
        if sol is None:
            detail={}
            if len(active)==1:
                i=next(i for i,row in enumerate(A) if row[0])
                v=rhs[i]*pow(A[i][0],-1,p)%p
                detail={'required_Bw_from_row':rows[i],'Bw':v,'mismatch_rows':[[z,(row[0]*v-b)%p] for z,row,b in zip(rows,A,rhs) if (row[0]*v-b)%p]}
            return ['INCONSISTENT',w,rank,len(active),detail]
        if rank<len(active):return ['UNDERDETERMINED',w,rank,len(active)]
        for idx,x in zip(active,sol):seqs[idx][w]=x
    return ['SURVIVES',cap]

def main():
    tests=[
      check_cover(7,1,(0,1,6),tuple(range(1,7)),(0,1,6),(2,3,4,5)),
      check_cover(11,2,(1,2,8),tuple(range(1,11)),(5,7,10),(0,3,4,5,6,7,9,10)),
    ]
    # actual admissible balanced slope restricted to prescribed arithmetic eps and q greater than b.
    primes=[p for p in range(5,10001) if all(p%d for d in range(2,math.isqrt(p)+1))]
    rows=[]
    for c in range(4,42):
        a,b=3,2*c-1
        for p in primes:
            if p<=b:continue
            e=-(pow(2,a,p)*pow(3,b,p))%p
            if e in (0,1,p-1) or U(c,c,2,e,p):continue
            T=c*(1+e)%p
            M=[[U(c-1,c,s,e,p),U(c,c-1,s,e,p)] for s in (1,2)]
            det=(M[0][0]*M[1][1]-M[0][1]*M[1][0])%p
            if not det or det!=(1-e)*(T-1)*(T-e)%p:
                raise RuntimeError(f"centering determinant failure {p,c,e}")
            # All three nontrivial homogeneous monomial branches. For h2,h3≠0,
            # vanishing at w4, w5 is independent of their particular nonzero values;
            # w6 mixes h2^3 and h3^2, so unit representative cannot classify that branch.
            branches={'h2_nonzero_h3_zero':model(p,e,c,1,0),
                      'h2_zero_h3_nonzero':model(p,e,c,0,1),
                      'both_nonzero_through_w5':model(p,e,c,1,1,5)}
            rows.append({'p':p,'c':c,'b':b,'eps':e,'m':pow(e,-1,p),'centering_determinant':det,'branches':branches})
    summary={}
    for row in rows:
        for k,v in row['branches'].items():
            summary.setdefault(k,{});s=f'{v[0]}_w{v[1]}'
            summary[k][s]=summary[k].get(s,0)+1
    # Guard decisive new certificate; if modified code changes any expected row, fail closed.
    new=[r for r in rows if r['c']==4]
    if [(r['p'],[v[:2] for v in r['branches'].values()]) for r in new] != [(29,[['INCONSISTENT',6],['INCONSISTENT',6],['INCONSISTENT',5]]),(607,[['INCONSISTENT',6],['INCONSISTENT',6],['INCONSISTENT',5]])]:
        raise RuntimeError("decisive balanced exclusions changed")
    print(json.dumps({'actual_covers':tests,'balanced_arithmetic_scope':{'c_range':[4,41],'p_range':[5,10000],'p_gt_b':True,'eps_excludes':[0,1,-1],'actual_root_rows':len(rows),'summary':summary},'rows':rows},indent=2))
if __name__=='__main__': main()
