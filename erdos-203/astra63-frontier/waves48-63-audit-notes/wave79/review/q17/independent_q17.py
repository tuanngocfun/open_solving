#!/usr/bin/env python3
"""Independent A×B enumeration, reverse-pivot strict-C obstruction, local replacement witnesses.
Uses only the public field parameters from Wave79 T02, not the submitted solver.
"""
from itertools import combinations
from collections import Counter
import json
Q=17
N=Q*Q

def need(ok,msg):
    if not ok: raise ValueError(msg)

def centered(k):
    return [x for x in combinations(range(Q),k) if sum(x)%Q==0]

def mask(x):
    return sum(1<<k for k in x)

def independent_covers(a,b,d,m):
    # Work at C=Fq\{+1,-1}; every uncovered sum is ±1, so fix A,B FIRST
    A_all,B_all,D_all=centered(a),centered(b),centered(d)
    Dm=[(D,mask(D)) for D in D_all]
    C=tuple(sorted(set(range(Q))-{1,Q-1}))
    normalized=[]
    for A in A_all:
        Am=mask(A)
        by_y=[]
        for y in range(Q):
            ds=set()
            for c in (1,Q-1):
                if Am>>( (c-y)%Q ) &1: ds.add((c+(m-1)*y)%Q)
            by_y.append(mask(ds))
        for B in B_all:
            required=0
            for y in B:
                required|=by_y[y]
                if required.bit_count()>d: break
            else:
                for D,Dmask in Dm:
                    if required&Dmask==required:
                        normalized.append((A,B,C,D))
    def dilate(s,k):return tuple(tuple(sorted(k*x%Q for x in z)) for z in s)
    covers={dilate(s,k) for s in normalized for k in range(1,9)}
    need(len(covers)==8*len(normalized),'duplicate in normalized expansion')
    reps=sorted({min(dilate(s,k) for k in range(1,Q)) for s in covers})
    return normalized,sorted(covers),reps

def strict_c_matrix(s,m):
    A,B,C,D=map(set,s)
    idx={ (j,x):i for i,(j,x) in enumerate((j,x) for j,S in enumerate(s[:3]) for x in S)}
    eq=[]
    labels=[]
    for x in sorted(A):
        for y in sorted(B):
            if (x+m*y)%Q in D: continue
            c=(x+y)%Q
            need(c in C,'not covered')
            row=[0]*(len(idx)+1)
            row[idx[0,x]]=row[idx[1,y]]=1
            row[idx[2,c]]=-1
            row[-1]=-((x+y)//Q)
            eq.append(row)
            labels.append((x,y,c))
    return eq,labels

def obstruction(rows,labels):
    # Reverse pivot, retain original row coefficients; the returned certificate is a direct relation.
    n=len(rows[0])-1
    basis={}
    for i,original in enumerate(rows):
        r=[v%Q for v in original]
        coeff={i:1}
        for j in reversed(range(n)):
            if not r[j]:continue
            if j not in basis:
                x=pow(r[j],-1,Q)
                basis[j]=([v*x%Q for v in r],{k:v*x%Q for k,v in coeff.items() if v*x%Q})
                break
            b,bc=basis[j]
            x=r[j]
            r=[(u-x*v)%Q for u,v in zip(r,b)]
            for k,v in bc.items():
                w=(coeff.get(k,0)-x*v)%Q
                if w:coeff[k]=w
                elif k in coeff:del coeff[k]
        else:
            if not r[-1]:continue
            sums=[sum(rows[i][j]*v for i,v in coeff.items())%Q for j in range(n+1)]
            need(not any(sums[:-1]) and sums[-1]==r[-1],'invalid certificate')
            return {'rank_at_contradiction':len(basis),'rhs_mod17':r[-1],
                    'rows':[[*labels[i],v] for i,v in sorted(coeff.items())]}
    raise ValueError('no strict-C contradiction')

def witness_replacement(s,m):
    A,B,C,D=map(set,s)
    # Test cuts/unit rotations of both lifted A/B. Choose D outputs to cover uncovered pairs
    # from two omitted C projections, plus additional C if helpful. Pure C upper bound via sumset.
    # Only output a witnessed cover, not an exhaustive optimum.
    best=None
    for u in range(1,Q):
        inv=pow(u,-1,N)
        for ca in range(Q):
            AA=sorted((((u*x-ca)%Q)+ca)*inv%N for x in A)
            for cb in range(Q):
                BB=sorted((((u*y-cb)%Q)+cb)*inv%N for y in B)
                # pure sumset bound (not sufficient to certify a two-family minimum)
                CC=sorted({(x+y)%N for x in AA for y in BB})
                score=len(CC)
                if best is None or score<best[0]:
                    best=(score,AA,BB,CC)
    score,AA,BB,CC=best
    need({x%Q for x in AA}==A and {x%Q for x in BB}==B,'bad input projections')
    need(all((x+y)%N in CC for x in AA for y in BB),'bad witness')
    return {'size':score,'A':AA,'B':BB,'C':CC,'D':[]}

def main():
    out=[]
    for a,b,d,m in [(9,11,3,12),(10,11,4,4)]:
        norms,covers,reps=independent_covers(a,b,d,m)
        items=[]
        for s in covers:
            rows,labs=strict_c_matrix(s,m)
            cert=obstruction(rows,labs)
            items.append({'cover':s,'strict_c_count':len(rows),'certificate':cert})
        # replacement witnesses on canonical representatives only
        reps_out=[{'cover':s,'pure_c_witness':witness_replacement(s,m)} for s in reps]
        out.append({'shape':[a,b,15,d],'m':m,'normalized':len(norms),'full':len(covers),'orbits':len(reps),'all_inconsistent':len(items),'entries':items,'replacement_witnesses':reps_out,
                   'pure_c_sizes':dict(Counter(x['pure_c_witness']['size'] for x in reps_out))})
    need([x['full'] for x in out]==[120,104] and [x['orbits'] for x in out]==[10,10],'wrong counts')
    print(json.dumps(out,separators=(',',':')))
if __name__=='__main__': main()
