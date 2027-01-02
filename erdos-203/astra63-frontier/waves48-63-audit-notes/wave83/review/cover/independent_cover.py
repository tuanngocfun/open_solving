#!/usr/bin/env python3
"""Independent dense-residue and integral-anchor check of W83 T02."""
from itertools import product, combinations
from pathlib import Path
import json
import argparse

A=(-4,-3,-2,-1,1,2,3,4)
B=tuple(range(-5,6))
C=(-8,-6,-4,-3,-2,-1,0,1,2,3,4,6,8)
D=(-3,-1,1,3)
families={'A':A,'B':B,'C':C,'D':D}
labels=[(k,v) for k,vals in families.items() for v in vals]
idx={lab:i for i,lab in enumerate(labels)}
ab=list(product(A,B))
outputs=labels[19:]

def require(test,label):
    if not test:raise RuntimeError(label)

def pairs(q):
    cm={c%q:c for c in C};dm={d%q:d for d in D}
    require(len(cm)==13 and len(dm)==4,'distinct output residues')
    cs={};ds={};bo={}
    for a,b in ab:
        c=cm.get((a+b)%q);d=dm.get((a-b)%q)
        if c is None and d is None:raise RuntimeError('uncovered')
        if c is not None and d is not None:bo[a,b]=(c,d)
        elif c is not None:cs[a,b]=c
        else:ds[a,b]=d
    return cs,ds,bo

def rows(q,cs,ds):
    ret=[]
    for family,items in [('C',cs),('D',ds)]:
        sig=1 if family=='C' else -1
        for (a,b),v in items.items():
            row=[0]*37
            row[idx['A',a]]=1;row[idx['B',b]]=sig;row[idx[family,v]]=-1
            rem=a+sig*b-v
            require(rem%q==0,'residue equation')
            row[-1]=-(rem//q)-(b if family=='D' else 0)
            ret.append(((family,v),row))
    return ret

def rank(rows,q):
    # Dense row echelon with full pivot-column loop, independent from sparse submitted algorithm.
    M=[list(map(lambda x:x%q,r)) for r in rows]
    rank=0
    for j in range(37):
        p=next((i for i in range(rank,len(M)) if M[i][j]),None)
        if p is None:continue
        M[rank],M[p]=M[p],M[rank]
        inv=pow(M[rank][j],-1,q)
        M[rank]=[x*inv%q for x in M[rank]]
        for i in range(rank+1,len(M)):
            if M[i][j]:
                f=M[i][j]
                M[i]=[(x-f*y)%q for x,y in zip(M[i],M[rank])]
        rank+=1
        if j==36:return rank-1,rank,False
    return rank,rank,True

def determinant(M):
    # Fraction-free Bareiss determinant.
    M=[r[:] for r in M]; n=len(M);sgn=1; den=1
    for i in range(n-1):
        p=next((j for j in range(i,n) if M[j][i]),None)
        if p is None:return 0
        if p!=i:M[p],M[i]=M[i],M[p];sgn=-sgn
        piv=M[i][i]
        for j in range(i+1,n):
            for k in range(i+1,n):
                x=M[j][k]*piv-M[j][i]*M[i][k]
                require(x%den==0,'Bareiss exact division')
                M[j][k]=x//den
            M[j][i]=0
        den=piv
    return sgn*M[-1][-1]

def main():
    par=argparse.ArgumentParser();par.add_argument('--out',required=True);args=par.parse_args()
    cls={}
    for q in [17,19,23,29,31]:
        cs,ds,bo=pairs(q)
        M=rows(q,cs,ds)
        mp={**{ab:('C',v) for ab,v in cs.items()},**{ab:('D',v) for ab,v in ds.items()}}
        rectangles=[]
        for a1,a2 in combinations(A,2):
            for b1,b2 in combinations(B,2):
                x=mp.get((a1,b1));y=mp.get((a1,b2));z=mp.get((a2,b1));w=mp.get((a2,b2))
                if x is not None and y is not None and x==w and y==z and x[0]!=y[0]:
                    require((b1-b2)%q!=0,'unit b diff')
                    rectangles.append({x,y})
        hits={k: [s for s in combinations(outputs,k) if all(set(s)&r for r in rectangles)] for k in range(1,5)}
        require(all(not hits[k] for k in (1,2,3)) and hits[4]==[tuple(('D',d) for d in D)],'hitting sets')
        outcome=rank([row for _,row in M],q)
        expect=(60,14,14,74,16) if q==17 else (60,16,12,76,22)
        require((len(cs),len(ds),len(bo),len(M),len(rectangles))==expect, 'classification')
        require(outcome==(33,34,False),'rank')
        item={'c_only':len(cs),'d_only':len(ds),'both':len(bo),'rows':len(M),'rectangles':len(rectangles),'rank':list(outcome),'min_hitting_sets':hits[4]}
        if q==17:
            counts={}
            for k in range(1,4):
                count=ok=0
                for omitted in combinations(outputs,k):
                    reduced=[row for lab,row in M if lab not in omitted]
                    _,_,consistent=rank(reduced,q)
                    count+=1
                    ok+=int(consistent)
                counts[k]=[count,ok]
            require(counts=={1:[17,0],2:[136,0],3:[680,0]},'omission tests')
            item['omission_tests']=counts
        cls[str(q)]=item
    # Use different free coordinates A_-4, B_-5, B_-4, of determinant 1.
    free=[idx['A',-4],idx['B',-5],idx['B',-4]]
    cols=[j for j in range(32) if j not in free]
    affine=[[int(f in 'AC'),int(f in 'BC'),v] for f,v in labels[:32]]
    require(determinant([affine[j] for j in free])==1,'anchor determinant')
    cs,ds,bo=pairs(17)
    full=[r[:32] for _,r in rows(17,cs,{})]
    for row in full:
        require(all(sum(row[j]*affine[j][k] for j in range(32))==0 for k in range(3)),'affine kernel')
    work=[([row[j] for j in cols],i) for i,row in enumerate(full)]
    selected=[];unit_count=0
    for j in range(len(cols)):
        p=next((i for i,(row,_) in enumerate(work) if abs(row[j])==1),None)
        require(p is not None,'unit pivot')
        rp,original=work.pop(p);unit_count+=1;selected.append(original)
        piv=rp[j]
        work=[([x-v[j]*piv*y for x,y in zip(v,rp)],ori) for v,ori in work]
    require(all(not any(r) for r,_ in work),'residual row')
    minor=determinant([[full[i][j] for j in cols] for i in selected])
    require(abs(minor)==1,'unit minor')
    wrapped=[(a,b,c,d) for (a,b),(c,d) in bo.items() if a+b not in C]
    require(wrapped==[(-4,-5,8,1),(4,5,-8,-1)],'wrap pairs')
    needs=[(a,b) for a,b in ab if a+b not in C]
    multiplicity=[sum(a-b==d for a,b in needs) for d in D]
    require(multiplicity==[3,5,5,3],'D lift multiplicities')
    for d in D:
        bs=[b for a,b in needs if a-b==d]
        require(len(bs)==len(set(bs)) and all(0<abs(x-y)<17 for x,y in combinations(bs,2)),'D injectivity')
    # Independently test exact 90 W83 cases plus exhaustive all tilt coefficients for q=17,19 depth2.
    examples=0
    for q in (17,19,23,29,31):
        for r in (2,3,4):
            n=q**r
            for v in range(1,r):
                for t in (1,2,q-1):
                    m=-1+q**v*t
                    dl={(a+m*b)%n for a,b in needs}
                    cl={c%n for c in C}
                    require(len(dl)==16 and len(cl)==13 and len(cl|dl)==29,'sharpness')
                    require(all((a+b)%n in cl or (a+m*b)%n in dl for a,b in ab),'cover')
                    examples+=1
    require(examples==90,'90 cases')
    extra=0
    for q in (17,19):
        n=q*q
        for t in range(1,q):
            m=-1+q*t
            dl={(a+m*b)%n for a,b in needs};cl={c%n for c in C}
            require(len(dl)==16 and len(cl|dl)==29,'additional sharpness')
            require(all((a+b)%n in cl or (a+m*b)%n in dl for a,b in ab),'additional cover')
            extra+=1
    obj={'status':'PASS','classification':cls,'independent_unimodular':{'anchors':[labels[j] for j in free],'free_det':1,'num_unit_pivots':unit_count,'minor_det':minor,'selected_rows':selected,'wrap_pairs':wrapped,'D_multiplicities':multiplicity},'sharpness_cases':examples,'additional_depth2_all_nonzero_tilts':extra}
    Path(args.out).write_text(json.dumps(obj,indent=2)+'\n')
    print('PASS: classifications, 833 omissions, unimodular minor',minor,', 90+%d sharpness cases'%extra)
if __name__=='__main__':main()
