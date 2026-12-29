#!/usr/bin/env python3
"""W84 peer: integer-cover rectangle obstruction and unimodular affine kernel."""
import json,itertools as it,sys
import sympy as S
A=(-4,-3,-2,-1,1,2,3,4);B=tuple(range(-5,6))
C=(-8,-6,-4,-3,-2,-1,0,1,2,3,4,6,8);D=(-3,-1,1,3)
P=list(it.product(A,B));labels=[('C',c) for c in C]+[('D',d) for d in D]
def need(c,msg):
    if not c:raise ValueError(msg)
def local(q):
    sets={'C':{x%q:x for x in C},'D':{x%q:x for x in D}}
    have={}
    for a,b in P:
        found=[(f,sets[f][z%q]) for f,z in [('C',a+b),('D',a-b)] if z%q in sets[f]]
        need(found,'projection not cover')
        have[a,b]=found
    fixed={p:v[0] for p,v in have.items() if len(v)==1}
    # Mark opposite-corner same-label rectangles with alternate families.
    rectangles=[]
    for a1,a2 in it.combinations(A,2):
        for b1,b2 in it.combinations(B,2):
            x,y,z,w=[fixed.get(a) for a in ((a1,b1),(a1,b2),(a2,b1),(a2,b2))]
            if x and y and x==w and y==z and x[0]!=y[0]:
                rectangles.append((x,y))
    counter={}
    for k in range(1,5):
        hit=[t for t in it.combinations(labels,k) if all(a in t or b in t for a,b in rectangles)]
        counter[k]=hit
    need(sum(len(counter[k]) for k in (1,2,3))==0,'small hitting set')
    need(counter[4]==[tuple(('D',d) for d in D)],'four label hitting set not unique')
    cc=[p for p,v in fixed.items() if v[0]=='C'];dd=[p for p,v in fixed.items() if v[0]=='D']
    ans={'C_only':len(cc),'D_only':len(dd),'both':len(P)-len(cc)-len(dd),'rectangles':len(rectangles),'tested_omissions':sum(len(list(it.combinations(labels,k))) for k in (1,2,3))}
    need((ans['C_only'],ans['D_only'],ans['both'],ans['rectangles'])==((60,14,14,16) if q==17 else (60,16,12,22)),'counts')
    return ans,cc
def main():
    rows={};base=None
    for q in (17,19,23,29,31,37,101):
        rows[q],cc=local(q)
        if base is None:base=cc
        need(set(cc)==set(base),'C-only mismatch')
    need(max(abs(a+b-c) for a,b,c in it.product(A,B,C))==17,'sum bound')
    need(max(abs(a-b-d) for a,b,d in it.product(A,B,D))==12,'difference bound')
    V=[('A',a) for a in A]+[('B',b) for b in B]+[('C',c) for c in C]
    mat=S.zeros(len(base),len(V))
    for j,(a,b) in enumerate(base):
        need(a+b in C,'carry')
        for f,x,v in [('A',a,1),('B',b,1),('C',a+b,-1)]:mat[j,V.index((f,x))]=v
    # Different affine anchors: B_-5,B_-4,C_-8.
    anchors=[V.index(x) for x in [('B',-5),('B',-4),('C',-8)]]
    T=S.Matrix([[int(f in ['A','C']),int(f in ['B','C']),x] for f,x in V])
    need(mat*T==S.zeros(60,3),'kernel');ad=T[anchors,:].det();need(abs(ad)==1,'anchor')
    m=mat.extract(list(range(60)),[i for i in range(32) if i not in anchors])
    _,piv=m.T.rref();need(len(piv)==29,'rank')
    det=m.extract(piv,list(range(29))).det(method='bareiss');need(abs(det)==1,'unit minor')
    uncovered=[(a,b) for a,b in P if a+b not in C]
    groups={d:[b for a,b in uncovered if a-b==d] for d in D}
    need([len(groups[d]) for d in D]==[3,5,5,3],'D multiplicity')
    need(all(0<abs(b-b1)<17 for v in groups.values() for b,b1 in it.combinations(v,2)),'D gap')
    n=0
    for q in (17,19,23,29,31,37,101):
        for r in range(2,6):
            Q=q**r
            for depth in range(1,r):
                for t in (1,2,q-1):
                    slope=-1+q**depth*t
                    DD={(a+slope*b)%Q for a,b in uncovered}
                    need(len(DD)==16 and all((a+b)%Q in {c%Q for c in C} or (a+slope*b)%Q in DD for a,b in P),'direct witness')
                    n+=1
    print(json.dumps({'status':'PASS','rows':rows,'affine_anchor_det':int(ad),'minor_det':int(det),'minor_rows':list(piv),'D_groups':groups,'sharpness_samples':n},indent=2))
if __name__=='__main__':main()
