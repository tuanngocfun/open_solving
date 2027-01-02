#!/usr/bin/env python3
"""Independent exact rectangle and affine-kernel proof check."""
from itertools import combinations,product
from pathlib import Path
import argparse,json
import sympy as s

A=(-4,-3,-2,-1,1,2,3,4); B=tuple(range(-5,6))
C=(-8,-6,-4,-3,-2,-1,0,1,2,3,4,6,8);D=(-3,-1,1,3)
labs=list(product(['C'],C))+list(product(['D'],D))
ab=list(product(A,B))
def need(p,msg):
    if not p: raise ValueError(msg)
def incidence(q):
    cm={x%q:x for x in C}; dm={x%q:x for x in D}
    choices={}
    for a,b in ab:
        choices[a,b]=tuple(z for z in (('C',cm.get((a+b)%q)),('D',dm.get((a-b)%q))) if z[1] is not None)
        need(choices[a,b],'uncovered')
    fixed={p:opts[0] for p,opts in choices.items() if len(opts)==1}
    # Every rectangle with distinct family labels in opposing corners.
    rect=[]
    for a1,a2 in combinations(A,2):
        for b1,b2 in combinations(B,2):
            u,v,w,x=[fixed.get((a,b)) for a,b in ((a1,b1),(a1,b2),(a2,b1),(a2,b2))]
            if u is not None and v is not None and u==x and v==w and u[0]!=v[0]:
                need(0<abs(b1-b2)<q,'unit gap')
                rect.append((a1,a2,b1,b2,u,v))
    bad={k:[] for k in range(5)}
    for k in range(5):
        for rem in combinations(labs,k):
            if all(set(rem)&set(r[-2:]) for r in rect): bad[k].append(rem)
    need(not any(bad[k] for k in range(4)),'small hitting set')
    need(bad[4]==[tuple(('D',x) for x in D)],'unique 4 hitting set')
    cc=[p for p,v in fixed.items() if v[0]=='C']; dd=[p for p,v in fixed.items() if v[0]=='D']
    both=[p for p,v in choices.items() if len(v)==2]
    return cc,dd,both,rect,{'C_only':len(cc),'D_only':len(dd),'both':len(both),'rectangles':len(rect),'all_833_omissions_have_intact_rectangle':True,'unique_hit4':bad[4]}
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--out',required=True,type=Path);args=ap.parse_args()
    report={};cc17=None
    for q in (17,19,23,29,31):
        cc,dd,both,rect,row=incidence(q)
        need(tuple(row[k] for k in ('C_only','D_only','both','rectangles'))==((60,14,14,16) if q==17 else (60,16,12,22)),'count')
        if q==17: cc17=set(cc)
        else: need(set(cc)==cc17,'C-only same')
        report[str(q)]=row
    # For q>=19 all possible integer sum/difference minus output label are bounded 17 and 12; no nonzero wrap.
    need(max(abs(a+b-c) for a,b,c in product(A,B,C))==17,'sum wrap threshold')
    need(max(abs(a-b-d) for a,b,d in product(A,B,D))==12,'difference wrap threshold')
    # Use affine free anchors A_-4,A_-3,B_-5 (different from prior specialists).
    V=[('A',x) for x in A]+[('B',x) for x in B]+[('C',x) for x in C]
    anchors=[V.index(z) for z in (('A',-4),('A',-3),('B',-5))]
    other=[i for i in range(32) if i not in anchors]
    M=s.zeros(60,32)
    for i,(a,b) in enumerate(sorted(cc17)):
        need(a+b in C,'C carry')
        for f,x,c in (('A',a,1),('B',b,1),('C',a+b,-1)): M[i,V.index((f,x))]=c
    T=s.Matrix([[int(f in ('A','C')),int(f in ('B','C')),x] for f,x in V])
    need(M*T==s.zeros(60,3),'affine kernel')
    ad=T.extract(anchors,range(3)).det();need(abs(ad)==1,'anchor determinant')
    S=M.extract(range(60),other)
    _,idx=S.T.rref()
    need(len(idx)==29,'rank')
    md=S.extract(idx,range(29)).det(method='bareiss')
    need(abs(md)==1,'minor determinant')
    pairs=[(a,b) for a,b in ab if a+b not in C]
    groups={d:[b for a,b in pairs if a-b==d] for d in D}
    need([len(groups[d]) for d in D]==[3,5,5,3],'counts')
    for d,bs in groups.items():
        need(all(0<abs(x-y)<17 for x,y in combinations(bs,2)),'D unit gap')
    ncase=0
    for q,r in product((17,19,23,29,31),(2,3,4)):
        n=q**r
        for v in range(1,r):
            for t in (1,2,q-1):
                m=-1+q**v*t
                dl={(a+m*b)%n for a,b in pairs}
                need(len(dl)==16 and all((a+b)%n in {c%n for c in C} or (a+m*b)%n in dl for a,b in ab),'sharpness')
                ncase+=1
    report['unimodular']={'anchors':[V[i] for i in anchors],'anchor_det':int(ad),'minor_det':int(md),'rows':list(idx),'D_b_groups':groups,'sharpness_instances':ncase}
    report['status']='PASS'
    args.out.write_text(json.dumps(report,indent=2)+'\n')
    print('PASS',ncase)
if __name__=='__main__':main()
