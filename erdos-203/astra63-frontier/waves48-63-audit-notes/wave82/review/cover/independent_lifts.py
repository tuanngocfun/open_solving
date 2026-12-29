#!/usr/bin/env python3
"""Independent residue-based audit. No imports of candidate verifier."""
import itertools as I, json, math
from pathlib import Path
A=(-4,-3,-2,-1,1,2,3,4)
B=tuple(range(-5,6))
C=(-8,-6,-4,-3,-2,-1,0,1,2,3,4,6,8)
D=(-3,-1,1,3)
S=dict(zip('ABCD',(A,B,C,D)))
L=[(family,x) for family,vals in S.items() for x in vals]
O=L[19:]
P=list(I.product(A,B))
def require(condition,label):
    if not condition: raise ValueError(label)
def classify(q):
    c={x%q:x for x in C}; d={x%q:x for x in D}
    f={}; both={}
    for a,b in P:
        cval=c.get((a+b)%q); dval=d.get((a-b)%q)
        require(cval is not None or dval is not None,'cover')
        if cval is not None and dval is not None:
            both[a,b]=(cval,dval)
        else:
            f[a,b]=('D',dval) if cval is None else ('C',cval)
    return f,both
def equation(q,a,b,fam,z,t=1):
    """Centered integer reps, with exact carry in digit rhs."""
    sign=1 if fam=='C' else -1
    diff=a+sign*b-z
    require(diff%q==0,'nonzero projection')
    rhs=-diff//q-(t*b if fam=='D' else 0)
    return {L.index(('A',a)):1,L.index(('B',b)):sign,L.index((fam,z)):-1},rhs
def rank_mod(rows,q):
    piv={}
    for row,rhs in rows:
        r={i:v%q for i,v in row.items() if v%q}
        if rhs%q:r[36]=rhs%q
        while r:
            i=min(r)
            if i in piv:
                v=r[i]
                for j,w in piv[i].items():
                    r[j]=(r.get(j,0)-v*w)%q
                    if not r[j]:r.pop(j)
            else:
                inv=pow(r[i],-1,q)
                piv[i]={j:v*inv%q for j,v in r.items()}
                break
    return len(piv)-(36 in piv),36 not in piv
def forcing_rects(f):
    out=[]
    for a1,a2 in I.combinations(A,2):
        for b1,b2 in I.combinations(B,2):
            x=[f.get((a,b)) for a,b in [(a1,b1),(a1,b2),(a2,b1),(a2,b2)]]
            if all(t is not None for t in x) and x[0]==x[3] and x[1]==x[2] and x[0][0]!=x[1][0]:
                # check integer identity: opposite sides coincide, no hidden carry
                out.append((a1,a2,b1,b2,set(x)))
    return out
def unit_integer_pivots(rows):
    # Exact elimination by ±1 pivots. Each pivot is a unit over every commutative ring.
    work=[dict(row) for row in rows]; piv=[]
    while True:
        choice=next(((i,j) for i,r in enumerate(work) for j,v in sorted(r.items()) if abs(v)==1),None)
        if choice is None: break
        i,j=choice
        r=work.pop(i)
        v=r[j];r={k:w*v for k,w in r.items()}
        piv.append(j)
        for rr in work:
            if j in rr:
                w=rr[j]
                for k,c in r.items():
                    rr[k]=rr.get(k,0)-w*c
                    if rr[k]==0:del rr[k]
    return piv,work
def main():
    result={}
    for q in (17,19,23,29):
        f,both=classify(q)
        rects=forcing_rects(f)
        for a1,a2,b1,b2,_ in rects:require((b2-b1)%q!=0,'rectangle unit')
        rows=[(equation(q,a,b,*fz),fz) for (a,b),fz in f.items()]
        rank,cons=rank_mod([r for r,_ in rows],q)
        hit=[]
        for k in range(5):
            hit=[list(T) for T in I.combinations(O,k) if all(set(T)&x[4] for x in rects)]
            if hit:break
        require(hit==[[('D',x) for x in D]],'unique hitting set')
        drop_counts={}
        if q==17:
            for k in (1,2,3):
                counts=[rank_mod([r for r,fz in rows if fz not in T],q)[1] for T in I.combinations(O,k)]
                drop_counts[str(k)]={'tested':len(counts),'consistent':sum(counts)}
                require(not any(counts),'drop consistency')
        require(not cons,'mandatory equations inconsistent')
        zero_free=sum(1 for alpha,beta in I.product(range(q),repeat=2)
                      if all((x+shift)%q for k,shift in zip('ABCD',(alpha,beta,alpha+beta,alpha-beta)) for x in S[k]))
        result[str(q)]={'exclusive_C':sum(fz[0]=='C' for fz in f.values()),'exclusive_D':sum(fz[0]=='D' for fz in f.values()),'both':len(both),
                        'mandatory_rows':len(rows),'rank':rank,'consistent':cons,'forcing_rectangles':len(rects),'minimum_hitting_set':hit,'drop_tests':drop_counts,'zero_free_translations':zero_free}
    f17,b17=classify(17)
    crows=[equation(17,a,b,*fz)[0] for (a,b),fz in f17.items() if fz[0]=='C']
    piv,rest=unit_integer_pivots(crows)
    require(len(piv)==29 and all(not r for r in rest),'unit elimination')
    # Free coordinates of affine solutions; determinant ±1 means all solutions parametrized
    free=sorted(set(range(32))-set(piv))
    def affine_row(j):
        fam,x=L[j];return [int(fam in ('A','C')),int(fam in ('B','C')),x]
    r1,r2,r3=map(affine_row,free)
    det=sum(r1[i]*(r2[(i+1)%3]*r3[(i+2)%3]-r2[(i+2)%3]*r3[(i+1)%3]) for i in range(3))
    require(abs(det)==1,'affine free coordinates')
    wrap=[(a,b,c,d) for (a,b),(c,d) in b17.items() if a+b not in C]
    require(wrap==[(-4,-5,8,1),(4,5,-8,-1)],'wrap')
    # Sharpness: original integer A,B,C, replace D with exact tilted differences for all pairs not covered by C.
    cases=0
    for q in (17,19,23,29,101):
        for r in (2,3,4):
            N=q**r
            for v in range(1,r):
                for t in (1,2,q-1):
                    m=-1+q**v*t
                    Dlift={(a+m*b)%N for a,b in P if a+b not in C}
                    require(len(Dlift)==16,'16 D lifts')
                    require(all((a+b)%N in {c%N for c in C} or (a+m*b)%N in Dlift for a,b in P),'sharpness cover')
                    cases+=1
    result['all_depth']={'unit_integer_pivots':piv,'free_labels':[L[j] for j in free],'affine_free_coordinate_det':det,
                         'wrapped_sum_choices_q17':wrap,'explicit_sharpness_cases':cases}
    out=Path(__file__).with_suffix('.json');out.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
