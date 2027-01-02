import itertools,json
from fractions import Fraction
from pathlib import Path
A=(-4,-3,-2,-1,1,2,3,4)
B=tuple(range(-5,6))
C=(-8,-6,-4,-3,-2,-1,0,1,2,3,4,6,8)
D=(-3,-1,1,3)
pairs=tuple(itertools.product(A,B))
keys=[(k,i) for k,S in zip('ABCD',(A,B,C,D)) for i in S]
outputs=keys[19:]
def check(c):
    if not c:raise ValueError('verification failure')
def dense_rank(M,q):
    M=[list(r) for r in M]; rank=0
    for j in range(len(M[0])):
        i=next((i for i in range(rank,len(M)) if M[i][j]%q),None)
        if i is None:continue
        M[rank],M[i]=M[i],M[rank]
        row=M[rank]; inv=pow(row[j]%q,-1,q)
        row[j:]=[x*inv%q for x in row[j:]]
        for rr in M[rank+1:]:
            c=rr[j]%q
            if c:rr[j:]=[(x-c*y)%q for x,y in zip(rr[j:],row[j:])]
        rank+=1
    return rank
def exact_det(M):
    M=[list(map(Fraction,r)) for r in M]; det=Fraction(1)
    for j in range(len(M)):
        i=next((i for i in range(j,len(M)) if M[i][j]),None)
        if i is None:return 0
        if i!=j:M[j],M[i]=M[i],M[j];det=-det
        p=M[j][j];det*=p
        for rr in M[j+1:]:
            c=rr[j]/p
            if c:rr[j:]=[x-c*y for x,y in zip(rr[j:],M[j][j:])]
    return det
# Generate equations from observed local predicates, using independent dense matrices.
def classify(q):
    mandatory=[]; mp={}; count=[0,0,0]
    for a,b in pairs:
        cs=[c for c in C if (a+b-c)%q==0]
        ds=[d for d in D if (a-b-d)%q==0]
        check(bool(cs or ds))
        if cs and ds:count[2]+=1;continue
        fam='C' if cs else 'D';z=(cs or ds)[0];count[0 if cs else 1]+=1
        mp[a,b]=(fam,z)
        s=1 if cs else -1
        row=[0]*37;row[keys.index(('A',a))]=1;row[keys.index(('B',b))]=s;row[keys.index((fam,z))]=-1
        row[-1]=-(a+s*b-z)//q-(0 if cs else b)
        mandatory.append(((fam,z),row))
    return mandatory,mp,count
def main():
    results={}
    for q in (17,19,23,29):
        mandatory,mp,count=classify(q)
        rows=[r for _,r in mandatory]
        rk=dense_rank([r[:-1] for r in rows],q); ra=dense_rank(rows,q)
        # each genuine checkerboard rectangle directly certifies inconsistent slope
        edges=[]
        for a1,a2 in itertools.combinations(A,2):
            for b1,b2 in itertools.combinations(B,2):
                e=[mp.get((a1,b1)),mp.get((a1,b2)),mp.get((a2,b1)),mp.get((a2,b2))]
                if None not in e and e[0]==e[3] and e[1]==e[2] and e[0][0]!=e[1][0]:
                    edges.append(set(e))
        # Verify rectangle hitting set (all 833 omissions) without matrix re-use.
        missed=[tuple(s) for n in (1,2,3) for s in itertools.combinations(outputs,n) if all(set(s)&e for e in edges)]
        check(missed==[])
        hits=[s for s in itertools.combinations(outputs,4) if all(set(s)&e for e in edges)]
        check(hits==[tuple(('D',d) for d in D)])
        results[q]={'counts':count,'rank':rk,'augmented_rank':ra,'rectangles':len(edges),'omissions_rejected':833,'unique_four':hits}
    # Construct a unimodular 29x29 minor directly by selecting arbitrary independent rows
    # using an exact greedy elimination, with the proposed free labels held fixed.
    mandatory,_,_=classify(17)
    free=[keys.index(k) for k in [('B',5),('C',3),('C',4)]]
    cols=[j for j in range(32) if j not in free]
    mat=[ [r[j] for j in cols] for fam,r in mandatory if fam[0]=='C']
    basis={}; selected=[]
    for i,row in enumerate(mat):
        rr=list(map(Fraction,row))
        for j,piv in sorted(basis.items()):
            c=rr[j]
            rr=[a-c*b for a,b in zip(rr,piv)]
        j=next((j for j,x in enumerate(rr) if x),None)
        if j is not None:
            basis[j]=[x/rr[j] for x in rr];selected.append(i)
    det=exact_det([mat[i] for i in selected])
    check(abs(det)==1)
    results['minor']={'rows':selected,'det':str(det),'free_labels':[keys[j] for j in free]}
    print(json.dumps(results,indent=2))
if __name__=='__main__':main()
