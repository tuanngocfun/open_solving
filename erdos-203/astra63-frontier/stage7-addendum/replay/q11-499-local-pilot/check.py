"""Compare like-for-like finite mixed terms in v9 higher-stage diagnostic."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import isqrt,lcm,prod
from pathlib import Path
import sys
front=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'q7-local-pilot'))
from importlib.util import spec_from_file_location,module_from_spec
spec=spec_from_file_location("q7_local_replay",Path(__file__).resolve().parents[1]/"q7-local-pilot"/"check.py")
q7=module_from_spec(spec);spec.loader.exec_module(q7)
old,exact,unit_tests=q7.old,q7.exact,q7.unit_tests
sch=dict(tuple(map(int,x.split())) for x in (front/'odd-index-two/schedule.tsv').read_text().splitlines())
def eligible(q):return 11<=q<=499
def prime(p):return p>1 and all(p%d for d in range(2,isqrt(p)+1))
def main():
    unit_tests()
    data=defaultdict(list)
    check=[]
    for p in range(5,100002,2):
        if p in (23,47,71) or not prime(p):continue
        e=lcm(old.order(2,p),old.order(3,p))
        if e>50000 or (p-1)//e>2 or not eligible(max(old.factors(e))):continue
        data[max(old.factors(e))].append((p,old.row(p),p==2*e+1 and e%2==0))
        check.append((p,e))
    other=[]
    for e in range(4,50001):
        fs=old.factors(e)
        if not eligible(max(fs)):continue
        for h in (1,2):
            p=h*e+1
            if p in (23,47,71) or not prime(p):continue
            if any(pow(g,e,p)!=1 for g in (2,3)):continue
            if any(all(pow(g,e//r,p)==1 for g in (2,3)) for r in fs):continue
            other.append((p,e))
    assert sorted(check)==sorted(other)
    old_t=defaultdict(F); new_t=defaultdict(F); raw=defaultdict(F)
    axes=defaultdict(int); n=m=0
    for q,rows in sorted(data.items()):
        d=F(sch[q],100)
        current=F(q,q-1)**2 if q in (11,23) else F(1)
        for (p,A,I),(u,B,J) in product(rows,repeat=2):
            if not (I or J):continue
            n+=1
            k=set(A)|set(B); prev=k-{q}
            factor=current/(4*d*(1-d)*A[q][0]*B[q][0])
            if 7 in prev:factor*=1+F(1,6)*(1 if 5 in prev else F(1,4))
            for r in prev:
                if r>=5:factor*=F(100,100-sch[r])
                if r in (11,23):factor*=F(r,r-1)
            T={r:old.reduce_forms(A,B,r) for r in prev}
            E={r:exact(r,A,B) for r in prev}
            td={r:prod(m for m,_,_ in v) for r,v in T.items()}
            ed={r:prod(m for m,_,_ in v) for r,v in E.items()}
            assert all(ed[r]%td[r]==0 for r in prev)
            assert all(not (r>53 and ed[r]>td[r]) for r in prev)
            f=F(1)
            dirs={old.direction(M[2],2) for M in (A,B) if 2 in M}
            sl={old.direction(M[3],3) for M in (A,B) if 3 in M}
            if len(dirs)==1:
                if 1 not in dirs:f=F(3,4)
                elif 2 not in sl and len(sl)<=1:f=F(5,6)
            b=factor/prod(td.values())*f
            changed={r for r in prev if ed[r]>td[r]}
            a=b
            if changed:
                # If the shallow 2/3 fibre changed, recompute the anchor
                # cap on the new fibre. Otherwise the earlier cap remains.
                t=f if not changed.intersection((2,3)) else old.retained(E.get(2,()),E.get(3,()))
                a=min(b, factor/prod(ed.values())*t)
                if a<b:
                    m+=1
                    for r in changed:axes[r]+=1
            old_t[q]+=b; new_t[q]+=a
    o=sum(old_t.values()); a=sum(new_t.values())
    print('rows / even-index2 / stages / pairs / better',len(check),sum(I for rr in data.values() for _,_,I in rr),len(data),n,m)
    for name,v in [('before',o),('after',a),('saving',o-a),('saving share',(o-a)/o)]:
        print(name,v,float(v))
    print('axes',sorted(axes.items()))
    for q in sorted(data,key=lambda q:old_t[q]-new_t[q],reverse=True)[:8]:
        print('stage',q,float(old_t[q]),float(new_t[q]),float(old_t[q]-new_t[q]))
    combined=F(12017097975,10**12)+F(888284462510545423,65396742242673623040)+a
    print('illustrative total finite',float(combined))
    print('stage7 / existing v9 restricted noncube slack',float(F(888284462510545423,65396742242673623040)/(1-F(84806890917763878598331,85030560000000000000000))))
    assert a<o
if __name__=='__main__':main()
