from itertools import product,combinations
import json
def insert(basis,row,rhs,q):
    r={i:x%q for i,x in row.items() if x%q}
    z=rhs%q
    while r:
        i=min(r)
        if i not in basis:
            inv=pow(r[i],-1,q)
            return {**basis,i:({j:v*inv%q for j,v in r.items()},z*inv%q)}
        rr,zz=basis[i]; f=r[i]
        for j,v in rr.items():
            n=(r.get(j,0)-f*v)%q
            if n:r[j]=n
            elif j in r:del r[j]
        z=(z-f*zz)%q
    return basis if z==0 else None
def options(q,k,new=None,t=1):
    C=list(range(k-9,10-k)); D=list(range(-k,k+1))
    if new:
        (C if new[0]=='C' else D).append(new[1])
    rows=[]
    for a,b in product(range(-5,6),repeat=2):
        opts=[]
        for f,s,vals in [('C',a+b,C),('D',a-b,D)]:
            for v in vals:
                if (s-v)%q==0:
                    opts.append((f,v,{'A'+str(a):1,'B'+str(b):1 if f=='C' else -1,f+str(v):-1},-(s-v)//q-(t*b if f=='D' else 0)))
        if not opts:raise RuntimeError('uncovered projection')
        rows.append(opts)
    return C,D,rows
def base(q,rows,skip=set()):
    basis={}
    for opts in rows:
        if len(opts)==1 and opts[0][:2] not in skip:
            _,_,r,z=opts[0]
            basis=insert(basis,r,z,q)
            if basis is None:return None
    return basis
def solve(q,rows,basis):
    # Branch on rows with multiple valid potential constraints. Forced choices
    # are propagated before branching. Return full linear-system witness.
    while True:
        todo=[]; changed=False
        for opts in rows:
            viable=[]
            for _,_,r,z in opts:
                b=insert(basis,r,z,q)
                if b is not None:
                    if b is basis:break
                    viable.append(b)
            else:
                if not viable:return None
                if len(viable)==1:
                    basis=viable[0];changed=True
                else:todo.append((opts,viable))
                continue
        if not changed: break
    if not todo:return basis
    opts,viable=min(todo,key=lambda t:len(t[1]))
    others=[o for o,_ in todo if o is not opts]
    for b in viable:
        got=solve(q,others,b)
        if got is not None:return got
    return None
def values(q,basis):
    result={}
    for i,(r,z) in sorted(basis.items(),reverse=True):
        result[i]=(z-sum(v*result.get(j,0) for j,v in r.items() if j!=i))%q
    return result
def check(q,k,C,D,vals,t):
    A=[(a+q*vals.get('A'+str(a),0))%(q*q) for a in range(-5,6)]
    B=[(b+q*vals.get('B'+str(b),0))%(q*q) for b in range(-5,6)]
    C=[(v+q*vals.get('C'+str(v),0))%(q*q) for v in C]
    D=[(v+q*vals.get('D'+str(v),0))%(q*q) for v in D]
    if not all((a+b)%(q*q) in C or (a+(t*q-1)*b)%(q*q) in D for a,b in product(A,B)):raise RuntimeError('bad witness')
    return dict(A=A,B=B,C=C,D=D,m=t*q-1)
def main():
    report=[]
    for q in [13,17,19]:
        for k in range(1,5):
            if q<=max(11,19-2*k,2*k+1):continue
            C,D,rows=options(q,k);slots=[(f,v) for f,vals in [('C',C),('D',D)] for v in vals]
            drop={}
            for d in range(4):
                ct=sum(base(q,rows,set(s)) is not None for s in combinations(slots,d))
                drop[d]=ct
            out=dict(q=q,k=k,drop=drop,new={})
            for f,vals in [('C',C),('D',D)]:
                entries=[]
                for z in range(q):
                    if z in {v%q for v in vals}:continue
                    for t in range(1,q):
                        c,d,r=options(q,k,(f,z),t)
                        b=base(q,r)
                        if b is None:continue
                        w=solve(q,r,b)
                        entries.append(dict(z=z,t=t,necessary_consistent=True,full_cover=w is not None,witness=check(q,k,c,d,values(q,w),t) if w is not None else None))
                out['new'][f]=entries
            report.append(out)
    print(json.dumps(report,indent=2))
if __name__=='__main__':main()
