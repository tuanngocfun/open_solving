"""Enumerate two distinct newly added projected output residues, fixed singleton input/output lifts, q=13/17/19."""
import importlib.util, itertools, json, sys, pathlib, time
p=pathlib.Path(sys.argv[1]); spec=importlib.util.spec_from_file_location('T05',p); S=importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
def options(q,k,new,t):
    C=list(range(k-9,10-k)); D=list(range(-k,k+1))
    for fam,v in new:(C if fam=='C' else D).append(v)
    rows=[]
    for a,b in itertools.product(range(-5,6),repeat=2):
        o=[]
        for fam,vals,s in [('C',C,a+b),('D',D,a-b)]:
            for z in vals:
                if (s-z)%q==0:o.append((fam,z,{('A',a):1,('B',b):(1 if fam=='C' else -1),(fam,z):-1},(-((s-z)//q)-(t*b if fam=='D' else 0))%q))
        if not o:raise ValueError('projection not covered')
        rows.append(o)
    return C,D,rows
def check(q,C,D,basis,t):
    vals={}
    for i,(r,z) in sorted(basis.items(),reverse=True):
        vals[i]=(z-sum(v*vals.get(j,0) for j,v in r.items() if j!=i))%q
    A=[(a+q*vals.get(('A',a),0))%(q*q) for a in range(-5,6)]
    B=[(b+q*vals.get(('B',b),0))%(q*q) for b in range(-5,6)]
    CC=[(a+q*vals.get(('C',a),0))%(q*q) for a in C]
    DD=[(b+q*vals.get(('D',b),0))%(q*q) for b in D]
    m=t*q-1
    if len(set(CC))!=len(C) or len(set(DD))!=len(D) or not all((a+b)%(q*q) in CC or (a+m*b)%(q*q) in DD for a,b in itertools.product(A,B)):raise ValueError('invalid solution')
    return dict(A=A,B=B,C=CC,D=DD,m=m)
for q in map(int,sys.argv[2:]):
 for k in range(1,5):
    if q<=max(11,19-2*k,2*k+1):continue
    new=[(f,z) for f,vs in [('C',list(range(k-9,10-k))),('D',list(range(-k,k+1)))] for z in range(q) if z not in {v%q for v in vs}]
    n=nc=ns=0; examples=[]; tm=time.monotonic()
    for pair in itertools.combinations(new,2):
      for t in range(1,q):
        C,D,rows=options(q,k,pair,t);n+=1
        b=S.initial_mandatory_basis(q,rows)
        if b is None:continue
        nc+=1
        sol=S.solve_disjunction(q,rows,b)
        if sol is not None:
            ns+=1; w=check(q,C,D,sol,t)
            if len(examples)<2:examples.append(dict(pair=pair,t=t,witness=w))
    print(json.dumps(dict(q=q,k=k,configs=n,necessary=nc,covers=ns,examples=examples,elapsed_ms=int(1000*(time.monotonic()-tm)))),flush=True)
