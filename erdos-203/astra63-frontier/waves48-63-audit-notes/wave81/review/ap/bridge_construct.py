import itertools,json
out=[]
for q in (19,23,29,47,101):
 for r in (2,3,4):
    mod=q**r
    for m in (q-1,2*q-1,mod-q-1,mod-1):
      A=B=tuple(x%mod for x in range(-5,6));C=tuple(x%mod for x in range(-8,11))
      D=tuple((a+m*b)%mod for a,b in [(-5,-5),(-5,-4),(-4,-5)])
      if len(set(x%q for x in C))!=19 or {x%q for x in D}!={0,1,q-1}:raise ValueError('projection')
      if not all((a+b)%mod in C or (a+m*b)%mod in D for a,b in itertools.product(A,B)):raise ValueError('cover')
      out.append(dict(q=q,r=r,m=m,covered=121,slots=len(C)+len(D)))
print(json.dumps(dict(cases=len(out),all_cover=True,checks=out),indent=2))
