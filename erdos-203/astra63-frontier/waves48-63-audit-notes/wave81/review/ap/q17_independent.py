import json,pathlib,itertools,sys
P=pathlib.Path(sys.argv[1])/'erdos-203/astra63-frontier/waves48-63-audit-notes'
A=json.loads((P/'wave79/review/q17/independent_q17.json').read_text())
R=json.loads((P/'wave79/review/q17/exact_relaxation.json').read_text())
W=json.loads((P/'wave80/review/q17/live_t05.json').read_text())
def key(c,d=1):return tuple(tuple(sorted(x*d%17 for x in a)) for a in c)
result=[]
for a,r,w in zip(A,R,W['shapes']):
    if not (a['shape']==r['shape']==w['shape'] and a['m']==r['m']==w['m']):raise ValueError('shape mismatch')
    original={key(x['cover']) for x in a['entries']};seen=set();sizes=[]
    for i,(rv,pv,sv) in enumerate(zip(r['orbits'],a['replacement_witnesses'],w['orbits_detail'])):
        c=key(rv['cover'])
        if c!=key(pv['cover']):raise ValueError('representative mismatch')
        orbit={key(c,d) for d in range(1,17)}
        if not orbit<=original or orbit&seen:raise ValueError('orbit partition invalid')
        seen|=orbit;sizes.append(len(orbit))
        u=pv['pure_c_witness'];aa,bb,cc,dd=map(u.get,('A','B','C','D'))
        if not all(len(z)==len(set(z)) and all(0<=v<289 for v in z) for z in (aa,bb,cc,dd)):raise ValueError('invalid lift')
        if set(x%17 for x in aa)!=set(c[0]) or set(x%17 for x in bb)!=set(c[1]):raise ValueError('projection')
        if not all((x+y)%289 in cc for x,y in itertools.product(aa,bb)):raise ValueError('uncovered')
        if dd or u['size']!=len(cc) or u['size']<sv['best_unrestricted']:raise ValueError('size')
    if seen!=original:raise ValueError('orbit partition incomplete')
    result.append(dict(shape=a['shape'],m=a['m'],all_cover_rows=len(original),orbit_sizes=sizes,pure_c_witnesses_verified=len(r['orbits'])))
print(json.dumps(result,indent=2))
