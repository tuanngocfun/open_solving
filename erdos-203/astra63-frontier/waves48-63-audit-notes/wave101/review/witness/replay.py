"""Independent exhaustive bitset replay for four strict margin=1 W101 rows."""
import itertools,json,math,pathlib,sys,hashlib
path=pathlib.Path(sys.argv[1])
rows=json.loads(path.read_text())['certificates']
out=[]
for row in rows:
    if row['margin']!=1: continue
    n=row['n']; side=math.isqrt(n)+1
    points=[divmod(i,side) for i in range(n)]
    pset=[p for p,v in row['factors']]
    center=row['center']
    if not(len(set(pset))==len(pset) and len(set(center))==len(center) and set(center)<=set(pset)): raise ValueError("bad prime list")
    buckets={}
    for p in pset:
        mp={}
        for i,(a,b) in enumerate(points):
            r=(pow(2,a,p)*pow(3,b,p))%p
            mp[r]=mp.get(r,0)|(1<<i)
        buckets[p]=mp
    h=sum(max(x.bit_count() for x in m.values()) for m in buckets.values())
    full=(1<<n)-1
    options=[list(buckets[p].items())+[(None,0)] for p in center]
    leaves=[p for p in pset if p not in center]
    best=-1;witness=None;num=0;best_count=0
    for selection in itertools.product(*options):
        union=0
        for _,m in selection: union|=m
        uncovered=full^union
        leaf_max=[max((mask&uncovered).bit_count() for mask in buckets[p].values()) for p in leaves]
        b=union.bit_count()+sum(leaf_max)
        num+=1
        if b>best:
            best=b;witness=[r for r,_ in selection];best_count=1
        elif b==best:best_count+=1
    if (h,best,n-best)!=(row['H'],row['B_direct'],row['margin']):raise ValueError(row['L'])
    out.append(dict(L=row['L'],n=n,H=h,B=best,margin=n-best,assignments=num,winning_assignments=best_count,one_maximizer=witness))
if len(out)!=4:raise ValueError('not four rows')
print(json.dumps(dict(status='PASS',sha256=hashlib.sha256(path.read_bytes()).hexdigest(),rows=out,total_assignments=sum(x['assignments'] for x in out)),indent=2))
