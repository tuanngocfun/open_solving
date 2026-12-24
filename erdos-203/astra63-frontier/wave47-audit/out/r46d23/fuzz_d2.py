import random,math,subprocess,itertools
from fractions import Fraction as F
from pathlib import Path
rng=random.Random(63172)
root=Path(__file__).resolve().parent
ns=0
def exact(M,specs,q):
    mode,g,a,b,h,c,d=q
    pts=[(x,y) for x in range(M) for y in range(M) if (a*x+b*y)%g==0 and(c*x+d*y)%h==0]
    masks=[]
    for _,e,aa,bb in specs:
        row=[0]*e
        for i,(x,y) in enumerate(pts): row[(aa*x+bb*y)%e] |= 1<<i
        masks.append(set(row))
    val=(min if mode==0 else max)(math.prod([1])*(a|b|c|d).bit_count() for a,b,c,d in itertools.product(*masks))
    return F(val,len(pts))
for i in range(75):
    M=rng.choice([4,6,8,10,12,15,16,18,20])
    ds=[d for d in range(1,M+1) if M%d==0]
    specs=[(p,e:=rng.choice(ds[1:]),rng.randint(-e,e),rng.randint(-e,e)) for p in [5,7,11,13]]
    qs=[(mode,1,0,0,1,0,0) for mode in [0,1]]
    for _ in range(2):
       g,h=rng.choices(ds,k=2); ab=(rng.randint(-g,g),rng.randint(-g,g)); cd=(rng.randint(-h,h),rng.randint(-h,h))
       qs.extend((mode,g,*ab,h,*cd) for mode in [0,1])
    payload='\n'.join([f'{M} {len(specs)}',*(' '.join(map(str,s)) for s in specs),str(len(qs)),*(' '.join(map(str,q)) for q in qs)])+'\n'
    expected=[exact(M,specs,q) for q in qs]
    for exe in ['v4','v5']:
       out=subprocess.check_output([str(root/exe),'0','0'],input=payload,text=True,timeout=5)
       rows=[list(map(int,line.split())) for line in out.splitlines()]
       got=[F(a,b) for a,b,_,_ in rows]
       if len(rows)!=len(qs) or any(to for *_,to in rows) or got!=expected:
         print(exe,M,specs,qs,expected,got); raise RuntimeError('mismatch')
    ns+=len(qs)
print(f'Independent full-grid Python bitsets vs v4 and v5, min/max, 75 seeds, {ns} exact queries, 0 mismatch')
