"""Finite W4 obstruction on normalized rank-three M2 branch."""
import math,json,sys
from collections import Counter
from itertools import combinations
from functools import lru_cache
@lru_cache(100000)
def k(u,v,c,d,m,q):
    if min(u,v,c,d)<0 or u+v!=c+d: return 0
    return sum(math.comb(c,v-j)*math.comb(d,j)*pow(m,j,q) for j in range(d+1) if 0<=v-j<=c)%q
def coeff(shape,w,tw,m,q,ds):
    a,b,c,d=shape
    return k(a-1-w+tw+ds[0],b-1-tw+ds[1],c-ds[2],d-ds[3],m,q)
def rank(m,q):
    m=[r[:] for r in m]
    r=0
    for j in range(len(m[0])):
        i=next((i for i in range(r,len(m)) if m[i][j]%q),None)
        if i is None:continue
        m[r],m[i]=m[i],m[r]
        inv=pow(m[r][j],-1,q)
        m[r]=[v*inv%q for v in m[r]]
        for i in range(len(m)):
            if i!=r:
                f=m[i][j]
                m[i]=[(v-f*t)%q for v,t in zip(m[i],m[r])]
        r+=1
    return r
def mat(shape,w,m,q):
    return [[coeff(shape,w,t,m,q,[w*(i==j) for i in range(4)]) for j in range(4)] for t in range(w+1)]
counts=Counter(); shapec=Counter(); witnesses=[]; prefix=Counter(); extension=Counter(); prime_counts=Counter()
for a in range(3,12):
    for d in range(2,(a+9)//2+1):
        sh=(a,11,a+9-d,d); a,b,c,d=sh
        for q in range(max(sh)+1,308):
            if q<2 or any(q%i==0 for i in range(2,math.isqrt(q)+1)):continue
            for m in range(2,q):
                if k(a-1,b-1,c,d,m,q): continue
                M2=mat(sh,2,m,q)
                if rank(M2,q)!=3:continue
                # reciprocal A,B coefficients reverse the signs of elementary e2.
                h=[-m*a*(a+1),b*(b+1),(m-1)*c*(c-1),-m*(m-1)*d*(d-1)]
                h=[v%q for v in h]
                if not any(h) or any(sum(x*y for x,y in zip(r,h))%q for r in M2):
                    counts['kernel_bad']+=1; (prefix if q<=149 else extension)['kernel_bad']+=1; continue
                M4=mat(sh,4,m,q)
                act=[j for j,n in enumerate(sh) if n>=4]
                rhs=[]
                for t in range(5):
                    z=0
                    for j,l in combinations(range(4),2):
                        ds=[2*(i==j or i==l) for i in range(4)]
                        z+=h[j]*h[l]*coeff(sh,4,t,m,q,ds)
                    # h4(A)=h2(A)^2 if |A|=3 and centered.
                    if a<4:z+=h[0]**2*M4[t][0]
                    rhs.append(-z%q)
                rows=[[r[j] for j in act] for r in M4]
                r=rank(rows,q); ra=rank([row+[y] for row,y in zip(rows,rhs)],q)
                result='w4_inconsistent' if ra>r else 'w4_consistent'
                counts[result]+=1; (prefix if q<=149 else extension)[result]+=1; prime_counts[(q,result)]+=1;shapec[(sh,result)]+=1
                if len(witnesses)<10 and ra>r:witnesses.append({'shape':sh,'q':q,'m':m,'matrix':rows,'rhs':rhs,'r':r,'augmented_rank':ra})
print(json.dumps({'q_max':307,'prefix_q_max':149,'prefix':dict(prefix),'extension':dict(extension),'per_prime':[{'q':k[0],'result':k[1],'n':v} for k,v in sorted(prime_counts.items())],'counts':dict(counts),'shapes':[{'shape':k[0],'result':k[1],'n':v} for k,v in sorted(shapec.items())],'witnesses':witnesses},indent=2))
