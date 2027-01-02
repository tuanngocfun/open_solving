"""Independent edge-case finite census using direct binomial coefficients."""
from math import comb,isqrt
def prime(q):
    return q>=2 and all(q%i for i in range(2,isqrt(q)+1))
def coeff(c,d,v,m):
    if min(c,d,v)<0 or v>c+d:
        return 0
    return sum(comb(c,v-j)*comb(d,j)*m**j for j in range(d+1) if 0<=v-j<=c)
def rank(M,q):
    M=[[x%q for x in row] for row in M]
    r=0
    for j in range(4):
        p=next((i for i in range(r,3) if M[i][j]),None)
        if p is None: continue
        M[r],M[p]=M[p],M[r]
        inv=pow(M[r][j],-1,q)
        M[r]=[x*inv%q for x in M[r]]
        for i in range(r+1,3):
            f=M[i][j]
            M[i]=[(a-f*b)%q for a,b in zip(M[i],M[r])]
        r+=1
        if r==3: break
    return r
def cubic(a,b,c,m):
    return ((a-c)*(a-c-2)*m**3+
            (-2*a*a-a*b+3*a*c+4*a-b*c-c*c-2*c)*m*m+
            (-a*b-a*c-2*b*b+3*b*c+4*b-c*c-2*c)*m+
            (b-c)*(b-c-2))
n=r3=0
for a in range(2,12):
    for b in range(2,12):
        for c in range(1,a+b-2):
            d=a+b-c-2
            if min(a,b)>2 and min(c,d)>1: continue
            for q in range(max(a+1,b+1,c,d)+1,50):
                if not prime(q): continue
                for m in range(2,q):
                    if coeff(c,d,b-1,m)%q: continue
                    M=[[0,-coeff(c,d,b+1,m),coeff(c-2,d,b-1,m),coeff(c,d-2,b-1,m)],
                       [-coeff(c,d,b-2,m),-coeff(c,d,b,m),coeff(c-2,d,b-2,m),coeff(c,d-2,b-2,m)],
                       [-coeff(c,d,b-3,m),0,coeff(c-2,d,b-3,m),coeff(c,d-2,b-3,m)]]
                    v=[m*a*(a+1),-b*(b+1),(m-1)*c*(c-1),-m*(m-1)*d*(d-1)]
                    if any(sum(x*y for x,y in zip(row,v))%q for row in M): raise ValueError("kernel")
                    rk=rank(M,q)
                    if (rk==3)!=(cubic(a,b,c,m)%q!=0): raise ValueError("rank")
                    n+=1;r3+=rk==3
print({'edge_roots_checked':n,'rank3':r3,'rank_le2':n-r3})
