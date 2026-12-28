"""Independent field arithmetic check for saturation supports over nonprime finite fields."""
from itertools import combinations, product

def check(p, n, modulus):
    q=p**n
    def coeff(a):
        return [(a//p**i)%p for i in range(n)]
    def enc(a):
        return sum((x%p)*p**i for i,x in enumerate(a))
    def add(a,b):
        return enc([x+y for x,y in zip(coeff(a),coeff(b))])
    def neg(a):
        return enc([-x for x in coeff(a)])
    def sub(a,b):
        return add(a,neg(b))
    def mul(a,b):
        x,y=coeff(a),coeff(b)
        z=[0]*(2*n-1)
        for i,j in product(range(n),repeat=2):
            z[i+j]=(z[i+j]+x[i]*y[j])%p
        for i in range(2*n-2,n-1,-1):
            k=z[i]%p
            for j in range(n):
                z[i-n+j]=(z[i-n+j]-k*modulus[j])%p
        return enc(z[:n])
    # Confirm field property; irreducibility follows from no nonzero zerodivisors.
    for a in range(1,q):
        if len({mul(a,b) for b in range(q)}) != q:
            raise ValueError('not a field')
    L={}
    for d in range(q+1):
        if d==1:
            continue
        for c in range(q):
            L[d,c]= {(x,y) for x,y in product(range(1,q),repeat=2)
                        if (x==c if d==q else y==add(mul(d,x),c))}
    P={(d,0) for d in range(2,q)}
    checked=0
    for t in range(2,q):
        if q<=t*t:
            break
        for extra in combinations(range(2,q),t-2):
            S={0,1,*extra}
            U=set(range(q))-S
            A={k:v for k,v in L.items() if U<={sub(y,x) for x,y in v}}
            E=set(A)-P
            wanted={(x,y) for x,y in product(range(1,q),repeat=2) if sub(y,x) in U}
            if not P<=set(A) or len(E)!=t*(t-1):
                raise ValueError((q,S,'candidate count'))
            for line in E:
                compatible=sum(not(A[line]&A[pencil]&wanted) for pencil in P)
                if compatible>t-2:
                    raise ValueError((q,S,line,compatible))
            if t==2:
                covers=[set(C) for C in combinations(A,q-2) if set().union(*(A[k] for k in C))>=wanted]
                if covers != [P]:
                    raise ValueError((q,S,'cover failure'))
            checked+=1
    print(f'GF({q}) independent saturation supports PASS, {checked} normalized S')

if __name__=='__main__':
    for data in [(2,3,[1,1,0]),(3,2,[1,0]),(2,4,[1,1,0,0])]:
        check(*data)
