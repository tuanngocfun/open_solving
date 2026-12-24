import itertools as I
def prime(q):return q>1 and all(q%d for d in range(2,int(q**.5)+1))
n=0
for q in range(11,102):
    if not prime(q):continue
    for r in range(2,(q-3)//4+1,2):
        A={x%q for x in range(-r,r+1) if x}
        B={x%q for x in range(-r-1,r+2)}
        C={x%q for x in range(-2*r-1,2*r+2) if abs(x)<r+1 or x%2==0}
        D={x%q for x in range(-r+1,r,2)}
        if len(C)!=3*r+1 or len(D)!=r or 2*q-len(A)-len(B)+len(C)+len(D)!=2*q-2:raise ValueError('wrong count')
        if not all((x+y)%q in C or (x-y)%q in D for x,y in I.product(A,B)):raise ValueError('uncovered')
        n+=1
print(n,'finite spot checks of symbolic even-r family')
