from math import comb, factorial, isqrt
q0,Q,S=15187,30000,10**12
ps=[n for n in range(2,Q+1) if all(n%d for d in range(2,isqrt(n)+1))]
A={2:[1,1],3:[1,4,1],4:[1,11,11,1]}
for t in (2,3,4):
    pref=S
    for p in ps:
        if p>=q0: break
        den=(p-1)**t; num=sum(c*p**(t-i) for i,c in enumerate(A[t]))
        if p>=5: num,den=20*num-3*den,17*den
        pref=pref*num//den
    low=0
    for l in range(q0,Q+1,1000):
        u=min(l+999,Q); count=sum(l<=p<=u for p in ps)
        n=3*t*u//(20*(t-1))
        low+=count*2**t*pref*(20*n-3*u)//(factorial(t)*17*u*comb(n,t))
    if low<=S//10: raise RuntimeError('unexpected')
    print(t,low)
