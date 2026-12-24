#!/usr/bin/env python3
"""Independent reference using brute order enumeration and naive AP sum."""
from pathlib import Path
from fractions import Fraction
from collections import Counter
import re, subprocess, math
Q=256; S=10**12
base=Path(__file__).resolve().parent
ROOT=base.parent/'combined'
def require(b,msg):
    if not b: raise ValueError(msg)
table=[(n**Q).bit_length()-1-8*Q for n in range(256,512)]
stored=list(map(int,re.findall(r'\d+', (ROOT/'log2_table.h').read_text().split('{',1)[1])))
require(stored==table,"table mismatch")
def loglb(x):
    b=x.bit_length()-1
    mant=(x*256)//(1<<b)
    return Q*b+table[mant-256]
def prime(p):
    return all(p%q for q in range(2,math.isqrt(p)+1))
def order(a,p):
    d=1; ai=a%p
    while ai!=1:
        ai=(ai*a)%p;d+=1
    return d
def ref(N):
    P=2*N; known=Counter();stars=Counter();klb=Counter();Kknown={};pcount=0;used=0
    for p in range(2,P+1):
        if not prime(p):continue
        pcount+=1
        if p==2:continue
        d=order(2,p)
        if d<=N:klb[d]+=loglb(p);Kknown[d]=Kknown.get(d,1)*p
        if p>=5:
            e=math.lcm(d,order(3,p))
            if e<=N:
                known[e]+=1;used+=1
                if p!=5 and math.lcm(d//math.gcd(d,4),order(6,p))==e:stars[e]+=1
    caps={}
    # Exact formula with direct elementary totient -> no shared sieve.
    for d in range(1,N+1):
        phi=sum(math.gcd(j,d)==1 for j in range(1,d+1))
        R=Q*(phi+2)-klb[d]-1
        s=math.lcm(2,d);p0=1+s*((P-1)//s+1)
        # Explicit pointwise assign each j to a dyadic block first index.
        candidates=[];x=p0
        # direct filter generating actual candidate integer list (ample cap+1)

        while len(candidates)<phi+4:
            if (x%8 in (1,7))==(((x-1)//d)%2==0):candidates.append(x)
            x+=s
            if x>p0+s*8*(phi+5):break
        k=0
        while k<len(candidates) and R>=0:
            block=0 if k==0 else 1<<(k.bit_length()-1)
            n=max(1,block//8)
            start=block+(k-block)//n*n
            R-=loglb(candidates[start])
            if R<0:break
            k+=1
        caps[d]=k
        # cross-check with exact integer cyclotomic evaluation for d<=80
        if d<=80:
            # exact order-divisor polynomial value using recursion on 2^d - 1
            vals={}
            for i in range(1,d+1):
                v=(1<<i)-1
                for j,n in vals.items():
                    if i%j==0:
                        require(v%n==0,'cyclo noninteger')
                        v//=n
                vals[i]=v
            require(vals[d] < (1<<(phi+2)),f'cyclo bound d={d}')
            K=Kknown.get(d,1)
            require(vals[d]%K==0,f'factor K d={d}')
            curr=K
            # Actual AP prefix product lower bound, verifies capacity not below necessary budget.
            for j in range(k+1): curr*=candidates[j]
            require(curr>vals[d],f'cap not excluding k+1 d={d}')
    expected={};mx=0;bind=0
    for L in range(1,N+1):
        ds=[d for d in range(1,L+1) if L%d==0]
        a=sum((known[d]*S+d-1)//d for d in ds)
        b=a+sum((caps[d]*S+d-1)//d for d in ds)
        savings=[0]
        for m,f in ((12,Fraction(5,72)),(20,Fraction(1,40)),(30,Fraction(1,60)),(60,Fraction(79,720))):
            if L%m==0:savings.append((S*f.numerator)//f.denominator)
        if L%4==0:savings.append(sum(stars[d]*S//(4*d) for d in ds))
        b-=max(savings)
        if b>=S:expected[L]=(a,b)
        elif b>mx:mx=b;bind=L
    dest=base/f'small{N}'
    result=subprocess.run([str(base/'run'/'combined'),str(N)],cwd=dest,capture_output=True,text=True,check=True)
    rows={int(l):(int(a),int(b)) for l,a,b in (line.split() for line in (dest/'unclosed.tsv').read_text().splitlines()[1:])}
    require(rows==expected,f'unclosed rows mismatch N={N}')
    require(f'primes={pcount} joint_used={used}' in result.stdout,'census mismatch')
    require(f'excluded={N-len(expected)} unresolved={len(expected)} max_pass={mx} at L={bind}' in result.stdout,'summary mismatch')
    print(result.stdout.strip())
    print(f'independent exhaustive row classification and exact cap/cyclotomic checks d<=80: PASS N={N}')
if __name__=='__main__':
    print('256 exact log-table entries PASS')
    for N in (1000,):ref(N)
