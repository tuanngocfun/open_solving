#!/usr/bin/env python3
"""Bounded W32 kernel ingress validator (canonical host-generated arithmetic only).

Use: python3 -B -O validate_payload.py ./kernel_u256 < payload
No claim of mathematical source / prime-row / rho / affine provenance validation.
"""
import math,re,sys,subprocess
S=10**24
E_MAX=10**9
U64=(1<<64)-1
U128=(1<<128)-1
U256=(1<<256)-1
MAX_ITEMS=2**20
MAX_GROUPS=4096
MAX_TOKEN=78 # 2^256 has 78 decimal digits
def positive(n,msg):
    if not n: raise ValueError(msg)
def need(flag,msg):
    if not flag: raise ValueError(msg)
def isprime(n):
    return n>=2 and all(n%d for d in range(2,math.isqrt(n)+1))
def validate(payload):
    ts=iter(payload.split())
    def take(limit=U64):
        try: t=next(ts)
        except StopIteration: raise ValueError('unexpected EOF') from None
        need(len(t)<=MAX_TOKEN and re.fullmatch(rb'[0-9]+',t) is not None,'invalid integer token')
        n=int(t); need(n<=limit,'integer exceeds bound'); return n
    q=take(257); need(q>=11 and isprime(q),'stage prime out of domain')
    n=take(MAX_ITEMS); ng=take(MAX_GROUPS); ngp=take(MAX_GROUPS*(MAX_GROUPS+1)//2)
    ma=take(29); mb=take(18)
    need(ng<=n and ngp==ng*(ng+1)//2 and (n==0)==(ng==0),'invalid group header')
    need(take(U128)==S,'unexpected scale')
    for _ in range((ma+1)*(mb+1)):
        rn,rd,td=take(),take(U128),take()
        positive(rd,'zero rd'); positive(td,'zero tail denominator')
        need(rn<=4*rd,'ratio outside arithmetic envelope')
    for _ in range(n):
        a,b,h,n11,v,d,u,w,mask,k=(take(ma),take(mb),take(1),take(11),take(15),take(E_MAX),take(q-1),take(q-1),take(U256),take(24))
        positive(v,'missing stage factor')
        need(math.gcd(math.gcd(u,w),q)==1,'nonprimitive stage gradient')
        support=set(); odd=1
        for _ in range(k):
            r,rv,rp,ga,gb,mm=take(255),take(29),take(E_MAX),take(E_MAX),take(E_MAX),take(E_MAX)
            need(5<=r<q and isprime(r) and r not in support and rv>=1,'invalid odd support')
            need(rp==r**rv and mm==rp and ga<mm and gb<mm,'invalid odd power or modulus')
            need(math.gcd(math.gcd(ga,gb),r)==1,'nonprimitive odd gradient')
            support.add(r); odd*=rp
        need(mask==sum(1<<r for r in support),'mask/support mismatch')
        need(h==bool(support&{5,7}) and n11==len(support-{5,7}),'wrong distortion count')
        need(odd==d and 2**a*3**b*q**v*d<=E_MAX,'invalid order/cutoff')
    total=0
    for _ in range(ng):
        start,l=take(n),take(n)
        need(start==total and l>0 and start+l<=n,'nonpartition group')
        total+=l
    need(total==n,'incomplete partition')
    gps=set()
    for _ in range(ngp):
        i,j,num,den=take(ng),take(ng),take(U128),take(U128)
        need(i<=j<ng and (i,j) not in gps,'invalid/duplicate group pair')
        positive(den,'zero affine denominator')
        need(num<=4*den,'affine ratio outside arithmetic envelope')
        gps.add((i,j))
    need(next(ts,None) is None,'trailing input')
def main():
    try:
        payload=sys.stdin.buffer.read(128*1024*1024+1)
        need(len(payload)<=128*1024*1024,'oversize input')
        validate(payload)
    except (ValueError,OverflowError) as e:
        print(f'REJECT: {e}',file=sys.stderr); return 2
    return subprocess.run([sys.argv[1]],input=payload).returncode
if __name__=='__main__':
    sys.exit(main())
