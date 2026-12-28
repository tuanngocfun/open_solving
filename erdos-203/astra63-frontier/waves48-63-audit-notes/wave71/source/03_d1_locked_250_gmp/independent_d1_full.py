#!/usr/bin/env python3
"""Scoped independent Wave70 D1 audit: trial division, exact joint-order
reduction from L, full-power GMP and segmented prime-product stripping.
No producer/checker dependency; pins the four upstream data files."""
import argparse, concurrent.futures, csv, ctypes as C, hashlib, math, time
from fractions import Fraction as F
from pathlib import Path

PINS={
'corrected':'af115f8341cbb0c9097883f286fecd8fe0db6913ade2c67e1659186a2f96f22e',
'old':'bea5052c7f2ec7c2b96bf7059c4958fb5225e9dce37576387fc7c46e0fb057d5',
'raw':'2bf30c797151dde559f3b5e443c15c01ed1d5fe3e249b9f18ed0ba33b9830111',
'known':'52d6329063129985f45be42b182a0f49281ec727be385189f0fda51e5aac0e2c'}
CAP=5_000_000
def need(x,msg):
    if not x: raise ValueError(msg)
def load(path,name):
    need(hashlib.sha256(path.read_bytes()).hexdigest()==PINS[name],f'pin mismatch {name}')
    with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def factor(n):
    fs=[];d=2
    while d*d<=n:
        if n%d==0:
            fs.append(d)
            while n%d==0:n//=d
        d=d+1 if d==2 else d+2
    if n>1:fs.append(n)
    return fs
def order(p,L):
    need(pow(2,L,p)==pow(3,L,p)==1,('not period',p,L))
    e=L
    for d in factor(L):
        while e%d==0 and pow(2,e//d,p)==pow(3,e//d,p)==1:e//=d
    return e
def arithmetic(corr,old,raw,known):
    same=set(r['L'] for r in corr)
    need(len(same)==len(corr)==250 and all(set(r['L'] for r in rr)==same and len(rr)==250 for rr in (old,raw,known)),'row census')
    old={r['L']:r for r in old};raw={r['L']:r for r in raw};known={r['L']:r for r in known}
    worst=(F(0),0);fixed=0;ps=set()
    for r in corr:
        l=r['L'];L=int(l);g=int(r['G_L_free']);facs=[] if g==1 else [int(p) for p in r['gt1_factors'].split('*')]
        need(len(facs)==len(set(facs))==int(r['gt1_prime_count']) and math.prod(facs)==g,'factor census')
        need(all(p>CAP and factor(p)==[p] for p in facs),'factor primality')
        ps.update(facs)
        charge=sum((F(1,order(p,L)) for p in facs),F(0));ks=F(int(r['known_sum_ceil'])-int(r['saving']),10**12)
        need(ks==F(r['ksum_exact']) and charge==F(r['free_sum_frac']) and ks+charge==F(r['full_bound_frac'])<1 and 1-ks-charge==F(r['margin_frac']),'bound')
        need(all(r[k]==raw[l][k] for k in raw[l]),'raw row differs')
        need(all(r[k]==known[l][k] for k in ('L','known_sum_ceil','saving')),'pinned known differs')
        fixed+=F(old[l]['free_sum_frac'])!=charge
        if L==2430234:print('witness',[(p,order(p,L)) for p in facs],'sumfree',charge,flush=True)
        worst=max(worst,(ks+charge,L))
    print('independent exact arithmetic',len(corr),'fixed',fixed,'unique primes',len(ps),'worst',worst,flush=True)
class MPZ(C.Structure):
    _fields_=[('alloc',C.c_int),('size',C.c_int),('limbs',C.c_void_p)]
def gmp_functions():
    g=C.CDLL('libgmp.so.10')
    PZ=C.POINTER(MPZ)
    def fn(n,args,rest=None):
        f=getattr(g,'__gmpz_'+n);f.argtypes=args;f.restype=rest;return f
    return (fn('init',[PZ]),fn('clear',[PZ]),fn('ui_pow_ui',[PZ,C.c_ulong,C.c_ulong]),fn('sub_ui',[PZ,PZ,C.c_ulong]),fn('gcd',[PZ,PZ,PZ]),fn('sizeinbase',[PZ,C.c_int],C.c_size_t),fn('get_str',[C.c_void_p,C.c_int,PZ],C.c_void_p))
def direct(corr,workers):
    s=bytearray(b'\x01')*(CAP+1);s[:2]=b'\0\0'
    for i in range(2,math.isqrt(CAP)+1):
        if s[i]:s[i*i::i]=b'\0'*((CAP-i*i)//i+1)
    primes=[i for i in range(5,CAP+1) if s[i]]
    segments=[(primes[i:i+128],math.prod(primes[i:i+128])) for i in range(0,len(primes),128)]
    print('prime census',len(primes),'segments',len(segments),flush=True)
    init,clear,power,sub,gcd,size,gs=gmp_functions()
    def full(n):
        a,b,h=MPZ(),MPZ(),MPZ()
        for x in a,b,h:init(C.byref(x))
        try:
            power(C.byref(a),2,n);power(C.byref(b),3,n)
            sub(C.byref(a),C.byref(a),1);sub(C.byref(b),C.byref(b),1)
            gcd(C.byref(h),C.byref(a),C.byref(b))
            buf=C.create_string_buffer(size(C.byref(h),16)+3)
            gs(C.byref(buf),16,C.byref(h))
            return int(buf.value,16)
        finally:
            for x in a,b,h:clear(C.byref(x))
    def check(r):
        L=int(r['L']);h=full(L);cnt=0
        for ps,prod in segments:
            v=math.gcd(h,prod)
            if v>1:
                for p in ps:
                    if v%p==0:
                        cnt+=1
                        while h%p==0:h//=p
            if h==1:break
        need((cnt,h.bit_length(),h)==(int(r['n_stripped']),int(r['gfree_bits']),int(r['G_L_free'])),(L,cnt,h.bit_length(),h))
        return r['status']
    start=time.monotonic();eq=gt=0
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        for i,f in enumerate(concurrent.futures.as_completed([ex.submit(check,r) for r in corr]),1):
            st=f.result();eq+=st=='FREE_EQ_1';gt+=st=='FREE_GT_1'
            if i%10==0:print('direct independent GMP/segmented sieve',i,'/250',eq,gt,'elapsed',round(time.monotonic()-start,2),flush=True)
    print('complete',eq,gt,round(time.monotonic()-start,2),flush=True)
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for n in PINS:ap.add_argument('--'+n,type=Path,required=True)
    ap.add_argument('--workers',type=int,default=4);a=ap.parse_args()
    need(1<=a.workers<=4,'worker count')
    corr,old,raw,known=(load(getattr(a,n),n) for n in PINS)
    arithmetic(corr,old,raw,known);direct(corr,a.workers)
if __name__=='__main__':main()
