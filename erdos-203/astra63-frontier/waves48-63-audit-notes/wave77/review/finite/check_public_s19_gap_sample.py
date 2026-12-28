#!/usr/bin/env python3
"""Independent public S19 sample at published boundary L=10668000, no private queue.
Compute full GMP gcd and direct exact-order progression census; conservative
residual cap. Not evidence of historical missing producer provenance."""
import hashlib,sys,math,functools,ctypes as C
from fractions import Fraction as F
from pathlib import Path

def need(ok,msg):
    if not ok:raise RuntimeError(msg)
base=Path(sys.argv[1]); P=22_000_000; L=10668000
public=base/'wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs/s19_in95_100.txt'
raw=public.read_bytes()
need(hashlib.sha256(raw).hexdigest()=='89a72e2e837fc82d1ff2f928858cea6fe4754475e568479a2c1a9bbb74b9f77d','public input pin')
need(str(L) in raw.decode().split(),'sample outside published W64 in95 target list')
# Full powers rather than dyadic stripping.
class MPZ(C.Structure):
    _fields_=[('alloc',C.c_int),('size',C.c_int),('limbs',C.c_void_p)]
g=C.CDLL('libgmp.so.10');Z=C.POINTER(MPZ)
def fn(n,args,ret=None):
    f=getattr(g,'__gmpz_'+n);f.argtypes=args;f.restype=ret;return f
ini=fn('init',[Z]);clr=fn('clear',[Z]);power=fn('ui_pow_ui',[Z,C.c_ulong,C.c_ulong]);sub=fn('sub_ui',[Z,Z,C.c_ulong]);gg=fn('gcd',[Z,Z,Z]);sz=fn('sizeinbase',[Z,C.c_int],C.c_size_t);gs=fn('get_str',[C.c_void_p,C.c_int,Z],C.c_void_p)
def full(L):
    x,y,z=MPZ(),MPZ(),MPZ()
    for v in x,y,z:ini(C.byref(v))
    try:
        power(C.byref(x),2,L);power(C.byref(y),3,L);sub(C.byref(x),C.byref(x),1);sub(C.byref(y),C.byref(y),1);gg(C.byref(z),C.byref(x),C.byref(y));buf=C.create_string_buffer(sz(C.byref(z),16)+3);gs(C.byref(buf),16,C.byref(z));return int(buf.value,16)
    finally:
        for v in x,y,z:clr(C.byref(v))
s=bytearray(b'\x01')*(P+1);s[:2]=b'\0\0'
for d in range(2,math.isqrt(P)+1):
    if s[d]:s[d*d::d]=b'\0'*((P-d*d)//d+1)
@functools.lru_cache(None)
def pf(n):
    f=[]
    for p in range(2,math.isqrt(n)+1):
        if p*p>n:break
        if n%p==0:
            f.append(p)
            while n%p==0:n//=p
    if n>1:f.append(n)
    return f
def divs(n):
    lo=[d for d in range(1,math.isqrt(n)+1) if n%d==0]
    return lo+[n//d for d in lo[::-1] if d*d!=n]
def strip(h,p):
    while (d:=math.gcd(h,p))>1:h//=d
    return h
G=full(L);ds=divs(L);subg={d:math.gcd(G,pow(2,d,G)-1,pow(3,d,G)-1) for d in ds}
qs=F(0);qr=F(0);nz=tc=0;known=0;all_known=set()
for e in ds:
    step=math.lcm(e,2);fs=pf(e)
    ps=tuple(p for p in range(step+1,P+1,step) if p>3 and s[p] and pow(2,e,p)==pow(3,e,p)==1 and not any(pow(2,e//d,p)==pow(3,e//d,p)==1 for d in fs))
    need(all_known.isdisjoint(ps),"duplicate prime order bin");all_known.update(ps)
    known+=len(ps);qs+=F(len(ps),e);h=subg[e]
    for d in fs:h=strip(h,subg[e//d])
    for p in ps:h=strip(h,p)
    cap=0;p0=step*((P-1)//step+1)+1
    while h>=p0:h//=p0;cap+=1;p0+=step
    if cap:nz+=1;tc+=cap;qr+=F(cap,e)
# Cross-check global GCD stripping independently of the per-order caps.
H=G
for p in sorted(all_known):
    need(H%p==0,"known prime not dividing full GCD")
    H=strip(H,p)
need(H==1,"this sample has a nontrivial global residual")
print("full GCD stripped by all",len(all_known),"distinct known primes; remaining",H)
print('public L',L,'G_bits',G.bit_length(),'G_hex',hex(G)[2:],'divisor bins',len(ds),'known',known,'nonzero residual bins',nz,'cap',tc)
print('qS',qs,'qR',qr,'qTot',qs+qr,'margin',1-qs-qr,'closed',qs+qr<1)
