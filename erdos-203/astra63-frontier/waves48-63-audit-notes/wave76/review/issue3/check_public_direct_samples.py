#!/usr/bin/env python3
"""Fresh full-power GMP samples from public S17,S18,S19 certificates only.
No producer or private queue. Rebuild exact order census on the sample's divisors.
"""
import csv,hashlib,sys,math,functools,ctypes as C
from fractions import Fraction as F
from pathlib import Path

def need(ok,msg):
    if not ok: raise RuntimeError(msg)
base=Path(sys.argv[1]); P=22_000_000
def read(rel,pin):
    b=(base/rel).read_bytes();need(hashlib.sha256(b).hexdigest()==pin,'pin '+rel)
    return list(csv.DictReader(b.decode().splitlines(),delimiter='\t'))
r17=read('wave67/provenance-w64/selected/wave_64/w64_s4/s17_in95_100_sb_w64.tsv','f0fcd20667cf9ce3860e7fa59dbbe25c1781e94f5d0f56f3dd5c0150a0b0bdfc')
r18=read('wave67/provenance-w64/selected/wave_63/w63_s5_S18/s18_in95_100_sb_w63.tsv','3413714d49bfa8d55967c305f835a6d6f9437b00c7b9c796b1f06acf2b1da610')
r19=read('wave67/provenance-w64/selected/wave_62/w62_s5_dir2_s19/s19_in95_100_sb_w62.tsv','0de3212e6db150ad1d5ce0c306a00501c68196100bd8deef5c83454aaa65e5af')
# Only publicly archived completed rows, not missing targets.
samples=[('S17',next(r for r in r17 if r['L']=='10000800')),('S18',max(r18,key=lambda r:F(r['qTot']))),('S19',max(r19,key=lambda r:F(r['qTot'])))]
print('public samples',[(k,r['L']) for k,r in samples],flush=True)
s=bytearray(b'\x01')*(P+1);s[:2]=b'\0\0'
for d in range(2,math.isqrt(P)+1):
    if s[d]: s[d*d::d]=b'\0'*((P-d*d)//d+1)
@functools.lru_cache(None)
def pf(n):
    p=2; f=[]
    while p*p<=n:
        if n%p==0:
            f.append(p)
            while n%p==0:n//=p
        p+=1
    if n>1:f.append(n)
    return f
@functools.lru_cache(None)
def primes_e(e):
    step=math.lcm(e,2);fs=pf(e)
    return tuple(p for p in range(step+1,P+1,step) if p>3 and s[p] and pow(2,e,p)==pow(3,e,p)==1 and not any(pow(2,e//d,p)==pow(3,e//d,p)==1 for d in fs))
def divs(n):
    lo=[d for d in range(1,math.isqrt(n)+1) if n%d==0]
    return lo+[n//d for d in lo[::-1] if d*d!=n]
class MPZ(C.Structure):
    _fields_=[('alloc',C.c_int),('size',C.c_int),('limbs',C.c_void_p)]
g=C.CDLL('libgmp.so.10');Z=C.POINTER(MPZ)
def fn(n,args,ret=None):
    f=getattr(g,'__gmpz_'+n);f.argtypes=args;f.restype=ret;return f
ini=fn('init',[Z]);clr=fn('clear',[Z]);power=fn('ui_pow_ui',[Z,C.c_ulong,C.c_ulong]);sub=fn('sub_ui',[Z,Z,C.c_ulong]);gg=fn('gcd',[Z,Z,Z]);sz=fn('sizeinbase',[Z,C.c_int],C.c_size_t);gs=fn('get_str',[C.c_void_p,C.c_int,Z],C.c_void_p)
def full(L):
    x,y,z=MPZ(),MPZ(),MPZ()
    for v in (x,y,z):ini(C.byref(v))
    try:
        power(C.byref(x),2,L);power(C.byref(y),3,L);sub(C.byref(x),C.byref(x),1);sub(C.byref(y),C.byref(y),1);gg(C.byref(z),C.byref(x),C.byref(y));buf=C.create_string_buffer(sz(C.byref(z),16)+3);gs(C.byref(buf),16,C.byref(z));return int(buf.value,16)
    finally:
        for v in (x,y,z):clr(C.byref(v))
def strip(h,p):
    while (d:=math.gcd(h,p))>1:h//=d
    return h
for label,r in samples:
    L=int(r['L']);G=full(L);need(G==int(r['G_hex'],16) and G.bit_length()==int(r['bits']),('GCD',label,L));ds=divs(L)
    subg={d:math.gcd(G,pow(2,d,G)-1,pow(3,d,G)-1) for d in ds};qs=F(0);qr=F(0);nz=tc=0
    for e in ds:
        ps=primes_e(e);qs+=F(len(ps),e);h=subg[e]
        for d in pf(e):h=strip(h,subg[e//d]);
        for p in ps:h=strip(h,p)
        step=math.lcm(e,2);c=0;p0=step*((P-1)//step+1)+1
        while h>=p0: h//=p0;c+=1;p0+=step
        if c:nz+=1;tc+=c;qr+=F(c,e)
    need(qs==F(r['qS']) and qr<=F(r['qR']) and qs+qr<1 and F(r['qS'])+F(r['qR'])==F(r['qTot']) and r['closed']=='1',('charge',label,L))
    if label=='S18':need((nz,tc,qr,qs+qr)==(int(r['nz']),int(r['tcap']),F(r['qR']),F(r['qTot'])),('S18 exact',L))
    print(label,L,'full GCD and direct joint orders PASS','exact qS',qs,'exact qR',qr,'historical qR',r['qR'],'qTot',qs+qr,'strict margin',1-qs-qr,'bins',len(ds),flush=True)
print('PASS 3/3 public samples, distinct divisor bins',primes_e.cache_info().currsize)
