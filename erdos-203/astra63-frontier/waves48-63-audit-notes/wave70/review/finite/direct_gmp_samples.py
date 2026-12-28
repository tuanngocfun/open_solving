#!/usr/bin/env python3
"""Independent direct full-power GMP sample audit; read only public archive members."""
from pathlib import Path
from fractions import Fraction as F
import argparse,zipfile,csv,io,math,ctypes as C,functools,time,concurrent.futures,hashlib

def require(ok,msg):
    if not ok: raise RuntimeError(msg)
def rows(b): return list(csv.DictReader(io.StringIO(b.decode()),delimiter="\t"))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--w64",required=True,type=Path)
    p.add_argument("--w70",required=True,type=Path)
    a=p.parse_args(); start=time.monotonic()
    with zipfile.ZipFile(a.w64) as z:
        targets=z.read("wave_64/w64_s3/replay_inputs/s18_in95_100.txt")
        bref=z.read("wave_63/w63_s5_S18/s18_in95_100_sb_w63.tsv")
        bs17=z.read("wave_64/w64_s4/s17_in95_100_sb_w64.tsv")
        bcensus=z.read("wave_64/w64_s3/replay_inputs/s18_cnt_e.txt")
    for raw,sha in [(targets,"5b0aa81ce0b1e36f4a964a427f271656425f379149255a60b815bb0d587ea2bb"),(bref,"3413714d49bfa8d55967c305f835a6d6f9437b00c7b9c796b1f06acf2b1da610"),(bs17,"f0fcd20667cf9ce3860e7fa59dbbe25c1781e94f5d0f56f3dd5c0150a0b0bdfc"),(bcensus,"e3c4728f680416e5a9ec5d8d2f86466c1454c7d14204075ea24778c4e789e893")]:
        require(hashlib.sha256(raw).hexdigest()==sha,"upstream pin mismatch")
    target=[int(x) for x in targets.split()]
    r17=rows(bs17)
    with zipfile.ZipFile(a.w70) as z:
        names=[n for n in z.namelist() if n.endswith("/s18_regen_in95_60_187_w70.tsv")]
        require(len(names)==1,"Wave70 output member not unique")
        batch=rows(z.read(names[0]))
    require([int(r["L"]) for r in batch]==target[60:187],"bad Wave70 slice")
    cn=dict(tuple(map(int,line.split())) for line in bcensus.splitlines())
    P=22_000_000
    s=bytearray(b"\x01")*(P+1);s[0]=s[1]=0
    for d in range(2,math.isqrt(P)+1):
        if s[d]:s[d*d:P+1:d]=b"\x00"*((P-d*d)//d+1)
    @functools.lru_cache(None)
    def factors(n):
        fs=[];q=2
        while q*q<=n:
            if n%q==0:
                fs.append(q)
                while n%q==0:n//=q
            q+=1
        if n>1:fs.append(n)
        return fs
    @functools.lru_cache(None)
    def primes(e):
        step=math.lcm(e,2)
        ps=[p for p in range(step+1,P+1,step) if p>3 and s[p] and pow(2,e,p)==1 and pow(3,e,p)==1 and all(not(pow(2,e//q,p)==pow(3,e//q,p)==1) for q in factors(e))]
        require(len(ps)==cn.get(e,0),("bad census",e))
        return ps
    def divisors(n):
        small=[d for d in range(1,math.isqrt(n)+1) if n%d==0]
        return small+[n//d for d in reversed(small) if d*d!=n]
    class MPZ(C.Structure): _fields_=[("alloc",C.c_int),("size",C.c_int),("limbs",C.c_void_p)]
    g=C.CDLL("libgmp.so.10");PZ=C.POINTER(MPZ)
    def fn(name,args,rest=None):
        f=getattr(g,"__gmpz_"+name);f.argtypes=args;f.restype=rest;return f
    init=fn("init",[PZ]);clear=fn("clear",[PZ]);pw=fn("ui_pow_ui",[PZ,C.c_ulong,C.c_ulong]);sub=fn("sub_ui",[PZ,PZ,C.c_ulong]);gcd=fn("gcd",[PZ,PZ,PZ]);sz=fn("sizeinbase",[PZ,C.c_int],C.c_size_t);gs=fn("get_str",[C.c_void_p,C.c_int,PZ],C.c_void_p)
    def fullg(n):
        x,y,h=MPZ(),MPZ(),MPZ()
        for z in (x,y,h):init(C.byref(z))
        try:
            pw(C.byref(x),2,n);pw(C.byref(y),3,n);sub(C.byref(x),C.byref(x),1);sub(C.byref(y),C.byref(y),1);gcd(C.byref(h),C.byref(x),C.byref(y))
            buf=C.create_string_buffer(sz(C.byref(h),16)+3);gs(C.byref(buf),16,C.byref(h));return int(buf.value,16)
        finally:
            for z in (x,y,h):clear(C.byref(z))
    def strip(h,p):
        while (d:=math.gcd(h,p))>1:h//=d
        return h
    def verify(r,conservative):
        n=int(r["L"]);G=fullg(n)
        require(G==int(r["G_hex"],16) and G.bit_length()==int(r["bits"]),("G mismatch",n))
        divs=divisors(n);gg={d:math.gcd(G,pow(2,d,G)-1,pow(3,d,G)-1) for d in divs};QS=QR=F(0);nz=tc=0
        for e in divs:
            ps=primes(e);QS+=F(len(ps),e);h=gg[e]
            for q in factors(e):h=strip(h,gg[e//q])
            for q in ps:h=strip(h,q)
            step=math.lcm(e,2);c=0;p0=step*((P-1)//step+1)+1
            while h>=p0:
                h//=p0;c+=1;p0+=step
            if c:nz+=1;tc+=c;QR+=F(c,e)
        require(QS==F(r["qS"]) and QS+QR<1 and r["closed"]=="1" and F(r["qTot"])==F(r["qS"])+F(r["qR"]),("charge mismatch",n))
        if conservative:require(QR<=F(r["qR"]),("non-conservative",n))
        else:require((nz,tc,QR,QR+QS)==(int(r["nz"]),int(r["tcap"]),F(r["qR"]),F(r["qTot"])),("bad exact charges",n))
        print("direct GMP","S17" if conservative else "S18",n,"PASS",str(QS+QR),flush=True)
    maxrow=max(batch,key=lambda r:F(r["qTot"]));sample=[batch[i] for i in (0,18,36,54,72,90,108,126)]
    sample=list({r["L"]:r for r in sample+[maxrow]}.values())
    ss17=list({r["L"]:r for r in [r17[0],r17[-1],next(r for r in r17 if r["L"]=="10164960")]}.values())
    needed={e for r in sample+ss17 for e in divisors(int(r["L"]))}
    print("Independent samples",[r["L"] for r in sample],[r["L"] for r in ss17],flush=True)
    for e in sorted(needed):primes(e)
    print("sample divisor bins",len(needed),"census match",flush=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        f=[pool.submit(verify,r,False) for r in sample]+[pool.submit(verify,r,True) for r in ss17]
        for q in concurrent.futures.as_completed(f):q.result()
    print("DIRECT GMP completed",len(sample),"S18 and",len(ss17),"S17","elapsed seconds",round(time.monotonic()-start,2))
if __name__=="__main__":main()
