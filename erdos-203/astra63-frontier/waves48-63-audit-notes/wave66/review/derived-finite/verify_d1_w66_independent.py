#!/usr/bin/env python3
"""Wave66 D1 exact corrected joint-order arithmetic and full-GCD check.

Uses direct GMP integer powers (no dyadic decomposition), deterministic small-prime
factorization verification, W60 pinned input values and W64 exclusion queue.
Checks newly supplied 250 rows, not historical closure claims.
"""
import argparse
import csv
import ctypes as C
import ctypes.util
import hashlib
import io
import math
from pathlib import Path
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor
import zipfile
import sympy as sp

SCALE=10**12
CUT=5_000_000
OLD_CUT=20_000_000
W64_SHA="8b97000002e34b8475c56a4f8cead1dfb3d6ae3211fdcb2614325e24b017c5a0"
IN_SHA="52d6329063129985f45be42b182a0f49281ec727be385189f0fda51e5aac0e2c"
RAW_SHA="2bf30c797151dde559f3b5e443c15c01ed1d5fe3e249b9f18ed0ba33b9830111"
LEDGER_SHA="bea5052c7f2ec7c2b96bf7059c4958fb5225e9dce37576387fc7c46e0fb057d5"
IN_HEADER="L known_sum_ceil best_upper_ceil saving".split()
RAW_HEADER="L known_sum_ceil saving status n_stripped gfree_bits G_L_free".split()
LEDGER_HEADER="L known_sum_ceil saving ksum_exact status n_stripped gfree_bits G_L_free gt1_factors gt1_prime_count free_sum_frac full_bound_frac margin_frac closed_verdict".split()

def need(ok,msg):
    if not ok:
        raise ValueError(msg)

def digest(b,h):
    need(hashlib.sha256(b).hexdigest()==h,"SHA-256 mismatch")
    return b

def table(b,header):
    r=csv.DictReader(io.StringIO(b.decode("utf-8")),delimiter="\t")
    need(r.fieldnames==header,"bad header")
    out=list(r)
    need(bool(out),"empty ledger")
    need(all(None not in x and all(v is not None and v!="" for v in x.values()) for x in out),"malformed row")
    need(all(x["L"].isdigit() and str(int(x["L"]))==x["L"] for x in out),"noncanonical L")
    need(len(set(x["L"] for x in out))==len(out),"duplicate periods")
    return out

def prime_factors(f):
    need(all(p>=2 and p<2**64 and sp.isprime(p) and k>=1 for p,k in f.items()),"factor primality not deterministic or invalid")
    return math.prod(p**k for p,k in f.items())

def parse_factors(s):
    if s=="1":
        return {}
    d={}
    for tok in s.split("*"):
        p,*es=tok.split("^")
        need(len(es)<=1,"bad factor syntax")
        p,e=int(p),int(es[0]) if es else 1
        need(p not in d,"duplicate factor")
        d[p]=e
    return d

def joint_order(p,L):
    need(pow(2,L,p)==pow(3,L,p)==1,"p not in gcd")
    e=L
    for q in sp.factorint(L):
        while e%q==0 and pow(2,e//q,p)==pow(3,e//q,p)==1:
            e//=q
    need((p-1)%e==0 and L%e==0,"bad order divisibility")
    need(all(pow(2,e//q,p)!=1 or pow(3,e//q,p)!=1 for q in sp.factorint(e)),"nonminimal order")
    return e

def verify_arithmetic(row,pinned,raw):
    L=int(row["L"])
    need(2_000_000<=L<=2_500_000,"range")
    need(all(row[k]==pinned[k] for k in ("known_sum_ceil","saving")),"pinned fields mismatch")
    need(all(row[k]==raw[k] for k in RAW_HEADER),"raw fields mismatch")
    k,s,ns,bits,g=(int(row[k]) for k in ("known_sum_ceil","saving","n_stripped","gfree_bits","G_L_free"))
    need(k>=s>=0 and ns>=0 and g>=1 and bits==g.bit_length(),"invalid numeric fields")
    known=F(k-s,SCALE)
    need(known==F(row["ksum_exact"]),"known arithmetic")
    f=parse_factors(row["gt1_factors"])
    need(prime_factors(f)==g and int(row["gt1_prime_count"])==len(f),"factor product/count")
    need(all(p>CUT for p in f),"small factor retained")
    orders={p:joint_order(p,L) for p in f}
    old_extra=sum((F(1,p) for p in f),F(0))
    need(old_extra==F(row["free_sum_frac"]),"submitted arithmetic mismatch")
    need(known+old_extra==F(row["full_bound_frac"]) and 1-known-old_extra==F(row["margin_frac"]),"submitted margin mismatch")
    corrected=sum((F(1,e) for e in orders.values()),F(0))
    corrected20=sum((F(1,e) for p,e in orders.items() if p>OLD_CUT),F(0))
    upper=known+corrected
    need(upper<1,"corrected bound not below one")
    need(row["status"]==("FREE_EQ_1" if g==1 else "FREE_GT_1"),"status mismatch")
    need(row["closed_verdict"]==("CLOSED_FREE_EQ_1" if g==1 else "CLOSED_GT1_FACTORED"),"verdict mismatch")
    return dict(row,gt1_joint_orders=",".join(f"{p}:{e}" for p,e in sorted(orders.items())) or "1",
                correct_free_sum_frac=str(corrected),correct_full_bound_frac=str(upper),
                correct_margin_frac=str(1-upper),correct_bound_cut20m=str(known+corrected20))

def full_gcd(L):
    lib=C.CDLL(C.util.find_library("gmp") or "libgmp.so.10")
    class Z(C.Structure):
        _fields_=[("alloc",C.c_int),("size",C.c_int),("d",C.c_void_p)]
    ptr=C.POINTER(Z)
    specs={
      "__gmpz_init":[ptr],"__gmpz_clear":[ptr],
      "__gmpz_ui_pow_ui":[ptr,C.c_ulong,C.c_ulong],"__gmpz_sub_ui":[ptr,ptr,C.c_ulong],
      "__gmpz_gcd":[ptr,ptr,ptr],"__gmpz_get_str":[C.c_char_p,C.c_int,ptr],
      "__gmpz_sizeinbase":[ptr,C.c_int]}
    for n,args in specs.items():
        f=getattr(lib,n);f.argtypes=args;f.restype=None
    lib.__gmpz_get_str.restype=C.c_void_p
    lib.__gmpz_sizeinbase.restype=C.c_size_t
    a,b,g=Z(),Z(),Z()
    try:
        for x,p in ((a,2),(b,3),(g,1)):
            lib.__gmpz_init(C.byref(x))
            lib.__gmpz_ui_pow_ui(C.byref(x),p,L)
            lib.__gmpz_sub_ui(C.byref(x),C.byref(x),1)
        lib.__gmpz_gcd(C.byref(g),C.byref(a),C.byref(b))
        buf=C.create_string_buffer(lib.__gmpz_sizeinbase(C.byref(g),16)+2)
        lib.__gmpz_get_str(buf,16,C.byref(g))
        return int(buf.value,16)
    finally:
        for x in (a,b,g):
            lib.__gmpz_clear(C.byref(x))

def trial_strip(ratio):
    d={}
    for p in sp.sieve.primerange(2,CUT+1):
        p=int(p)
        if p*p>ratio:
            break
        while ratio%p==0:
            ratio//=p;d[p]=d.get(p,0)+1
        if ratio==1:
            break
    if ratio>1:
        need(ratio<=CUT and sp.isprime(ratio),"unstripped prime or composite remainder")
        d[ratio]=d.get(ratio,0)+1
    return d

def check_full(row):
    L=int(row["L"]);gf=int(row["G_L_free"]);g=full_gcd(L)
    need(g%gf==0,f"{L}: claimed residual not divisor")
    ratio=g//gf
    stripped=trial_strip(ratio)
    need(prime_factors(stripped)==ratio,f"{L}: incomplete stripped-factor product")
    need(all(p<=CUT for p in stripped),f"{L}: omitted residual factor")
    need(len(stripped)==int(row["n_stripped"]),f"{L}: stripped count")
    return dict(row,full_gcd_hex=format(g,"x"),stripped_factors="*".join(f"{p}^{k}" for p,k in sorted(stripped.items())) or "1",
                exact_stripped_gcd="PASS")

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prior-zip",type=Path,required=True)
    ap.add_argument("--source",type=Path,required=True,help="03_dir1_2m_2p5m_14col directory")
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--workers",type=int,default=2)
    ap.add_argument("--arithmetic-only",action="store_true")
    args=ap.parse_args()
    need(1<=args.workers<=4,"workers range")
    z=zipfile.ZipFile(io.BytesIO(digest(args.prior_zip.read_bytes(),W64_SHA)))
    prior=table(z.read("wave_64/w64_s6/gl_2M_2p5M_cum_w64_s6.tsv"),RAW_HEADER)
    pool=table(z.read("wave_60/w60_s1/unresolved_2M_2p5M.tsv"),IN_HEADER)
    inp=table(digest((args.source/"chunk_2m_w66_250_in.tsv").read_bytes(),IN_SHA),IN_HEADER)
    raw=table(digest((args.source/"gl_2M_2p5M_w66_250_raw.tsv").read_bytes(),RAW_SHA),RAW_HEADER)
    led=table(digest((args.source/"gl_2M_2p5M_w66_250_14col.tsv").read_bytes(),LEDGER_SHA),LEDGER_HEADER)
    need(len(prior)==27500 and len(pool)==32031 and len(inp)==len(raw)==len(led)==250,"count mismatch")
    prior_ids={int(x["L"]) for x in prior}
    pool_map={int(x["L"]):x for x in pool}
    need(prior_ids.issubset(pool_map),"prior outside pool")
    need(all([x["L"] for x in group]==[x["L"] for x in inp] for group in (raw,led)),"row order mismatch")
    need([int(x["L"]) for x in inp]==sorted(set(pool_map)-prior_ids)[:250],"not next residual queue")
    need(all(x==pool_map[int(x["L"])] for x in inp),"input fields not pinned")
    res=[verify_arithmetic(a,b,c) for a,b,c in zip(led,inp,raw)]
    gt=sum(int(x["G_L_free"])>1 for x in res)
    nfac=sum(int(x["gt1_prime_count"]) for x in res)
    w=max(res,key=lambda r:F(r["correct_full_bound_frac"]))
    diff=max((F(x["correct_free_sum_frac"])-F(x["free_sum_frac"]),int(x["L"])) for x in res)
    print(f"ARITHMETIC PASS 250/250; EQ1={250-gt} GT1={gt} factors={nfac}; worst={w['correct_full_bound_frac']} L={w['L']}; max understatement={diff}",flush=True)
    if not args.arithmetic_only:
        results=[]
        sp.sieve.extend(CUT)
        # Incremental checkpoint contains only independently verified rows.
        with args.out.open("w",newline="",encoding="utf-8") as f, ProcessPoolExecutor(max_workers=args.workers) as ex:
            wr=None
            for i,row in enumerate(ex.map(check_full,res),1):
                if wr is None:
                    wr=csv.DictWriter(f,fieldnames=list(row),delimiter="\t",lineterminator="\n")
                    wr.writeheader()
                wr.writerow(row)
                f.flush()
                results.append(row)
                if i%25==0:
                    print(f"FULL DIRECT GMP STRIPPED GCD {i}/250",flush=True)
        res=results
    if args.arithmetic_only:
        with args.out.open("w",newline="",encoding="utf-8") as f:
            wr=csv.DictWriter(f,fieldnames=list(res[0]),delimiter="\t",lineterminator="\n")
            wr.writeheader();wr.writerows(res)
    print("PASS exact corrected 1/e_p bound; full stripped-GCD "+("NOT RUN" if args.arithmetic_only else "250/250 PASS"),flush=True)

if __name__=="__main__":
    main()
