#!/usr/bin/env python3
"""Independent progression sieve and direct GMP checks of W69 Track04.
No use of producer or private queues. Requires original W64 ZIP, W69 Track04
directory and libgmp. Full scope by default; --sample-only verifies 12+10.
The archive holds historical references; its target rows are checked before
each replay. GMP full powers are used rather than dyadic decomposition.
"""
import argparse
import ctypes as C, zipfile, csv, io, math, functools, concurrent.futures, time
from fractions import Fraction as F
from pathlib import Path
ap=argparse.ArgumentParser()
ap.add_argument('w64_zip')
ap.add_argument('w69_track04', type=Path)
ap.add_argument('--sample-only', action='store_true')
ap.add_argument('--workers', type=int, default=4)
args=ap.parse_args()
z=zipfile.ZipFile(args.w64_zip);w=args.w69_track04
def rows(b): return list(csv.DictReader(io.StringIO(b.decode()),delimiter='\t'))
s17=rows(z.read('wave_64/w64_s4/s17_in95_100_sb_w64.tsv'))
s18=rows(z.read('wave_63/w63_s5_S18/s18_in95_100_sb_w63.tsv'))
s17new=rows((w/'s17_191_audit_summary.tsv').read_bytes())
s18new=rows((w/'s18_regen_in95_20_60_w69.tsv').read_bytes())
r17={int(r['L']):r for r in s17};r17new={int(r['L']):r for r in s17new}
r18={int(r['L']):r for r in s18new};r18hist={int(r['L']):r for r in s18}
q17=[int(x) for x in z.read('wave_64/w64_s3/replay_inputs/s17_in95_100.txt').split()]
q18=[int(x) for x in z.read('wave_64/w64_s3/replay_inputs/s18_in95_100.txt').split()]
def req(x,msg):
 if not x: raise RuntimeError(msg)
req(len(s17)==len(s17new)==len(r17)==191 and list(r17)==q17 and list(r17new)==q17,'bad S17 coverage')
req(len(s18new)==len(r18)==40 and list(r18)==q18[20:60],'bad S18 coverage')
for n,x in r17new.items():
 r=r17[n]
 req(F(r['qS'])+F(r['qR'])==F(r['qTot'])<1 and F(x['ref_qR'])==F(r['qR']) and F(x['qR_diff'])==F(r['qR'])-F(x['exact_qR']) and F(x['exact_qTot'])==F(r['qS'])+F(x['exact_qR']) and int(x['ref_nz'])==int(r['nz']) and int(x['ref_tcap'])==int(r['tcap']) and int(x['exact_closed'])==1,'bad S17 summary')
for n,x in r18.items():
 req(all(x[k]==r18hist[n][k] for k in x if k!='dt_s'),'bad S18 archive row')
print('Archived comparison S17 191/191 arithmetic; S18 360/360 non-timing fields',flush=True)
census=dict(tuple(map(int,line.split())) for line in z.read('wave_64/w64_s3/replay_inputs/s18_cnt_e.txt').splitlines())
P=22_000_000
s=bytearray(b'\x01')*(P+1);s[0]=s[1]=0
for d in range(2, math.isqrt(P)+1):
 if s[d]: s[d*d:P+1:d]=b'\x00'*((P-d*d)//d+1)
def fact(n):
 out={};q=2
 while q*q<=n:
  while n%q==0: out[q]=out.get(q,0)+1;n//=q
  q+=1
 if n>1: out[n]=1
 return out
@functools.lru_cache(None)
def primes_e(e):
 step=math.lcm(e,2);fac=fact(e)
 ans=[]
 for p in range(step+1,P+1,step):
  if p<5 or not s[p]: continue
  if pow(2,e,p)!=1 or pow(3,e,p)!=1: continue
  if any(pow(2,e//q,p)==pow(3,e//q,p)==1 for q in fac): continue
  ans.append(p)
 req(len(ans)==census.get(e,0),('census mismatch',e,len(ans),census.get(e,0)))
 return tuple(ans)
def divisors(n):
 small=[d for d in range(1,math.isqrt(n)+1) if n%d==0]
 return small+[n//d for d in reversed(small) if d*d!=n]
class MPZ(C.Structure):
 _fields_=[('alloc',C.c_int),('size',C.c_int),('limbs',C.c_void_p)]
g=C.CDLL('libgmp.so.10')
PZ=C.POINTER(MPZ)
def fn(name,args,rest=None):
 f=getattr(g,'__gmpz_'+name);f.argtypes=args;f.restype=rest;return f
init=fn('init',[PZ]);clear=fn('clear',[PZ]);power=fn('ui_pow_ui',[PZ,C.c_ulong,C.c_ulong]);sub=fn('sub_ui',[PZ,PZ,C.c_ulong]);gcd=fn('gcd',[PZ,PZ,PZ]);size=fn('sizeinbase',[PZ,C.c_int],C.c_size_t);gs=fn('get_str',[C.c_void_p,C.c_int,PZ],C.c_void_p)
def full_gcd(n):
 a,b,h=MPZ(),MPZ(),MPZ()
 for x in (a,b,h): init(C.byref(x))
 try:
  power(C.byref(a),2,n);power(C.byref(b),3,n)
  sub(C.byref(a),C.byref(a),1);sub(C.byref(b),C.byref(b),1)
  gcd(C.byref(h),C.byref(a),C.byref(b))
  buf=C.create_string_buffer(size(C.byref(h),16)+3);gs(C.byref(buf),16,C.byref(h))
  return int(buf.value,16)
 finally:
  for x in (a,b,h): clear(C.byref(x))
def strip(x,y):
 while (v:=math.gcd(x,y))>1: x//=v
 return x
def check(n,kind):
 G=full_gcd(n)
 r=(r17 if kind==17 else r18)[n]
 req(G==int(r['G_hex'],16) and G.bit_length()==int(r['bits']),('G mismatch',n))
 ds=divisors(n)
 gcds={d:math.gcd(G,pow(2,d,G)-1,pow(3,d,G)-1) for d in ds}
 qS=qR=F(0);nz=tcap=0
 for e in ds:
  ps=primes_e(e);qS+=F(len(ps),e)
  h=gcds[e]
  for q in fact(e): h=strip(h,gcds[e//q])
  for p in ps: h=strip(h,p)
  step=math.lcm(2,e);candidate=1+step*((P-1)//step+1);c=0
  while h>=candidate:
   h//=candidate;c+=1;candidate+=step
  if c:nz+=1;tcap+=c;qR+=F(c,e)
 req(qS==F(r['qS']),('qS mismatch',n))
 rnew=r17new[n] if kind==17 else r
 vals=(rnew['exact_nz'],rnew['exact_tcap'],rnew['exact_qR'],rnew['exact_qTot']) if kind==17 else (r['nz'],r['tcap'],r['qR'],r['qTot'])
 req((nz,tcap,qR,qS+qR)==(int(vals[0]),int(vals[1]),F(vals[2]),F(vals[3])) and qS+qR<1,('qR row mismatch',kind,n))
 return kind,n
start=time.monotonic()
n17=list(r17);n18=list(r18)
idx17=sorted({0,1,2,11,37,72,95,120,150,170,190,n17.index(10164960)})
idx18=[0,1,5,10,15,20,25,30,35,39]
prior=[(n17[i],17) for i in idx17]+[(n18[i],18) for i in idx18]
rest=[(n,17) for n in n17 if (n,17) not in prior]+[(n,18) for n in n18 if (n,18) not in prior]
for e in sorted({d for n,k in prior+rest for d in divisors(n)}): primes_e(e)
print('Independent progression primality & joint order census all relevant divisor bins',primes_e.cache_info(),'elapsed',round(time.monotonic()-start,2),flush=True)
for tasks in ([prior] if args.sample_only else [prior,rest]):
 count={17:0,18:0}
 with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as ex:
  for f in concurrent.futures.as_completed([ex.submit(check,n,k) for n,k in tasks]):
   k,n=f.result();count[k]+=1
   if sum(count.values())%5==0: print('direct GMP progress',count,round(time.monotonic()-start,2),flush=True)
 print('DIRECT GMP exact nine-field checks complete',count,'elapsed',round(time.monotonic()-start,2),flush=True)
