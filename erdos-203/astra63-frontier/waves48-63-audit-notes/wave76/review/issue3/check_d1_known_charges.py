#!/usr/bin/env python3
"""Compare archived known-charge values to fresh 5M exact joint-order census.
This does not derive the geometric savings (different proof obligation)."""
from pathlib import Path
import csv,sys,subprocess,tempfile,math,hashlib
from fractions import Fraction as F
base=Path(sys.argv[1]); source=Path(__file__).with_name('d1_known_order_census.cpp'); S=10**12
with tempfile.TemporaryDirectory() as td:
    binary=Path(td)/'census';subprocess.run(['g++','-std=c++17','-O3',str(source),'-o',str(binary)],check=True); out=subprocess.check_output([str(binary)],text=True)
cnt=dict(map(lambda l:tuple(map(int,l.split())),out.splitlines()));print('order bins',len(cnt),'prime count',sum(cnt.values()))
if sum(cnt.values())!=348511:raise RuntimeError('unexpected prime count')
p=base/'wave66/source/03_dir1_2m_2p5m_14col/chunk_2m_w66_250_in.tsv';raw=p.read_bytes()
if hashlib.sha256(raw).hexdigest()!='52d6329063129985f45be42b182a0f49281ec727be385189f0fda51e5aac0e2c':raise RuntimeError('known table pin')
rows=list(csv.DictReader(raw.decode().splitlines(),delimiter='\t'))
def divs(n):
    lo=[d for d in range(1,math.isqrt(n)+1) if n%d==0]
    return lo+[n//d for d in lo[::-1] if d*d!=n]
def ceil(x):return -(-x.numerator//x.denominator)
corr_path=base/'wave67/review/derived-finite/d1_strict_corrected_w66_250.tsv';corr_raw=corr_path.read_bytes()
if hashlib.sha256(corr_raw).hexdigest()!='af115f8341cbb0c9097883f286fecd8fe0db6913ade2c67e1659186a2f96f22e':raise RuntimeError('corrected table pin')
corr={int(r['L']):r for r in csv.DictReader(corr_raw.decode().splitlines(),delimiter='\t')}
if set(corr)!={int(r['L']) for r in rows}:raise RuntimeError('row census')
no_saving=[]; requires_saving=[]; max_nosave=(F(0),0)
flags={'exact_ceil':0,'ceil_each_order':0,'ceil_each_prime':0,'valid_upper':0};worst_over=(F(0),0);under=[];examples=[]
for r in rows:
    L=int(r['L']);ds=divs(L);ks=sum((F(cnt.get(e,0),e) for e in ds),F(0));k=int(r['known_sum_ceil'])
    cs=[ceil(ks*S),sum(ceil(F(cnt.get(e,0)*S,e)) for e in ds),sum(cnt.get(e,0)*ceil(F(S,e)) for e in ds)]
    for f,c in zip(['exact_ceil','ceil_each_order','ceil_each_prime'],cs):flags[f]+=int(k==c)
    flags['valid_upper']+=int(F(k,S)>=ks)
    exact_total=ks+F(corr[L]['free_sum_frac'])
    if exact_total<1:
        no_saving.append(L);max_nosave=max(max_nosave,(exact_total,L))
    else:requires_saving.append((L,exact_total))
    if F(k,S)<ks:under.append((L,str(ks-F(k,S))))
    worst_over=max(worst_over,(F(k,S)-ks,L))
    if len(examples)<3:examples.append((L,k,cs,str(ks)))
print('counts',flags,'of',len(rows),'worst upper excess',worst_over,'first 3',examples)
print('below independently computed exact sum',len(under),under[:5])
if under: raise RuntimeError('known_sum not upper bound')
print('NO-SAVING closures from exact known charge plus pinned corrected residual charge',len(no_saving),'of',len(rows),'worst passing',max_nosave,'require savings',len(requires_saving))
print('still requires nonzero savings',[(L,str(x),str(x-1)) for L,x in requires_saving])
# The two exceptional public periods are multiples of 12; p=5,7 form two
# congruence rows with unavoidable 1/24 intersection on any period divisible by 12.
from collections import Counter
for p,g,e,a,b in [(5,2,4,1,3),(7,3,6,2,1)]:
    if len({pow(g,k,p) for k in range(e)})!=e or pow(g,e,p)!=1 or pow(g,a,p)!=2%p or pow(g,b,p)!=3%p:
        raise RuntimeError('p5/p7 primitive root check')
fibers=Counter(((x+3*y)%4,(2*x+y)%6) for x in range(12) for y in range(12))
if set(fibers)!={(u,v) for u in range(4) for v in range(6)} or set(fibers.values())!={6}:raise RuntimeError('independent intersection check')
print('p5/p7 joint fiber counts: 24/24 residues have six out of 144, overlap',F(1,24))
for L,total in requires_saving:
    if L%12 or not total-F(1,24)<1:raise RuntimeError('pair savings insufficient')
    print('independent pair closure',L,'raw',total,'minus unavoidable',F(1,24),'=',total-F(1,24),'margin',1-total+F(1,24))
print('PASS 250/250 scoped finite D1 union bounds independent of archived saving values; residual equality/charge separately replayed by T08 with GMP')
