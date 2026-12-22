#!/usr/bin/env python3
"""Independent exact row, provenance and raw exception check, optional GMP cofactor replay."""
from pathlib import Path
from math import gcd,isqrt
from collections import defaultdict
from fractions import Fraction
import hashlib,json,argparse,subprocess,tempfile

def need(ok,s):
    if not ok: raise ValueError(s)
def load(p):
    def hook(pairs):
        d={}
        for k,v in pairs:
            need(k not in d,f"duplicate key {k}")
            d[k]=v
        return d
    return json.loads(p.read_text(),object_pairs_hook=hook)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def one(root,name):
    paths=list(root.rglob(name));need(len(paths)==1,f"{name}: {len(paths)} copies")
    return paths[0]
def factors(n):
    out={}
    k=2
    while k*k<=n:
        while n%k==0: out[k]=out.get(k,0)+1;n//=k
        k+=1
    if n>1:out[n]=1
    return out
def prime(p):
    # Exact trial division: all shipped primes <2^32.
    return p>=2 and (p==2 or p%2 and all(p%k for k in range(3,isqrt(p)+1,2)))
def rows(a,hi):
    d={}
    for sp,e in a:
        p=int(sp)
        need(type(e)is int and 40000<e<=hi and p not in d and str(p)==sp,'row form/range/duplicate')
        need(prime(p) and (p-1)%e==0,f'prime or index {p,e}')
        need(pow(2,e,p)==1 and pow(3,e,p)==1,f'not order divisor {p,e}')
        need(all(pow(2,e//q,p)!=1 or pow(3,e//q,p)!=1 for q in factors(e)),f'nonminimal joint order {p,e}')
        d[p]=e
    return d

def caps(pool):
    need(sha(pool)=="ce8a60108021e25ecae8a43ca11ac14851ee047398803b5147898d3ad7d96f5e","pool pin")
    pp=[tuple(map(int,l.split())) for l in pool.read_text().splitlines()]
    need(len(pp)==5713 and len(dict(pp))==5713,'pool count')
    groups=defaultdict(list); used={5,7,13,19}
    for p,e in sorted(pp,key=lambda t:(t[1],t[0])):
        if p not in used:
            for q,a in factors(e).items():
                if q>=5 and a==1: groups[q].append((p,e))
    out={};count=0
    for q in sorted(groups,reverse=True):
        dirs=set()
        for p,e in groups[q]:
            if p in used:continue
            a,b=pow(2,e//q,p),pow(3,e//q,p)
            if a==1: v=q
            else:
                x=1;v=None
                for j in range(q):
                    if x==b:v=j;break
                    x=x*a%p
                need(v is not None,'projection')
            if v in dirs:continue
            dirs.add(v);used.add(p)
            if len(dirs)==(max(1,q*24//100) if q<=100 else 10):break
        if dirs:
            z=len(dirs);count+=z;out[q]=Fraction(q,q-z+1 if z>1 else q-1)
    need(len(out)==1068 and count==3006,'anchor totals')
    return out

def sieve_spf(N):
    from array import array
    spf=array("I",range(N+1))
    for q in range(2,isqrt(N)+1):
        if spf[q]==q:
            for n in range(q*q,N+1,q):
                if spf[n]==n:spf[n]=q
    return spf

def keyscores(n,cap,spf):
    g=gcd(n,144); b=n
    while b%2==0:b//=2
    while b%3==0:b//=3
    block=0 if b==1 else (1 if g==1 else 2)
    nmr=1;den=n
    while b>1:
        q=spf[b];a=cap.get(q)
        if a is None:nmr*=q*q;den*=q*q-1
        else:nmr*=a.numerator;den*=a.denominator
        while b%q==0:b//=q
    return (block,g),nmr,den
def main():
    a=argparse.ArgumentParser()
    a.add_argument('--input',type=Path,required=True);a.add_argument('--pool',type=Path,required=True)
    a.add_argument('--cofactor',choices=['none','sample','delta','full'],default='none')
    z=a.parse_args();prev=None;paths={};caps0=caps(z.pool);prev_orders=set();spf=sieve_spf(900000)
    for cut,count in [(175000,8806),(200000,10661),(225000,12546)]:
        k=cut//1000;p=one(z.input,f'cert_cube_universal_{k}k_complete.json');c=load(p)
        raw=rows(c[f'verified_primes_40k_{k}k'],cut)
        need(len(raw)==count,'census size')
        paths[k]=p
        newfile=one(z.input,f'new_primes_{k}k.json');newdata=load(newfile)
        new=rows(newdata['new_primes'],cut)
        need(not newdata['unfactored'],'unfactored')
        if prev is not None:
            need(not(set(prev)&set(new)) and raw==prev|new,'not previous + exact delta')
            need(c['provenance'][f'cert_{k-25}k_sha256']==sha(paths[k-25]),'previous provenance')
            need(c['provenance'][f'new_primes_{k}k_sha256']==sha(newfile),'delta provenance')
        else:
            miss=rows(load(one(z.input,'missing_40k_100k_primes.json')),cut)
            need(not(set(miss)&set(new)) and all(raw.get(p)==e for p,e in (miss|new).items()),'old rows not included')
        prev=raw
        tail={tuple(map(int,k.split(','))):Fraction(v['value']) for k,v in c[f'exact_tail_{k}k'].items()}
        height=c['tail_height'];power=c['tail_exponent'];need(power==7 and height==cut*4,'tail parameters')
        need(all(f**power<=q for q,f in caps0.items()) and Fraction(25,24)**power<=5,'tail cap power')
        maxima={};witness={}
        for e in range(cut+1,height+1):
            key,num,den=keyscores(e,caps0,spf)
            x=maxima.get(key)
            if x is None or num*x[1]>den*x[0]:maxima[key]=(num,den);witness[key]=e
        need(set(maxima)==set(tail),'tail keys')
        for key,x in maxima.items():
            t=tail[key];need(Fraction(*x)==t,'tail maximum discrepancy')
            w=c[f'exact_tail_{k}k'][','.join(map(str,key))]['witness_order'];need(w==witness[key],'witness mismatch')
            if key[0]==0:need(t>=Fraction(1,height+1),'smooth tail beyond height')
            else:need(key[1]*(height+1)**(power-1)*t.numerator**power>=t.denominator**power,'non-smooth tail beyond height')
        print(f'PASS exact tail maxima {k}k through height={height}',flush=True)
        orders=set()
        for e in range(40001,cut+1):
            key,num,den=keyscores(e,caps0,spf)
            t=tail[key]
            if num*t.denominator>den*t.numerator:orders.add(e)
        need(len(orders)==c['provenance'][f'raw_exc_orders_40k_{k}k_total'],'raw count')
        need(all(e in orders for e in raw.values()),'out-of-exception row')
        dd=orders-prev_orders
        if k>175:need(len(dd)==newdata['orders_checked'],'delta exception count')
        print(f'PASS rows {k}k={len(raw)} max={max(raw)} raw_exc={len(orders)} delta={len(dd)}',flush=True)
        if k==225 and z.cofactor!='none':
            groups=defaultdict(list)
            for p,e in raw.items():groups[e].append(p)
            selected=orders if z.cofactor=='full' else dd
            if z.cofactor=='sample':selected=sorted(dd)[::101]
            with tempfile.TemporaryDirectory() as td:
                exe=Path(td)/'check'; fn=Path(td)/'orders'
                fn.write_text(''.join(f'{e} {len(groups[e])} '+ ' '.join(map(str,groups[e]))+'\n' for e in sorted(selected)))
                cpp=Path(__file__).with_name('cube_cofactor.cpp')
                subprocess.run(['g++','-O3','-std=c++17','-fopenmp',str(cpp),'-lgmpxx','-lgmp','-o',str(exe)],check=True)
                subprocess.run([str(exe),str(fn)],check=True)
        prev_orders=orders
    print('PASS rows/provenance/raw-exception counts; universal completeness iff full exact cofactor/tail and inherited <=40k census independently certified')
if __name__=='__main__':main()
