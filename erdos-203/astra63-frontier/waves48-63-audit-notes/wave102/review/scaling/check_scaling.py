import json, math, hashlib, sys, time
from collections import Counter
from fractions import Fraction
from pathlib import Path
from decimal import Decimal,localcontext

def check(value,message):
    if not value: raise RuntimeError(message)

def primes_and_spf(N):
    sieve=bytearray(b'\x01')*(N+1);sieve[:2]=b'\x00\x00'
    for i in range(2,math.isqrt(N)+1):
        if sieve[i]: sieve[i*i::i]=b'\x00'*(((N-i*i)//i)+1)
    primes=[i for i in range(2,N+1) if sieve[i]]
    spf=list(range(N+1))
    for p in primes:
        if p*p>N: break
        for k in range(p*p,N+1,p):
            if spf[k]==k: spf[k]=p
    return primes,spf

def factor(n,spf):
    out=[]
    while n>1:
        p=spf[n];out.append(p)
        while n%p==0:n//=p
    return out

def ord_mod(a,p,fs):
    o=p-1
    for q in fs:
        while o%q==0 and pow(a,o//q,p)==1:o//=q
    return o

def smooth_numbers(limit,ps):
    out=[]
    def gen(n,i):
        if i==len(ps):
            out.append(n);return
        while n<=limit:
            gen(n,i+1);n*=ps[i]
    gen(1,0)
    return sorted(out)

def decimal(f):
    with localcontext() as c:
        c.prec=30
        return str(Decimal(f.numerator)/Decimal(f.denominator))

def compare_row(row,records):
    L=row['L']; eligible=[(p,e) for p,e in records if L%e==0]
    actual=[(p,e) for p,e in records if pow(2,L,p)==pow(3,L,p)==1]
    check(actual==eligible,f'independent direct modular mismatch {L}')
    s1=sum((Fraction(1,p-1) for p,e in eligible),Fraction())
    s2=sum((Fraction(1,e) for p,e in eligible),Fraction())
    check(row['count_p_le_1M']==len(eligible),f'count mismatch {L}')
    if 'max_p_le_1M' in row:check(row['max_p_le_1M']==eligible[-1][0],f'max mismatch {L}')
    if 'count_p_le_200k' in row:check(row['count_p_le_200k']==sum(p<=200000 for p,e in eligible),f'200k count mismatch {L}')
    for k,v in [('sum_inv_pm1_le_1M',s1),('sum_inv_lcm_le_1M',s2)]:
        check(abs(float(v)-row[k])<=1e-10,f'sum mismatch {L} {k}')
    return {'L':L,'count':len(eligible),'max_prime':eligible[-1][0],
            'sum_inv_pm1':decimal(s1),'sum_inv_joint_order':decimal(s2),
            'prime_pool_sha256':hashlib.sha256(('\n'.join(str(x[0]) for x in eligible)+'\n').encode()).hexdigest()},eligible

def main():
    t=time.perf_counter()
    d=json.loads(Path(sys.argv[1]).read_text())
    outdir=Path(sys.argv[2])
    primes,spf=primes_and_spf(1000000)
    check(len(primes)==78498,'unexpected sieve count')
    records=[]
    for p in primes[2:]:
        fs=factor(p-1,spf);o2=ord_mod(2,p,fs);o3=ord_mod(3,p,fs);e=math.lcm(o2,o3)
        check((p-1)%e==0 and pow(2,e,p)==pow(3,e,p)==1,'order identity')
        check(all(pow(2,e//q,p)!=1 or pow(3,e//q,p)!=1 for q in fs if e%q==0),'nonminimal order')
        records.append((p,e))
    ps=(2,3,5,7,11,13,17)
    smooth=smooth_numbers(50_000_000,ps);check(len(smooth)==len(set(smooth)),'duplicate smooth')
    orderhist=Counter(e for p,e in records if all(q in ps for q in factor(e,spf)))
    counts={L:0 for L in smooth}
    for e,c in orderhist.items():
        for mult in smooth:
            L=e*mult
            if L>50_000_000: break
            counts[L]+=c
    rank=sorted(counts.items(),key=lambda x:(-x[1],x[0]))
    print('smooth count',len(smooth),'multiples of 12',sum(L%12==0 for L in smooth),'rank max',rank[:20],flush=True)
    rows=[]; pool=None
    for row in d['top_15_17smooth_le_50M']+d['scaling_stress_runs']:
        result,eligible=compare_row(row,records);rows.append(result)
        if row.get('label')=='ultra_hp19':
            pool=eligible
    check(pool is not None and len(pool)==1424,'ultra pool')
    # count ranking is unambiguous at boundary; ties sorted by reciprocal sum reported by source
    top_claim=d['top_15_17smooth_le_50M']
    check([r['count_p_le_1M'] for r in top_claim]==[v for _,v in rank[:15]],'rank counts')
    check({r['L'] for r in top_claim}=={L for L,_ in rank[:15]},'rank membership')
    check(all(counts[r['L']]==r['count_p_le_1M'] for r in top_claim),'rank candidate counts')
    (outdir/'ultra_hp19_pool.tsv').write_text('prime\tjoint_order\n'+''.join(f'{p}\t{e}\n' for p,e in pool))
    out={'status':'PASS','sieve_prime_count':len(primes),'p_ge_5':len(records),
         'order_histogram_keys_17smooth':len(orderhist),'smooth_count':len(smooth),'smooth_multiples_of_12':sum(L%12==0 for L in smooth),
         'top20':rank[:20],'rows_verified':len(rows),'rows':rows,
         'elapsed_seconds':time.perf_counter()-t}
    (outdir/'result.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k!='rows'},indent=2))
if __name__=='__main__':main()
