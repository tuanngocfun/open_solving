import json, pathlib, math, fractions, hashlib, subprocess, sys, concurrent.futures
HERE=pathlib.Path(__file__).resolve().parent
SRC=pathlib.Path(sys.argv[1]) if len(sys.argv)>1 else HERE.parent.parent/'input/erdos203_wave102_hard_frontier_and_h3_gate_v2/w102_n17_n19_factorization_register.json'
doc=json.loads(SRC.read_text())
records=doc['records']
def check(c,desc):
    if not c:raise ValueError(desc)
def fac(n):
    out={}
    d=2
    while d*d<=n:
        while n%d==0:out[d]=out.get(d,0)+1;n//=d
        d += 1 if d==2 else 2
    if n>1: out[n]=1
    return out
def order(a,p,f):
    n=p-1
    for q in f:
        while n%q==0 and pow(a,n//q,p)==1:n//=q
    return n
N17=math.lcm(*range(1,18)); N19=math.lcm(*range(1,20)); N13=math.lcm(*range(1,14))
check((N13,N17,N19)==(doc['N_13'],doc['N_17'],doc['N_19']),'N values')
check(len({r['L'] for r in records})==len(records)==doc['periods_analyzed']==16,'cohort')
prime_set=set()
vals={}
summary=[]
products={}
for r in records:
    L=r['L']
    check(type(L) is int and L>0, 'L type')
    fs=r['factorization'];ps=[k['p'] for k in fs]
    check(ps==r['primes']==sorted(set(ps)),'prime list')
    prod=1
    for f in fs:
        p,v=f['p'],f['v']
        check(type(p) is int and type(v) is int and p>=5 and v>=1,'factor types')
        if p not in vals:
            check(fac(p)=={p:1}, f'composite {p}')
            fpm1=fac(p-1)
            o2,o3=order(2,p,fpm1),order(3,p,fpm1)
            vals[p]=math.lcm(o2,o3)
        pp=p**v; prod*=pp
        check(pow(2,L,pp)==pow(3,L,pp)==1 and (pow(2,L,pp*p)!=1 or pow(3,L,pp*p)!=1),'valuation '+str((L,p,v)))
    check(prod.bit_length()==r['gcd_bit_length'] and len(str(prod))==r['gcd_digits'],'product metadata')
    check(len(ps)==r['prime_count'] and max(ps)==r['max_prime'] and max(ps).bit_length()==r['max_prime_bits'],'summary metadata')
    for p in [5,7,11,13,17,19]:check(r['contains_'+str(p)]==(p in ps),'contains')
    for label,ratio in [('sum_inv_pm1_ratio',sum((fractions.Fraction(1,p-1) for p in ps),fractions.Fraction(0))),('sum_inv_lcm_ratio',sum((fractions.Fraction(1,vals[p]) for p in ps),fractions.Fraction(0)))]:
        check(fractions.Fraction(r[label])==ratio,'ratio '+label)
    summary.append({'L':L,'label':r['label'],'primes':len(ps),'max_prime':max(ps),'product_bits':prod.bit_length(),'modular_valuations':len(fs),'ratio_pm1_verified':True,'ratio_e_verified':True})
    products[L]=prod
    prime_set.update(ps)
preflight={'status':'PASS','sha256':hashlib.sha256(SRC.read_bytes()).hexdigest(),'records':len(records),'primes':len(prime_set),'incidences':sum(len(r['factorization']) for r in records),'max_prime':max(prime_set),'rows':summary}
(HERE/'register_preflight.json').write_text(json.dumps(preflight,indent=2)+'\n')
print(json.dumps({k:v for k,v in preflight.items() if k!='rows'}),flush=True)
# N17, N19 first; then smallest records. 2 workers to limit load.
periods=[N17,N19]+sorted(set(products)-{N17,N19})
def verify(L):
    res=subprocess.run([str(HERE/'register_gcdr')],input=f'{L}\n{products[L]}\n',text=True,capture_output=True)
    row=json.loads(res.stdout); row['exit_code']=res.returncode
    print(json.dumps(row),flush=True)
    return row
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
    futures=[ex.submit(verify,L) for L in periods]
    with open(HERE/'register_gcd_results.jsonl','w') as out:
        for fut in concurrent.futures.as_completed(futures):
            out.write(json.dumps(fut.result())+'\n'); out.flush()
