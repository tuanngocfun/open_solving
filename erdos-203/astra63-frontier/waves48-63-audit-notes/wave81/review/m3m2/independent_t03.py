import json, math, pathlib, importlib.util, sympy as sp
import os
root=pathlib.Path(os.environ['ERDOS_REPO_DIR'])/'erdos-203/astra63-frontier/waves48-63-audit-notes/wave80/review/m3'
products=json.load(open(root/'factor_products.json'))
certs=json.load(open(root/'factor_certificates.json'))['certs']
primes=set()
def positive(n): return type(n) is int and n>0
def need(ok,why):
    if not ok: raise ValueError(why)
nodes=0
def verify(key, c):
    global nodes
    n=int(key); need(str(n)==key and c['n']==n and positive(c['n']), 'node')
    nodes+=1
    if n<2**64:
        need(set(c)=={'n'} and sp.isprime(n),'deterministic <64-bit prime')
        return
    f,s,w=c['factors'],c['subcerts'],c['witnesses']
    need(set(c)=={'n','factors','subcerts','witnesses'} and set(f)==set(s)==set(w),'keys')
    need(all(positive(e) for e in f.values()) and math.prod(int(p)**e for p,e in f.items())==n-1,'factor product')
    for p in f:
        need(1<int(p)<n,'decreasing recursion')
        verify(p,s[p]); a=w[p]
        need(positive(a) and 1<a<n and pow(a,n-1,n)==1 and math.gcd(pow(a,(n-1)//int(p),n)-1,n)==1,'Lucas witness')
for k,f in products.items():
    need(all(positive(e) for e in f.values()) and math.prod(int(p)**e for p,e in f.items())==int(k),'residual product')
    primes.update(f)
need(primes==set(certs),'root census')
for p,c in certs.items(): verify(p,c)
spec=importlib.util.spec_from_file_location('m3',pathlib.Path(os.environ['W81_SOURCE'])/'w81_t03_patched_v2zero_v3nonzero_closure.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
calls=set()
original_factor=m.factor_from_certificates
def lookup(n,*args):
    k=str(n);calls.add(k);return sorted(map(int, products[k]))
m.factor_from_certificates=lookup
orig=m.make_quotient_ops
proper_den=[]
def checked_ops(*args):
    ops=orig(*args)
    f=ops[-1]
    def checked(pq):
        for z in pq:
            resid=m.strip_primes(int(z.denominator),m.SMALL_PRIMES_11)
            if resid!=1:proper_den.append(resid)
        return f(pq)
    return (*ops[:-1],checked)
m.make_quotient_ops=checked_ops
generic_products={}
old_factorint=sp.factorint
def exact_small_factorint(n,*args,**kwargs):
    r=old_factorint(n,*args,**kwargs)
    need(math.prod(int(p)**int(e) for p,e in r.items())==int(n),'generic factor product')
    need(all(2<=int(p)<2**64 and sp.isprime(p) for p in r),'generic deterministic factor')
    generic_products[str(n)]={str(p):int(e) for p,e in r.items()}
    return r
sp.factorint=exact_small_factorint
m.main()
need(calls==set(products),'exact lookup census')
need(not proper_den,'all reduced resultants must have 11-smooth denominators')
print(json.dumps({'residuals':len(calls),'primes':len(primes),'cert_nodes':nodes,'large_roots':sum(int(p)>=2**64 for p in primes),'proper_res_with_f_denominator_count':len(proper_den),'proper_denominator_residuals':sorted(set(proper_den)),'generic_factor_products':generic_products}))
