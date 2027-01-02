"""Factored first ten repaired supports; explicit Fq K0 roots, not whole 48 support."""
import importlib.util, json, re, sys
from pathlib import Path
import sympy as sp
def load(name,p):
    spec=importlib.util.spec_from_file_location(name,p)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
M=load('M',Path(sys.argv[1]))
T=load('T',Path(sys.argv[2]))
m=M.M_SYM
cases=M.enumerate_h3_outside_k0()
known={int(q) for x in Path(sys.argv[3]).read_text().splitlines() for q in json.loads(x)['roots']}
for line in Path(sys.argv[4]).read_text().splitlines():
    idx=int(line.split()[0]); shape,f,exp=cases[idx-1]
    g=int(re.search(r' g (\d+) residual',line).group(1))
    residual=int(re.search(r'residual_after_small (\d+) LC',line).group(1))
    factors=sp.factorint(residual)
    if any(not sp.isprime(q) for q in factors):raise ValueError('unverified factorint cofactor')
    extra=sorted(set(factors)-known)
    qs=sorted(set(factors)|set(sp.factorint(abs(int(f.LC()))))|{q for q in (2,3,5,7,11,13,17,19) if g%q==0})
    roots=[]
    for q in qs:
        if q<=max(shape):continue
        a,b,c,d=shape
        k0=M.dict_to_poly_z(M.k_dict(a-1,b-1,c,d))
        gp=sp.gcd(sp.Poly(f,m,modulus=q),sp.Poly(k0,m,modulus=q))
        if gp.is_zero:
            roots.append((q,'ALL_FQ'))
            continue
        for z in T.frobenius_roots_fq(gp,m,q,True) or []:
            roots.append((q,z))
    print(idx,shape,'residual_factors',factors,'outside_170',extra,'proper_K0_roots',roots,flush=True)
