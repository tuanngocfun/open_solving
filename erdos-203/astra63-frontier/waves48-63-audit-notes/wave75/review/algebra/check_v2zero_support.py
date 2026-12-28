"""Rebuild weight-6 necessary support on W65 factor rows, using active columns and preserving numerator content.
Produces integer support diagnostics, not a proof of complete prime factorization or global cover exclusion.
"""
import importlib.util,math,sys
from itertools import combinations
from pathlib import Path
import sympy as sp
def load(name,p):
    spec=importlib.util.spec_from_file_location(name,p)
    m=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m
M=load('M',Path(sys.argv[1]))
T=load('T',Path(sys.argv[2]))
m=M.M_SYM
# f is primitive; exclude all prime divisors of LC(f) separately.
# A nonzero adjugate vector at f root spans ker M3 if rank 3; if rank<3
# or chosen vector vanishes, augmented obstruction determinants vanish as well.
# Must preserve vector normalization primes: use raw QQ cofactors, NOT primitive vectors.
for idx,(shape,f,exp) in enumerate(M.enumerate_h3_outside_k0(),1):
    if len(sys.argv)>3 and idx>int(sys.argv[3]): break
    a,b,c,d=shape
    fq=sp.Poly(f,m,domain=sp.QQ)
    def poly(k):
        return sp.Poly(M.dict_to_poly_z(k),m,domain=sp.QQ).rem(fq)
    M3=[[poly(k) for k in row] for row in M.build_mk_dict(*shape,3)]
    M6=M.build_mk_dict(*shape,6)
    for rows in combinations(range(4),3):
        v=[]
        for j in range(4):
            c0=T.det_qq_mod_fp([[M3[r][s] for s in range(4) if j!=s] for r in rows],fq,m)
            v.append(c0 if j%2==0 else -c0)
        if any(not x.is_zero for x in v): break
    else:
        print(idx,shape,'NO_GENERIC_RANK3',flush=True)
        continue
    # one nonzero adjugate in QQ[m]/f; remove NO content
    r6=[]
    for t in range(7):
        i=a-1-6+t;j=b-1-t
        val=sp.Poly(0,m,domain=sp.QQ)
        for x,y in combinations(range(4),2):
            ds=[0]*4;ds[x]=ds[y]=3
            val=(val+v[x]*v[y]*poly(M.k_dict(i+ds[0],j+ds[1],c-ds[2],d-ds[3]))).rem(fq)
        if a<6: val=(val+v[0]**2*poly(M6[t][0])).rem(fq)
        r6.append(-val)
    active=[j for j,n in enumerate(shape) if n>=6]
    aug=[[poly(M6[t][j]) for j in active]+[r6[t]] for t in range(7)]
    g=0
    for rows in combinations(range(7),len(active)+1):
        p=T.det_qq_mod_fp([aug[t] for t in rows],fq,m)
        if p.is_zero: continue
        den=math.lcm(*(int(c.denominator) for c in p.all_coeffs()))
        num=sp.Poly.from_list([int(c*den) for c in p.all_coeffs()],m,domain=sp.ZZ)
        raw=abs(int(sp.resultant(num,f,m)))
        g=math.gcd(g,raw)
        if g==1: break
    # Separate LC exceptional support; do not infer all primes certified from integer gcd.
    g2=g
    for q in [2,3,5,7,11,13,17,19]:
        while g2 and g2%q==0:g2//=q
    print(idx,shape,'active',active,'g',g,'residual_after_small',g2,'LC',f.LC(),flush=True)
