"""Independent check of M3 primitive determinant contents across all 61 shapes.
This is a necessary-support diagnostic, not arbitrary characteristic proof."""
import argparse, hashlib, importlib.util, json, math
from itertools import combinations
from pathlib import Path
import sympy as sp

def main():
    p=argparse.ArgumentParser();p.add_argument('generator',type=Path);p.add_argument('ledger',type=Path); args=p.parse_args()
    if hashlib.sha256(args.generator.read_bytes()).hexdigest()!='69e502a9421bd3ee49f93fc7ab90af40e154787abad5921e55d15cc5145569cd':raise ValueError('pin')
    spec=importlib.util.spec_from_file_location('w65',args.generator);mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    rs=[json.loads(l) for l in args.ledger.read_text().splitlines()]
    allps={int(q) for row in rs for q in row['roots']}
    byshape={tuple(row['tup']):row for row in rs}
    n=0; missing=[]
    for a in range(3,12):
        for d in range(2,(a+9)//2+1):
            c=a+9-d;tup=(a,11,c,d);n+=1
            M=mod.build_mk_dict(*tup,3)
            inds=[0,1,2]+([3] if d>=3 else [])
            minors=[mod.dict_to_poly_z(mod.det_dict([[r[j] for j in inds] for r in (M[i] for i in rows)])) for rows in combinations(range(4),len(inds))]
            nonzero=[p for p in minors if not p.is_zero]
            if not nonzero:
                print('identically rank-deficient',tup);continue
            cont=math.gcd(*(abs(int(p.content())) for p in nonzero))
            ps=set(map(int,sp.factorint(cont)))
            # For d=2, divide the common primitive polynomial and content,
            # then inspect resultants of the residuals. Pairwise nonzero
            # resultant supplies a finite superset of extra bad primes.
            g=nonzero[0]
            for p in nonzero[1:]:g=sp.gcd(g,p,domain=sp.ZZ)
            resids=[p.exquo(g) for p in nonzero]
            extras=set()
            if len(resids)>1 and not any(r.degree()==0 and abs(int(r.LC()))==1 for r in resids):
                rr=[]
                for x,y in combinations(resids,2):
                    v=abs(int(sp.resultant(x,y)))
                    if v:rr.append(v)
                if rr:
                    extras=set(map(int,sp.factorint(math.gcd(*rr))))
                else: print('no finite resultants',tup)
            row=byshape.get(tup)
            if row:
                local={int(q) for q in row['roots']}
                if (ps|extras)-local:missing.append((row['row'],tup,sorted((ps|extras)-local)))
            print(tup,'content',cont,'content_primes',sorted(ps),'pairresultant_suspects',sorted(extras),'outside170',sorted((ps|extras)-allps))
            for q in sorted((ps|extras)-allps):
                ff=lambda x:sp.Poly(x.as_expr(),mod.M_SYM,modulus=q)
                # Restrict to roots of all minors, excluding slopes 0,±1. Count the K0=0 subset separately.
                gg=ff(nonzero[0])
                for f in nonzero[1:]:gg=sp.gcd(gg,ff(f))
                k0=ff(mod.dict_to_poly_z(mod.k_dict(a-1,10,c,d)))
                bad=sp.Poly(mod.M_SYM*(mod.M_SYM-1)*(mod.M_SYM+1),mod.M_SYM,modulus=q)
                if not gg.is_zero:
                    while True:
                        common=sp.gcd(gg,bad)
                        if common.degree()==0:break
                        gg=gg.exquo(common)
                if gg.is_zero:print('EXTRA ALL ROOTS',tup,q);continue
                if gg.degree()>0:
                    # finite-field roots exactly by Frobenius remainder gcd.
                    x=sp.Poly(mod.M_SYM,mod.M_SYM,modulus=q)
                    z=sp.Poly(1,mod.M_SYM,modulus=q); power=x.rem(gg); ee=q
                    while ee:
                        if ee%2:z=(z*power).rem(gg)
                        power=(power*power).rem(gg);ee//=2
                    gg=sp.gcd(gg,z-x)
                print('EXTRA TEST',tup,q,'root_count',gg.degree(),'K0_ZERO',sp.gcd(gg,k0).degree(),'poly',gg.as_expr())
    if n!=61:raise ValueError(n)
    print('Missing row-level M3 content/pairresultant primes:',missing)

if __name__=='__main__':main()
