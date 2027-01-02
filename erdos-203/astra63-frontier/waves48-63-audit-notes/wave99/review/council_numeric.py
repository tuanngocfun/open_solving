"""Independent arithmetic consistency and witness review of Wave 99 peer receipts."""
from pathlib import Path
from itertools import product,islice
from math import gcd,isqrt,prod,lcm,comb
from fractions import Fraction
import hashlib,json
d=Path(__file__).resolve().parent
def read(n): return json.loads((d/n).read_text())
def ok(b,msg):
    if not b: raise ValueError(msg)
def G(L): return gcd(2**L-1,3**L-1)
def prime(p): return p>=2 and all(p%i for i in range(2,isqrt(p)+1))
m1=read("m1.json"); a=read("large_jtree_independent.json"); t=read("tree_generalization.json")
ok(sum(G(i)==1 for i in range(1,201))==89==m1["g1_count"],"G=1")
for L in (55440,65520):
    s=str(L); P=a[s]["complete_prime_pool"]; g=G(L); k=g
    for p in P:
        ok(prime(p) and k%p==0,"factor")
        while k%p==0:k//=p
    ok(k==1 and len(P)==len(set(P))==m1["large"][s]["prime_count"],"pool")
    def order(b,p):
        x=b%p;n=1
        while x!=1:x=x*b%p;n+=1
        return n
    mass=sum((Fraction(1,lcm(order(2,p),order(3,p))) for p in P),Fraction(0))
    ok(mass==Fraction(m1["large"][s]["sum_inv_lcm"])>1,"mass")
    for n in (100,400):
        points=list(islice(product(range(n),range(isqrt(n)+1)),n))
        bins={p:{} for p in P}
        for i,(x,y) in enumerate(points):
            for p in P:
                r=(-pow(pow(2,x,p)*pow(3,y,p)%p,-1,p))%p
                bins[p].setdefault(r,set()).add(i)
        def check(row):
            C=row["centers"]; w={int(p):r for p,r in row["witness"].items()}
            ok(set(w)==set(P),"witness pool")
            sets={p:bins[p].get(w[p],set()) for p in P}
            U=set().union(*(sets[p] for p in C))
            maxU=len(U)+sum(max(len(v-U) for v in bins[p].values()) for p in P if p not in C)
            actual=len(set().union(*sets.values()))
            H=sum(max(map(len,bins[p].values())) for p in P)
            ok(H==row["H"] and maxU==row["max_upper"] and actual==row["actual_union_of_witness"] and H-maxU==row["min_cost"],"fan witness")
        for row in [a[s]["rows"][str(n)]["star_5"],a[s]["rows"][str(n)]["fan_5_7"],*a[s]["rows"][str(n)]["ranked_shortlist"]]: check(row)
        if n==400:
            for row in t[s]["width3_ranked"]:check(row)
            ok(t[s]["gap"]==t[s]["width3_ranked"][0]["max_upper"]-n>0 and not t[s]["strict_excluded"],"gap")
cores=read("minimal_independent.json"); grid=read("minimal_grid_extension.json")
nDel=0
for c,w in zip(cores["cases"],grid):
    L=c["L"]; g=G(L); ps={int(p):e for p,e in c["factorization"].items()}
    ok(g==c["G"]==prod(p**e for p,e in ps.items()) and all(map(prime,ps)), "core pool")
    # Direct arithmetic witness and complete modulus enumeration on each core.
    S=c["core"]; n=len(S)
    high=0
    domains=[]
    for p in ps:
        domains.append(list({frozenset(i for i,(x,y) in enumerate(S) if (r*2**x*3**y+1)%p==0) for r in range(p)}))
    high=max(len(frozenset().union(*u)) for u in product(*domains))
    ok(high==c["maximum_union"]==n-1==w["min_UNSAT_cardinality"]-1,"core bound")
    for r in c["deletions"]:
        m=r["m"]; hit=[s for s in S if any((m*2**s[0]*3**s[1]+1)%p==0 for p in ps)]
        ok(hit==[s for s in S if s!=r["deleted"]],"deletion")
        nDel+=1
ok(nDel==27==cores["deletions"],"deletion count")
qr=read("qr_peer.json")
for r in qr["records"]:
    q=r["q"]; h=(q-1)//2; expected=h*((q-1 if q%4==1 else q+1)//4)**h
    ok(prime(q) and int(r["det"])==expected and r["det_mod_q"]==expected%q==h,"QR determinant")
    ok(r["cofactors"]==q*q and r["nonzero_cofactors"]==(q*q if q>=5 else 3),"QR cofactors")
    ok(r["zero_principal_codim2"]==(comb(q,2) if q%4==1 else 0),"QR minors")
for k, f in [("cofactor_count","cofactors"),("direct_cofactors","direct_cofactors"),("direct_principal_codim2","direct_principal_codim2"),("zero_principal_codim2","zero_principal_codim2")]:
    ok(qr[k]==sum(r[f] for r in qr["records"]),"QR count")
archive=read("archive_inventory.json"); ar=read("archive_native.json")
ok(archive["fixture_hashes"]==ar["fixture_hashes"],"archive agree")
c=archive["partition_counts"]
ok(c["canonical"]==c["finite_union"]+c["remaining"]==557 and c["finite_union"]==c["inherited"]+c["canary"]==160 and c["remaining"]==c["unverified_claims"]+c["outside_claims"]==397,"partition")
ok(len(ar["rows"])==len({r["L"] for r in ar["rows"]})==8 and all(r["route_match"] for r in ar["rows"]),"archive")
print(json.dumps({"status":"PASS","G1":89,"large_periods":2,"core_bin_product_direct":5,"deletion_witnesses":nDel,"qr_records":len(qr["records"]),"archive_partition":[160,397],"scope":"Consistency, complete core residue-bin product enumeration, finite fan witness checks; not independent fan optima or new archive proof."},indent=2))
