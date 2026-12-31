"""Independent arithmetic and exact point-clause reconstruction for W98."""
import math, hashlib, json, sys, random, pathlib
from fractions import Fraction
from itertools import product,combinations
import os
sys.path.insert(0, os.environ.get("W98_SOURCE", "."))
import w98_compact_amo_binder as b
import w98_m1_arithmetic_freeze as m

def primes(n):
    a=bytearray(b'\1')*(n+1); a[:2]=b'\0\0'
    for i in range(2,math.isqrt(n)+1):
        if a[i]:a[i*i:n+1:i]=b'\0'*((n-i*i)//i+1)
    return [i for i,v in enumerate(a) if v]
P=primes(400000)
def independent(L):
    M=(1<<L)-1
    g=math.gcd(M,(pow(3,L,M)-1)%M)
    rem=g; fs=[]
    for p in P:
        if rem==1:break
        if p*p>rem:
            if rem not in P: raise RuntimeError("terminal prime outside sieve")
            fs.append((rem,1));rem=1;break
        e=0
        while rem%p==0:rem//=p;e+=1
        if e:fs.append((p,e))
    if rem!=1:raise RuntimeError("incomplete independent sieve")
    out=[]
    for p,v in fs:
        orders=[]
        for a in (2,3):
            x=a%p;k=1
            while x!=1:
                x=x*a%p;k+=1
                if k>L:raise RuntimeError("order does not divide L")
            orders.append(k)
        out.append(dict(p=p,valuation=v,ord2=orders[0],ord3=orders[1],joint_order=math.lcm(*orders)))
    return g,out
r={"arithmetic":{},"cnf":[],"small_oracle":[],"semantic_notes":[]}
R=random.Random(98)
for L in (6,12,24,36,48,55440,65520):
    g,rs=independent(L); a=m.build_frozen_arithmetic(L)
    assert rs==a["prime_records"]
    density=sum((Fraction(1,x["joint_order"]) for x in rs),Fraction(0))
    assert str(density)==a["sum_inv_lcm"]
    assert hashlib.sha256(str(g).encode()).hexdigest()==a["g_sha256"]
    r["arithmetic"][str(L)]={"primes":len(rs),"bits":g.bit_length(),"density":str(density),"complete":True}
    ns=(2,9,15) if L<50 else (144,400,500)
    for n in ns:
        pts=sorted({(R.randrange(L),R.randrange(L)) for _ in range(n)})
        pset=[x["p"] for x in rs]
        rows=[]
        for a,c in pts:
            row=[]
            for p in pset:
                value=pow(2,a,p)*pow(3,c,p)%p
                row.append((p,-pow(value,p-2,p)%p))
            rows.append(row)
        pairs=sorted(set(x for rr in rows for x in rr)); mapping={x:i+1 for i,x in enumerate(pairs)}
        clauses=[[mapping[x] for x in row] for row in rows]
        expected_entries=[[p,t,mapping[(p,t)]] for p,t in pairs]
        for enc in b.ENCODINGS:
            if enc=="pairwise" and n>=400:continue
            built=b.build_bound_cnf(L,pts,enc)
            assert built["var_map_entries"]==expected_entries
            assert built["clauses"][:len(pts)]==clauses
            if enc=="pairwise":
                amos=[]
                for p in pset:
                    lits=[mapping[x] for x in pairs if x[0]==p]
                    amos.extend([[-i,-j] for i,j in combinations(lits,2)])
                assert built["clauses"]==clauses+amos
            dimacs="p cnf %d %d\n"%(built["num_vars"],len(built["clauses"]))+"".join(" ".join(map(str,x))+" 0\n" for x in built["clauses"])
            assert dimacs==built["dimacs"]
            # Verify all AMO clauses use only that prime's variable groups.
            aux=built["aux_namespace"]["by_prime"]
            owners={i:p for p,t,i in expected_entries}
            for p,(lo,hi) in aux.items():
                for i in range(lo,hi+1):
                    assert i not in owners;owners[i]=int(p)
            assert sorted(owners)==list(range(1,built["num_vars"]+1))
            for cl in built["clauses"][len(pts):]:
                assert len({owners[abs(i)] for i in cl})==1
            r["cnf"].append(dict(L=L,n=len(pts),enc=enc,variables=built["num_vars"],clauses=built["num_clauses"]))
# exhaustive CRT multiplier oracle for small finite pools
for L in (6,12,24,36,48):
    _,rs=independent(L); ps=[x["p"] for x in rs]
    n=math.prod(ps)
    for pts in (b.VERIFIED_MINIMAL_UNSAT_CORES[L],b.VERIFIED_MINIMAL_UNSAT_CORES[L][:-1]):
        # exact aggregate union across complete residue domains
        domains=[set(-pow(pow(2,a,p)*pow(3,c,p)%p,p-2,p)%p for a,c in pts)|{0} for p in ps]
        masks=[]
        for p,ds in zip(ps,domains):
            masks.append({sum(1<<i for i,(a,c) in enumerate(pts) if (t*pow(2,a,p)*pow(3,c,p)+1)%p==0) for t in ds})
        reached={0}
        for ms in masks:reached={x|y for x in reached for y in ms}
        target=(1<<len(pts))-1; truth=target in reached
        for enc in b.ENCODINGS:
            built=b.build_signed_bundle(L,pts,enc)
            got=b.verify_bound_bundle(built)
            assert got["status"]=="PASS" and (got["result"]=="SAT")==truth
            r["small_oracle"].append(dict(L=L,n=len(pts),enc=enc,truth=truth))
# G(L)=1 valid periods should be accepted as empty prime pool (mathematical edge)
for L in (1,2,3,5,7,11):
    G=math.gcd((1<<L)-1,3**L-1)
    try: m.build_frozen_arithmetic(L);status="accepted"
    except Exception as e:status=str(e)
    r["semantic_notes"].append(dict(period=L,gcd=G,status=status))
print(json.dumps(r,indent=2))
