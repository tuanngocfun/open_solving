"""Independent W95 Farkas exact oracle and API scope checks.
Usage: python -BO exp2_95.py PATH_TO_W95_SOURCE
"""
import sys,json,itertools,subprocess,hashlib,random
from pathlib import Path
from fractions import Fraction as F
source=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(source))
import w95_exp2_lp_farkas_dual_verifier as v
def sha(L,C):
    return hashlib.sha256(json.dumps({"period":L,"constraints":C},sort_keys=True,separators=(",",":")).encode()).hexdigest()
def certify(A,b,y):
    rows=[{"id":str(i+1),"sense":"<=","rhs":str(b[i]),"clause":[[j+1,str(z)] for j,z in enumerate(row)]} for i,row in enumerate(A)]
    c={"period":12,"constraints":rows,"dual_y":[str(x) for x in y]}
    r=v.verify_farkas_certificate(c,sha(12,rows),12)
    if r["model_equivalence_certified"] is not False: raise RuntimeError("scope")
    return r
def feasible(A,b):
    # Independent exact Fourier-Motzkin projection of unrestricted real x.
    rows=[(list(map(F,ar)),F(br)) for ar,br in zip(A,b)]
    for j in range(len(A[0])-1,-1,-1):
        pos=[r for r in rows if r[0][j]>0]; neg=[r for r in rows if r[0][j]<0]
        reduced=[(a[:j],c) for a,c in rows if a[j]==0]
        for (a,c),(aa,cc) in itertools.product(pos,neg):
            p,n=a[j],aa[j]
            reduced.append(([(-n)*ai+p*bi for ai,bi in zip(a[:j],aa[:j])],(-n)*c+p*cc))
        rows=reduced
    return all(c>=0 for a,c in rows)
def check(A,b,y):
    theory=all(x>=0 for x in y) and all(sum(t*r[j] for t,r in zip(y,A))==0 for j in range(len(A[0]))) and sum(t*r for t,r in zip(y,b))<0
    r=certify(A,b,y)
    if r["passed"] != theory or (r["passed"] and feasible(A,b)): raise RuntimeError((A,b,y,r,theory))
    return int(r["passed"])
n=p=0
for a,b in itertools.product(itertools.product(range(-2,3),repeat=2),repeat=2):
    for y in itertools.product(range(3),repeat=2):
        n+=1;p+=check([[a[0]],[a[1]]],b,y)
print("one-variable exhaustive",n,"accepted",p)
rng=random.Random(95);n=p=0
vals=[F(i,j) for i in range(-2,3) for j in (1,2,3)]
for _ in range(10000):
    A=[[rng.choice(vals) for j in range(2)] for i in range(3)]
    b=[rng.choice(vals) for i in range(3)]
    y=[rng.choice(vals) for i in range(3)]
    n+=1;p+=check(A,b,y)
# Construct meaningful rational witnesses by ensuring third row balances first two.
for _ in range(300):
    A=[[rng.choice(vals) for j in range(2)] for i in range(2)]
    y=[F(1,2),F(2,3),F(1)]
    A.append([-y[0]*A[0][j]-y[1]*A[1][j] for j in range(2)])
    b=[F(1,5),F(1,7),F(-1)]
    n+=1;p+=check(A,b,y)
print("two-variable rational tests",n,"accepted",p)
C=[{"id":"1","sense":"<=","rhs":0,"clause":[[1,1]]},{"id":"2","sense":"<=","rhs":-1,"clause":[[1,-1]]}]
def case(name,mut=None,period=12,ep=12,hash_override=None):
    rows=json.loads(json.dumps(C))
    if mut: mut(rows)
    cert={"period":period,"constraints":rows,"dual_y":[1,1]}
    try:
        r=v.verify_farkas_certificate(cert,sha(period,rows) if hash_override is None else hash_override,ep)
    except Exception as e: r={"exception":type(e).__name__,"message":str(e)[:100]}
    print(name,json.dumps(r,sort_keys=True))
case("genuine")
case("wrong expected period",ep=13)
case("wrong expected hash",hash_override="0"*64)
case("bool period",period=True,ep=1)
case("invalid sense",lambda c:c[0].update(sense=">="))
case("missing rhs",lambda c:c[0].pop("rhs"))
case("leading-zero ID",lambda c:c[0].update(id="01"))
case("newline ID accepted",lambda c:c[0].update(id="1\n"))
case("unicode superscript RHS",lambda c:c[0].update(rhs="²"))
case("oversized coefficient",lambda c:c[0]["clause"][0].__setitem__(1,"9"*4500))
case("duplicate term additive",lambda c:c[0].update(clause=[[1,2],[1,-1]]))
case("arbitrary period with matching supplied hash",period=999999,ep=999999)
for arg in (["--selftest"],["--verify","unused.json"]):
    r=subprocess.run([sys.executable,"-B",str(source/"w95_exp2_lp_farkas_dual_verifier.py"),*arg],capture_output=True,text=True)
    print("CLI",arg,"rc",r.returncode,"stdout",r.stdout.strip().replace("\n"," "),"stderr",r.stderr.strip().replace("\n"," "))
print("proof interfaces",[x for x in dir(v) if x.startswith("verify_")])
